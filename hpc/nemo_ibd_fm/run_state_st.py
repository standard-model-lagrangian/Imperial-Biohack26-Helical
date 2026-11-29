#!/usr/bin/env python3
"""Run Arc STATE ST-SE-Replogle generative KO prediction on covered targets.

1. Inspects pert_onehot_map.pt to compute exact overlap with Szonja's 52 + controls + nulls.
2. Replicates unperturbed CD_inflamed cells (with X_state from SE-600M) for each covered KO.
3. Runs `state tx infer --embed-key X_state` and compares predicted X_state embeddings
   against unperturbed Healthy centroids in X_state space per label.
"""
from __future__ import annotations

import argparse
import subprocess
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import torch


def load_pert_vocab(st_dir: Path) -> set[str]:
    map_path = st_dir / "pert_onehot_map.pt"
    if not map_path.exists():
        raise FileNotFoundError(f"Missing {map_path}")
    obj = torch.load(map_path, map_location="cpu", weights_only=False)
    if isinstance(obj, dict):
        return set(str(k) for k in obj.keys())
    return set(str(x) for x in obj)


def cosine_dist_rows(X: np.ndarray, target_vec: np.ndarray) -> np.ndarray:
    Xn = X / np.maximum(np.linalg.norm(X, axis=1, keepdims=True), 1e-12)
    tn = target_vec / max(float(np.linalg.norm(target_vec)), 1e-12)
    return 1.0 - (Xn @ tn)


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--unpert-se-h5ad", type=Path, required=True)
    p.add_argument("--manifest-tsv", type=Path, required=True)
    p.add_argument("--st-model-dir", type=Path, required=True)
    p.add_argument("--out-overlap", type=Path, required=True)
    p.add_argument("--out-scores", type=Path, required=True)
    p.add_argument("--work-dir", type=Path, required=True)
    p.add_argument("--checkpoint", default="checkpoints/final.ckpt")
    p.add_argument("--context-name", default="jurkat")
    args = p.parse_args()

    args.work_dir.mkdir(parents=True, exist_ok=True)
    vocab = load_pert_vocab(args.st_model_dir)

    manifest = pd.read_csv(args.manifest_tsv, sep="\t", keep_default_na=False, na_values=[""])
    ko_manifest = manifest[manifest["edit_type"] == "KO"].copy()
    ko_manifest["in_replogle_vocab"] = ko_manifest["target_gene"].isin(vocab)
    args.out_overlap.parent.mkdir(parents=True, exist_ok=True)
    ko_manifest[["label", "target_gene", "role", "qualifying_de", "in_replogle_vocab"]].to_csv(
        args.out_overlap, sep="\t", index=False
    )

    covered = ko_manifest[ko_manifest["in_replogle_vocab"]]
    print(
        f"ST-SE-{args.context_name} vocab size={len(vocab)} | "
        f"covered KO pairs={len(covered)}/{len(ko_manifest)} | "
        f"covered unique genes={covered['target_gene'].nunique()}/{ko_manifest['target_gene'].nunique()}"
    )
    if covered.empty:
        raise RuntimeError(f"Zero overlap between targets and {args.st_model_dir}/pert_onehot_map.pt")

    ad_unpert = ad.read_h5ad(args.unpert_se_h5ad)
    if "X_state" not in ad_unpert.obsm:
        raise KeyError("unperturbed_state_se.h5ad missing obsm['X_state']")

    # Replicate CD_inflamed cells for non-targeting + covered perturbations per label.
    # Use valid keys in cell_type_onehot_map.torch ('jurkat'/'k562') and batch_onehot_map.torch ('1').
    blocks = []
    inf_mask = ad_unpert.obs["condition"].astype(str) == "CD_inflamed"
    ad_inf = ad_unpert[inf_mask].copy()
    ad_inf.obs["pert_gene"] = "non-targeting"
    ad_inf.obs["cell_type"] = args.context_name
    ad_inf.obs["gem_group"] = "1"
    blocks.append(ad_inf)

    for _, row in covered.iterrows():
        lbl = row["label"]
        tg = row["target_gene"]
        sub = ad_unpert[(ad_unpert.obs["label"] == lbl) & (ad_unpert.obs["condition"] == "CD_inflamed")].copy()
        sub.obs["pert_gene"] = tg
        sub.obs["cell_type"] = args.context_name
        sub.obs["gem_group"] = "1"
        sub.obs["role"] = row["role"]
        sub.obs["target_gene"] = tg
        blocks.append(sub)

    ad_infer_in = ad.concat(blocks, join="inner", merge="same")
    ad_infer_in.obs_names_make_unique()
    in_h5ad = args.work_dir / "st_infer_input.h5ad"
    out_h5ad = args.work_dir / "st_infer_output.h5ad"
    ad_infer_in.write_h5ad(in_h5ad)

    ckpt_path = args.st_model_dir / args.checkpoint
    cmd = [
        "state",
        "tx",
        "infer",
        "--model-dir", str(args.st_model_dir),
        "--checkpoint", str(ckpt_path),
        "--adata", str(in_h5ad),
        "--pert-col", "pert_gene",
        "--embed-key", "X_state",
        "--celltype-col", "cell_type",
        "--batch-col", "gem_group",
        "--control-pert", "non-targeting",
        "--output", str(out_h5ad),
    ]
    print("Running:", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)

    ad_pred = ad.read_h5ad(out_h5ad)
    if "X_state" in ad_pred.obsm:
        X_pred = np.asarray(ad_pred.obsm["X_state"], dtype=np.float32)
    elif "X_state_pred" in ad_pred.obsm:
        X_pred = np.asarray(ad_pred.obsm["X_state_pred"], dtype=np.float32)
    else:
        raise KeyError(f"Predicted X_state missing in {out_h5ad} obsm keys={list(ad_pred.obsm.keys())}")

    ad_h = ad_unpert[ad_unpert.obs["condition"].astype(str) == "Healthy"]
    X_h_state = np.asarray(ad_h.obsm["X_state"], dtype=np.float32)

    nt_mask = ad_pred.obs["pert_gene"].astype(str) == "non-targeting"
    rows_out = []
    for lbl in sorted(covered["label"].unique()):
        h_lbl = (ad_h.obs["label"].astype(str) == lbl).to_numpy()
        mu_h = X_h_state[h_lbl].mean(axis=0)
        lbl_mask = (ad_pred.obs["label"].astype(str) == lbl).to_numpy()

        nt_lbl = nt_mask.to_numpy() & lbl_mask
        d_nt = cosine_dist_rows(X_pred[nt_lbl], mu_h)
        nt_df = pd.DataFrame({
            "orig_cell_id": ad_pred.obs.loc[nt_lbl, "orig_cell_id"].astype(str).to_numpy(),
            "individual_id": ad_pred.obs.loc[nt_lbl, "individual_id"].astype(str).to_numpy(),
            "cohort": ad_pred.obs.loc[nt_lbl, "cohort"].astype(str).to_numpy(),
            "d_nt": d_nt,
        })

        for _, mrow in covered[covered["label"] == lbl].iterrows():
            tg = mrow["target_gene"]
            pm = (ad_pred.obs["pert_gene"].astype(str) == tg).to_numpy() & lbl_mask
            if pm.sum() == 0:
                continue
            d_pert = cosine_dist_rows(X_pred[pm], mu_h)
            df = pd.DataFrame({
                "orig_cell_id": ad_pred.obs.loc[pm, "orig_cell_id"].astype(str).to_numpy(),
                "individual_id": ad_pred.obs.loc[pm, "individual_id"].astype(str).to_numpy(),
                "cohort": ad_pred.obs.loc[pm, "cohort"].astype(str).to_numpy(),
                "d_pert": d_pert,
            }).merge(nt_df[["orig_cell_id", "d_nt"]], on="orig_cell_id", how="left")
            df["delta_cos"] = (df["d_nt"] - df["d_pert"]) / np.maximum(df["d_nt"], 1e-6)
            donor_means = df.groupby(["cohort", "individual_id"], as_index=False)["delta_cos"].mean()
            rows_out.append({
                "label": lbl,
                "target_gene": tg,
                "role": mrow["role"],
                "edit_type": "KO",
                "st_context": args.context_name,
                "mean_delta_cos": float(donor_means["delta_cos"].mean()),
                "disc_delta_cos": float(donor_means.loc[donor_means["cohort"] == "Discovery", "delta_cos"].mean()),
                "rep_delta_cos": float(donor_means.loc[donor_means["cohort"] == "Replication", "delta_cos"].mean()),
                "n_donors": int(len(donor_means)),
            })

    out_df = pd.DataFrame(rows_out)
    out_df.to_csv(args.out_scores, sep="\t", index=False)
    print(f"STATE ST-{args.context_name} finished: scored {len(out_df)} pairs -> {args.out_scores}")


if __name__ == "__main__":
    main()
