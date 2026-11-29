#!/usr/bin/env python3
"""Score and rank Szonja's 52 targets across Geneformer, scGPT, TranscriptFormer, STATE, and PCA check.

Methodology:
  - Donor-averaged cosine shift toward Healthy centroid per label (`d_cos(base, H) - d_cos(pert, H)` / `d_cos(base, H)`)
  - Cell-type identity preservation gate (>=90% of perturbed cells remain closest to their own label's Healthy centroid)
  - In-window gate (`in_window_frac >= 0.10` for Geneformer/scGPT/TranscriptFormer; otherwise NA, never 0)
  - Expression-matched neutral background (`null_bg`) z-score calibration per (model, label, edit_type)
  - Equal-weighted NA-aware percentile rank across passing models
  - PCA linear count-zeroing diagnostic to measure correlation with trivial expression x DE shift
"""
from __future__ import annotations

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import spearmanr


def cosine_dist_matrix(X: np.ndarray, target_vec: np.ndarray) -> np.ndarray:
    Xn = X / np.maximum(np.linalg.norm(X, axis=1, keepdims=True), 1e-12)
    tn = target_vec / max(float(np.linalg.norm(target_vec)), 1e-12)
    return 1.0 - (Xn @ tn)


def compute_pca_embeddings(h5ad_path: Path, n_pcs: int = 50) -> tuple[pd.DataFrame, np.ndarray]:
    """2-minute CPU diagnostic: fit PCA on unperturbed cells, project all cells."""
    adata = ad.read_h5ad(h5ad_path)
    X_raw = sp.csr_matrix(adata.X)
    tot = np.maximum(adata.obs["orig_total"].to_numpy(dtype=np.float32), 1.0)
    # Use log1p CPM with fixed orig_total, centered/projected via SVD on top 3,000 HVGs of unperturbed cells.
    unpert_mask = (adata.obs["edit_type"].astype(str) == "none").to_numpy()
    X_norm = X_raw.multiply(1e4 / tot[:, None]).tocsr()
    X_log = X_norm.copy()
    X_log.data = np.log1p(X_log.data)

    X_unpert = X_log[unpert_mask].toarray()
    var_g = X_unpert.var(axis=0)
    hvg_idx = np.argsort(-var_g)[:3000]
    mu = X_unpert[:, hvg_idx].mean(axis=0)
    sd = np.maximum(X_unpert[:, hvg_idx].std(axis=0), 1e-6)
    Xu = (X_unpert[:, hvg_idx] - mu) / sd
    _, _, vt = np.linalg.svd(Xu, full_matrices=False)
    V = vt[:n_pcs].T  # [3000, n_pcs]

    # Project all cells in chunks to save RAM.
    n = adata.n_obs
    emb = np.zeros((n, n_pcs), dtype=np.float32)
    for s in range(0, n, 4096):
        e = min(s + 4096, n)
        Xc = (X_log[s:e, hvg_idx].toarray() - mu) / sd
        emb[s:e] = Xc @ V

    obs = adata.obs.copy()
    obs["in_window"] = True
    return obs, emb


def score_embedding_model(
    obs: pd.DataFrame,
    emb: np.ndarray,
    model_name: str,
    min_in_window: float = 0.10,
    min_id_keep: float = 0.90,
) -> pd.DataFrame:
    emb = emb.astype(np.float32)
    labels = sorted(obs["label"].astype(str).unique())

    # Donor-balanced Healthy centroids per label.
    healthy_centroids = {}
    for lbl in labels:
        hm = (obs["label"].astype(str) == lbl) & (obs["role"].astype(str) == "healthy_ref")
        hdf = obs.loc[hm, ["individual_id"]].copy()
        hdf["_row"] = np.where(hm)[0]
        donor_vecs = [emb[grp["_row"].to_numpy()].mean(axis=0) for _, grp in hdf.groupby("individual_id", observed=True)]
        healthy_centroids[lbl] = np.mean(donor_vecs, axis=0)

    centroid_mat = np.stack([healthy_centroids[l] for l in labels], axis=0)  # [L, d]
    centroid_norm = centroid_mat / np.maximum(np.linalg.norm(centroid_mat, axis=1, keepdims=True), 1e-12)

    # Precompute unperturbed CD_inflamed distances to own Healthy centroid.
    base_mask = (obs["role"].astype(str) == "inflamed_base").to_numpy()
    base_rows = np.where(base_mask)[0]
    base_lookup = {}
    for r in base_rows:
        lbl = str(obs["label"].iloc[r])
        cid = str(obs["orig_cell_id"].iloc[r])
        d_base = float(cosine_dist_matrix(emb[r:r + 1], healthy_centroids[lbl])[0])
        base_lookup[(cid, lbl)] = d_base

    pert_mask = (obs["edit_type"].astype(str) != "none").to_numpy()
    p_obs = obs.loc[pert_mask].copy()
    p_emb = emb[pert_mask]

    # Cell-type identity preservation against all 4 Healthy centroids.
    p_emb_n = p_emb / np.maximum(np.linalg.norm(p_emb, axis=1, keepdims=True), 1e-12)
    nearest_idx = np.argmax(p_emb_n @ centroid_norm.T, axis=1)
    p_obs["_id_keep"] = [labels[i] == str(lbl) for i, lbl in zip(nearest_idx, p_obs["label"])]

    # Cosine shift toward own label's Healthy centroid.
    d_pert = np.zeros(len(p_obs), dtype=np.float32)
    d_base = np.zeros(len(p_obs), dtype=np.float32)
    for i, (lbl, cid) in enumerate(zip(p_obs["label"].astype(str), p_obs["orig_cell_id"].astype(str))):
        d_pert[i] = float(cosine_dist_matrix(p_emb[i:i + 1], healthy_centroids[lbl])[0])
        d_base[i] = base_lookup[(cid, lbl)]
    p_obs["_delta_cos"] = (d_base - d_pert) / np.maximum(d_base, 1e-6)

    # Aggregate first by donor within each (label, target_gene, edit_type, role), then across donors.
    donor_agg = (
        p_obs.groupby(
            ["label", "target_gene", "target_ensembl", "edit_type", "role", "qualifying_de", "edit_scope", "cohort", "individual_id"],
            as_index=False,
            observed=True,
        )
        .agg(
            delta_cos=("_delta_cos", "mean"),
            id_keep=("_id_keep", "mean"),
            in_window=("in_window", "mean") if "in_window" in p_obs.columns else ("_id_keep", lambda s: 1.0),
            expr_before=("gene_expressed_before", "mean"),
        )
    )

    pair_agg = (
        donor_agg.groupby(
            ["label", "target_gene", "target_ensembl", "edit_type", "role", "qualifying_de", "edit_scope"],
            as_index=False,
            observed=True,
        )
        .agg(
            raw_shift=("delta_cos", "mean"),
            id_keep=("id_keep", "mean"),
            in_window_frac=("in_window", "mean"),
            expr_before=("expr_before", "mean"),
            n_donors=("individual_id", "nunique"),
        )
    )
    cohort_agg = (
        donor_agg.groupby(["label", "target_gene", "edit_type", "cohort"], as_index=False, observed=True)["delta_cos"]
        .mean()
        .pivot(index=["label", "target_gene", "edit_type"], columns="cohort", values="delta_cos")
        .reset_index()
        .rename(columns={"Discovery": "disc_shift", "Replication": "rep_shift"})
    )
    pair_agg = pair_agg.merge(cohort_agg, on=["label", "target_gene", "edit_type"], how="left")

    # Calibrate against expression-matched neutral nulls per (label, edit_type).
    z_vals = []
    valid_flags = []
    for _, row in pair_agg.iterrows():
        nulls = pair_agg[
            (pair_agg["label"] == row["label"])
            & (pair_agg["edit_type"] == row["edit_type"])
            & (pair_agg["role"] == "null_bg")
            & (pair_agg["in_window_frac"] >= min_in_window)
        ]
        in_win_ok = float(row["in_window_frac"]) >= min_in_window
        id_ok = float(row["id_keep"]) >= min_id_keep
        if not in_win_ok or not id_ok or len(nulls) < 3:
            z_vals.append(np.nan)
            valid_flags.append(f"gate_fail(win={in_win_ok},id={id_ok})")
            continue
        mu_n = float(nulls["raw_shift"].mean())
        sd_n = max(float(nulls["raw_shift"].std(ddof=1)), 1e-6)
        z_vals.append((float(row["raw_shift"]) - mu_n) / sd_n)
        valid_flags.append("ok")

    pair_agg["z_null"] = z_vals
    pair_agg["status"] = valid_flags
    pair_agg["model"] = model_name
    return pair_agg


def load_npz_obs_emb(path: Path) -> tuple[pd.DataFrame, np.ndarray]:
    z = np.load(path, allow_pickle=False)
    data = {k: z[k] for k in z.files if k not in ("emb", "obs_names")}
    obs = pd.DataFrame(data, index=z["obs_names"])
    if "in_window" not in obs.columns:
        obs["in_window"] = True
    return obs, z["emb"]


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--h5ad", type=Path, required=True)
    p.add_argument("--targets-tsv", type=Path, required=True)
    p.add_argument("--outputs-dir", type=Path, required=True)
    args = p.parse_args()

    model_files = {
        "geneformer": args.outputs_dir / "geneformer_emb.npz",
        "scgpt": args.outputs_dir / "scgpt_emb.npz",
        "transcriptformer": args.outputs_dir / "transcriptformer_emb.npz",
        "state_se": args.outputs_dir / "state_se_emb.npz",
    }

    all_scores = []
    # Always run 2-minute PCA diagnostic.
    pca_obs, pca_emb = compute_pca_embeddings(args.h5ad)
    all_scores.append(score_embedding_model(pca_obs, pca_emb, "pca_diag"))

    loaded_models = []
    for mname, path in model_files.items():
        if path.exists():
            obs, emb = load_npz_obs_emb(path)
            all_scores.append(score_embedding_model(obs, emb, mname))
            loaded_models.append(mname)
        else:
            print(f"Warning: missing {path}, skipping {mname}")

    # Optionally include STATE ST-SE-Replogle KO-only scores.
    st_path = args.outputs_dir / "state_st_jurkat_scores.tsv"
    if st_path.exists():
        st_df = pd.read_csv(st_path, sep="\t", keep_default_na=False, na_values=[""])
        if not st_df.empty:
            st_df["model"] = "state_st"
            st_df["raw_shift"] = st_df["mean_delta_cos"]
            # Calibrate ST against its own covered null_bg if >=3 nulls present.
            z_st = []
            for _, row in st_df.iterrows():
                nulls = st_df[(st_df["label"] == row["label"]) & (st_df["role"] == "null_bg")]
                if len(nulls) >= 3:
                    z_st.append((row["raw_shift"] - nulls["raw_shift"].mean()) / max(nulls["raw_shift"].std(ddof=1), 1e-6))
                else:
                    z_st.append(row["raw_shift"])
            st_df["z_null"] = z_st
            st_df["status"] = "ok"
            all_scores.append(st_df)
            loaded_models.append("state_st")

    scores_df = pd.concat(all_scores, ignore_index=True)
    scores_df.to_csv(args.outputs_dir / "nemo_fm_per_pair_scores.tsv", sep="\t", index=False)

    # Equal-weighted consensus strictly over the 4 full-coverage FMs; keep state_st as diagnostic column.
    primary_fms = ["geneformer", "scgpt", "transcriptformer", "state_se"]
    fm_models = [m for m in primary_fms if m in loaded_models]
    cand_df = scores_df[scores_df["model"].isin(fm_models) & (scores_df["role"] == "candidate")].copy()
    cand_df["pct_rank"] = cand_df.groupby(["model", "label", "edit_type"], observed=True)["z_null"].rank(pct=True) * 100.0

    piv_ko = (
        cand_df[cand_df["edit_type"] == "KO"]
        .pivot(index=["label", "target_gene", "qualifying_de", "edit_scope"], columns="model", values="pct_rank")
        .reset_index()
    )
    piv_oe = (
        cand_df[cand_df["edit_type"] == "OE"]
        .pivot(index=["label", "target_gene"], columns="model", values="pct_rank")
        .reset_index()
    )
    avail_cols = [c for c in fm_models if c in piv_ko.columns]
    piv_ko["n_models_scored"] = piv_ko[avail_cols].notna().sum(axis=1)
    piv_ko["mean_ko_rank"] = piv_ko[avail_cols].mean(axis=1, skipna=True)

    avail_oe = [c for c in fm_models if c in piv_oe.columns]
    piv_oe["mean_oe_rank"] = piv_oe[avail_oe].mean(axis=1, skipna=True)
    merged = piv_ko.merge(piv_oe[["label", "target_gene", "mean_oe_rank"]], on=["label", "target_gene"], how="left")
    merged["ko_minus_oe_rank"] = merged["mean_ko_rank"] - merged["mean_oe_rank"]

    if "state_st" in loaded_models:
        st_sub = scores_df[(scores_df["model"] == "state_st") & (scores_df["role"] == "candidate")][
            ["label", "target_gene", "z_null"]
        ].rename(columns={"z_null": "state_st_ko_z"})
        merged = merged.merge(st_sub, on=["label", "target_gene"], how="left")

    # Collapse to one row per gene (prefer best qualifying macrophage DE label; keep best fibro score separately).
    mac = merged[merged["qualifying_de"] == True].sort_values("mean_ko_rank", ascending=False)
    best_mac = mac.groupby("target_gene", as_index=False, observed=True).first()
    fib = merged[merged["label"] == "Fibroblasts"][["target_gene", "mean_ko_rank"]].rename(
        columns={"mean_ko_rank": "fibro_ko_rank"}
    )

    targets_df = pd.read_csv(args.targets_tsv, sep="\t", keep_default_na=False, na_values=[""])
    final = targets_df.merge(best_mac, left_on="symbol", right_on="target_gene", how="left").merge(
        fib, left_on="symbol", right_on="target_gene", how="left"
    )
    final = final.sort_values(["mean_ko_rank", "n_kept_terms"], ascending=[False, False])
    final.to_csv(args.outputs_dir / "nemo_fm_52_ranked.csv", index=False)

    # Write concise diagnostics report (controls, PCA correlation, cohort concordance).
    diag_lines = ["# NEMO 4-FM Diagnostics", "", f"Models scored: {', '.join(loaded_models)}", ""]
    pca_ko = scores_df[(scores_df["model"] == "pca_diag") & (scores_df["edit_type"] == "KO")][
        ["label", "target_gene", "z_null"]
    ].rename(columns={"z_null": "pca_z"})
    diag_lines.append("## PCA Correlation & Control Separation (KO)")
    for m in loaded_models:
        sub = scores_df[(scores_df["model"] == m) & (scores_df["edit_type"] == "KO")].merge(
            pca_ko, on=["label", "target_gene"], how="inner"
        )
        valid = sub.dropna(subset=["z_null", "pca_z"])
        rho = spearmanr(valid["z_null"], valid["pca_z"]).statistic if len(valid) >= 5 else float("nan")
        pos_m = sub[sub["role"] == "pos_ctrl"]["z_null"].mean()
        neg_m = sub[sub["role"] == "neg_ctrl"]["z_null"].mean()
        both_pos = sub.dropna(subset=["disc_shift", "rep_shift"])
        sign_agree = float(((both_pos["disc_shift"] > 0) == (both_pos["rep_shift"] > 0)).mean()) if len(both_pos) else float("nan")
        diag_lines.append(
            f"- **{m}**: Spearman vs PCA = `{rho:.3f}` | pos_ctrl mean z = `{pos_m:.2f}` | "
            f"neg_ctrl mean z = `{neg_m:.2f}` | Disc/Rep sign agreement = `{sign_agree:.1%}`"
        )
    (args.outputs_dir / "nemo_fm_diagnostics.md").write_text("\n".join(diag_lines) + "\n", encoding="utf-8")
    print(f"Wrote ranked 52 targets to {args.outputs_dir / 'nemo_fm_52_ranked.csv'}")


if __name__ == "__main__":
    main()
