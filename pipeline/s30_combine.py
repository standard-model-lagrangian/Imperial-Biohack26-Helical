"""Stage 3: combine Geneformer and scGPT into one model-support score per gene.

  - per model and label: weight 0 if the go/no-go failed, 0.5 if positive controls failed
  - credit an edit only if its donor-bootstrap interval excludes 0 and identity is preserved
  - weighted Stouffer across models when both agree in sign; flag disagreement
    (scGPT weighted 2:1 for knockdown and overexpression, which Geneformer reads poorly)
  - best edit per gene across labels; direction (inhibit / activate)
  - direction-aware druggability: activation x0.5, and x0.5 again without antibody access

Output: outputs/model_layer.csv
"""
from __future__ import annotations

import argparse
import json

import numpy as np
import pandas as pd

from common import get_logger, load_config, load_csv_if, out_dir

log = get_logger("s30")


def model_weights(cfg, model) -> dict:
    qc = json.load(open(out_dir(cfg, "scores") / f"{model}_qc.json"))
    w = {}
    for label, q in qc.items():
        w[label] = 0.0 if not q["go"] else (0.5 if q.get("positive_calibrated") is False else 1.0)
    return w


def credited(df: pd.DataFrame) -> pd.Series:
    ok = ((df["ci_low"] > 0) | (df["ci_high"] < 0)) & df["identity_ok"].astype(bool)
    return df["z"].where(ok, 0.0).fillna(0.0)


def mechanistic_support_genes(cfg: dict) -> set[str] | None:
    """Genes with mechanistic support from s06 (activity), s07 (LR axes) or s08 (network top decile)."""
    found_any = False
    sup: set[str] = set()

    mech = load_csv_if(out_dir(cfg, "activity") / "mechanism_genes.csv")
    if mech is not None:
        found_any = True
        if "gene" in mech.columns:
            sup |= set(mech["gene"].dropna().astype(str))

    lr = load_csv_if(out_dir(cfg, "signalling") / "lr_axes.csv")
    if lr is not None:
        found_any = True
        if not lr.empty and "replicated" in lr.columns:
            for gs in lr.loc[lr["replicated"].astype(bool), "genes"].dropna():
                sup |= {g for g in str(gs).split(";") if g}

    net = load_csv_if(out_dir(cfg, "network") / "propagation.csv")
    if net is not None:
        found_any = True
        if not net.empty and "network_z" in net.columns:
            q = cfg.get("network", {}).get("top_quantile", 0.90)
            thresh = float(net["network_z"].quantile(q))
            sup |= set(net.loc[net["network_z"] >= thresh, "gene"].dropna().astype(str))

    return sup if found_any else None


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--config")
    args = p.parse_args(argv)
    cfg = load_config(args.config)
    sd = out_dir(cfg, "scores")
    models = [m for m in ["geneformer", "scgpt"] if (sd / f"{m}.csv").exists()]
    if not models:
        raise SystemExit("no score files; run s20_score.py first")

    parts = []
    for m in models:
        df = pd.read_csv(sd / f"{m}.csv", keep_default_na=False, na_values=[""])
        df = df[df["role"].isin(["candidate", "positive"])].copy()
        w = model_weights(cfg, m)
        df["w"] = df["label"].map(w).fillna(0.0)
        df["zc"] = credited(df)
        parts.append(df[["label", "edit_id", "edit_type", "target_gene", "role", "z", "zc", "w",
                         "mean_shift", "linear_shift"]].rename(columns={
            "z": f"z_{m}", "zc": f"zc_{m}", "w": f"w_{m}", "mean_shift": f"shift_{m}", "linear_shift": f"linear_{m}"}))
    df = parts[0]
    for other in parts[1:]:
        df = df.merge(other, on=["label", "edit_id", "edit_type", "target_gene", "role"], how="outer")

    kd_oe_w = cfg["combine"]["kd_oe_scgpt_weight"]
    comb, flag = [], []
    for _, r in df.iterrows():
        zs, ws, wm, raw_zs = [], [], [], []
        for m in models:
            zc, zr, w = r.get(f"zc_{m}", np.nan), r.get(f"z_{m}", np.nan), r.get(f"w_{m}", 0.0)
            if pd.notna(zc) and pd.notna(w) and w > 0:
                arch = kd_oe_w if (m == "scgpt" and r["edit_type"] in ("KD", "OE")) else 1.0
                zs.append(float(zc))
                ws.append(float(w * arch))
                wm.append(float(w))
                raw_zs.append(float(zr) if pd.notna(zr) else 0.0)
        pos_idx = [i for i, v in enumerate(zs) if v > 0]
        neg_ci = any(v < 0 for v in zs)
        if not pos_idx:
            comb.append(0.0); flag.append("no_model_passed")
        elif neg_ci or any(rz < -1.0 for i, rz in enumerate(raw_zs) if i not in pos_idx):
            comb.append(0.0); flag.append("models_disagree")
        elif len(zs) == 1:
            comb.append(zs[0] * wm[0]); flag.append("single_model")
        elif len(pos_idx) == 1:
            zs_a, ws_a = np.array(zs), np.array(ws)
            comb.append(float((ws_a * zs_a).sum() / np.sqrt((ws_a ** 2).sum()))); flag.append("single_model_ci")
        else:
            zs_a, ws_a = np.array(zs), np.array(ws)
            comb.append(float((ws_a * zs_a).sum() / np.sqrt((ws_a ** 2).sum()))); flag.append("agree")
    df["z_combined"] = comb
    df["flag"] = flag

    # Direction-aware druggability, per edit
    df["direction"] = np.where(df["edit_type"] == "OE", "activate", "inhibit")
    gt = pd.read_csv(out_dir(cfg) / "gene_table.csv").set_index("symbol")
    tg = pd.read_csv(out_dir(cfg, "opentargets") / "targets.csv").set_index("ensembl_id")
    ab = df["target_gene"].map(gt["ensembl_id"]).map(tg["tract_ab"]).fillna(False).astype(bool)
    act = df["direction"] == "activate"
    df["druggability_mult"] = np.where(act, 0.5, 1.0) * np.where(act & ~ab, 0.5, 1.0)
    df["model_score"] = df["z_combined"].clip(lower=0) * df["druggability_mult"]

    # Mechanistic biology gate (s06/s07/s08)
    sup = mechanistic_support_genes(cfg)
    penalty = float(cfg.get("rank", {}).get("biology_gate_penalty", 1.0))
    if sup is not None and penalty < 1.0:
        has_sup = df["target_gene"].isin(sup)
        df["mechanistic_support"] = has_sup
        df["model_score"] = np.where(has_sup, df["model_score"], df["model_score"] * penalty)
        log.info("biology gate (x%.2f): %d / %d edits have mechanistic support",
                 penalty, int(has_sup.sum()), len(df))
    else:
        df["mechanistic_support"] = True

    df = df.rename(columns={"target_gene": "gene"}).sort_values("model_score", ascending=False)

    # Best edit per gene and cell type (used for the per-cell-type quotas in s40) ...
    df.drop_duplicates(["label", "gene"]).to_csv(out_dir(cfg) / "model_by_label.csv", index=False)
    # ... and best edit per gene overall
    best = df.drop_duplicates("gene")
    best.to_csv(out_dir(cfg) / "model_layer.csv", index=False)
    log.info("model layer: %d genes, %d with model_score > 2; flags %s", len(best),
             (best["model_score"] > 2).sum(), best["flag"].value_counts().to_dict())


if __name__ == "__main__":
    main()
