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

from common import get_logger, load_config, out_dir

log = get_logger("s30")


def model_weights(cfg, model) -> dict:
    qc = json.load(open(out_dir(cfg, "scores") / f"{model}_qc.json"))
    w = {}
    for label, q in qc.items():
        w[label] = 0.0 if not q["go"] else (0.5 if q.get("positive_calibrated") is False else 1.0)
    return w


def credited(df: pd.DataFrame) -> pd.Series:
    ok = (df["ci_low"] > 0) & df["identity_ok"].astype(bool)
    return df["z"].where(ok, 0.0).fillna(0.0)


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
        df = pd.read_csv(sd / f"{m}.csv")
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
        zs, ws, wm = [], [], []
        for m in models:
            z, w = r.get(f"zc_{m}", np.nan), r.get(f"w_{m}", 0.0)
            if pd.notna(z) and pd.notna(w) and w > 0:
                arch = kd_oe_w if (m == "scgpt" and r["edit_type"] in ("KD", "OE")) else 1.0
                zs.append(z)
                ws.append(w * arch)
                wm.append(w)
        if not zs:
            comb.append(0.0); flag.append("no_model_passed")
        elif len(zs) == 1:
            comb.append(zs[0] * wm[0]); flag.append("single_model")  # one model: its z, down-weighted if calibration failed
        elif np.sign(zs[0]) != np.sign(zs[1]) and zs[0] != 0 and zs[1] != 0:
            comb.append(0.0); flag.append("models_disagree")
        else:
            zs, ws = np.array(zs), np.array(ws)
            comb.append(float((ws * zs).sum() / np.sqrt((ws ** 2).sum()))); flag.append("agree")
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
