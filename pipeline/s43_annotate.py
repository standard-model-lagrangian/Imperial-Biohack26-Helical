"""Annotated top-100 table for the rationale and the worked example.

One row per submitted gene: rank, tier, cell type(s), therapeutic direction, the mechanism(s)
behind it (dysregulated pathway/TF, ligand-receptor axis, curated programme, reference IBD
pathways), which evidence layers support it, model shift, druggability and clinical status.

Inputs:  outputs/ranking_full.csv (s40), reference/ibd_pathways.csv (s09, optional)
Output:  outputs/submission/top100_annotated.csv
"""
from __future__ import annotations

import argparse

import numpy as np
import pandas as pd

from common import get_logger, load_config, load_csv_if, out_dir

log = get_logger("s43")


def _flag(row, col, thr=0.0):
    v = row.get(col)
    return v is not None and not pd.isna(v) and float(v) > thr


def therapeutic_direction(row) -> str:
    md = row.get("model_direction")
    if isinstance(md, str) and md:
        return md                                   # from the model edit (KO/KD -> inhibit, OE -> activate)
    d = row.get("direction")
    if d == "up":
        return "inhibit"                            # up in inflamed CD -> block it
    if d == "down":
        return "activate"
    return "unknown"


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--config")
    p.add_argument("--n-pathways", type=int, default=3)
    args = p.parse_args(argv)
    cfg = load_config(args.config)
    r = cfg["rank"]

    t = pd.read_csv(out_dir(cfg) / "ranking_full.csv", index_col=0)
    top = t[t["rank"].notna()].sort_values("rank")

    ref = load_csv_if(out_dir(cfg, "reference") / "ibd_pathways.csv")
    gene_pw: dict[str, list[tuple[float, str]]] = {}
    if ref is not None and not ref.empty:
        for term, w, members in zip(ref["term"], ref["weight"], ref["members"].astype(str)):
            for g in members.split(";"):
                gene_pw.setdefault(g, []).append((float(w), term))
    progs = cfg["programmes"]
    groups = list(r["cell_groups"])
    min_prior = cfg["opentargets"]["min_prior_score"]

    rows = []
    for g, row in top.iterrows():
        row = row.to_dict()
        layers = []
        if _flag(row, "prior", min_prior - 1e-12):
            layers.append("prior")
        if row.get("replicated") in (True, "True"):
            layers.append("DE")
        if _flag(row, "model_score", r["model_support"] - 1e-12):
            layers.append("model")
        if row.get("activity_replicated") in (True, "True"):
            layers.append("pathway_activity")
        if _flag(row, "lr"):
            layers.append("ligand_receptor")
        if _flag(row, "network"):
            layers.append("network")
        mech = [m for m in [row.get("activity_mechanism"), row.get("lr_axis")] if isinstance(m, str) and m]
        prog = [p_ for p_, m in progs.items() if g in m]
        pws = [term for _, term in sorted(gene_pw.get(g, []), reverse=True)[: args.n_pathways]]
        modality = [m for m, c in [("small_molecule", "tract_sm"), ("antibody", "tract_ab")]
                    if row.get(c) in (True, "True")]
        rows.append({
            "rank": int(row["rank"]), "gene": g, "tier": row.get("tier"),
            "cell_types": ";".join(gn for gn in groups if row.get(f"group_{gn}") in (True, "True")) or row.get("spec_label"),
            "direction": therapeutic_direction(row),
            "mechanism": " | ".join(mech) if mech else "",
            "programmes": ";".join(prog),
            "ibd_pathways": ";".join(pws),
            "evidence_layers": ";".join(layers), "n_layers": len(layers),
            "genetic": row.get("genetic"), "clinical": row.get("clinical"),
            "de_label": row.get("de_label"), "de_direction": row.get("direction"),
            "model_score": row.get("model_score"), "model_edit": row.get("model_edit"),
            "model_label": row.get("model_label"), "model_flag": row.get("flag"),
            "network_z": row.get("network_z"),
            "modality": ";".join(modality), "clinical_precedent": row.get("clinical_any"),
            "n_drugs": row.get("n_drugs"), "ibd_trial_hits": row.get("ibd_trial_hits"),
            "composite": row.get("composite"),
        })
    ann = pd.DataFrame(rows)
    path = out_dir(cfg, "submission") / "top100_annotated.csv"
    ann.to_csv(path, index=False)

    no_mech = ann[(ann["mechanism"] == "") & (ann["programmes"] == "") & (ann["ibd_pathways"] == "")]
    log.info("wrote %s (%d genes). Median evidence layers %.1f; %d genes with no mechanism label: %s",
             path, len(ann), float(np.median(ann["n_layers"])) if len(ann) else 0.0, len(no_mech),
             ", ".join(no_mech["gene"].head(20)))
    best = ann.sort_values(["n_layers", "rank"], ascending=[False, True]).head(5)
    log.info("worked-example candidates (most layers): %s",
             "; ".join(f"{g} ({l})" for g, l in zip(best["gene"], best["evidence_layers"])))


if __name__ == "__main__":
    main()
