"""Data-derived reference of IBD biology, used to measure and reward functional coverage.

Pathways from Reactome, GO Biological Process and MSigDB Hallmark that are enriched among
  (a) genes with Open Targets genetic or clinical evidence for IBD / Crohn's, and
  (b) genes with replicated DE in our fibroblasts or myeloid cells (up or down),
redundancy-filtered (orsum rule) and weighted by -log10 FDR (capped).

Output: outputs/reference/ibd_pathways.csv
  library, term, weight, source (genetics / data / both), n_members, members (;-separated,
  all background genes in the pathway, so any chosen gene in it counts as coverage)
"""
from __future__ import annotations

import argparse

import numpy as np
import pandas as pd

from common import detection_by_label, get_logger, load_config, out_dir, symbol_map
from s42_enrichment import load_library, ora, orsum_filter

log = get_logger("s09")


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--config")
    args = p.parse_args(argv)
    cfg = load_config(args.config)
    rcfg = cfg["reference"]
    e = {"min_size": rcfg["min_size"], "max_size": rcfg["max_size"],
         "ibd_keywords": cfg["enrichment"]["ibd_keywords"]}
    libs = {name: load_library(cfg, name) for name in rcfg["libraries"]}

    gt, ens2sym = symbol_map(cfg)
    det = detection_by_label(cfg)
    # Excluded genes (ribosomal, mitochondrial, stress, sex, housekeeping) can never be chosen,
    # so pathways they drive (e.g. translation) would only inflate the reference.
    excluded = set(gt.index[gt["exclusion"].notna()])
    background = set(det.index[det.max(axis=1) > 0]) - excluded
    assoc = pd.read_csv(out_dir(cfg, "opentargets") / "associations.csv")
    assoc["gene"] = assoc["ensembl_id"].map(ens2sym).fillna(assoc["symbol"])
    cols = [c for c in assoc.columns if c.endswith(("_genetic_association", "_clinical"))]
    ibd_genes = set(assoc.loc[assoc[cols].max(axis=1) >= rcfg["ot_min_score"], "gene"]) & background

    rep = pd.read_csv(out_dir(cfg, "de") / "replicated.csv")
    groups = cfg["rank"]["cell_groups"]
    lists = {"genetics": sorted(ibd_genes)}
    for gname, g in groups.items():
        genes = set(rep.loc[rep["replicated"] & rep["label"].isin(g["labels"]), "gene"]) & background
        lists[f"data_{gname}"] = sorted(genes)
    log.info("input lists: %s", {k: len(v) for k, v in lists.items()})

    frames = []
    for name, genes in lists.items():
        if len(genes) < 10:
            continue
        df = ora(genes, background, libs, e)
        if df.empty:
            continue
        df = df[df["fdr"] < rcfg["fdr"]].assign(source="genetics" if name == "genetics" else "data")
        frames.append(df)
    allsig = pd.concat(frames, ignore_index=True)
    src = allsig.groupby(["library", "term"])["source"].agg(lambda s: "both" if s.nunique() > 1 else s.iloc[0])
    best = allsig.sort_values("p").drop_duplicates(["library", "term"]).set_index(["library", "term"])
    best["source"] = src
    best = orsum_filter(best.reset_index())

    rows = []
    for _, r in best.iterrows():
        members = libs[r["library"]][r["term"]] & background
        rows.append({"library": r["library"], "term": r["term"], "source": r["source"],
                     "weight": float(min(-np.log10(max(r["fdr"], 1e-300)), rcfg["weight_cap"])),
                     "n_members": len(members), "members": ";".join(sorted(members))})
    ref = pd.DataFrame(rows).sort_values("weight", ascending=False)
    ref.to_csv(out_dir(cfg, "reference") / "ibd_pathways.csv", index=False)
    log.info("reference: %d non-redundant pathways (%s). Top: %s", len(ref), ref["source"].value_counts().to_dict(),
             "; ".join(ref["term"].head(8)))


if __name__ == "__main__":
    main()
