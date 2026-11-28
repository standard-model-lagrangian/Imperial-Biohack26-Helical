"""Functional score check: pathway over-representation of the top 100.

Downloads Enrichr gene-set libraries (Reactome, GO Biological Process, KEGG; config), then
runs a hypergeometric test for the submission and for the DE baseline, against a background
of every gene that could have been ranked (all atlas genes detected in the focus cells).
Reports significant terms, how many match IBD-relevant keywords, and how many distinct
gene sets drive them, so a narrow list (one pathway repeated) is visible.

Outputs (outputs/enrichment/):
  <library>.gmt.txt            cached libraries
  enrichment_<list>.csv        term, library, overlap, p, fdr, ibd_relevant, genes
  enrichment_summary.json      per list: significant terms, IBD-relevant terms, breadth
"""
from __future__ import annotations

import argparse

import numpy as np
import pandas as pd
import requests
from scipy.stats import hypergeom

from common import detection_by_label, get_logger, load_config, out_dir, write_json

log = get_logger("s42")


def load_library(cfg, name: str) -> dict[str, set[str]]:
    path = out_dir(cfg, "enrichment") / f"{name}.gmt.txt"
    if not path.exists():
        r = requests.get(cfg["enrichment"]["url"] + name, timeout=120)
        r.raise_for_status()
        path.write_text(r.text, encoding="utf-8")
    sets = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        parts = line.split("\t")
        if len(parts) > 2:
            sets[parts[0]] = {g.split(",")[0] for g in parts[2:] if g}
    return sets


def bh(p: np.ndarray) -> np.ndarray:
    n = len(p)
    order = np.argsort(p)
    q = p[order] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(q, 0, 1)
    return out


def ora(genes: list[str], background: set[str], libs: dict, e: dict) -> pd.DataFrame:
    hits = set(genes) & background
    M, N = len(background), len(hits)
    rows = []
    for lib, sets in libs.items():
        for term, members in sets.items():
            K_set = members & background
            if not (e["min_size"] <= len(K_set) <= e["max_size"]):
                continue
            ov = hits & K_set
            if not ov:
                continue
            rows.append({"library": lib, "term": term, "set_size": len(K_set), "overlap": len(ov),
                         "p": hypergeom.sf(len(ov) - 1, M, len(K_set), N), "genes": ";".join(sorted(ov))})
    df = pd.DataFrame(rows)
    if df.empty:
        return df
    df["fdr"] = bh(df["p"].values)
    kw = [k.lower() for k in e["ibd_keywords"]]
    df["ibd_relevant"] = df["term"].str.lower().map(lambda s: any(k in s for k in kw))
    return df.sort_values("p")


def orsum_filter(df: pd.DataFrame, gene_col: str = "genes") -> pd.DataFrame:
    """Redundancy filter (orsum principle, Ozisik et al. 2022): walking terms from most to least
    significant, drop a term if an already-kept term annotates at least the same genes."""
    kept, kept_sets = [], []
    for i, r in df.sort_values("p").iterrows():
        g = set(str(r[gene_col]).split(";"))
        if any(g <= k for k in kept_sets):
            continue
        kept.append(i)
        kept_sets.append(g)
    return df.loc[kept]


def summarise(df: pd.DataFrame, fdr: float, n_genes: int) -> dict:
    if df.empty:
        return {"significant_terms": 0}
    sig = df[df["fdr"] < fdr]
    genes_in_sig = set(g for s in sig["genes"] for g in s.split(";"))
    # Breadth: greedy count of significant terms that each add genes not already explained
    covered, distinct = set(), 0
    for s in sig.sort_values("p")["genes"]:
        new = set(s.split(";")) - covered
        if len(new) >= 2:
            distinct += 1
            covered |= new
    nr = orsum_filter(sig) if len(sig) else sig
    return {"significant_terms": int(len(sig)), "non_redundant_terms": int(len(nr)),
            "ibd_relevant_terms": int(sig["ibd_relevant"].sum()),
            "non_redundant_ibd_relevant": int(nr["ibd_relevant"].sum()) if len(nr) else 0,
            "share_ibd_relevant": float(sig["ibd_relevant"].mean()) if len(sig) else 0.0,
            "genes_in_significant_terms": len(genes_in_sig), "share_of_list": len(genes_in_sig) / max(n_genes, 1),
            "distinct_term_groups": distinct,
            "top_terms": nr.head(20)[["library", "term", "overlap", "fdr"]].to_dict("records") if len(nr) else []}


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--config")
    args = p.parse_args(argv)
    cfg = load_config(args.config)
    e = cfg["enrichment"]
    libs = {name: load_library(cfg, name) for name in e["libraries"]}
    det = detection_by_label(cfg)
    background = set(det.index[det.max(axis=1) > 0])
    lists = {"submission": pd.read_csv(out_dir(cfg, "submission") / "top100.csv")["gene"].tolist(),
             "de_baseline": pd.read_csv(out_dir(cfg, "de") / "baseline_ranking.csv")["gene"].head(100).tolist()}
    summary = {}
    for name, genes in lists.items():
        df = ora(genes, background, libs, e)
        df.to_csv(out_dir(cfg, "enrichment") / f"enrichment_{name}.csv", index=False)
        summary[name] = summarise(df, e["fdr"], len(genes))
        log.info("%s: %s", name, {k: v for k, v in summary[name].items() if k != "top_terms"})
    write_json(summary, out_dir(cfg, "enrichment") / "enrichment_summary.json")


if __name__ == "__main__":
    main()
