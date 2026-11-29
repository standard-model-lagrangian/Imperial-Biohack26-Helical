"""Probe hypotheses H1-H8, copied verbatim from submission1/probe.py (same block as backfill/select.py)."""
import pandas as pd

U = pd.read_csv("submission1/gene_scores.tsv.gz", sep="\t", index_col=0)
U = U[U.in_atlas & U.symbol.notna()].copy()
ex = U.exclude.fillna("")
coding = ~ex.isin(["non-coding or pseudogene", "ribosomal/histone/mitochondrial/Ig"])
hla = U.symbol.str.startswith("HLA-")
cons = U.consensus.str[0]
U["ot_rank"] = U.ot_max.where(coding).rank(ascending=False, method="first")
trial = (U.clin_verdict.notna() | U.uc_verdict.notna() | (U.clinical.fillna(0) >= 0.45)) & ~ex.eq("supportive or off-mechanism drug target")
experimental = (U.animal.fillna(0) >= 0.5)
curated = coding & ~hla & (trial | U.list_effector_genes | U.list_rare_variant | (U.gwas_cd_score.fillna(0) >= 0.8) | experimental)
H = {
    "H1 OT top 100": coding & (U.ot_rank <= 100),
    "H2 OT top 300": coding & (U.ot_rank <= 300),
    "H3 curated clinical+genetic+experimental": curated,
    "H3b curated, efficacy failures removed": curated & ~ex.eq("efficacy failure in IBD"),
    "H4 curated, expressed in focus cells": curated & U.in_focus_cells,
    "H5 curated, FM-visible (focus CPM >= 100)": curated & U.fm_visibility.eq("strong"),
    "H6 curated, ligand or receptor": curated & U.lr_family_proxy.notna(),
    "H7 atlas consensus DE with any Open Targets link": cons.isin(["A", "B"]) & (U.ot_max.fillna(0) >= 0.05),
    "H8 atlas consensus DE only": cons.isin(["A", "B"]),
}
HSET = {h: set(U.symbol[m]) for h, m in H.items()}


def hits(genes):
    return {h: len(set(genes) & HSET[h]) for h in H}


def member(g):
    return ",".join(h.split()[0] for h in H if g in HSET[h]) or "none"
