"""Pre-registered probe for submission 1.

Submission 1 ranks by external evidence only. Every gene is tagged with whether the atlas, a foundation-model
in-silico perturbation (FM) or a ligand-receptor (LR) analysis could surface it. This script states, before the
leaderboard result, how many hits submission 1 and comparison lists would get under each hypothesis about how the
hidden list was built. The observed score, set against the DE baseline already on the leaderboard, then says which
hypothesis fits and so how far submission 2 should move toward atlas, FM or LR picks.

Run after build_submission1.py, from the repo root:
    uv run --no-project --with pandas python -I submission1/probe.py
"""
import io
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path("submission1")
SZONJA = "63f69e565926d2b1c437910f260455014bc96d6f"
LEIF = "2033d2c871e54c73379efedf7f18898a4678cff1"


def git_csv(commit, path, **kw):
    raw = subprocess.run(["git", "show", f"{commit}:{path}"], check=True, capture_output=True).stdout
    return pd.read_csv(io.BytesIO(raw), **kw)


U = pd.read_csv(OUT / "gene_scores.tsv.gz", sep="\t", index_col=0)
U = U[U.in_atlas & U.symbol.notna()].copy()
ex = U.exclude.fillna("")
coding = ~ex.isin(["non-coding or pseudogene", "ribosomal/histone/mitochondrial/Ig"])
hla = U.symbol.str.startswith("HLA-")
sym2id = dict(zip(U.symbol, U.index))
cons = U.consensus.str[0]

# ------------------------------------------------------------------ hypotheses about the hidden list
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

# ------------------------------------------------------------------ lists to compare
sub1 = pd.read_csv(OUT / "submission1_top100.csv").gene.tolist()
leif = git_csv(LEIF, "results/top100.csv").gene.tolist()
de_pb = git_csv(SZONJA, "results_clawbio_deseq2/DE_candidates_top100_CD_inflamed_vs_Healthy.csv").gene.tolist()
st3 = pd.read_csv("results/stage_03_clawbio_scrna_focus/clawbio_scrna_orchestrator/tables/contrastive_markers_top.csv")
de_cell = st3[st3.comparison_id == "CD_inflamed__vs__Healthy"].sort_values("scores", ascending=False).names.head(100).tolist()
ok = coding & ~ex.isin(["HLA (genetic signal, not a drug target)"]) & U.in_focus_cells
lfc = np.maximum(U.F_max_abs_lfc.fillna(0), U.S_max_abs_lfc_sig.fillna(0))
# FM emulation: genes an in-silico deletion screen in focus cells tends to rank high = well expressed and moving with disease.
fm_emu = U[ok & cons.isin(["A", "B", "C", "D"])].assign(k=lfc * np.log2(1 + U.focus_cpm_max.fillna(0))).sort_values("k", ascending=False).symbol.head(100).tolist()
# LR emulation: ligands and receptors that change with disease in focus cells (what a DE-to-LR LIANA run surfaces first).
lr_emu = U[ok & U.lr_family_proxy.notna() & cons.isin(["A", "B", "C", "D", "E"])].assign(w=cons.map({"A": 4, "B": 3, "C": 2, "D": 2, "E": 1}), k=lfc) \
    .sort_values(["w", "k"], ascending=False).symbol.head(100).tolist()
ot_raw = U[coding].sort_values("ot_rank").symbol.head(100).tolist()
L = {"submission 1": sub1, "Leif top 100": leif, "DE baseline proxy: pseudobulk top 100": de_pb, "DE baseline proxy: cell-level Wilcoxon top 100": de_cell,
     "FM-bias emulation": fm_emu, "LR-bias emulation": lr_emu, "raw Open Targets top 100": ot_raw}

rows = []
for ln, genes in L.items():
    ids = {sym2id[g] for g in genes if g in sym2id}
    r = {"list": ln, "n_mapped": len(ids)}
    for hn, mask in H.items():
        r[hn] = len(ids & set(U.index[mask]))
    rows.append(r)
P = pd.DataFrame(rows).set_index("list").astype(float)
sizes = pd.Series({hn: int(m.sum()) for hn, m in H.items()}, name="hidden list size")
P.loc["hypothesis size"] = [np.nan] + sizes.tolist()
for b in ["DE baseline proxy: pseudobulk top 100", "DE baseline proxy: cell-level Wilcoxon top 100"]:
    P.loc[f"ratio submission 1 / {b.split(': ')[1]}"] = [np.nan] + [round(P.loc["submission 1", h] / max(P.loc[b, h], 0.5), 1) for h in H]
P.to_csv(OUT / "probe_predictions.tsv", sep="\t")

# submission 1 composition by visibility, with hits under the cell-type and FM/LR hypotheses
S1 = U.loc[[sym2id[g] for g in sub1 if g in sym2id]]
comp = pd.DataFrame({
    "atlas_visible": S1.in_focus_cells, "fm_visibility": S1.fm_visibility, "lr_family_proxy": S1.lr_family_proxy.fillna("none"),
    "consensus": S1.consensus, "tier": S1.tier})
comp.index = S1.symbol
comp.to_csv(OUT / "probe_lists.tsv", sep="\t")
pd.DataFrame({k: pd.Series(v) for k, v in L.items()}).to_csv(OUT / "probe_comparison_lists.tsv", sep="\t", index=False)

pd.set_option("display.width", 250); pd.set_option("display.max_columns", 20)
print(P.T.to_string())
print("\nsubmission 1 composition:", comp.atlas_visible.value_counts().to_dict(), comp.fm_visibility.value_counts().to_dict(), comp.lr_family_proxy.value_counts().to_dict())
print("atlas-invisible genes in submission 1:", ", ".join(comp.index[~comp.atlas_visible]))
for ln in ["FM-bias emulation", "LR-bias emulation", "DE baseline proxy: cell-level Wilcoxon top 100"]:
    print(f"\n{ln}: " + ", ".join(L[ln][:40]))
