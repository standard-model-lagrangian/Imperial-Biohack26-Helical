"""Atlas reservoir: consensus-DE genes (both analyses agree, classes A/B) ranked for target-likeness, and what
swapping them into submission 1 would do under each hidden-list hypothesis and for GO programme coverage.

Run from the repo root after build_submission1.py and probe.py:
    uv run --no-project --with pandas python -I submission1/atlas_reservoir.py
GO programmes: ORA terms significant in BOTH Szonja's (PyDESeq2) and Frederick's (limma-voom) enrichments,
from origin/szonja go_comparison/term_comparison.csv (269edb5).
"""
import io
import re
import subprocess

import numpy as np
import pandas as pd

SZONJA_GO = "269edb5"
U = pd.read_csv("submission1/gene_scores.tsv.gz", sep="\t", index_col=0)
U = U[U.in_atlas & U.symbol.notna()].copy()
sub = pd.read_csv("submission1/submission1_top100.csv").gene.tolist()
cons = U.consensus.str[0]

# ---------------------------------------------------------------- GO programmes shared by both enrichments (up and down lists)
raw = subprocess.run(["git", "show", f"{SZONJA_GO}:go_comparison/term_comparison.csv"], check=True, capture_output=True).stdout
T = pd.read_csv(io.BytesIO(raw))
T = T[T.status == "shared"]
term_genes = {f"{r.library}:{r.term_clean}": set(str(r.genes_A).split(";")) | set(str(r.genes_B).split(";")) for r in T.itertuples()}
gene_terms = {}
for t, gs in term_genes.items():
    for g in gs:
        gene_terms.setdefault(g, set()).add(t)

# ---------------------------------------------------------------- non-target programmes that dominate the enrichments
NONTARGET = re.compile(r"^(PSM[ABCDE]\d+|POMP|B2M|TAP[12]|TAPBP|HLA-|RP[LS]\d|MRP[LS]|COX\d|ATP5|NDUF|UQCR|ATP6V|CYC[S1]$|EIF\d|"
                       r"IFITM|IFI\d|ISG\d|MX\d|OAS\d|HSP|DNAJ|CALR|PDIA|FT[HL]\d?$|S100A|MT[12])")
U["programme_nontarget"] = U.symbol.str.match(NONTARGET)

AB = U[cons.isin(["A", "B"]) & U.exclude.isna() & ~U.programme_nontarget].copy()
nlab = AB.F_up_labels.fillna("").str.count(r"[a-z]+") + AB.F_down_labels.fillna("").str.count(r"[a-z]+") \
    + AB.S_up_groups.fillna("").str.count(";") + AB.S_up_groups.notna() + AB.S_down_groups.fillna("").str.count(";") + AB.S_down_groups.notna()
eff = np.maximum(AB.F_max_abs_lfc.fillna(0), AB.S_max_abs_lfc_sig.fillna(0)).clip(0, 1.5) / 1.5
tract = AB.druggability_flag.map({"clinical_precedence": 1.0, "druggable_predicted": 0.6}).fillna(0.3) + 0.15 * AB.lr_family_proxy.notna()
AB["atlas_score"] = (0.3 * np.where(cons[AB.index] == "A", 1.0, 0.7) + 0.15 * (nlab.clip(0, 6) / 6) + 0.2 * eff
                     + 0.25 * tract.clip(0, 1) + 0.1 * AB.fm_visibility.map({"strong": 1.0, "weak": 0.6}).fillna(0.0))
AB["go_programmes"] = AB.symbol.map(lambda g: len(gene_terms.get(g, ())))
AB["in_submission1"] = AB.symbol.isin(sub)

# greedy, programme-diverse ordering of the reservoir (genes not already in submission 1)
res = AB[~AB.in_submission1].sort_values("atlas_score", ascending=False)
covered, order = {}, []
pool = res.copy()
while len(order) < min(150, len(res)):
    bonus = pool.symbol.map(lambda g: sum(1 for t in gene_terms.get(g, ()) if covered.get(t, 0) < 2)).clip(0, 5) * 0.03
    pick = (pool.atlas_score + bonus).idxmax()
    order.append(pick)
    for t in gene_terms.get(pool.at[pick, "symbol"], ()):
        covered[t] = covered.get(t, 0) + 1
    pool = pool.drop(pick)
res = res.loc[order].copy()
res.insert(0, "reservoir_rank", range(1, len(res) + 1))
cols = ["reservoir_rank", "symbol", "consensus", "consensus_dir", "atlas_score", "P", "ot_max", "druggability_flag", "lr_family_proxy",
        "fm_visibility", "focus_best", "go_programmes", "F_up_labels", "F_down_labels", "S_up_groups", "S_down_groups"]
res[cols].round(3).to_csv("submission1/atlas_reservoir.tsv", sep="\t")

# ---------------------------------------------------------------- swap trade-off under the probe hypotheses
coding = ~U.exclude.fillna("").isin(["non-coding or pseudogene", "ribosomal/histone/mitochondrial/Ig"])
hla = U.symbol.str.startswith("HLA-")
U["ot_rank"] = U.ot_max.where(coding).rank(ascending=False, method="first")
trial = (U.clin_verdict.notna() | U.uc_verdict.notna() | (U.clinical.fillna(0) >= 0.45)) & ~U.exclude.eq("supportive or off-mechanism drug target")
curated = coding & ~hla & (trial | U.list_effector_genes | U.list_rare_variant | (U.gwas_cd_score.fillna(0) >= 0.8) | (U.animal.fillna(0) >= 0.5))
H = {"H1 OT100": coding & (U.ot_rank <= 100), "H2 OT300": coding & (U.ot_rank <= 300), "H3 curated": curated,
     "H4 curated focus": curated & U.in_focus_cells, "H5 curated FM": curated & U.fm_visibility.eq("strong"),
     "H6 curated LR": curated & U.lr_family_proxy.notna(), "H7 atlas+OT": cons.isin(["A", "B"]) & (U.ot_max.fillna(0) >= 0.05),
     "H8 atlas": cons.isin(["A", "B"])}
Hs = {k: set(U.symbol[v]) for k, v in H.items()}
all_terms = set(term_genes)


def score(genes):
    r = {k: len(set(genes) & v) for k, v in Hs.items()}
    r["GO programmes covered"] = len({t for g in genes for t in gene_terms.get(g, ())})
    return r


rows = []
for k in [0, 10, 15, 25, 40, 60, 100]:
    lst = sub[: 100 - k] + res.symbol.head(k).tolist()
    rows.append({"swap": f"bottom {k} of sub1 -> top {k} of reservoir", **score(lst)})
rows.append({"swap": "reservoir top 100 by external P only", **score(res.sort_values("P", ascending=False).symbol.head(100).tolist())})
X = pd.DataFrame(rows).set_index("swap")
X.loc["(shared GO programmes available)"] = [np.nan] * len(Hs) + [len(all_terms)]
X.to_csv("submission1/atlas_swap_tradeoff.tsv", sep="\t")
pd.set_option("display.width", 250)
print(f"consensus A/B after target filters: {len(AB)}; already in submission 1: {int(AB.in_submission1.sum())}; reservoir: {len(res)}")
print(X.to_string())
print("\nreservoir top 40:", ", ".join(f"{r.reservoir_rank}.{r.symbol}({r.consensus[0]}{r.consensus_dir[0]})" for r in res.head(40).itertuples()))
