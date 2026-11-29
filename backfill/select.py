"""Step 5: merge scores, apply the pre-registered selection rules, and compare explicit swap sets with the
current submission 1 tail under every probe.py hypothesis (whole revised top 100).

    uv run --no-project --with pandas,numpy python -I backfill/select.py
"""
import ast
import re
from pathlib import Path

import numpy as np
import pandas as pd

B = Path("backfill")
OUT = B / "submission2_candidates"
OUT.mkdir(exist_ok=True)

# ---------------------------------------------------------------- hypotheses: copied verbatim from submission1/probe.py
U = pd.read_csv("submission1/gene_scores.tsv.gz", sep="\t", index_col=0)
U = U[U.in_atlas & U.symbol.notna()].copy()
ex = U.exclude.fillna("")
coding = ~ex.isin(["non-coding or pseudogene", "ribosomal/histone/mitochondrial/Ig"])
hla = U.symbol.str.startswith("HLA-")
sym2id = dict(zip(U.symbol, U.index))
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
H15 = [h for h in H if h.split()[0] in {"H1", "H2", "H3", "H3b", "H4", "H5"}]
HSET = {h: set(U.symbol[m]) for h, m in H.items()}


def nh15(g):
    return sum(g in HSET[h] for h in H15)


def hits(genes):
    return {h: len(set(genes) & HSET[h]) for h in H}


# ---------------------------------------------------------------- eligibility filters reused from reselect_leif39.py
src = Path("submission1/reselect_leif39.py").read_text()
REVIEW_DROP = ast.literal_eval(re.search(r"REVIEW_DROP = (\{.*?\n\s*\})", src, re.S).group(1))
HUBS = {"GRB2", "UBE2D1", "RHOA", "GNB4", "IGF2R"}
EFFECTOR_FAMILIES = re.compile(r"^(GBP\d|UBE2|IFIT\d|ISG\d|OAS\d|OASL|MX\d|PARP(9|14)|DTX3L|IFI\d+|BST2)")
G = pd.read_csv("submission1/gene_scores.tsv.gz", sep="\t", index_col=0)

pool = pd.read_csv(B / "pool.tsv", sep="\t")
saf = pd.read_csv(B / "safety.tsv", sep="\t").set_index("gene_id")
rev = pd.read_csv(B / "reversal_genes.tsv", sep="\t").set_index("symbol")
gate = pd.read_csv(B / "gate.tsv", sep="\t")
GATE = bool(gate.GATE_PASSED.iloc[0])
ens = pd.read_csv("results/isp_probe_check/ensemble_candidate_ranking.tsv", sep="\t").set_index("target_gene")

P = pool.join(saf[["essential", "bystander_epithelium", "bystander_labels", "lof_or_contradicted"]], on="gene_id")
P = P.join(rev[["scored_footprints", "reversal_z_Discovery", "reversal_z_Replication", "replicated_reversal"]], on="symbol")
P["scfm_ens_z"] = P.symbol.map(ens.best_z_ens)
g = G.reindex(P.gene_id)
P["eligible"] = (g.in_focus_cells.fillna(False).to_numpy() & g.ot_cd_overall.fillna(0).gt(0).to_numpy() & g.neg_hard.isna().to_numpy()
                 & g.exclude.isna().to_numpy() & ~g.neg_soft.fillna("").str.contains("housekeeping").to_numpy()
                 & ~P.symbol.isin(HUBS | REVIEW_DROP.keys()) & ~P.symbol.str.match(EFFECTOR_FAMILIES, na=False)
                 & ~P.essential.astype(bool))
# gate failed -> no reversal veto (pre-registered); if it had passed, the veto would also need bootstrap CIs
P["vetoed_wrong_direction"] = False
P["nH1_5"] = P.symbol.map(nh15)
TIER = {"1 approved IBD mechanism": 1, "2 late-stage IBD pipeline": 2, "3 causal genetics": 3, "4 external + atlas consensus": 4, "5 external evidence": 5}
P["tier_n"] = P.tier.map(TIER).fillna(6)
cw = P.evidence_class.map({"direct": 1.0, "receptor": 1.0, "pathway": 0.5}).fillna(0.0)
rz = P[["reversal_z_Discovery", "reversal_z_Replication"]].mean(axis=1).fillna(0.0)
P["within_tier_score"] = 0.3 * P.de_strength + 0.2 * (~P.bystander_epithelium.astype(bool)) + (0.5 * rz * cw if GATE else 0.0)
# Amendment 1 (see PREREGISTRATION.md): final tie-break by Open Targets score, after the scFM tie-break
P = P.sort_values(["eligible", "tier_n", "within_tier_score", "scfm_ens_z", "ot_max"],
                  ascending=[False, True, False, True, False], na_position="last").reset_index(drop=True)
P["order"] = np.where(P.eligible, np.arange(1, len(P) + 1), np.nan)
P.to_csv(B / "pool_scored.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- swap sets against submission 1 ranks 62-100
sub1 = pd.read_csv("submission1/submission1_top100.csv").gene.tolist()
tail = pd.DataFrame({"rank": range(62, 101), "gene": sub1[61:]})
tail["nH1_5"] = tail.gene.map(nh15)
tail["H_memberships"] = tail.gene.map(lambda x: ",".join(h.split()[0] for h in H if x in HSET[h]))
ATLAS_ONLY_FLAGGED = {"FOXP1", "RNASET2", "EPSTI1", "CPEB4", "SKAP2", "LITAF"}
inc = P[P.eligible].copy()


def gene_reason(gid, sym):
    r = G.loc[gid] if gid in G.index else None
    bits = []
    if r is not None:
        bits.append(f"tier {r.tier}")
        bits.append(f"OT CD {r.ot_max:.2f}" if pd.notna(r.ot_max) else "OT n/a")
        if pd.notna(r.clin_verdict): bits.append(f"clinical: {r.clin_verdict}")
        if pd.notna(r.gwas_cd_score): bits.append(f"GWAS CD L2G {r.gwas_cd_score:.2f}")
        if r.list_effector_genes: bits.append("Krzak effector gene")
    return "; ".join(bits)


def build(name, out_genes, inc_list):
    new = sub1.copy()
    rows = []
    for o, i in zip(out_genes, inc_list.itertuples()):
        k = new.index(o)
        new[k] = i.symbol
        ok = nh15(o) == 0 or i.nH1_5 >= nh15(o)
        rows.append(dict(set=name, rank=k + 1, outgoing=o, outgoing_H=",".join(h.split()[0] for h in H if o in HSET[h]) or "none",
                         outgoing_reason=gene_reason(sym2id.get(o, ""), o),
                         incoming=i.symbol, incoming_H=",".join(h.split()[0] for h in H if i.symbol in HSET[h]) or "none",
                         incoming_reason=gene_reason(i.gene_id, i.symbol) + f"; DE {i.label_cohorts}"
                         + (f"; footprint {i.scored_footprints} (reported only)" if isinstance(i.scored_footprints, str) else "")
                         + ("; epithelial bystander" if i.bystander_epithelium else "") + ("; direction contradicted" if i.lof_or_contradicted else ""),
                         admissible=ok))
    assert len(set(new)) == 100
    return new, rows


swap_rows, lists = [], {"submission 1 (as submitted)": sub1}
# A: small: review-flagged atlas-only tail genes that sit in none of H1-H5
outA = tail[(tail.nH1_5 == 0) & tail.gene.isin(ATLAS_ONLY_FLAGGED)].sort_values("rank", ascending=False).gene.tolist()
# B: medium: every tail gene in none of H1-H5
outB = tail[tail.nH1_5 == 0].sort_values("rank", ascending=False).gene.tolist()
for name, outs in [("A small", outA), ("B medium", outB)]:
    new, rows = build(name, outs, inc.head(len(outs)))
    lists[name] = new; swap_rows += rows
# C: score-led: B plus further pairs only where the incoming gene sits in at least as many of H1-H5 as the outgoing one (and >= 1)
used = set(inc.head(len(outB)).symbol)
rest_in = inc[~inc.symbol.isin(used) & (inc.nH1_5 >= 1)].sort_values(["nH1_5", "order"], ascending=[False, True])
rest_out = tail[(tail.nH1_5 > 0)].sort_values(["nH1_5", "rank"], ascending=[True, False])
outC, incC = list(outB), list(inc.head(len(outB)).itertuples())
for o in rest_out.itertuples():
    cand = rest_in[(rest_in.nH1_5 >= o.nH1_5) & ~rest_in.symbol.isin([x.symbol for x in incC])]
    if len(cand):
        outC.append(o.gene); incC.append(next(cand.itertuples()))
new, rows = build("C score-led", outC, pd.DataFrame([x._asdict() for x in incC]))
lists["C score-led"] = new; swap_rows += rows

SW = pd.DataFrame(swap_rows)
SW.to_csv(B / "swaps.tsv", sep="\t", index=False)
PR = pd.DataFrame({k: hits(v) for k, v in lists.items()}).T
PR.insert(0, "n_swaps", [0] + [int((SW.set == k).sum()) for k in list(lists)[1:]])
PR.to_csv(B / "swap_probe.tsv", sep="\t")
for k, v in lists.items():
    if k != "submission 1 (as submitted)":
        pd.DataFrame({"rank": range(1, 101), "gene": v}).to_csv(OUT / f"{k.split()[0]}_top100.csv", index=False)
tail.to_csv(B / "tail_hypotheses.tsv", sep="\t", index=False)

pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 120)
print(f"gate passed: {GATE}; eligible incoming genes: {int(P.eligible.sum())} / {len(P)}")
print("eligible incoming by nH1_5:", inc.nH1_5.value_counts().sort_index().to_dict())
print("tail genes by nH1_5:", tail.nH1_5.value_counts().sort_index().to_dict())
print("\ntail:\n", tail.to_string(index=False))
print("\nwhole-list hits per hypothesis:\n", PR.to_string())
print("\nswaps:\n", SW[["set", "rank", "outgoing", "outgoing_H", "incoming", "incoming_H", "admissible"]].to_string(index=False))
print("\ntop 25 eligible incoming:\n", inc.head(25)[["order", "symbol", "tier", "ot_max", "de_strength", "label_cohorts", "nH1_5",
                                                       "bystander_epithelium", "scored_footprints", "scfm_ens_z"]].to_string(index=False))
