"""Can Szonja's 52 GO-curated DE genes fill ranks 62-100? Put them on the same footing as the current tail.

1. Same score as ranks 1-61: rank the submission 1 tail (62-100) together with the eligible Szonja genes by
   submission 1's own evidence score P, and keep the best 39. This is partly circular: submission 1 already holds the
   top-P genes, and only the integration-forced genes at 95-100 (P 0.33-0.77) sit below its P cut-off (0.81). So the
   check asks whether any Szonja gene carries external evidence that P missed. It is repeated with two looser filter
   sets: submission 1's own exclusions (39 genes), and those plus housekeeping, review-drop and interferon families (31).
2. Biology shortlist: eligible Szonja genes replicated in both cohorts, with a drug or tool compound for the planned
   direction (block, since all are up in inflamed tissue) and no failed trial on the same axis. Hand-annotated below.

    uv run --no-project --with pandas python -I backfill/szonja52_priority.py
"""
import ast
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from hyp import hits, member  # noqa: E402

B = Path("backfill")
U = pd.read_csv("submission1/gene_scores.tsv.gz", sep="\t").drop_duplicates("symbol").set_index("symbol")
sub1 = pd.read_csv("submission1/submission1_top100.csv").gene.tolist()
D = pd.read_csv(B / "submission2_candidates/D_top100.csv").gene.tolist()
pool = pd.read_csv(B / "pool_scored.tsv", sep="\t").set_index("symbol")
pc = pd.read_csv("hpc/nemo_ibd_fm/inputs/pathways_curated.csv")
sz = {g.strip() for gs in pc[pc.keep == "keep"].genes for g in str(gs).replace(";", ",").split(",") if g.strip()}

# Why each eligible Szonja gene is or is not a sane block-target. Checked 2026-11-29 (sources in backfill/RESULTS.md §10).
NOTE = {
    "C5AR1": ("weak", "avacopan approved for ANCA vasculitis, but the EMA recommended revoking its EU authorisation "
                      "(June 2026) over unreliable ADVOCATE trial data; already in set D"),
    "MMP12": ("yes", "Mmp12-/- mice and oral MMP408 reduce DSS colitis (Nighot 2021); aderamastat (FP-025) phase 2a in asthma"),
    "PLA2G7": ("no", "PAF acetylhydrolase: it inactivates PAF (PTAFR is rank 47), so blocking it may raise PAF; "
                     "darapladib failed in phase 3 with excess diarrhoea (12% vs 6%) and odour (13% vs 2%)"),
    "PLAUR": ("weak", "uPAR; antibodies and imaging agents only in early or preclinical work"),
    "MEFV": ("weak", "pyrin inflammasome; no direct inhibitor (colchicine acts indirectly; IL1B already in the list)"),
    "STAT1": ("weak", "no direct drug; JAK1/JAK2/TYK2 in the list already cover the axis"),
    "CD274": ("no", "PD-L1 is a brake; blocking it causes colitis"),
    "PDCD1LG2": ("no", "PD-L2 is a brake; blocking it is the wrong direction"),
    "IL21R": ("no", "anti-IL-21 (NNC0114-0006) did not advance in Crohn's; IL21 is excluded for that reason"),
    "CXCL9": ("no", "CXCR3 axis; anti-CXCL10 eldelumab missed its endpoints in Crohn's and UC"),
    "CR1": ("no", "complement brake; soluble CR1 is itself a complement inhibitor"),
    "IL4I1": ("no", "immunosuppressive enzyme; blocking it is the wrong direction"),
}

# ---------------------------------------------------------------- why the other Szonja genes are not eligible (select.py filters)
src = Path("submission1/reselect_leif39.py").read_text()
REVIEW_DROP = ast.literal_eval(re.search(r"REVIEW_DROP = (\{.*?\n\s*\})", src, re.S).group(1))
EFF = re.compile(r"^(GBP\d|UBE2|IFIT\d|ISG\d|OAS\d|OASL|MX\d|PARP(9|14)|DTX3L|IFI\d+|BST2)")
inel = pool[pool.index.isin(sz) & ~pool.eligible]
why = {}
for s, r in inel.iterrows():
    u = U.loc[s]
    w = [w for w, bad in [
        ("efficacy failure in IBD", u.exclude == "efficacy failure in IBD"),
        ("core-essential", "core-essential" in str(u.exclude) or bool(r.essential)),
        ("biology review", "manual biology review" in str(u.exclude) or s in REVIEW_DROP),
        ("IFN effector family", bool(EFF.match(s))),
        ("no Open Targets CD score", not (u.ot_cd_overall > 0)),
        ("housekeeping", "housekeeping" in str(u.neg_soft)),
        (f"not in focus cells (top: {u.other_lineage_top})", u.in_focus_cells is not True and not u.in_focus_cells),
    ] if bad]
    why[s] = "; ".join(w)
WHY = pd.Series(why, name="reasons").rename_axis("gene").reset_index()
WHY["P"] = WHY.gene.map(U.P)
WHY["H"] = WHY.gene.map(member)
WHY = WHY.sort_values("P", ascending=False)


def tail_table(genes):
    T = pd.DataFrame({"gene": sub1[61:] + genes, "origin": ["submission 1 tail"] * 39 + ["szonja52"] * len(genes)})
    T["P"] = T.gene.map(U.P)
    return T.sort_values("P", ascending=False).reset_index(drop=True)


elig = [g for g in pool.index[pool.eligible] if g in sz]
T = tail_table(elig)
T["tier"] = T.gene.map(U.tier)
T["H"] = T.gene.map(member)
T["consensus"] = T.gene.map(U.consensus)
T["gwas_cd_score"] = T.gene.map(U.gwas_cd_score)
T["ot_cd_rank"] = T.gene.map(U.ot_cd_rank)
T["replicated_both"] = T.gene.map(pool.de_strength).eq(1.0).where(T.origin.eq("szonja52"))  # shortlist criterion only; blank for tail rows
T["sane_target"] = T.gene.map(lambda g: NOTE.get(g, ("no", "no drug or target rationale found"))[0]).where(T.origin.eq("szonja52"), "")
T["note"] = T.gene.map(lambda g: NOTE.get(g, ("", ""))[1]).where(T.origin.eq("szonja52"), "")
T.insert(0, "rank_if_tail_by_P", range(62, 62 + len(T)))
E = sub1[:61] + T.gene.head(39).tolist()

# looser: Szonja genes passing only submission 1's own exclusions (no focus-cell, Open Targets CD or housekeeping drop)
loose = [g for g in sorted(sz) if g in U.index and g not in sub1 and U.loc[g, "exclude"] != U.loc[g, "exclude"]]
TL = tail_table(loose)
# middle: also drop housekeeping, review-drop and interferon-family genes (select.py minus its focus-cell and OT CD filters)
mid = [g for g in loose if "housekeeping" not in str(U.loc[g, "neg_soft"]) and g not in REVIEW_DROP and not EFF.match(g)]
TM = tail_table(mid)

D1 = D.copy()  # set D plus MMP12, replacing SKAP2: the lowest-P tail gene left after D's swaps (P 0.698; FOXP1 0.738)
D1[D1.index("SKAP2")] = "MMP12"
assert len(set(D1)) == 100

PR = pd.DataFrame({"submission 1": hits(sub1), "E: tail re-ranked by P with Szonja genes": hits(E),
                   "D (3 swaps)": hits(D), "D+1 (SKAP2->MMP12)": hits(D1)}).T
T.to_csv(B / "szonja52_vs_tail.tsv", sep="\t", index=False, float_format="%.4f")
WHY.to_csv(B / "szonja52_ineligible.tsv", sep="\t", index=False, float_format="%.4f")
PR.to_csv(B / "szonja52_probe.tsv", sep="\t")
pd.DataFrame({"rank": range(1, 101), "gene": D1}).to_csv(B / "submission2_candidates/D1_top100.csv", index=False)

pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 110)
best_sz = T[T.origin == "szonja52"].P.max()
print(f"Szonja 52: {len(sz & set(sub1))} already in submission 1, {len(elig)} eligible, {len(inel)} not eligible")
for k in ["efficacy failure", "core-essential", "biology review", "IFN effector", "no Open Targets CD", "housekeeping", "not in focus"]:
    print(f"  not eligible, {k}: {int(WHY.reasons.str.contains(k, regex=False).sum())}")
print(f"tail genes beating every eligible Szonja gene: {int((T[T.origin != 'szonja52'].P > best_sz).sum())} of 39")
print(f"Szonja genes beating EPSTI1 (P {U.loc['EPSTI1', 'P']:.4f}): {int((T[T.origin == 'szonja52'].P > U.loc['EPSTI1', 'P']).sum())}")
print("entering a P-ranked tail:", [g for g in T.gene.head(39) if g in elig], "| pushed out:", [g for g in sub1[61:] if g not in E])
print(f"looser rules ({len(loose)} Szonja genes): entering:", [g for g in TL.gene.head(39) if g in loose],
      "| best non-entrant:", TL[TL.origin == "szonja52"].iloc[1][["gene", "P"]].to_dict())
print(f"middle rules ({len(mid)} Szonja genes): entering:", [g for g in TM.gene.head(39) if g in mid])
print(T[T.origin == "szonja52"][["rank_if_tail_by_P", "gene", "P", "H", "replicated_both", "sane_target", "note"]].to_string(index=False))
print()
print(WHY.round(3).to_string(index=False))
print()
print(PR.rename(columns=lambda c: c.split()[0]).to_string())
