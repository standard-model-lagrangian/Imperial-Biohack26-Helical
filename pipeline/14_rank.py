"""Filter the master table and cut to 100. Usage: rank_top100.py <master.tsv> <open_targets.tsv> <out_dir> [literature.tsv] [stability.tsv]"""
import sys

import numpy as np
import pandas as pd

MASTER, OT, OUT = sys.argv[1:4]
LIT = sys.argv[4] if len(sys.argv) > 4 else None
STAB = sys.argv[5] if len(sys.argv) > 5 else None
m = pd.read_csv(MASTER, sep="\t", low_memory=False).set_index("Unnamed: 0")
m.index.name = "ensembl_id"
for c in ("neg_hard", "clin_verdict", "mouse_direction", "paper_de_where", "our_de_where"):
    m[c] = m[c].fillna("")

VERDICT = {"approved in Crohn's": 1.0, "approved drug, secondary target": 0.7, "in active phase 2-3 trials": 0.7, "mixed: an efficacy failure, but still in trials": 0.5,
           "phase 2-3 completed or stopped, outcome not recorded": 0.4, "phase 1 only": 0.2}
m["C"] = m.clin_verdict.map(VERDICT).fillna(0)
m["G"] = np.maximum.reduce([m.gwas_cd_score.fillna(0), m.L6_effector45 * 1.0, m.L4_rare_variant * 0.7])
ot = pd.read_csv(OT, sep="\t", low_memory=False).drop_duplicates("ensembl_id").set_index("ensembl_id")
animal = pd.to_numeric(ot.ibd_animal_model, errors="coerce").reindex(m.index).fillna(0)
mouse = np.where(m.mouse_direction.str.startswith("mutation protects"), 1.0, np.where(m.L5_mouse, 0.6, 0.0))
lit = np.zeros(len(m))
if LIT:
    li = pd.read_csv(LIT, sep="\t").drop_duplicates("symbol").set_index("symbol")
    m["lit_papers"] = m.symbol.map(li.n_mentioning_gene)
    m["lit_mouse"] = m.symbol.map(li.n_mouse_model)
    lit = np.where(m.lit_mouse.fillna(0) >= 2, 0.5, 0.0)
m["E"] = np.maximum.reduce([mouse, 0.5 * animal, lit])
def signs(s):
    return {x[0] for x in s.split(";") if x}
# fold changes are not comparable across methods, so "confirmed" means same direction in the paper's per-cell model and our pseudobulk
both = [bool(signs(a) & signs(b)) for a, b in zip(m.paper_de_where, m.our_de_where)]
m["de_confirmed_both_methods"] = both
m["A"] = np.where(both, 1.0, np.where(m.L7_paper_de | m.L8_our_de | m.L9_focus_specific, 0.5, 0.0))
if STAB:
    m["de_stability"] = m.symbol.map(pd.read_csv(STAB, sep="\t").set_index("symbol").stability)
m["n_classes"] = (m.C > 0).astype(int) + (m.G > 0)


def rank(d, use=("C", "G", "A"), scope=True, mouse_tiebreak=True, clinical_first=True):
    k = d[(d.neg_hard == "") & (d.clin_verdict != "failed on efficacy")]
    if scope:
        k = k[k.in_focus_cells]
    prior = sum(k[c] for c in use if c != "A")
    k = k.assign(score=prior + (0.5 * k.A if "A" in use else 0))[prior > 0]      # needs clinical or genetic evidence
    # tiers: 2 approved designed target, 1 reached phase 2 in Crohn's, 0 genetics only
    tier = (np.where(k.C >= 1, 2, np.where(k.C >= 0.4, 1, 0)) if "C" in use and clinical_first else 0)
    k = k.assign(tier=tier, tie=k.E if mouse_tiebreak else 0)                # mouse evidence only breaks ties
    return k.sort_values(["tier", "score", "tie", "ot_cd_overall"], ascending=False)


full = rank(m)
top = full.head(100).copy()
top.insert(0, "rank", range(1, len(top) + 1))
cols = ["rank", "symbol", "tier", "score", "C", "G", "E", "A", "n_classes", "clin_verdict", "clin_drugs", "gwas_cd_score", "L6_effector45", "mouse_direction",
        "ot_cd_rank", "focus_best", "focus_cpm_max", "de_confirmed_both_methods", "paper_de_where", "our_de_where", "neg_soft"] + [c for c in ("lit_papers", "lit_mouse", "de_stability") if c in top]
top[cols].round(3).to_csv(f"{OUT}/top100_evidence.tsv", sep="\t")
top[["rank", "symbol"]].rename(columns={"symbol": "gene"}).to_csv(f"{OUT}/top100.csv", index=False)
full.assign(rank=range(1, len(full) + 1))[["rank", "symbol", "score", "C", "G", "E", "A", "n_classes"]].round(3).to_csv(f"{OUT}/ranked_all.tsv", sep="\t")

T = set(top.symbol)
print(f"DE confirmed by both methods: {sum(both)} genes ({int((m.de_confirmed_both_methods & m.in_focus_cells & (m.neg_hard == '')).sum())} in scope); paper only {int(((m.paper_de_where != '') & ~m.de_confirmed_both_methods).sum())}")
print(f"pool {len(full)} -> top 100 | in top 100: clinical {(top.C > 0).sum()}, genetic {(top.G > 0).sum()}, mouse or animal {(top.E > 0).sum()}, atlas-supported {(top.A > 0).sum()}, DE both methods {(top.A == 1).sum()}")
print("by number of prior classes:", top.n_classes.value_counts().sort_index().to_dict(), "| pool:", full.n_classes.value_counts().sort_index().to_dict())
eff = m[m.L6_effector45]
print(f"effector genes: {len(eff)} in table, {int(eff.in_focus_cells.sum())} in scope, {len(T & set(eff.symbol))} in top 100")
ap = m[m.clin_verdict == "approved in Crohn's"]
print(f"approved Crohn's targets: {len(ap)}, in scope {int(ap.in_focus_cells.sum())}, in top 100 {len(T & set(ap.symbol))}")
print("tiers in top 100:", top.tier.value_counts().sort_index(ascending=False).to_dict(), "| in pool:", full.tier.value_counts().sort_index(ascending=False).to_dict())
print("effector genes left out:", ", ".join(sorted(set(eff[eff.in_focus_cells].symbol) - T)))
print(f"Open Targets Crohn's top 100: {len(T & set(m[m.ot_cd_rank <= 100].symbol))} shared")
print("\nrobustness: top-100 overlap when one input is removed")
for name, kw in (("no clinical", dict(use=("G", "A"))), ("no genetic", dict(use=("C", "A"))), ("clinical not first", dict(clinical_first=False)), ("no mouse tie-break", dict(mouse_tiebreak=False)),
                 ("mouse as a full class", dict(use=("C", "G", "E", "A"))), ("no atlas", dict(use=("C", "G"))), ("no cell-type scope", dict(scope=False))):
    alt = set(rank(m, **kw).head(100).symbol)
    print(f"  {name:20s} {len(T & alt):3d}/100 kept | enter: {', '.join(sorted(alt - T)[:12])}")
print("\ntop 100:\n" + ", ".join(f"{r.rank}.{r.symbol}" for r in top.itertuples()))
print("\nsoft-flagged in top 100:", ", ".join(f"{r.symbol}({r.neg_soft})" for r in top[top.neg_soft.fillna("") != ""].itertuples()))
print("mouse says protective:", ", ".join(top[top.mouse_direction.str.startswith("mutation worsens")].symbol))
