"""Filter the master table, assign each gene to its first source, cut to 100. Usage: 14_rank.py <master.tsv> <out_dir> <de_stability.tsv>"""
import sys

import numpy as np
import pandas as pd

MASTER, OUT, STAB = sys.argv[1:4]
m = pd.read_csv(MASTER, sep="\t", low_memory=False).set_index("Unnamed: 0")
m.index.name = "ensembl_id"
for c in ("neg_hard", "neg_soft", "clin_verdict", "uc_verdict", "uc_drugs", "paper_de_where", "our_de_where"):
    m[c] = m[c].fillna("")

VERDICT = {"approved in Crohn's": 1.0, "approved drug, secondary target": 0.7, "in active phase 2-3 trials": 0.7,
           "mixed: an efficacy failure, but still in trials": 0.5, "phase 2-3 completed or stopped, outcome not recorded": 0.4, "phase 1 only": 0.2}
m["C"] = m.clin_verdict.map(VERDICT).fillna(0)                                                    # Crohn's disease trials
m["C_uc"] = m.uc_verdict.str.replace("ulcerative colitis", "Crohn's").map(VERDICT).fillna(0)        # ulcerative colitis trials, same scale
m["G"] = np.maximum.reduce([m.gwas_cd_score.fillna(0), m.list_effector_genes * 1.0, m.list_rare_variant * 0.7])
m["OT"] = m.ot_cd_overall.fillna(0)                                                                 # Open Targets overall Crohn's disease score

# Atlas verified: inflamed Crohn's disease vs healthy, same direction in the paper's per-cell model and in our pseudobulk,
# each replicated across cohorts, and stable in at least 80% of random half-splits. Fold-change sizes are not compared.
paper = [{x[0] for x in s.split(";") if x} for s in m.paper_de_where]
ours = [{x[0] for x in s.split(";") if x and not x.split(":")[0].endswith("?")} for s in m.our_de_where]
m["de_stability"] = m.symbol.map(pd.read_csv(STAB, sep="\t").set_index("symbol").stability).fillna(0)
m["atlas_verified"] = np.array([bool(a & b) for a, b in zip(paper, ours)]) & (m.de_stability >= 0.8)
m["atlas_direction"] = ["up" if "+" in (a & b) else "down" if (a & b) else "" for a, b in zip(paper, ours)]

SOURCES = ["approved in Crohn's disease", "clinical, Crohn's disease", "effector gene", "GWAS + atlas", "Open Targets + atlas"]


def rank(d, scope=True, clinical=True, effector=True, genetic=True, ot=True, n=100):
    # excluded: failed in Crohn's disease, or failed in ulcerative colitis without an approved or active Crohn's disease programme
    k = d[(d.neg_hard == "") & (d.clin_verdict != "failed on efficacy") & ~((d.uc_verdict == "failed on efficacy") & (d.C < 0.7))]
    if scope:
        k = k[k.in_focus_cells]
    v = k.atlas_verified
    strong_gwas = (k.gwas_cd_score.fillna(0) >= 0.5) | k.list_rare_variant                           # weaker GWAS hits compete in the Open Targets source
    src = np.select([(k.C >= 1) & clinical, (k.C > 0) & clinical, k.list_effector_genes & effector, strong_gwas & v & genetic, (k.OT > 0) & v & ot], [0, 1, 2, 3, 4], -1)
    key = np.select([src <= 1, src == 2, src == 3], [k.C + k.G, k.OT + 0.5 * v, k.gwas_cd_score.fillna(0.7)], k.OT)   # order inside a source
    k = k.assign(src=src, key=key)[src >= 0].sort_values(["src", "key", "OT"], ascending=[True, False, False])
    return k.head(n) if n else k


full = rank(m, n=None)
top = full.head(100).copy()
top.insert(0, "rank", range(1, len(top) + 1))
top["source"] = top.src.map(dict(enumerate(SOURCES)))
cols = ["rank", "symbol", "source", "C", "C_uc", "G", "OT", "ot_cd_rank", "atlas_verified", "atlas_direction", "de_stability", "clin_verdict", "clin_drugs", "uc_verdict", "uc_drugs",
        "gwas_cd_score", "list_effector_genes", "list_rare_variant", "focus_best", "focus_cpm_max", "paper_de_where", "our_de_where", "neg_soft"]
top[cols].round(3).to_csv(f"{OUT}/top100_evidence.tsv", sep="\t")
top[["rank", "symbol"]].rename(columns={"symbol": "gene"}).to_csv(f"{OUT}/top100.csv", index=False)
full.assign(rank=range(1, len(full) + 1), source=full.src.map(dict(enumerate(SOURCES))))[["rank", "symbol", "source", "C", "C_uc", "G", "OT", "atlas_verified"]].round(3).to_csv(f"{OUT}/ranked_all.tsv", sep="\t")

T = set(top.symbol)
print(f"pool {len(full)}\nsource: in pool / in top 100")
for i, name in enumerate(SOURCES):
    print(f"  {name:34s} {int((full.src == i).sum()):4d} / {int((top.src == i).sum()):3d}")
last = top[top.src == 4]
if len(last):
    print(f"Open Targets + atlas reaches down to Open Targets rank {int(last.ot_cd_rank.max())}")
print(f"in top 100: atlas verified {int(top.atlas_verified.sum())} (up {int((top.atlas_direction == 'up').sum())}, down {int((top.atlas_direction == 'down').sum())}); soft-flagged {int((top.neg_soft != '').sum())}")
eff = m[m.list_effector_genes]
print(f"effector genes: in scope {int(eff.in_focus_cells.sum())}, in top 100 {len(T & set(eff.symbol))}; left out: {', '.join(sorted(set(eff[eff.in_focus_cells].symbol) - T))}")
print(f"shared with Open Targets Crohn's disease top 100: {len(T & set(m[m.ot_cd_rank <= 100].symbol))}")
print("\nrobustness: top-100 overlap when one source is removed")
for name, kw in (("no clinical", dict(clinical=False)), ("no effector genes", dict(effector=False)), ("no GWAS + atlas", dict(genetic=False)), ("no Open Targets + atlas", dict(ot=False)), ("no cell-type scope", dict(scope=False))):
    print(f"  {name:22s} {len(T & set(rank(m, **kw).symbol)):3d}/100 kept")
for i, name in enumerate(SOURCES):
    print(f"\n{name}: " + ", ".join(f"{r.rank}.{r.symbol}" for r in top[top.src == i].itertuples()))
