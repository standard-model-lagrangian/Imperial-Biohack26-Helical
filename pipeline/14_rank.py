"""Filter the master table, assign tiers, cut to 100. Usage: 14_rank.py <master.tsv> <out_dir> <de_stability.tsv>"""
import sys

import numpy as np
import pandas as pd

MASTER, OUT, STAB = sys.argv[1:4]
m = pd.read_csv(MASTER, sep="\t", low_memory=False).set_index("Unnamed: 0")
m.index.name = "ensembl_id"
for c in ("neg_hard", "neg_soft", "clin_verdict", "paper_de_where", "our_de_where"):
    m[c] = m[c].fillna("")

VERDICT = {"approved in Crohn's": 1.0, "approved drug, secondary target": 0.7, "in active phase 2-3 trials": 0.7,
           "mixed: an efficacy failure, but still in trials": 0.5, "phase 2-3 completed or stopped, outcome not recorded": 0.4, "phase 1 only": 0.2}
m["C"] = m.clin_verdict.map(VERDICT).fillna(0)
m["G"] = np.maximum.reduce([m.gwas_cd_score.fillna(0), m.list_effector_genes * 1.0, m.list_rare_variant * 0.7])

# Atlas: differential expression, inflamed Crohn's vs healthy. Fold changes are not comparable across methods, so we compare direction.
paper = [{x[0] for x in s.split(";") if x} for s in m.paper_de_where]                                    # paper's per-cell model, both cohorts
ours = [{x[0] for x in s.split(";") if x and not x.split(":")[0].endswith("?")} for s in m.our_de_where]  # our pseudobulk, both cohorts
m["de_stability"] = m.symbol.map(pd.read_csv(STAB, sep="\t").set_index("symbol").stability).fillna(0)
stable = m.de_stability >= 0.8
m["atlas_confirmed"] = np.array([bool(a & b) for a, b in zip(paper, ours)]) & stable                      # same direction in both, stable across splits
m["atlas_up"] = np.array([("+" in a) and ("+" in b) for a, b in zip(paper, ours)]) & stable
m["A"] = np.where(m.atlas_confirmed, 1.0, np.where(m.list_paper_de | m.list_our_de | m.list_focus_specific, 0.5, 0.0))
m["score"] = m.C + m.G + 0.5 * m.A

TIERS = {5: "approved", 4: "clinical", 3: "effector gene", 2: "genetics + atlas", 1: "single source"}


def rank(d, scope=True, clinical=True, genetic=True, atlas=True, n=100):
    k = d[(d.neg_hard == "") & (d.clin_verdict != "failed on efficacy")]
    if scope:
        k = k[k.in_focus_cells]
    C = k.C if clinical else 0 * k.C
    G = k.G if genetic else 0 * k.G
    conf = k.atlas_confirmed & atlas
    nominated = k.atlas_up & atlas & (C == 0) & (G == 0) & (k.neg_soft == "")      # atlas-only: up, confirmed, stable, not housekeeping or stress
    tier = np.select([C >= 1, C >= 0.4, k.list_effector_genes & genetic, (G >= 0.5) & conf, (G > 0) | nominated], [5, 4, 3, 2, 1], 0)
    k = k.assign(tier=tier, source=np.where(nominated, "atlas", np.where(G > 0, "genetic", "clinical")), score=C + G + 0.5 * k.A * atlas)[tier > 0]
    head = k[k.tier >= 2].sort_values(["tier", "score", "ot_cd_overall"], ascending=False)
    gen = k[(k.tier == 1) & (k.source == "genetic")].sort_values(["G", "ot_cd_overall"], ascending=False)
    atl = k[(k.tier == 1) & (k.source == "atlas")].sort_values("our_de_max_abs_lfc", ascending=False)
    rows = [None] * (2 * max(len(gen), len(atl)))                                   # alternate atlas and genetic nominations
    rows[0:2 * len(atl):2] = list(atl.index)
    rows[1:2 * len(gen):2] = list(gen.index)
    tail = [r for r in rows if r is not None]
    return pd.concat([head, k.loc[tail]]).head(n) if n else pd.concat([head, k.loc[tail]])


full = rank(m, n=None)
top = full.head(100).copy()
top.insert(0, "rank", range(1, 101))
top["tier_name"] = top.tier.map(TIERS)
cols = ["rank", "symbol", "tier_name", "source", "score", "C", "G", "A", "clin_verdict", "clin_drugs", "gwas_cd_score", "list_effector_genes", "list_rare_variant",
        "atlas_confirmed", "de_stability", "our_de_max_abs_lfc", "ot_cd_rank", "focus_best", "focus_cpm_max", "paper_de_where", "our_de_where", "neg_soft"]
top[cols].round(3).to_csv(f"{OUT}/top100_evidence.tsv", sep="\t")
top[["rank", "symbol"]].rename(columns={"symbol": "gene"}).to_csv(f"{OUT}/top100.csv", index=False)
full.assign(rank=range(1, len(full) + 1), tier_name=full.tier.map(TIERS))[["rank", "symbol", "tier_name", "source", "score", "C", "G", "A"]].round(3).to_csv(f"{OUT}/ranked_all.tsv", sep="\t")

T = set(top.symbol)
print(f"pool {len(full)}")
print("tier: in pool / in top 100")
for t, name in TIERS.items():
    print(f"  {name:18s} {int((full.tier == t).sum()):4d} / {int((top.tier == t).sum()):3d}")
s1 = top[top.tier == 1]
print("single-source split in top 100:", s1.source.value_counts().to_dict())
print(f"in top 100: clinical evidence {(top.C > 0).sum()}, genetic {(top.G > 0).sum()}, atlas-confirmed {int(top.atlas_confirmed.sum())}, any atlas support {(top.A > 0).sum()}, no atlas signal {(top.A == 0).sum()}")
eff = m[m.list_effector_genes]
print(f"effector genes: in scope {int(eff.in_focus_cells.sum())}, in top 100 {len(T & set(eff.symbol))}")
print(f"shared with Open Targets Crohn's top 100: {len(T & set(m[m.ot_cd_rank <= 100].symbol))}")
print("\nrobustness: top-100 overlap when one input is removed")
for name, kw in (("no clinical", dict(clinical=False)), ("no genetic", dict(genetic=False)), ("no atlas", dict(atlas=False)), ("no cell-type scope", dict(scope=False))):
    alt = set(rank(m, **kw).symbol)
    print(f"  {name:20s} {len(T & alt):3d}/100 kept")
for t, name in TIERS.items():
    x = top[top.tier == t]
    print(f"\n{name}: " + ", ".join(f"{r.rank}.{r.symbol}" + ("°" if (t == 1 and r.source == "atlas") else "") for r in x.itertuples()))
