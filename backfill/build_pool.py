"""Step 1: build the 391-gene backfill pool and join the pre-registered footprint map.

Run from the repo root:
    uv run --no-project --with pandas python -I backfill/build_pool.py
"""
from pathlib import Path

import pandas as pd

B = Path("backfill")
sub1 = pd.read_csv("submission1/submission1_top100.csv").gene.tolist()

fp = pd.read_csv(B / "leif39_candidate_pool.tsv" if (B / "leif39_candidate_pool.tsv").exists() else "submission1/leif39_candidate_pool.tsv", sep="\t")
fp = fp.rename(columns={"ensembl_id": "gene_id"})[["gene_id", "symbol", "de_direction", "label_cohorts", "de_strength"]]
fp["source"] = "frederick_pool"

pc = pd.read_csv("hpc/nemo_ibd_fm/inputs/pathways_curated.csv")
sz = {g.strip() for gs in pc[pc.keep == "keep"].genes for g in str(gs).replace(";", ",").split(",") if g.strip()}
de = pd.read_csv("hpc/nemo_ibd_fm/inputs/de_genes.csv")
de = de[de.symbol.isin(sz)]
szg = de.groupby(["gene_id", "symbol"]).agg(
    de_direction=("direction", lambda x: x.iloc[0] if x.nunique() == 1 else "mixed"),
    label_cohorts=("label_code", lambda x: ";".join(f"{l}={c}" for l, c in zip(x, de.loc[x.index, "cohorts"]))),
    de_strength=("cohorts", lambda x: 1.0 if (x == "both").any() else 0.6)).reset_index()
szg["source"] = "szonja52"

pool = pd.concat([fp, szg[~szg.gene_id.isin(fp.gene_id)]], ignore_index=True)
pool.loc[pool.gene_id.isin(szg.gene_id) & pool.source.eq("frederick_pool"), "source"] = "both"
pool = pool[~pool.symbol.isin(sub1)].reset_index(drop=True)

G = pd.read_csv("submission1/gene_scores.tsv.gz", sep="\t").set_index("ensembl_id")
cols = ["tier", "ot_max", "ot_is_essential", "other_lineage_top", "focus_cpm_max", "clin_verdict", "gwas_cd_score", "exclude"]
pool = pool.join(G[cols], on="gene_id")
pool["intervention"] = pool.de_direction.map({"up": "inhibit", "down": "activate"}).fillna("unclear")

fm = pd.read_csv(B / "footprint_map.tsv", sep="\t")
unknown_map = set(fm.gene) - set(pool.symbol)
assert not unknown_map, f"map genes not in pool: {unknown_map}"
order = {"direct": 0, "receptor": 1, "pathway": 2, "inverse": 3}
best = fm.assign(o=fm.evidence_class.map(order)).sort_values("o").groupby("gene").first()
pool["evidence_class"] = pool.symbol.map(best.evidence_class).fillna("none")
pool["footprints"] = pool.symbol.map(fm.groupby("gene").footprint.agg(";".join)).fillna("")
pref = pool.symbol.map(best.preferred_intervention).fillna("unknown")
pool["prior_direction"] = "unknown"
pool.loc[pref.ne("unknown") & pref.eq(pool.intervention), "prior_direction"] = "supports"
pool.loc[pref.ne("unknown") & pref.ne(pool.intervention), "prior_direction"] = "contradicts"
pool["reference_tag"] = pool.evidence_class.map(lambda c: "expression-only / no perturbation reference" if c == "none" else f"footprint ({c})")
pool.to_csv(B / "pool.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- footprint summary
m = fm.merge(pool[["symbol", "intervention", "prior_direction"]], left_on="gene", right_on="symbol")
summ = m.groupby("footprint").agg(source=("source", "first"), n_genes=("gene", "nunique"), genes=("gene", lambda x: ",".join(sorted(set(x)))),
                                  classes=("evidence_class", lambda x: ",".join(sorted(set(x))))).reset_index().sort_values("n_genes", ascending=False)
summ.to_csv(B / "footprint_summary.tsv", sep="\t", index=False)

n = len(pool)
print(f"pool: {n} genes ({pool.source.value_counts().to_dict()})")
print(f"with any footprint: {(pool.evidence_class != 'none').sum()} / {n}")
print("best evidence class:", pool.evidence_class.value_counts().to_dict())
print(f"distinct footprints used: {summ.shape[0]} ({summ.source.value_counts().to_dict()})")
print("footprints shared by >1 gene:", summ[summ.n_genes > 1][["footprint", "genes"]].to_string(index=False))
print("prior direction among mapped genes:", pool[pool.evidence_class != "none"].prior_direction.value_counts().to_dict())
print("contradicts:", pool[pool.prior_direction == "contradicts"][["symbol", "intervention"]].to_string(index=False))
cov = set(pd.read_csv("results/expression_coverage/genes.tsv.gz", sep="\t").gene_id)
extra = sorted(set(pool.gene_id) - cov)
(B / "extra_ids.txt").write_text("\n".join(extra) + "\n")
print(f"pool genes missing from expression coverage: {len(extra)} (written to extra_ids.txt)")
