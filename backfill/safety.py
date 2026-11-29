"""Step 4: safety flags (pre-registered): essential, epithelial bystander, loss-of-function / contradicted direction.

    uv run --no-project --with pandas,numpy python -I backfill/safety.py
"""
from pathlib import Path

import pandas as pd

B = Path("backfill")
pool = pd.read_csv(B / "pool.tsv", sep="\t")
cov = pd.read_csv(B / "expression_coverage/coverage.tsv.gz", sep="\t")
cov = cov[cov.gene_id.isin(pool.gene_id)]

EPI = cov.label.str.contains("Enterocyte|Stem cells|Goblet|Tuft|Enteroendocrine|Enterochromaffin")
FOC = cov.label.str.contains("Fibroblasts|Macrophages|Monocytes")
# epithelial bystanders in healthy tissue, averaged over cohorts
epi = cov[EPI & (cov.condition == "Healthy")].groupby(["gene_id", "label"])[["donor_fraction_detected", "donor_CPM_median"]].mean().reset_index()
foc = cov[FOC].groupby(["gene_id", "label", "condition"]).donor_CPM_median.mean().groupby("gene_id").max().rename("best_focus_cpm")
epi = epi.join(foc, on="gene_id")
epi["hit"] = (epi.donor_fraction_detected >= 0.5) & (epi.donor_CPM_median >= epi.best_focus_cpm)
flag = epi.groupby("gene_id").apply(lambda d: ",".join(d.label[d.hit]), include_groups=False)
top = epi.sort_values("donor_CPM_median").groupby("gene_id").tail(1).set_index("gene_id")

S = pool[["gene_id", "symbol", "intervention", "prior_direction", "ot_is_essential"]].copy()
S["essential"] = S.ot_is_essential.fillna(False).astype(bool)
S["bystander_epithelium"] = S.gene_id.map(flag).fillna("").ne("")
S["bystander_labels"] = S.gene_id.map(flag).fillna("")
S["top_epithelial_label"] = S.gene_id.map(top.label)
S["top_epithelial_cpm"] = S.gene_id.map(top.donor_CPM_median).round(1)
S["best_focus_cpm"] = S.gene_id.map(foc).round(1)
S["lof_or_contradicted"] = S.prior_direction.eq("contradicts")
S["coverage_missing"] = ~S.gene_id.isin(cov.gene_id)
S.drop(columns="ot_is_essential").to_csv(B / "safety.tsv", sep="\t", index=False)
print(f"essential: {S.essential.sum()} ({', '.join(S.symbol[S.essential])})")
print(f"epithelial bystander: {S.bystander_epithelium.sum()} ({', '.join(S.symbol[S.bystander_epithelium])})")
print(f"contradicted direction: {', '.join(S.symbol[S.lof_or_contradicted])}")
print(f"no coverage: {S.coverage_missing.sum()}")
