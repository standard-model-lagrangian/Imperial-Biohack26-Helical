"""Submission 2: submission 1's ranks 1-99 unchanged, with CDH11 replacing EPSTI1 at rank 100.

EPSTI1 is the only tail gene in none of the external-evidence hypotheses H1-H5 and has the lowest score P (0.33).
CDH11 (cadherin-11) is up in inflamed-CD fibroblasts (Replication; both cohorts in the exploratory fibroblast fits)
and has independent human-stricture and experimental intestinal-fibrosis support. The decision and its review are
in backfill/RESULTS.md sections 10-11.

    uv run --no-project --with pandas python -I submission2/build_submission2.py
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "backfill"))
from hyp import hits  # noqa: E402

sub1 = pd.read_csv("submission1/submission1_top100.csv")
assert list(sub1["rank"]) == list(range(1, 101)) and sub1.gene.is_unique
assert sub1.gene.iloc[99] == "EPSTI1" and "CDH11" not in set(sub1.gene)
sub2 = sub1.copy()
sub2.loc[99, "gene"] = "CDH11"
assert sub2.gene.is_unique and len(sub2) == 100
sub2.to_csv("submission2/submission2_top100.csv", index=False)

PR = pd.DataFrame({"submission 1": hits(sub1.gene), "submission 2": hits(sub2.gene)}).T
PR.loc["change"] = PR.loc["submission 2"] - PR.loc["submission 1"]
print(PR.rename(columns=lambda c: c.split()[0]).to_string())
print("changed ranks:", [(r, a, b) for r, a, b in zip(sub1["rank"], sub1.gene, sub2.gene) if a != b])
