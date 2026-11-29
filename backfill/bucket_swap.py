"""Post-hoc set D (amendment 3): swap the three weakest tail genes for complement and fibroblast-axis targets,
aimed at uncovered functional buckets. Scores the whole revised top 100 under H1-H8 against submission 1.

    uv run --no-project --with pandas python -I backfill/bucket_swap.py
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from hyp import H, hits, member  # noqa: E402

B = Path("backfill")
SWAPS = [  # (rank, outgoing, incoming, why incoming)
    (98, "CPEB4", "RHBDF2", "iRhom2 controls ADAM17/TNF shedding; anti-iRhom2 antibody SR-878 in phase 1b (RA); up in CD163-hi macrophages"),
    (99, "RNASET2", "C5AR1", "complement C5a receptor; avacopan (C5aR1 antagonist) approved for ANCA vasculitis; up in CD163-hi macrophages in both cohorts"),
    (100, "EPSTI1", "CDH11", "fibroblast cadherin-11; anti-CDH11 antibody tested in RA; up in fibroblasts in both cohorts"),
]

sub1 = pd.read_csv("submission1/submission1_top100.csv").gene.tolist()
ref = pd.read_csv(B / "swap_probe.tsv", sep="\t", index_col=0)
assert all(ref.loc["submission 1 (as submitted)", h] == v for h, v in hits(sub1).items()), "hypotheses differ from select.py"

pool = pd.read_csv(B / "pool_scored.tsv", sep="\t").set_index("symbol")
new = sub1.copy()
rows = []
for rank, out, inc, why in SWAPS:
    assert new[rank - 1] == out, (rank, new[rank - 1], out)
    assert inc not in sub1 and bool(pool.loc[inc, "eligible"]), inc
    new[rank - 1] = inc
    p = pool.loc[inc]
    rows.append(dict(rank=rank, outgoing=out, outgoing_H=member(out), incoming=inc, incoming_H=member(inc),
                     incoming_DE=p.label_cohorts, incoming_OT=p.ot_max, epithelial_bystander=bool(p.bystander_epithelium), reason=why))
assert len(set(new)) == 100

SW = pd.DataFrame(rows)
PR = pd.DataFrame({"submission 1 (as submitted)": hits(sub1), "D bucket 3-swap": hits(new),
                   "C score-led (for reference)": ref.loc["C score-led", list(H)].to_dict()}).T
PR.loc["D minus submission 1"] = PR.loc["D bucket 3-swap"] - PR.loc["submission 1 (as submitted)"]
out_dir = B / "submission2_candidates"
pd.DataFrame({"rank": range(1, 101), "gene": new}).to_csv(out_dir / "D_top100.csv", index=False)
SW.to_csv(B / "swaps_D.tsv", sep="\t", index=False)
PR.to_csv(B / "swap_probe_D.tsv", sep="\t")

pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 140)
print(SW.to_string(index=False))
print()
print(PR.astype(int).rename(columns=lambda c: c.split()[0]).to_string())
