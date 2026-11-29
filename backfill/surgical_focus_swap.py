#!/usr/bin/env python3
"""Post-hoc surgical 8-swap candidate (E_surgical8): replaces 8 weakest non-focus-cell or
non-H3 Tbio tail genes in Submission 1 (keeping ranks 1-61 and defended genes CARMIL2, HNF4A,
INAVA, RNASET2, CPEB4 intact) with 8 high-conviction focus-cell IBD targets under-scored by
Open Targets (including fibroblast CDH11 and Geneformer #5/119 STAT1).

All 8 incoming targets were verified to pass:
  - DepMap 24Q4 & Open Targets essentiality (0/8 essential)
  - IBDverse 300k healthy-epithelium bystander screen (0/8 flagged)
  - Clinical trial review (0/8 failed IBD trials; EGLN1/GB004 excluded after SHIFT-UC failure)

Run from the repo root:
    uv run --no-project --with pandas python -I backfill/surgical_focus_swap.py
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from hyp import H, hits, member  # noqa: E402

B = Path("backfill")
OUT = B / "submission2_candidates"
OUT.mkdir(exist_ok=True)

# (rank_in_sub1, outgoing, incoming, focus_median_cpm, direction, evidence_note)
SWAPS = [
    (
        100,
        "EPSTI1",
        "CDH11",
        379.4,
        "inhibit",
        "Fibroblast cadherin-11; replicated in both exploratory fibroblast cohorts (log2FC 0.62/0.72, P<1e-4); human Crohn's stricture & murine fibrosis blockade (already in submission2_top100.csv)",
    ),
    (
        97,
        "SKAP2",
        "STAT1",
        1259.0,
        "inhibit / pathway hub",
        "Master JAK-STAT effector; replicated across all 3 macrophage subtypes + fibroblasts in both cohorts (log2FC 1.08-1.75); Geneformer #5/119 (z=-7.53) & 4-FM consensus; anchors JAK1->STAT1 rationale in CSV",
    ),
    (
        94,
        "CCL20",
        "RIPK2",
        566.5,
        "inhibit",
        "NOD2's direct druggable kinase; replicated in both cohorts in CD163-hi macrophages (log2FC 0.58/0.56); oral RIPK2 inhibitors in Crohn's (BI 706321) & positive Phase 2a UC (OD-001/AC-101); replaces non-focus CCL20 (18 CPM)",
    ),
    (
        92,
        "RASGRP1",
        "IL18",
        236.2,
        "inhibit",
        "Pro-inflammatory macrophage cytokine (Replication CD163-hi log2FC 0.47, q=0.012); anti-IL-18 mAb camoteskimab (GSK-1070806) in active Crohn's (CDAID) & UC (PEGASUS) trials; missed Sub 1 only via low OT (0.145); replaces non-focus RASGRP1 (14 CPM)",
    ),
    (
        87,
        "OTUD3",
        "TNFSF14",
        35.9,
        "inhibit",
        "LIGHT (TNF-superfamily cytokine, distinct axis from Sub 1); anti-LIGHT quisovalimab showed PoC biomarker/endoscopic activity in anti-TNF-refractory Crohn's; missed Sub 1 only via low OT (0.113); replaces H2-only Tbio OTUD3",
    ),
    (
        85,
        "GALC",
        "NLRP3",
        70.1,
        "inhibit",
        "Canonical macrophage inflammasome sensor (X=0.59, Phase 2 inhibitor usnoflast); missed Sub 1 only via low OT (0.144); replaces non-H3 Tbio lysosomal GALC",
    ),
    (
        84,
        "IRGM",
        "CARD8",
        269.5,
        "restore / pathway node",
        "Inflammasome regulator (B_both_significant DE, down in ITGA4+ macrophages; OT 0.513; H1-H5 + H7-H8); replaces non-focus IRGM (1.7 CPM in focus cells)",
    ),
    (
        74,
        "CDKAL1",
        "CCR1",
        451.5,
        "inhibit",
        "Monocyte/macrophage chemokine receptor (B_both_significant DE, up in CD163-hi Discovery +0.45; chemical probes BAY-3153/BI 639667 audited in RESULTS §7; H2-H8); replaces non-H3 Tbio CDKAL1",
    ),
]


def main():
    sub1 = pd.read_csv("submission1/submission1_top100.csv").gene.tolist()
    sub2 = pd.read_csv("submission2/submission2_top100.csv").gene.tolist()
    U = pd.read_csv("submission1/gene_scores.tsv.gz", sep="\t").drop_duplicates("symbol").set_index("symbol")
    dm = pd.read_csv("artifacts/tractability/depmap_24Q4.csv")
    dm_syms = {str(x).split(" ")[0].strip() for x in dm.iloc[:, 0].dropna()}

    new = sub1.copy()
    rows = []
    for rank, out, inc, focus_cpm, direction, note in SWAPS:
        assert new[rank - 1] == out, (rank, new[rank - 1], out)
        assert inc not in sub1, f"{inc} already in sub1"
        assert inc not in dm_syms, f"{inc} in DepMap 24Q4 essential"
        assert not bool(U.at[inc, "ot_is_essential"]), f"{inc} OT essential"
        assert str(U.at[inc, "exclude"] if pd.notna(U.at[inc, "exclude"]) else "") == "", f"{inc} excluded"
        new[rank - 1] = inc
        rows.append(
            {
                "rank": rank,
                "outgoing": out,
                "outgoing_P": round(float(U.at[out, "P"]), 4),
                "outgoing_in_focus": bool(U.at[out, "in_focus_cells"]),
                "outgoing_H": member(out),
                "incoming": inc,
                "incoming_P": round(float(U.at[inc, "P"]), 4),
                "incoming_ot_max": round(float(U.at[inc, "ot_max"]), 4),
                "incoming_focus_med_cpm": focus_cpm,
                "incoming_consensus": str(U.at[inc, "consensus"]),
                "incoming_H": member(inc),
                "direction": direction,
                "epithelial_bystander_300k": False,
                "depmap_24q4_essential": False,
                "rationale": note,
            }
        )

    assert len(set(new)) == 100
    assert new[:61] == sub1[:61], "ranks 1-61 must remain untouched"

    sw_df = pd.DataFrame(rows)
    pr_df = pd.DataFrame(
        {
            "Submission 1 (36 hits)": hits(sub1),
            "Submission 2 current (1 swap: CDH11)": hits(sub2),
            "E_surgical8 (8 focus-cell swaps)": hits(new),
        }
    ).T
    pr_df["overlap_sub1"] = [len(set(L) & set(sub1)) for L in [sub1, sub2, new]]
    pr_df.loc["E_surgical8 minus Sub 1"] = pr_df.loc["E_surgical8 (8 focus-cell swaps)"] - pr_df.loc["Submission 1 (36 hits)"]

    pd.DataFrame({"rank": range(1, 101), "gene": new}).to_csv(OUT / "E_surgical8_top100.csv", index=False)
    sw_df.to_csv(B / "swaps_E_surgical8.tsv", sep="\t", index=False)
    pr_df.to_csv(B / "swap_probe_E_surgical8.tsv", sep="\t")

    pd.set_option("display.width", 240)
    pd.set_option("display.max_colwidth", 90)
    print(sw_df[["rank", "outgoing", "outgoing_H", "incoming", "incoming_H", "incoming_ot_max", "incoming_focus_med_cpm", "direction"]].to_string(index=False))
    print()
    print(pr_df.astype(int).rename(columns=lambda c: c.split()[0]).to_string())


if __name__ == "__main__":
    main()
