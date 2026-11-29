#!/usr/bin/env python3
"""Post-hoc surgical 7-swap review candidate (E_surgical7).

Submission 1 ranks 1-61 and the tail genes defended in RESULTS §11 (INAVA, HNF4A, CARMIL2,
CPEB4, RNASET2) stay where they are. Seven tail genes are replaced. Each is outside the curated
set (H3) and poorly characterised (Pharos Tbio), or barely expressed in the focus cells. The
incoming genes are IBD targets that Open Targets under-scores. Each takes the slot of the gene
it replaces, so ranks 74-100 no longer follow submission 1's P order.

The incoming genes rest on two kinds of evidence (details in RESULTS §13):
  - atlas DE in the focus cells: CDH11, RIPK2, CCR1, CARD8, and IL18 (Replication only)
  - outside clinical evidence only, with no DE call: TNFSF14, NLRP3
DE values are Stage 05 inflamed-vs-healthy log2FC with family FDR (q), primary fit unless stated.

Checks:
  - not DepMap 24Q4 common-essential (gitignored artifacts/tractability/depmap_24Q4.csv)
    and not Open Targets essential
  - not excluded in submission 1
  - the pre-registered epithelial-bystander flag (backfill/safety.py rule; a flag, not a veto),
    computed from backfill/surgical_swap_coverage.tsv.gz and cross-checked against safety.tsv
The trial notes come from a manual review; sources are in RESULTS §13.

The first version (commit 0d5a48d, E_surgical8) also swapped SKAP2 -> STAT1 at rank 97. The
review dropped it: it loses an H2 gene and gains no other proxy, IFN-gamma blockade is an IBD
efficacy failure in our own exclusions, and the Geneformer score cited for STAT1 is the
interferon echo that RESULTS §12 rules out for selection.

Run from the repo root:
    uv run --no-project --with pandas python -I backfill/surgical_focus_swap.py

To rebuild the coverage file, run pipeline/build_expression_coverage.py with the 14 swapped
genes' Ensembl IDs in --extra-ids (it reads the 2.2 GB atlas in under a minute), then:
    uv run --no-project --with pandas python -I backfill/surgical_focus_swap.py --coverage-from <its --out dir>
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from hyp import hits, member  # noqa: E402

B = Path("backfill")
OUT = B / "submission2_candidates"
COV = B / "surgical_swap_coverage.tsv.gz"
NAME = "E_surgical7"
DEFENDED = ["INAVA", "HNF4A", "CARMIL2", "CPEB4", "RNASET2"]
EPI = "Enterocyte|Stem cells|Goblet|Tuft|Enteroendocrine|Enterochromaffin"
FOC = "Fibroblasts|Macrophages|Monocytes"

# (rank in submission 1, outgoing, incoming, intended direction, evidence class, note)
SWAPS = [
    (100, "EPSTI1", "CDH11", "inhibit", "atlas DE, exploratory fits",
     "Fibroblast cadherin-11. Up in inflamed fibroblasts in both cohorts in the exploratory released20 fit "
     "(+0.62, q 0.005; +0.72, q 0.006); the primary Discovery fit has no inflamed fibroblasts. Human Crohn's "
     "stricture and murine fibrosis-blockade support (RESULTS §11). Already the submission 2 swap."),
    (94, "CCL20", "RIPK2", "inhibit", "atlas DE, both cohorts",
     "Kinase downstream of NOD2. Up in CD163-hi macrophages in both cohorts. Oral RIPK2 inhibitors: OD-001 "
     "positive phase 2a in UC (UEG 2026); AC-101 phase 1b/2a in UC; BI 706321 with ustekinumab in Crohn's was "
     "terminated by company decision, with no results. Replaces CCL20, an epithelial chemokine barely "
     "expressed in the focus cells."),
    (92, "RASGRP1", "IL18", "inhibit", "atlas DE, Replication only; clinical",
     "Macrophage cytokine. Up in CD163-hi macrophages in Replication only (Discovery +0.05). Anti-IL-18 "
     "aletekitug (GSK1070806): the CDAID phase 2 in Crohn's completed after downsizing, with no efficacy "
     "conclusion published; the PEGASUS phase 1b in UC started in October 2026. Missed submission 1 on its "
     "low Open Targets score (0.145). Replaces RASGRP1, a T-cell gene barely expressed in the focus cells."),
    (87, "OTUD3", "TNFSF14", "inhibit", "clinical only, no DE",
     "LIGHT, a TNF-superfamily ligand. No DE call and low focus-cell expression. Anti-LIGHT quisovalimab "
     "(CERC-002) in an open-label phase 1b in anti-TNF-refractory Crohn's lowered free LIGHT and reported "
     "endoscopic improvement. Missed submission 1 on its low Open Targets score (0.113). Replaces OTUD3 "
     "(H2 only, Tbio)."),
    (85, "GALC", "NLRP3", "inhibit", "clinical only, no DE",
     "Inflammasome sensor. No DE call and low focus-cell expression. The NLRP3 inhibitor usnoflast (ZYIL1) "
     "completed a phase 2 in UC; no results found. The genetic direction is mixed: Crohn's risk variants lower "
     "NLRP3 expression (Villani 2009). Missed submission 1 on its low Open Targets score (0.144). Replaces "
     "GALC (not in H3, Tbio)."),
    (84, "IRGM", "CARD8", "restore / pathway node", "atlas DE, Discovery only; rare variant",
     "Inflammasome regulator and rare-variant IBD gene (Open Targets 0.513). Down in ITGA4+ macrophages in "
     "Discovery only (Replication -0.14, q 0.44). Replaces IRGM, which the atlas barely detects in the "
     "focus cells."),
    (74, "CDKAL1", "CCR1", "inhibit", "atlas DE, Discovery only",
     "Monocyte and macrophage chemokine receptor. Up in CD163-hi macrophages in Discovery (Replication +0.36, "
     "q 0.17). CCR1 antagonist probes BAY-3153 and BI 639667 audited in RESULTS §7. Replaces CDKAL1 "
     "(not in H3, Tbio)."),
]


def write_coverage(src):
    """Keep the swapped genes' rows from a build_expression_coverage.py output directory."""
    symbols = pd.read_csv(src / "genes.tsv.gz", sep="\t").set_index("gene_id").symbol
    cov = pd.read_csv(src / "coverage.tsv.gz", sep="\t")
    cov.insert(1, "symbol", cov.gene_id.map(symbols))
    swapped = {g for s in SWAPS for g in s[1:3]}
    cov = cov[cov.symbol.isin(swapped)]
    assert set(cov.symbol) == swapped, f"missing coverage: {swapped - set(cov.symbol)}"
    cov.to_csv(COV, sep="\t", index=False, compression={"method": "gzip", "mtime": 0, "compresslevel": 9})


def bystander_flags(cov):
    """Epithelial-bystander flag, same rule as backfill/safety.py (PREREGISTRATION.md)."""
    healthy_epi = cov.label.str.contains(EPI) & cov.condition.eq("Healthy")
    epi = (cov[healthy_epi].groupby(["symbol", "label"])[["donor_fraction_detected", "donor_CPM_median"]]
           .mean().reset_index())
    foc = (cov[cov.label.str.contains(FOC)].groupby(["symbol", "label", "condition"]).donor_CPM_median
           .mean().groupby("symbol").max())
    epi["best_focus_cpm"] = epi.symbol.map(foc)
    epi["hit"] = (epi.donor_fraction_detected >= 0.5) & (epi.donor_CPM_median >= epi.best_focus_cpm)
    top = epi.sort_values("donor_CPM_median").groupby("symbol").tail(1).set_index("symbol")
    return pd.DataFrame({
        "best_focus_cpm": foc.round(1),
        "bystander_epithelium": epi.groupby("symbol").hit.any(),
        "top_epithelial_label": top.label,
        "top_epithelial_cpm": top.donor_CPM_median.round(1),
    })


def de_summary(de, sym):
    """Labels where either cohort passes family q < 0.05, with both cohorts' log2FC."""
    parts = []
    for label, g in de[de.symbol.eq(sym)].groupby("label_code"):
        if (g.q_family < 0.05).any():
            cohorts = ", ".join(f"{r.cohort[0]} {r.log2FC:+.2f} (q {r.q_family:.2g})"
                                for r in g.sort_values("cohort").itertuples())
            parts.append(f"{label} {cohorts}")
    return "; ".join(parts) or "none at q < 0.05"


def main():
    ap = argparse.ArgumentParser(description="Build the E_surgical7 review candidate.")
    ap.add_argument("--coverage-from", type=Path,
                    help="build_expression_coverage.py --out directory; rewrites the coverage file first")
    args = ap.parse_args()
    if args.coverage_from:
        write_coverage(args.coverage_from)

    sub1 = pd.read_csv("submission1/submission1_top100.csv").gene.tolist()
    sub2 = pd.read_csv("submission2/submission2_top100.csv").gene.tolist()
    U = pd.read_csv("submission1/gene_scores.tsv.gz", sep="\t").drop_duplicates("symbol").set_index("symbol")
    dm = pd.read_csv("artifacts/tractability/depmap_24Q4.csv")
    dm_syms = {str(x).split(" ")[0].strip() for x in dm.iloc[:, 0].dropna()}
    de = pd.read_csv("results/stage_05_donor_de/full/primary.tsv.gz", sep="\t",
                     usecols=["symbol", "label_code", "cohort", "contrast", "log2FC", "q_family"])
    de = de[de.contrast.eq("inflamed_vs_healthy")]

    F = bystander_flags(pd.read_csv(COV, sep="\t"))
    saf = pd.read_csv(B / "safety.tsv", sep="\t").set_index("symbol")
    shared = F.index.intersection(saf.index)
    assert len(shared) and np.allclose(F.loc[shared, "best_focus_cpm"], saf.loc[shared, "best_focus_cpm"])
    assert (F.loc[shared, "bystander_epithelium"] == saf.loc[shared, "bystander_epithelium"]).all()

    new = sub1.copy()
    rows = []
    for rank, out, inc, direction, evidence, note in SWAPS:
        assert new[rank - 1] == out, (rank, new[rank - 1], out)
        assert inc not in sub1, f"{inc} already in sub1"
        assert inc not in dm_syms, f"{inc} in DepMap 24Q4 essential"
        assert not bool(U.at[inc, "ot_is_essential"]), f"{inc} OT essential"
        assert pd.isna(U.at[inc, "exclude"]), f"{inc} excluded"
        new[rank - 1] = inc
        rows.append({
            "rank": rank,
            "outgoing": out,
            "outgoing_P": round(float(U.at[out, "P"]), 4),
            "outgoing_H": member(out),
            "outgoing_best_focus_cpm": F.at[out, "best_focus_cpm"],
            "outgoing_bystander_epithelium": bool(F.at[out, "bystander_epithelium"]),
            "incoming": inc,
            "incoming_P": round(float(U.at[inc, "P"]), 4),
            "incoming_ot_max": round(float(U.at[inc, "ot_max"]), 4),
            "incoming_H": member(inc),
            "incoming_consensus": str(U.at[inc, "consensus"]),
            "incoming_de_primary": de_summary(de, inc),
            "incoming_best_focus_cpm": F.at[inc, "best_focus_cpm"],
            "incoming_bystander_epithelium": bool(F.at[inc, "bystander_epithelium"]),
            "incoming_top_epithelial_cpm": F.at[inc, "top_epithelial_cpm"],
            "depmap_24q4_essential": False,
            "direction": direction,
            "evidence": evidence,
            "rationale": note,
        })

    assert len(set(new)) == 100
    assert new[:61] == sub1[:61], "ranks 1-61 must remain untouched"
    assert all(new.index(g) == sub1.index(g) for g in DEFENDED), "defended genes must keep their ranks"

    sw_df = pd.DataFrame(rows)
    label = f"{NAME} ({len(SWAPS)} swaps)"
    pr_df = pd.DataFrame({
        "Submission 1 (36 hits)": hits(sub1),
        "Submission 2 current (1 swap: CDH11)": hits(sub2),
        label: hits(new),
    }).T
    pr_df["overlap_sub1"] = [len(set(L) & set(sub1)) for L in [sub1, sub2, new]]
    pr_df.loc[f"{NAME} minus Sub 1"] = pr_df.loc[label] - pr_df.loc["Submission 1 (36 hits)"]

    pd.DataFrame({"rank": range(1, 101), "gene": new}).to_csv(OUT / f"{NAME}_top100.csv", index=False)
    sw_df.to_csv(B / f"swaps_{NAME}.tsv", sep="\t", index=False)
    pr_df.to_csv(B / f"swap_probe_{NAME}.tsv", sep="\t")

    pd.set_option("display.width", 240)
    pd.set_option("display.max_colwidth", 70)
    print(sw_df[["rank", "outgoing", "outgoing_H", "outgoing_best_focus_cpm", "outgoing_bystander_epithelium",
                 "incoming", "incoming_H", "incoming_best_focus_cpm", "incoming_bystander_epithelium",
                 "incoming_de_primary"]].to_string(index=False))
    print()
    print(pr_df.astype(int).rename(columns=lambda c: c.split()[0]).to_string())


if __name__ == "__main__":
    main()
