"""Build the negative gene list and mark overlaps with the candidate table. Usage: python3 -I build_negatives.py <hgnc_complete_set.txt> <HK_genes.txt> <tables_dir>"""
import csv
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

# Dissociation-induced immediate-early / heat-shock genes (van den Brink et al. 2017, core set).
STRESS = """FOS FOSB JUN JUNB JUND EGR1 EGR2 IER2 IER3 IER5 ATF3 DUSP1 NR4A1 NR4A2 KLF2 KLF4 KLF6 BTG1 BTG2
ZFP36 ZFP36L1 HSPA1A HSPA1B HSPA5 HSPA8 HSPB1 HSPD1 HSPE1 HSPH1 HSP90AA1 HSP90AB1 DNAJA1 DNAJB1 UBC
MYC CEBPB CEBPD PPP1R15A GADD45B MCL1 SOCS3 NFKBIA CCNL1 SRSF5 DDX5 MALAT1""".split()
# Classic reference/normalisation genes.
REFERENCE = """ACTB ACTG1 GAPDH B2M TUBB TUBA1B EEF1A1 EEF2 PPIA PGK1 TBP HPRT1 UBB TPT1 FTL FTH1 TMSB4X
TMSB10 HMBS SDHA YWHAZ GUSB POLR2A ALDOA ENO1 LDHA TPI1 PKM MYL6 CFL1 PFN1""".split()

HARD_GROUPS = [  # (category, regex on HGNC gene_group)
    ("ribosomal_protein", r"ribosomal protein"),
    ("histone", r"\bhistones\b"),
    ("hemoglobin", r"hemoglobin subunit"),
]


def main(hgnc_path, hk_path, tables_dir):
    tables_dir = Path(tables_dir)
    neg = defaultdict(lambda: {"hard": set(), "soft": set()})
    ens = {}
    hk = {line.split()[0] for line in open(hk_path) if line.strip()}
    with open(hgnc_path, newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["status"] != "Approved":
                continue
            s = r["symbol"]
            ens[s] = r["ensembl_gene_id"]
            if r["locus_group"] != "protein-coding gene":
                # IG/TR segments sit in locus_group "other"; everything else here is non-coding/pseudo.
                lt = r["locus_type"]
                cat = "ig_tr_segment" if re.search(r"immunoglobulin|T cell receptor", lt) else \
                      "pseudogene" if "pseudogene" in r["locus_group"] else \
                      "non_coding_rna" if r["locus_group"] == "non-coding RNA" else "other_non_protein_coding"
                neg[s]["hard"].add(cat)
            if s.startswith("MT-"):
                neg[s]["hard"].add("mito_encoded")
            for cat, pat in HARD_GROUPS:
                if re.search(pat, r["gene_group"], re.I):
                    neg[s]["hard"].add(cat)
            if re.match(r"HLA-", s):
                neg[s]["soft"].add("hla")
            if s in hk:
                neg[s]["soft"].add("housekeeping_eisenberg2013")
    for s in STRESS:
        neg[s]["soft"].add("dissociation_stress")
    for s in REFERENCE:
        neg[s]["soft"].add("reference_gene")

    rows = [{"symbol": s, "ensembl_id": ens.get(s, ""), "tier": "hard" if v["hard"] else "soft",
             "hard_categories": ";".join(sorted(v["hard"])), "soft_flags": ";".join(sorted(v["soft"]))}
            for s, v in sorted(neg.items())]
    with open(tables_dir / "negatives.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    # Annotate candidates, joining on Ensembl ID first and symbol second.
    by_ens = {r["ensembl_id"]: r for r in rows if r["ensembl_id"]}
    by_sym = {r["symbol"]: r for r in rows}
    cand_path = tables_dir / "candidates_open_targets.tsv"
    with open(cand_path, newline="") as f:
        rd = csv.DictReader(f, delimiter="\t")
        cols = [c for c in rd.fieldnames if c not in ("neg_hard", "neg_soft")]
        cands = list(rd)
    for c in cands:
        n = by_ens.get(c["ensembl_id"]) or by_sym.get(c["symbol"]) or {}
        c["neg_hard"], c["neg_soft"] = n.get("hard_categories", ""), n.get("soft_flags", "")
    cols = cols[:4] + ["neg_hard", "neg_soft"] + cols[4:]
    with open(cand_path, "w", newline="") as f:
        w = csv.DictWriter(f, cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(cands)

    print("negatives:", Counter(r["tier"] for r in rows))
    print("hard categories:", Counter(c for r in rows for c in r["hard_categories"].split(";") if c))
    print("soft flags:", Counter(c for r in rows for c in r["soft_flags"].split(";") if c))
    print("candidates:", len(cands), "| hard-negative:", sum(bool(c["neg_hard"]) for c in cands),
          "| soft-flagged:", sum(bool(c["neg_soft"]) and not c["neg_hard"] for c in cands),
          "| clean:", sum(not c["neg_hard"] and not c["neg_soft"] for c in cands))
    clin = [c for c in cands if c["max_clinical_stage"] and (c["neg_hard"] or c["neg_soft"])]
    print("clinical-stage targets carrying a negative flag:", len(clin))
    for c in clin:
        print("  ", c["symbol"], c["max_clinical_stage"], c["neg_hard"] or "-", c["neg_soft"] or "-")


if __name__ == "__main__":
    main(*sys.argv[1:4])
