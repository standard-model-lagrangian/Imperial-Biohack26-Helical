#!/usr/bin/env python3
"""Extract Szonja's curated 52 up-regulated macrophage targets (origin/szonja@2ca2dad).

Reads pathways_curated.csv (keep == 'keep'), joins de_genes.csv (direction == 'up'),
annotates with target_assessment.md tiers and submission1 metadata where available,
and writes szonja_52_targets.tsv and szonja_52_pairs.tsv.
"""
from __future__ import annotations

import argparse
import csv
import gzip
from collections import defaultdict
from pathlib import Path


LABEL_MAP = {
    "cd163_hi": "Macrophages CD163-hi",
    "cd163_lo": "Macrophages CD163-lo",
    "itga4": "Macrophages ITGA4+",
}

ASSESSMENT_TIERS = {
    "JAK3": "strong",
    "STAT1": "strong",
    "STAT4": "strong",
    "IL1B": "strong",
    "CD40": "strong",
    "PDE4B": "strong",
    "CXCL10": "strong",
    "CXCL9": "strong",
    "C5AR1": "plausible_novel",
    "IL21R": "plausible_novel",
    "PLAU": "plausible_novel",
    "PLAUR": "plausible_novel",
    "NAMPT": "plausible_novel",
    "PIM1": "plausible_novel",
    "CD274": "do_not_block",
    "PDCD1LG2": "do_not_block",
    "CD80": "do_not_block",
    "IL2RA": "do_not_block",
    "IL4I1": "do_not_block",
    "CR1": "do_not_block",
    "F13A1": "do_not_block",
    "IFITM2": "do_not_block_isg",
    "IFITM3": "do_not_block_isg",
    "IFI27": "do_not_block_isg",
    "GBP1": "do_not_block_isg",
    "GBP5": "do_not_block_isg",
    "IFIT2": "do_not_block_isg",
    "MT2A": "do_not_block_isg",
    "LAP3": "do_not_block_isg",
    "TAP1": "do_not_block_mhc",
    "NLRC5": "do_not_block_mhc",
    "CDKN1A": "do_not_block_cellcycle",
}


def load_gene_scores(path: Path) -> dict[str, dict]:
    if not path.exists():
        return {}
    out = {}
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            out[row["ensembl_id"]] = row
    return out


def load_pool(path: Path) -> dict[str, dict]:
    if not path.exists():
        return {}
    with open(path, "r", encoding="utf-8") as f:
        return {row["ensembl_id"]: row for row in csv.DictReader(f, delimiter="\t")}


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--inputs-dir", type=Path, required=True)
    p.add_argument("--sub1-dir", type=Path, default=None)
    p.add_argument("--out-dir", type=Path, required=True)
    args = p.parse_args()

    curated_path = args.inputs_dir / "pathways_curated.csv"
    de_path = args.inputs_dir / "de_genes.csv"

    gene_terms: dict[str, list[str]] = defaultdict(list)
    gene_progs: dict[str, list[str]] = defaultdict(list)
    with open(curated_path, "r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            if row["keep"].strip().lower() != "keep":
                continue
            for g in row["genes"].replace(",", ";").split(";"):
                g = g.strip()
                if g:
                    gene_terms[g].append(row["term"].strip())
                    gene_progs[g].append(row["programme"].strip())

    genes_52 = sorted(gene_terms.keys())
    if len(genes_52) != 52:
        raise ValueError(f"Expected 52 kept genes from pathways_curated.csv, got {len(genes_52)}")

    sub1_scores = load_gene_scores(args.sub1_dir / "gene_scores.tsv.gz") if args.sub1_dir else {}
    sub1_pool = load_pool(args.sub1_dir / "leif39_candidate_pool.tsv") if args.sub1_dir else {}
    sub1_ev = load_pool(args.sub1_dir / "submission1_evidence.tsv") if args.sub1_dir else {}

    pairs = []
    by_gene: dict[str, list[dict]] = defaultdict(list)
    with open(de_path, "r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            sym = row["symbol"].strip()
            if sym in gene_terms and row["direction"].strip() == "up":
                rec = {
                    "symbol": sym,
                    "ensembl_id": row["gene_id"].strip(),
                    "label_code": row["label_code"].strip(),
                    "label": LABEL_MAP[row["label_code"].strip()],
                    "cohorts": row["cohorts"].strip(),
                    "log2FC_Discovery": row["log2FC_Discovery"],
                    "q_family_Discovery": row["q_family_Discovery"],
                    "log2FC_Replication": row["log2FC_Replication"],
                    "q_family_Replication": row["q_family_Replication"],
                }
                pairs.append(rec)
                by_gene[sym].append(rec)

    args.out_dir.mkdir(parents=True, exist_ok=True)
    pairs_out = args.out_dir / "szonja_52_pairs.tsv"
    with open(pairs_out, "w", newline="", encoding="utf-8") as f:
        fields = [
            "symbol", "ensembl_id", "label_code", "label", "cohorts",
            "log2FC_Discovery", "q_family_Discovery",
            "log2FC_Replication", "q_family_Replication",
        ]
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(sorted(pairs, key=lambda r: (r["symbol"], r["label_code"])))

    targets_out = args.out_dir / "szonja_52_targets.tsv"
    with open(targets_out, "w", newline="", encoding="utf-8") as f:
        fields = [
            "symbol", "ensembl_id", "n_kept_terms", "n_programmes", "programmes",
            "qualifying_labels", "both_cohort_labels", "szonja_assessment",
            "in_leif39_pool", "lr_family_proxy", "ot_max", "focus_cpm_max",
            "sub1_exclude", "in_sub1_top100",
        ]
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        for sym in genes_52:
            recs = by_gene[sym]
            if not recs:
                raise ValueError(f"Gene {sym} missing from de_genes.csv direction=='up'")
            ens = recs[0]["ensembl_id"]
            progs = sorted(set(gene_progs[sym]))
            terms = sorted(set(gene_terms[sym]))
            qlabels = ";".join(f"{r['label_code']}={r['cohorts']}" for r in sorted(recs, key=lambda x: x["label_code"]))
            blabels = ";".join(r["label_code"] for r in sorted(recs, key=lambda x: x["label_code"]) if r["cohorts"] == "both")
            gs = sub1_scores.get(ens, {})
            w.writerow({
                "symbol": sym,
                "ensembl_id": ens,
                "n_kept_terms": len(terms),
                "n_programmes": len(progs),
                "programmes": ";".join(progs),
                "qualifying_labels": qlabels,
                "both_cohort_labels": blabels,
                "szonja_assessment": ASSESSMENT_TIERS.get(sym, "unreviewed"),
                "in_leif39_pool": str(ens in sub1_pool),
                "lr_family_proxy": gs.get("lr_family_proxy", ""),
                "ot_max": gs.get("ot_max", ""),
                "focus_cpm_max": gs.get("focus_cpm_max", ""),
                "sub1_exclude": gs.get("exclude", ""),
                "in_sub1_top100": str(ens in sub1_ev),
            })

    print(f"Wrote {len(genes_52)} targets to {targets_out} and {len(pairs)} pairs to {pairs_out}")


if __name__ == "__main__":
    main()
