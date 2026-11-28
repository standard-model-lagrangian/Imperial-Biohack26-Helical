# GO pipeline

**DE data:** `input/gene_label_evidence.tsv.gz`. This is a byte-identical copy of `results/de_pool/gene_label_evidence.tsv.gz` on branch `frederick` at commit `9896a2a` (Frederick's Stage 05 limma-voom DE). Its sha256 is `85cdaa75584a7e7a16e6a27169a184796770466345b828312971ddc2db56df64`.

**Genes:** rows with `specification = primary` and `contrast = inflamed_vs_healthy`, for CD163-hi, CD163-lo and ITGA4+ macrophages, with both cohorts tested. Within one cell type:
- `q_family < 0.05` in at least one cohort
- the other cohort is the same sign or not significant
- `|log2FC| ≥ 1` in a significant cohort
- Ig, ribosomal, MT-, ambient and immediate-early genes are removed

**GO:** a hypergeometric test against genes tested in both cohorts (background 8,521), with BH correction and FDR < 0.05. The libraries are in `gene_sets/` (Enrichr: GO BP/MF/CC 2025, Reactome 2024, KEGG 2021, Hallmark).

**Result:** 182 genes (112 up, 70 down). There are 69 significant up pathways and 2 down pathways, or 78 unique terms in total. See `output/`.

**Curated:** `output/pathways_curated.csv` keeps 34 of the 71 terms (9 programmes, 52 genes). It drops unrelated infections, cancer and generic terms, compartments and duplicates, and both down terms. `output/target_assessment.md` gives the target sense-check. Built by `curate_pathways.py`.

**Run:** `python go_pipeline.py && python curate_pathways.py` (needs pandas, scipy and matplotlib).
