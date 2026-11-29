# Biological rationale

The atlas is Crohn's disease terminal ileum, so we rank Crohn's disease targets in fibroblasts, macrophages and monocytes. Public evidence nominates the first tier; the atlas and foundation models nominate and rank the second.

## Data use

Differential expression is inflamed vs healthy within one cell type, with the donor as the unit. A gene counts only if it is significant in both cohorts with the same sign. Three analyses agree on direction for every shared gene: the published per-cell model, our donor-level pseudobulk and our per-cell model with donor-clustered errors. Shuffled labels give zero hits.

## Genes avoided

- Non-targets: pseudogenes, non-coding, antibody and T-cell receptor segments, ribosomal, histone, mitochondrial (−6,928).
- Not expressed in the three cell types (−13,986). Monocytes are kept because they enter inflamed gut and become macrophages.
- Targets whose trials failed on efficacy (−22). Safety failures stay: the biology may still be right.
- Housekeeping and essential genes.

## Ranking logic

1. **Tier 1 (61):** targets of approved or trial-stage Crohn's disease drugs (30) and curated effector genes at GWAS loci (31). Ranked together by replicated effect size in the focus cell types, so clinical status gets a gene in and the atlas decides its rank.
2. **Tier 2 (39):** nominated from the atlas alone. Genes with replicated differential expression in macrophages, after the exclusions above (120), ranked by foundation model; the top 39 are taken with no manual picks.

No Open Targets score is used in either ranking.

## Model use

Four foundation models (Geneformer, scGPT, TranscriptFormer, STATE). For each tier 2 candidate we simulate the intervention in inflamed cells (knockout if the gene is up in disease, overexpression if down) and score how far the cells move towards healthy cells of the same type, against random-gene controls. We also ran Geneformer and scGPT on the Helical platform with pass rules fixed in advance.

Limits, stated plainly: the models separate inflamed from healthy donors (AUROC 0.76–0.85), but once differential expression is removed their gene ranking is near chance (0.50–0.57). We therefore let them order atlas-derived genes and never let them override clinical or genetic evidence.

## Example: JAK2

- **Genetics:** Crohn's disease GWAS locus (score 0.82).
- **Clinical:** target of the JAK inhibitor class; upadacitinib is approved in Crohn's disease.
- **Atlas:** expressed in macrophages (408 counts per million). Up in inflamed fibroblasts and macrophages in both cohorts, in all three analyses.
- **Pathway:** its downstream readout STAT1 rises 2.5 to 3.7-fold in fibroblasts and every macrophage subtype.
- **Models:** the interferon-gamma / JAK–STAT1 programme (GBP1, GBP5, TAP1, STAT1, CXCL9) is what the models rank highest in tier 2.

Genetics, an approved drug class, replicated expression and the model signal all point at the same pathway in the cell types we were asked to study.
