# Biological rationale

We rank Crohn's disease targets in fibroblasts, macrophages and monocytes in four steps. No Open Targets score is used in the ranking.

## 1. Curate known targets from the literature (61 genes)

- **Clinical targets (30):** every Crohn's disease trial on ClinicalTrials.gov and Amass (833 trials); drug targets from Amass DrugCore; trial outcomes checked against the published results (Amass BiomedCore, PubMed ID per call). Broad, supportive and probe drugs are ignored.
- **Effector genes (31):** the curated effector genes at IBD GWAS loci from the atlas paper (Krzak et al., Nat Genet 2026).
- **Removed:** targets that failed on efficacy (22; safety failures stay) and genes not expressed in fibroblasts, macrophages or monocytes.

## 2. Rank them by effect size in the atlas

- Differential expression is inflamed vs healthy within one cell type, with the donor as the unit. A gene counts only if significant in both cohorts with the same sign.
- The 61 are ranked together by replicated fold change in the focus cell types. The literature gets a gene in; the atlas decides its rank.

## 3. Nominate new genes from the atlas (39 genes)

- Take the genes differentially expressed in macrophages in both cohorts (182) and run pathway enrichment (GO, KEGG, Reactome, Hallmark) on them.
- **Filtered out:** already in step 1 (4), not in the atlas gene table (6), non-coding, immunoglobulin and HLA genes (15), failed in trials (3), not expressed in the three cell types (24), housekeeping (6), essential (4). 120 remain.

## 4. Rank them with Geneformer

- For each of the 120 we simulate the intervention in inflamed cells (knockout if the gene is up in disease, overexpression if down) and score how far Geneformer moves the cells towards healthy, against random-gene controls. The top 39 are taken with no manual picks.
- **Limit:** the model separates inflamed from healthy donors but adds little beyond differential expression, so it ranks atlas genes and never overrides clinical or genetic evidence.

## Example: JAK2

- Crohn's disease GWAS locus; target of the JAK inhibitor class (upadacitinib is approved in Crohn's disease); up in inflamed fibroblasts and macrophages in both cohorts, with downstream STAT1 rising 2.5 to 3.7-fold; and the interferon-gamma / JAK–STAT1 programme is what Geneformer ranks highest in step 4.
