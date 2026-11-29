# Biological rationale

We ask which genes a pharma team would bet on in Crohn's disease, in fibroblasts, macrophages and monocytes. Public evidence nominates; the atlas confirms; foundation models test the result.

## 1. Curate the evidence from the literature

- **Clinical:** every Crohn's disease and ulcerative colitis trial on ClinicalTrials.gov and Amass; drug targets from Amass DrugCore; outcomes checked against the published results (Amass BiomedCore, PubMed ID per call).
- **Genetic:** the 45 curated effector genes at IBD GWAS loci from the atlas paper (Krzak et al., Nat Genet 2026), fine-mapped Crohn's disease credible sets, rare variants.
- **Experimental:** animal-model and literature evidence.

## 2. Remove genes we should not pick

- Targets whose IBD trials failed on efficacy: IL-17A, IFN-γ, IL-13, SMAD7, ICAM1, MMP9, CXCL10, OSMR, PDE4 and others. Safety failures stay.
- COX enzymes (NSAIDs flare IBD), HLA genes, targets of supportive or off-mechanism drugs.
- Housekeeping, essential, ribosomal, mitochondrial, stress-response and non-coding genes.

## 3. Confirm in the atlas

- Inflamed vs healthy within one cell type (fibroblasts and three macrophage subtypes), donor as the unit, in two independent analyses (limma-voom and DESeq2). A gene is atlas-confirmed only if it replicates in both cohorts with the same direction.
- 84 of our 100 are expressed in the focus cells. Atlas confirmation decides which genetically supported genes enter the lower ranks, for example FCGR2A, IRF1 and SKAP2 in macrophages and CDH11 in fibroblasts.

## 4. Rank with one score

- Clinical, genetic, experimental and atlas evidence are scored separately and combined so that independent lines add up (noisy-OR). The Open Targets association is used only as a second view, so strong monogenic genes are not missed. Approved mechanisms come out on top, then causal genetics, then atlas-confirmed genes.

## 5. Test the ranking with foundation models

- We ran simulated knockouts of our candidates in inflamed cells with Geneformer, scGPT, TranscriptFormer and STATE, on our cluster and on the Helical platform, against random-gene controls and with pass rules fixed in advance.
- **What worked:** a disease axis learned on Geneformer embeddings separates inflamed from healthy donors (AUROC 0.79–0.80) and separates targets of effective IBD drugs from failed ones (0.85, 6 vs 8 genes), where differential expression does not (0.31).
- **What did not:** single knockouts move cells less than 2% of the way to healthy and the models disagree on genes. So the models check our exclusions; they do not set the ranks.

## Example: JAK1 (rank 12)

- Upadacitinib, a JAK1 inhibitor, is approved in Crohn's disease. JAK1 is expressed in monocytes and macrophages (370 counts per million) but does not change with inflammation, so differential expression alone would miss it. Its pathway does change: STAT1 rises 2.5 to 3.7-fold in fibroblasts and every macrophage subtype. In Geneformer, knocking out JAK1 moves inflamed CD163-hi macrophages and fibroblasts towards healthy. Clinical evidence, the atlas and the model point at the same pathway.
