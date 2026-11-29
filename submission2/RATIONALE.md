# Biological rationale

We ask which genes a pharma team would bet on in Crohn's disease, in fibroblasts, macrophages and monocytes.

## 1. Curate evidence from the literature

- Clinical trials and drug targets (ClinicalTrials.gov, exhaustive search with Amass), curated GWAS effector genes from the atlas paper (Krzak et al., Nat Genet 2026), and experimental evidence.

## 2. Remove genes we should not pick

- Targets that failed on efficacy in IBD trials (IL-17A, IFN-γ, SMAD7 and others), targets of supportive drugs, and housekeeping, essential and non-coding genes.

## 3. Confirm in the atlas

- Inflamed vs healthy within one cell type, donor as the unit, two independent analyses. A gene is confirmed only if it replicates in both cohorts. 84 of our 100 are expressed in the focus cells.

## 4. Rank with one score

- Clinical, genetic, experimental and atlas evidence are combined so that independent lines add up. Approved mechanisms rank first, then causal genetics, then atlas-confirmed genes.

## 5. Test with foundation models

- Simulated knockouts with Geneformer, scGPT, TranscriptFormer and STATE, against random-gene controls. A Geneformer disease axis separates targets of effective IBD drugs from failed ones (AUROC 0.85) where differential expression does not (0.31). Single knockouts move cells too little to rank genes, so the models check the list and do not set it.

## Example: JAK1 (rank 12)

- A JAK1 inhibitor is approved in Crohn's disease. JAK1 itself does not change with inflammation, so differential expression would miss it, but its readout STAT1 rises about 3-fold in fibroblasts and macrophages, and in Geneformer a JAK1 knockout moves inflamed cells towards healthy.
