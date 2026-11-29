# Submission rationale — first draft

Draft for the [`E_surgical7`](../backfill/submission2_candidates/E_surgical7_top100.csv) list. It merges Leif's `RATIONALE.docx` (curation sources, filters, JAK2 example) with the pipeline on `frederick`. The text between the rules is for the form (about 410 words, roughly half a page). Notes for editors follow it.

---

**Biological rationale**

We rank Crohn's disease targets in fibroblasts, macrophages and monocytes with a staged pipeline. Each stage is a script with fixed rules and checksummed outputs, so it reruns on a new atlas or disease.

1. **Curate.** We take every Crohn's trial on ClinicalTrials.gov and Amass (833, outcomes checked against publications), the 45 GWAS effector genes from the atlas paper (Krzak et al., 2026), and Open Targets genetic and animal-model evidence.
2. **Filter by rule.** We remove efficacy failures (IL-17A, IFN-γ, IL-13, SMAD7), NSAID targets, and HLA, non-coding, housekeeping, DepMap-essential and focus-cell-absent genes.
3. **Score.** Clinical, genetic, experimental and atlas evidence are scored 0–1 and combined by noisy-OR, so independent support adds up; Open Targets is a second view.
4. **Read the atlas by donor.** We compare inflamed with healthy tissue within each cell type, with the donor as the unit and the two cohorts fitted separately (limma-voom, PyDESeq2 cross-check). 132 of 134 replicated pairs match the published statistics. The atlas confirms entries and nominates under-scored targets that have trial or genetic support: CDH11 (fibroblasts), RIPK2, CCR1, CARD8, IL18, TNFSF14 and NLRP3.

The 100 include 13 approved mechanisms, 7 late-stage targets and 42 GWAS effector genes; 87 are expressed in the focus cells and 29 are confirmed by both DE methods.

**Model use.** We ran one in-silico perturbation test on the Helical platform (Geneformer, scGPT) and, for four models, on HPC (adding TranscriptFormer and STATE SE). Each candidate is knocked out if up in disease or overexpressed if down, and scored against null genes, approved and failed controls and a DE-residual test. The embeddings separate inflamed from healthy donors (AUROC 0.76–0.85). A post-hoc check found that Geneformer separates 6 approved from 8 failed mechanisms better than DE (AUROC 0.85 vs 0.31). The pre-registered four-model test did not (0.61), and single-gene shifts largely track DE. We also used the models prospectively, scoring 135 atlas-nominated genes on HPC and 49 on the Helical platform before selection. Net of DE, candidates scored at null (AUROC 0.50–0.57), none passed the pre-set Helical criteria, and the top hits were interferon effectors already excluded on biology. So no gene was selected on model score; the models check targets chosen on other evidence.

**Example: JAK2 (rank 7).** JAK2 is an IBD GWAS effector gene and a secondary target of approved JAK inhibitors (upadacitinib). It is up in inflamed CD163-hi and ITGA4+ macrophages (Replication log2FC +0.38 and +0.46). Downstream, STAT1 rises 2.1–3.4-fold in all macrophage subsets in both cohorts. Geneformer moves JAK2-knockout cells towards healthy.

---

## Notes for editors

- **Removed from Leif's draft because it no longer matches the list:**
  - "No Open Targets score is used in the ranking": the score blends Open Targets in (step 3).
  - "the 61 are ranked by replicated fold change": the order is the noisy-OR score.
  - "the top 39 are taken from a Geneformer ranking": we ran Geneformer on Leif's 119 atlas genes (`backfill/leif_tier2_gf/`) and kept it as validation, not selection.
- **Cut to reach half a page.** Reinstate these if space allows:
  - the QC clause: doublet and quality filtering kept 91% of 69k focus cells;
  - age and sex adjustment and the chip-lot sensitivity;
  - the failed pre-registered footprint test (PROGENy, CollecTRI, CytoSig), which was kept out of the ranking;
  - the safety paragraph: every target is annotated with Pharos, Open Targets tractability and probes, gnomAD constraint, DepMap and healthy-epithelium expression, and none is common-essential;
  - the full JAK inhibitor list (tofacitinib and filgotinib in UC).
- **JAK2 numbers are our Stage 05 values**, not Leif's PyDESeq2 values. The primary fit finds JAK2 in Replication only. CD163-hi Discovery reaches significance in the released-cell fit (+0.32, q 0.045). Fibroblasts are not significant. STAT1 is log2FC 1.08–1.75 in the primary fit. The Geneformer JAK2 shift is modest (mean z −0.86; −0.46 after removing DE). Upadacitinib is JAK1-selective, which is why JAK2 is called a secondary target.
- **Unverified here:** the 833 trials figure and the trial-outcome checks come from Leif's draft and were not rechecked.
- **If submission 2 (1 swap) is uploaded instead of E_surgical7,** change the step 4 nomination sentence to CDH11 only and use 13 approved, 7 late-stage, 42 effector genes, 84 expressed and 26 confirmed by both methods (computed from `gene_scores.tsv.gz`).
- **Sources:** `backfill/RESULTS.md` §§6, 7, 9, 12 and 13; `results/DE_REVIEW.md`; `submission1/README.md`; `backfill/isp_diagnostics/forensic_*.tsv`.
