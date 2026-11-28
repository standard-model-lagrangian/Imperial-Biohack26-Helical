# Claude DE review 1: IBD single-cell QC + ClawBio analysis

**Reviewed:** commit `5407b68` on branch `frederick`, covering `pipeline/`, `hpc/run_qc_pipeline.pbs`, every stage under `results/`, and `results/QC_ANALYSIS_REPORT.md`.
**Checked against:** the local raw h5ad, the Methods of Krzak et al. 2026, and the Helical participant brief.
**Reviewer:** Claude Code, 2026-11-28, worktree `.claude/worktrees/ibd-sc-review` (branch `claude/ibd-sc-review`).
**Re-check scripts:** `reviews/scripts/`. Run them as `python3 <script> data/IBDverse_TI_atlas_300k_cells.h5ad [results]`.

## Bottom line

The QC is mostly sound and the provenance holds up, but the analysis has real gaps, and nothing has been done on the deliverable yet. The brief asks for a top-100 ranked target CSV and a half-page rationale by Sunday 12:00. So far no genes have been ranked, no Helical model has run, and there is no DE baseline for the leaderboard to compare against. The time so far has gone into re-doing QC.

## What holds up

- **Provenance:** `shasum -a 256 -c results/checksums.sha256` passes for all 50 files and `verify_trace.py --skip-large` passes. Every manifest's `script_sha256` matches the committed `pipeline/*.py`.
- **Cell counts:** the attrition numbers reproduce from the raw data. 63,262 focus cells remain after `min_genes 200` + MT ≤ 20%, matching `qc_attrition_table.csv`.
- **Sex check:** clean. All 343 donors match, and the two sexes are separated by more than two log10 units.
- **Lot confounding:** reagent lots really are associated with `condition`. The chi-square test's assumptions are violated (81–85% of expected cells < 5 for chip, bead and GEM lots). Permutation tests still confirm the association: p ≤ 0.001 for every lot field, `age_binned_10` and `atlas`.

## Main gaps

1. **The "Monocytes S100A8/9+" and "SOD2+" cells look like neutrophils.** They detect FCGR3B and CXCR2 but almost no CSF1R, CD68 or HLA-DR. "Macrophages CCL3/4+ CXCL9/10+" look monocyte-like.
2. **The stage 03 DE can't be used to rank targets.** It is a cell-level Wilcoxon test with no donor term, and the cell-level sex mix is skewed by condition. The top hits include XIST, MT- genes and ambient RNA, a few donors dominate some labels, and the tracked tables list up-regulated genes only.
3. **"Unprocessed and unaudited" is wrong.** The authors had already QC'd the atlas, so the second pass repeats work.
4. **The extra filters remove cells unevenly across conditions.**
5. **The recommended full-tissue QC flag is inconsistent.** `qc_pass_lineage_aware` drops about 27% of monocyte cells.
6. **Standard analyses are missing:** differential abundance, donor-level pseudobulk DE, batch integration, an age covariate and a Discovery → Replication check.

Details and evidence for each gap follow.

## 1. The "Monocyte" labels look like neutrophils

Fraction of cells with ≥1 UMI:

| marker | S100A8/9+ | SOD2+ | CD163-hi mac | ITGA4+ mac |
|---|---|---|---|---|
| FCGR3B (CD16b, neutrophil-specific) | 0.77 | 0.61 | 0.01 | 0.01 |
| CXCR2 | 0.53 | 0.28 | 0.02 | 0.07 |
| CSF3R | 0.84 | 0.75 | 0.57 | 0.71 |
| PROK2 / CMTM2 | 0.41 / 0.32 | 0.26 / 0.21 | ~0 | ~0 |
| CSF1R | 0.00 | 0.00 | 0.91 | 0.72 |
| CD68 | 0.01 | 0.01 | 0.76 | 0.71 |
| HLA-DRA | 0.05 | 0.09 | 0.96 | 0.97 |
| LYZ | 0.11 | 0.08 | 0.87 | 0.95 |
| FCN1 / VCAN | 0.05 / 0.00 | 0.02 / 0.00 | ~0 | 0.47 / 0.40 |

- **Library profile:** these cells have a median of ~0.4–0.9% MT counts, 0.1–0.2% ribosomal counts and ~400 genes per cell. That is the typical neutrophil profile in 10x 3′ data.
- **DE genes:** their "inflamed" genes are neutrophil genes too (G0S2, HCAR3, NAMPT, MME, CSF3R).
- **Likely cause:** the paper says it found no distinct neutrophil cluster, so these cells probably carry a label inherited from that annotation.
- **The CCL3/4+ label:** "Macrophages CCL3/4+ CXCL9/10+" looks monocyte-like (FCN1 0.60, VCAN 0.68, S100A8 0.76, C1QA 0.11).

This changes how any target from these labels should be described, and the brief's focus is fibroblasts and macrophages.

## 2. Why the stage 03 DE can't be used to rank targets

- **No donor term:** it is a cell-level Wilcoxon test, so cells from the same donor count as independent samples (pseudoreplication). The report itself says not to rely on this, then lists the results as findings.
- **The cell-level sex mix is skewed by condition, even though donor-level sex is balanced.** Female fraction of cells:

  | label | Healthy | CD_uninflamed | CD_inflamed |
  |---|---|---|---|
  | Monocytes SOD2+ | 0.19 | 0.96 | 0.88 |
  | Macrophages CCL3/4+ CXCL9/10+ | 0.26 | 0.95 | 0.85 |
  | Monocytes S100A8/9+ | 0.45 | 0.96 | 0.77 |
  | Macrophages ITGA4+ | 0.45 | 0.78 | 0.64 |

  This is why XIST is a top "DE gene" in four contrasts.
- **A few donors dominate some labels.** In SOD2+ the top donor holds 45% of cells; in CCL3/4+ macrophages, 33%. Only 4 (SOD2+), 9 (S100A8/9+) and 6 (CCL3/4+) healthy donors have ≥10 cells, so most pseudobulk contrasts for these labels are underpowered.
- **Technical genes rank high.** MT- genes are top hits in 7 contrasts, along with MALAT1, NEAT1, H3F3B, ACTB, GAPDH and RPS genes. DEFA5 shows up in CD163-lo macrophages, which looks like ambient RNA from Paneth cells.
- **Composition drives the dataset-level contrasts:** S100A8/9+ has 561 healthy cells against 10,436 CD_inflamed cells.
- **No covariates:** the test is not adjusted for sex, age, MT% or complexity (the paper's covariates), and the Discovery/Replication split is unused. The paper used a MAST mixed model with a donor random effect plus pseudobulk DESeq2.
- **Up-regulated genes only:** the tracked top tables have 0 of 2,100 rows with a negative logFC. Down-regulated genes exist only in the `*_full.csv` files on CX3, and the report's gene lists give no direction.

## 3. The atlas was already QC'd

The paper's Methods already cover:
- CellBender ambient-RNA removal
- Scrublet (100k simulated multiplets, threshold_li)
- an XIST/chrY sex check
- removal of cells with < 100 genes or > 50% MT
- isolation-forest outlier removal
- removal of cells with CellTypist confidence < 0.5

The brief also calls the atlas "pre-loaded and quality controlled".

- **Second Scrublet pass:** it flagged 0.31% of cells, and 87 donors had zero doublets, even though it was set to an expected rate of 6%.
- **Wrong cell mix:** it ran on a subsample in which non-focus cell types were capped, so its simulated doublets don't match the real composition.

## 4. The extra filters remove cells unevenly across conditions

| filter | label | Healthy | CD_uninflamed | CD_inflamed |
|---|---|---|---|---|
| `<200 genes` | Monocytes SOD2+ | 0.6% | 14.9% | 13.6% |
| `<200 genes` | Monocytes S100A8/9+ | 0.2% | 7.7% | 7.3% |
| `MT > 20%` | Macrophages CD163-hi | 13.4% | 10.1% | 9.0% |

The paper did not use a 20% MT cut. It included MT% as a DE covariate instead.

## 5. Inconsistent QC flag in the 300k annotated h5ad

- **What it drops:** `qc_pass_lineage_aware`, which the report recommends for full-tissue work, includes `total_counts ≥ 500`. That rule drops 26.9% of S100A8/9+, 26.5% of SOD2+ and 7.9% of CD163-lo cells.
- **Contradiction:** this undercuts the report's claim that it avoided the "critical pitfall" of filtering out low-RNA monocytes.
- **Unused flag:** `flag_mad_outlier_lineage` is computed but never used.

## 6. Analyses that are missing

- **Differential abundance:** per-donor cell-type proportions by condition. The paper ran this with limma-voom/dream, and the shift in cell-type proportions is the strongest signal in this data.
- **Pseudobulk DE:** donor-level, with covariates (sex, age, plus cohort or lot), fitted on Discovery and checked in Replication.
- **Integration and annotation:** no batch integration before Leiden and UMAP. The 22 clusters are not annotated or cross-tabulated against `label`.
- **Age:** CD donors are much younger (146/232 healthy donors are aged ≥ 50 vs 15/64 CD_inflamed). The report stresses lot adjustment instead, but fitting 33–41-level lot fixed effects with 343 donors uses many degrees of freedom and can absorb the condition effect.

## 7. Minor issues

- **ClawBio `sample-qc-triage` inputs are mostly placeholders:** `mapped_pct` is 100, `duplicate_pct` is 0, contamination is the doublet rate, and `total_reads` is the subsample's UMI count. Its pass/flag calls therefore carry little information.
  - Epithelial fraction explains most of the 9 flagged donors (donor MT vs epithelial fraction ρ = 0.69).
  - It doesn't explain two of them: `IBDverse-1-9A7D25A773FFF1` (23% epithelial) and `IBDverse-1-F211C1C8D550EC` (28%).
  - The report also drops the `IBDverse-1-` prefix from donor IDs.
- **ClawBio metadata doesn't match the run.** Its `environment.yml` (py3.11, scanpy 1.10.2) is a static template; the run actually used py3.12.3 and scanpy 1.12.6. Its `result.json` `input_checksum` (`d81c6da2…`) is not the input h5ad's SHA-256 (`37147767…`).
- **No git commit recorded:** `workspace_git` is empty in every manifest because the CX3 project dir is not a git checkout. The code version is recorded only through script SHAs.
- **Ribosomal regex:** `^RP[SL]` also matches the RPS6KA*/RPS6KB* kinases. This only affects reporting.
- **Files only on CX3:** the clean h5ad files exist only there, so nothing downstream can run locally without re-creating them.

## Suggested next steps for the target ranking

1. Start from the authors' QC'd cells. At most, keep MT% and complexity as covariates rather than filtering on them again.
2. Decide how to treat the neutrophil-like "Monocyte" labels: exclude them, or analyse them as neutrophils. State the choice in the rationale.
3. **Baseline:**
   - pseudobulk per donor × label (≥ 10 cells)
   - DESeq2/edgeR or limma-voom with `~ sex + age + condition`
   - fit on Discovery, check direction in Replication
   - keep both up- and down-regulated genes
4. Run differential abundance per donor.
5. Exclude genes that should not be targets:
   - MT-, RPS/RPL
   - XIST and Y-linked genes
   - MALAT1/NEAT1
   - histone and housekeeping genes
   - immunoglobulin genes
   - ambient epithelial genes (DEFA5/6, REG*, OLFM4…)
6. Then add Helical embeddings or in-silico perturbation, plus prior evidence (GWAS/effector genes, druggability), to rank the top 100.

## Notes on agents in this folder

- **Shared checkout:** the main checkout (`frederick`) is shared with an idle Claude session ("Helical connector installation") and the Antigravity IDE, which has the repo's `.git` open.
- **This review's location:** it lives in its own worktree, `.claude/worktrees/ibd-sc-review` on branch `claude/ibd-sc-review`, excluded through `.git/info/exclude`.
- **Changes:** nothing in `pipeline/` or `results/` was changed.
