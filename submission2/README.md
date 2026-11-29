# Submission 2: instructions

Deadline: Sunday 29 Nov, 12:00. One submission left.

## Why change

Submission 1 scored 45.63: 36 hits, functional 5/7, rationale 7/25 (model use 0, example target 0, ranking logic 1). Organisers on Discord: too many Open Targets priors; the method must add something on top. So: no Open Targets in the open slots, and the foundation models must do real work.

## The list

| Ranks | Tier | Genes | Members | Order |
|---|---|---|---|---|
| 1–61 | 1 | 61 | [tier1_61_genes.csv](tier1_61_genes.csv), fixed | DE effect size |
| 62–100 | 2 | 39 | top 39 of [tier2_pool_to_score.tsv](tier2_pool_to_score.tsv) | foundation models |

Tier 1 always ranks above tier 2.

## Tier 1: keep all 61, interleave, rank by effect size

- **Members:** the `leif` top 61 (6 approved, 24 clinical, 31 effector genes). None removed; NCBP1, NCBP2 and CD52 stay.
- **Interleave:** drop the old sub-tiers (approved, then clinical, then effector). One ranking across all 61.
- **Effect size:** from your donor-level DE (inflamed vs healthy, within one cell type). Per gene, the largest absolute log2 fold change among focus cell types where it replicates in both cohorts with the same sign; mean of the two cohorts.
- **No replicated effect:** bottom of tier 1, in the current order.

Check after sorting: TNF, IL12B and IL23A barely change in these cells and will drop to the bottom of tier 1.

## Tier 2: Szonja's genes, ranked by the models, top 39

**Pool.** All 182 DE genes from Szonja's pipeline (`szonja@2ca2dad`, `go_pipeline/output/de_genes.csv`), not only the 52 behind the kept pathways. Status of each gene: [szonja_genes_eligibility.tsv](szonja_genes_eligibility.tsv).

| Step | Genes |
|---|---|
| Szonja's DE genes | 182 |
| Already in tier 1 | −4 |
| Not in the atlas gene table | −6 |
| Non-target class (non-coding, immunoglobulin, HLA and similar) | −15 |
| Failed in trials | −3 |
| Not expressed in fibroblasts, macrophages or monocytes | −24 |
| Housekeeping | −6 |
| Essential | −4 |
| **Eligible** | **120** |

**To do:**

1. **Essential check.** 47 of the 120 were never checked against your DepMap flag (`essential_checked` = False). Check them and remove any that fail.
2. **Score all 120 with the models.** Only 36 have a score (`model_score` = `best_z_ens` from `frederick@2e68bdb`). Run the same four-model ensemble on the other 84.
3. **Direction.** 75 are up in disease: knock out. 45 are down: overexpress, as in your OE blocks. In both cases the score is the shift of inflamed cells towards healthy.
4. **Rank by model score and take the top 39.** No manual picks, no Open Targets.

If there is no time to score the 84: the 36 scored genes are the fallback, three short of 39.

## Rationale: what to say

- **Ranking logic:** two tiers. Clinical and effector genes first, ordered by replicated DE effect size in the focus cell types. Atlas-derived genes second, ordered by foundation-model perturbation score.
- **What we add beyond Open Targets:** the cell-type scope filter (−13,986 genes), failed-trial exclusions (−22), DE effect size as the ranking key, and 39 genes nominated from the atlas and ranked by the models.
- **Model use:** four models; simulated knockout or overexpression of each candidate in inflamed cells; score is the shift towards healthy against random-gene controls. State the limits: the models separate inflamed from healthy donors (AUROC 0.76–0.85) but add little beyond DE (0.50–0.57).
- **Example target: JAK1**, not TL1A. Approved drug class, and the interferon-gamma / JAK–STAT1 programme is what the models rank highest (GBP1, GBP5, TAP1, STAT1, CXCL9).
- **Genes avoided:** housekeeping, essential, failed in trials, outside the three cell types.

## DE definition

Inflamed vs healthy within one cell type, significant in both cohorts with the same sign. Three analyses agree on direction for every shared gene: the paper's per-cell model, donor-level pseudobulk, and a per-cell run with donor-clustered errors (`leif`, not committed).
