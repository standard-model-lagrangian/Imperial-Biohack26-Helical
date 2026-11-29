# Submission 2: instructions

Deadline: Sunday 29 Nov, 12:00. One submission left.

## Why change

Submission 1 scored 45.63: 36 hits, functional 5/7, rationale 7/25 (model use 0, example target 0, ranking logic 1). Organisers on Discord: too many Open Targets priors; the method must add something on top. So: no Open Targets in the open slots, and a foundation model must do real work.

## Draft list

[draft_top100.csv](draft_top100.csv), tiers in [draft_top100_annotated.tsv](draft_top100_annotated.tsv). **Membership is set. Tier 2 is already in model order; tier 1 still needs ordering.**

| Tier | Genes | Source |
|---|---|---|
| 1 | 61 | `leif` top 61, unchanged: 6 approved, 24 clinical, 31 effector genes. NCBP1, NCBP2 and CD52 stay in. |
| 2 | 36 | Szonja's GO genes after exclusions |
| 2 | 3 | Fill to reach 100: NFKBIA, PTPN2, IRF1 |

Tier 1 always ranks above tier 2.

## How tier 2 was built

Table: [go_genes_model_ranked.tsv](go_genes_model_ranked.tsv), column `status`.

1. Start: the 52 up-regulated genes behind Szonja's kept pathways (`szonja@2ca2dad`, `go_pipeline/`).
2. Remove: already in tier 1 (4), failed in trials (PDE4B, CD80), housekeeping (VAMP5, LAP3, NAMPT), essential (IFITM3, MT2A, FCGR1A, IFITM2), not in fibroblasts, macrophages or monocytes (STAT4, LGALS3, FBP1). 36 remain.
3. Three slots short of 100. The fill genes are Crohn's disease GWAS genes with replicated DE; swap in three more GO genes if you have better ones.

## Frederick: how to order

Tier 1 always ranks above tier 2. The two tiers are ordered differently.

**Tier 1 (ranks 1–61): by DE effect size.** Use your donor-level DE (inflamed vs healthy, within one cell type, both cohorts).

1. Effect per gene: the largest absolute log2 fold change among focus cell types where the gene replicates in both cohorts with the same sign; mean of the two cohorts.
2. Sort the 61 by effect, largest first.
3. No replicated effect: bottom of the tier, in the current order.

Check after sorting: TNF, IL12B and IL23A have little or no DE in these cells and will fall to the bottom of tier 1. If that looks wrong, pin the 6 approved targets on top and sort the other 55.

**Tier 2 (ranks 62–100): by the foundation models.**

1. Score: `best_z_ens`, your four-model knockout ensemble (`frederick@2e68bdb`, `results/isp_probe_check/ensemble_candidate_ranking.tsv`). More negative means the knockout moves inflamed cells further towards healthy.
2. Sort most negative first. The 36 GO genes in the draft are already in this order (GBP1 first, MMP12 last).
3. The 3 fill genes (NFKBIA, PTPN2, IRF1) have no model score. Score them, or replace them with three scored genes; unscored genes go last.

## Still open

- **Brakes in tier 2:** CD274, PDCD1LG2, CR1 and IL4I1 dampen inflammation; they only make sense as targets to activate. Left in, flagged.
- **Rationale:** to write, below.

## Rationale: what to say

- **Ranking logic:** two tiers. Clinical and effector genes first, atlas-derived GO genes second; the first tier is ordered by replicated DE effect size in the focus cell types, the second by the foundation-model knockout score.
- **What we add beyond Open Targets:** the cell-type scope filter (−13,986 genes), failed-trial exclusions (−22), and 36 genes nominated from the atlas alone.
- **Model use:** four models, simulated knockout of each candidate in inflamed cells, scored by shift towards healthy against random-gene controls. State the limits: the models separate inflamed from healthy donors (AUROC 0.76–0.85) but add little beyond DE (0.50–0.57), so they order the atlas tier and nothing else. The Helical platform run confirmed it.
- **Example target: JAK1**, not TL1A. Approved drug class, and the interferon-gamma / JAK–STAT1 programme is what the models rank highest (GBP1, GBP5, TAP1, STAT1, CXCL9).
- **Genes avoided:** housekeeping, essential, failed in trials, outside the three cell types.

## DE definition

Inflamed vs healthy within one cell type, significant in both cohorts with the same sign. Three analyses agree on direction for every shared gene: the paper's per-cell model, donor-level pseudobulk, and a per-cell run with donor-clustered errors (`leif`, not committed; 376 fibroblast and 41–1,008 macrophage genes replicate).
