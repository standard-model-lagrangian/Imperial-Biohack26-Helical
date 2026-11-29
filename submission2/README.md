# Submission 2: instructions

Deadline: Sunday 29 Nov, 12:00. One submission left.

## Why change

Submission 1 scored 45.63: 36 hits, functional 5/7, rationale 7/25 (model use 0, example target 0, ranking logic 1). Organisers on Discord: too many Open Targets priors; the method must add something on top. So: no Open Targets in the open slots, and a foundation model must do real work.

## Draft list

[draft_top100.csv](draft_top100.csv), annotated in [draft_top100_annotated.tsv](draft_top100_annotated.tsv). Three blocks:

| Ranks | Block | Genes | Source |
|---|---|---|---|
| 1–58 | Clinical and effector | 58 | `leif` top 61 minus NCBP1, NCBP2, CD52 |
| 59–64 | Atlas fill | 6 | NFKBIA, PTPN2, IRF1, NFKB1, CIITA, FCGR2A |
| 65–100 | GO + models | 36 | Szonja's GO genes, ordered by the four-model knockout score |

It shares 53 genes with submission 1 (the `leif` list shares 58). Expect fewer hits from the last block: 2 of its 36 are in submission 1.

## How the GO + models block was built

Table: [go_genes_model_ranked.tsv](go_genes_model_ranked.tsv), column `status`.

1. Start: the 52 up-regulated genes behind Szonja's kept pathways (`szonja@2ca2dad`, `go_pipeline/`). Only these have model scores.
2. Remove: already in the first 61 (4), failed in trials (PDE4B, CD80), housekeeping (VAMP5, LAP3, NAMPT), essential (IFITM3, MT2A, FCGR1A, IFITM2), not in fibroblasts, macrophages or monocytes (STAT4, LGALS3, FBP1). 36 remain.
3. Order by `best_z_ens` from `frederick@2e68bdb`, `results/isp_probe_check/ensemble_candidate_ranking.tsv`. More negative means the knockout moves cells further towards healthy.

Thirty of the 36 move towards healthy; 21 in at least two models.

## Changes to the first 61

Table: [first58_scores.tsv](first58_scores.tsv).

**Removed (3):**
- NCBP1, NCBP2: nominal binding partners of obefazimod; the essential RNA cap-binding complex, not disease biology.
- CD52: alemtuzumab, a lymphocyte-depleting antibody.

**Reordered.** Before: strict tiers (approved, other clinical, effector genes), effector genes by Open Targets score. Now:

1. Approved Crohn's disease targets first, order unchanged (6).
2. Everything else by one score, no Open Targets overall score:
   `clinical + genetics + 0.15 × DE support`
   - clinical: 0.7 active phase 2–3 or secondary target of an approved drug; 0.4 outcome unknown; 0.2 phase 1.
   - genetics: Crohn's disease GWAS credible-set score, at least 0.6 for a curated effector gene.
   - DE support: how many of three analyses replicate the gene in a focus cell type (paper per-cell, pseudobulk, our per-cell).
   - Ties: share of expression in focus cells.

**Effect:** NOD2, STAT3, IL10, LRRK2, SMAD3 move up to ranks 12–19. Thin clinical targets (IL6, CXCL10, IL11RA, IL18, RARA, CSF2RA, LANCL2, CX3CL1, TNFSF14, PPARG) move to 49–58. None of those ten is in submission 1.

**Check against submission 1:** on the 45 shared genes, rank correlation is 0.62 (0.71 before). Not an improvement by that measure; the main gain is the demotion of the ten above, which it cannot see.

**Left in, weak:** CSF2RA and IL11RA (drugs activate the receptor, trials disappointing), CXCL10 (eldelumab did not clearly work), and TMEM258, SDF2L1, SHARPIN, PDLIM5, DOK2, SLAMF8 (curated effector genes, hard to call targets).

## To do before submitting

1. **Check the new order of ranks 1–58** against your own view; IL10RA (33), MST1 (40), CARD9 (41) and PLCG2 (46) sit much lower than in submission 1.
2. **Decide on the brakes.** CD274, PDCD1LG2, CR1 and IL4I1 dampen inflammation; they only make sense as targets to activate. Left in, flagged.
3. **Decide on the fill.** The 6 fill genes come from the Open Targets + atlas set. Alternatives without Open Targets: score more GO genes on the Helical platform, or take picks from Frederick's set D.
4. **Optional:** move C5AR1, CD40 and MMP12 up within their block. They are the most drug-like and the models rank them last.
5. **Rewrite the rationale**, below.

## Rationale: what to say

- **Ranking logic:** approved targets, then one score of clinical stage, genetics and replicated DE, then atlas-derived genes: replicated DE within a cell type, pathway enrichment, exclusion filters, foundation-model order.
- **What we add beyond Open Targets:** the cell-type scope filter (−13,986 genes), failed-trial exclusions (−22), and 36 genes nominated from the atlas alone.
- **Model use:** four models, simulated knockout of each candidate in inflamed cells, scored by shift towards healthy against random-gene controls. State the limits: the models separate inflamed from healthy donors (AUROC 0.76–0.85) but add little beyond DE (0.50–0.57), so they order the atlas block and nothing else. The Helical platform run confirmed it.
- **Example target: JAK1**, not TL1A. Approved drug class, and the interferon-gamma / JAK–STAT1 programme is what the models rank highest (GBP1, GBP5, TAP1, STAT1, CXCL9).
- **Genes avoided:** housekeeping, essential, failed in trials, outside the three cell types.

## DE definition

Inflamed vs healthy within one cell type, significant in both cohorts with the same sign. Three analyses agree on direction for every shared gene: the paper's per-cell model, donor-level pseudobulk, and a per-cell run with donor-clustered errors (`leif`, not committed; 376 fibroblast and 41–1,008 macrophage genes replicate).
