# Public record first

Branch `public-record-first`. Rank Crohn's targets from published genetic, clinical and experimental evidence. The atlas cross-checks and scopes; it does not nominate.

Run: `pipeline/run.sh` (all steps) or `pipeline/run.sh 13 14`. Inputs and versions: `sources/sources.tsv`.

## Steps

| # | File | Does | Output |
|---|---|---|---|
| 01 | `01_open_targets.py` | Open Targets associations for IBD, CD, UC | 12,057 genes |
| 02 | `02_negatives.py` | Non-targets: pseudogenes, non-coding, Ig/TCR segments, ribosomal, histone, mitochondrial | 26,473 hard; 3,435 soft flags |
| 03 | `03_genetics_mouse.py` | GWAS and rare-variant scores by source; MGI gut-inflammation mutants | 889 GWAS (CD), 48 rare, 221 mouse |
| 04 | `04_ctgov_trials.py` | Every Crohn's drug trial, ClinicalTrials.gov | 833 trials |
| 05 | `05_amass_trials.py` | Trial drugs to mechanism targets, Amass | 569 drugs |
| 06 | `06_clinical_targets.py` | Drop broad drugs; verdict per target from trial outcomes | 122 targets |
| 07 | `07_paper_evidence.py` | Source paper's DE, replicated in both cohorts | 659 genes |
| 08 | `08_pseudobulk.py` | Sum counts per donor and cell type | 16,511 profiles |
| 09 | `09_de_inputs.py` | DE inputs: 5 cell groups, per cohort, 10 label permutations | 39 designs |
| 10 | `10_de_splits.py` | 10 random half-splits per group | 100 designs |
| 11 | `11_run_de.sh` | PyDESeq2 via ClawBio, `~ sex + age + cohort + condition` | 139 fits |
| 12 | `12_stability.py` | Share of splits where a gene holds in both halves | per-gene score |
| 13 | `13_compile.py` | One row per gene, one column per list, cell-type scope | 8,988 genes |
| 14 | `14_rank.py` | Filter, score, cut to 100 | `results/top100.csv` |

## Candidate lists (step 13)

| List | Genes | In scope |
|---|---|---|
| L1 Crohn's trials, specific drugs | 122 | 80 |
| L2 Open Targets top 500, CD | 496 | 368 |
| L3 GWAS, CD | 889 | 617 |
| L4 Rare variant | 48 | 32 |
| L5 Mouse mutants | 221 | 127 |
| L6 Effector genes (Krzak 2026) | 45 | 36 |
| L7 Paper DE, replicated | 659 | 649 |
| L8 Our DE, FDR 5% | 7,922 | 7,012 |
| L9 Specific to a focus cell type | 1,552 | 1,552 |

In scope: at least 3 CPM in fibroblasts, macrophages or monocytes, and at least a quarter of the level in the highest other lineage.

Prior only 591, atlas only 7,768, both 629. Open Targets top 500: 290 have atlas support.

## Clinical verdicts (step 06)

| Verdict | Targets |
|---|---|
| Approved in Crohn's (designed target) | 6: TNF, IL12B, IL23A, ITGA4, ITGB7, JAK1 |
| Approved drug, secondary target | 5 |
| Active phase 2-3 | 31 |
| Phase 2-3 done, outcome not recorded | 54 |
| Failed on efficacy (excluded) | 11: S1PR1/4/5, SMAD7, IL17A, PDE4A-D, IFNAR1/2 |
| Mixed | 1: CCR9 |
| Phase 1 only | 15 |

## DE robustness (steps 09-12)

| Group | Donors H / I | Up | Down | Replicated across cohorts | Stable in 80% of splits | Paper's replicated genes recovered |
|---|---|---|---|---|---|---|
| Fibroblast | 104 / 48 | 393 | 264 | 22% | 417 of 1,616 | 89 / 90 |
| Macrophage, pooled | 222 / 64 | 712 | 1,002 | 56% | 2,638 of 6,761 | n/a |
| Mac CD163-lo | 177 / 60 | 197 | 28 | 32% | 210 of 602 | 102 / 102 |
| Mac CD163-hi | 148 / 57 | 462 | 356 | 48% | 1,301 of 3,782 | 249 / 249 |
| Mac ITGA4+ | 93 / 60 | 200 | 216 | 37% | 401 of 1,863 | 208 / 223 |

Shuffled labels: median 0 significant genes (max 23) against 1,616 and 6,761 real. Direction agrees with the paper for every shared gene. Monocytes: too few healthy donors to test; they enter through specific expression (L9).

Fold changes differ in scale between the paper's per-cell model and pseudobulk, so "confirmed" means same direction in both: 697 genes.

## Cut to 100 (step 14)

Filter: not a hard negative; in scope; not failed on efficacy; at least one of clinical, genetic, experimental.

Score = C + G + E + 0.5 A, each 0 to 1. Designed targets of approved Crohn's drugs first; ties by Open Targets CD score.

| Term | Value |
|---|---|
| C clinical | approved 1.0; secondary or active 0.7; mixed 0.5; outcome unknown 0.4; phase 1 0.2 |
| G genetic | max of GWAS score, effector gene 1.0, rare variant 0.7 |
| E experimental | mouse mutation protects 1.0; other mouse phenotype 0.6; 0.5 x Open Targets animal score |
| A atlas | DE confirmed by both methods 1.0; any DE or specific expression 0.5 |

Pool 963. Top 100: clinical 24, genetic 70, experimental 68, atlas support 88. Effector genes in scope 36, in top 100: 34. Approved 6 of 6. Shared with Open Targets CD top 100: 38.

| Input removed | Top 100 kept |
|---|---|
| Clinical | 84 |
| Genetic | 54 |
| Experimental | 63 |
| Atlas | 91 |
| Cell-type scope | 86 |

The list rests on genetics and mouse evidence; the atlas moves 9 genes.

## Limits

- Hidden list unknown. Crohn's only and three cell types only are our choices; the scope filter drops IL23R, S1PR1, MADCAM1, PTPN22, FUT2.
- Trials that completed and missed their endpoint carry no stop reason; 54 targets have unknown outcome.
- Mouse direction is unreliable: knockout worsens colitis for TNF, yet anti-TNF is the standard drug. Flagged, not filtered.
- Some MGI entries look spurious (BTBD8, ATP5IF1, ZNF362, STX2). Unchecked.
- Weights are untuned. No pathway-diversity constraint. No foundation model.
- `approved_crohns_drugs.tsv` and 9 of 25 rows in `manual_drug_target_curation.tsv` are from memory, unverified.
- Steps 01-05 and 07-11 ran in a working folder, not from this layout; steps 06 and 12-14 were re-run here and give the same top 100.
- Publisher files, the atlas and raw Amass responses are not committed.

## Top 100

| # | Gene | Score | Evidence | Cell |
|---|---|---|---|---|
| 1 | ITGA4 | 2.50 | approved; effector; DE, both methods | mac |
| 2 | IL23A | 2.25 | approved; mouse; atlas partial | mac |
| 3 | ITGB7 | 2.10 | approved; mouse; DE, both methods | mac |
| 4 | IL12B | 1.93 | approved; GWAS 0.93; no atlas signal | mac |
| 5 | TNF | 1.85 | approved; mouse; atlas partial | mac |
| 6 | JAK1 | 1.25 | approved; atlas partial | mono |
| 7 | IL2RA | 2.55 | active trials; effector; mouse; atlas partial | mac |
| 8 | MMP9 | 2.33 | phase 2-3, outcome unknown; GWAS 0.68; mouse; atlas partial | mono |
| 9 | JAK2 | 2.20 | approved drug, secondary; effector; DE, both methods | mac |
| 10 | IL10RA | 2.10 | effector; mouse; DE, both methods | mac |
| 11 | CCL2 | 1.97 | GWAS 0.72; mouse; atlas partial | fib |
| 12 | GPR35 | 1.89 | GWAS 0.89; mouse; no atlas signal | mac |
| 13 | TNFSF15 | 1.86 | active trials; GWAS 0.91; atlas partial | fib |
| 14 | NOD2 | 1.85 | effector; mouse; atlas partial | mono |
| 15 | IL10 | 1.85 | effector; mouse; atlas partial | mac |
| 16 | TNFAIP3 | 1.85 | effector; mouse; atlas partial | mono |
| 17 | NFKB1 | 1.72 | GWAS 0.62; mouse; DE, both methods | mono |
| 18 | TYK2 | 1.70 | approved drug, secondary; effector; no atlas signal | mono |
| 19 | ITGAV | 1.66 | effector; animal model; DE, both methods | fib |
| 20 | ICAM1 | 1.65 | phase 2-3, outcome unknown; mouse; atlas partial | mono |
| 21 | IL6ST | 1.62 | GWAS 0.12; mouse; DE, both methods | fib |
| 22 | RUNX3 | 1.62 | GWAS 0.77; mouse; atlas partial | mac |
| 23 | SMAD3 | 1.60 | effector; mouse; no atlas signal | fib |
| 24 | ATG16L1 | 1.60 | effector; mouse; no atlas signal | mac |
| 25 | MST1 | 1.60 | effector; mouse; no atlas signal | fib |
| 26 | TMEM258 | 1.60 | effector; mouse; no atlas signal | fib |
| 27 | JAK3 | 1.55 | approved drug, secondary; mouse; atlas partial | mono |
| 28 | PTGS2 | 1.55 | active trials; mouse; atlas partial | mono |
| 29 | PTGS1 | 1.55 | active trials; mouse; atlas partial | mac |
| 30 | IL10RB | 1.55 | GWAS 0.15; mouse; atlas partial | mono |
| 31 | PTPN2 | 1.51 | GWAS 0.81; animal model; DE, both methods | mac |
| 32 | STAT3 | 1.50 | effector; DE, both methods | mono |
| 33 | LRRK2 | 1.50 | effector; DE, both methods | mono |
| 34 | CYLD | 1.50 | GWAS 0.65; mouse; atlas partial | mono |
| 35 | NFKBIA | 1.48 | GWAS 0.84; animal model; DE, both methods | mono |
| 36 | SLC22A4 | 1.44 | GWAS 0.58; mouse; atlas partial | mono |
| 37 | IFNGR2 | 1.43 | phase 2-3, outcome unknown; GWAS 0.78; atlas partial | mono |
| 38 | CCR7 | 1.43 | effector; animal model; atlas partial | mac |
| 39 | CAMK2G | 1.41 | GWAS 0.56; mouse; atlas partial | mono |
| 40 | IL1RL2 | 1.40 | phase 2-3, outcome unknown; mouse; no atlas signal | fib |
| 41 | NRIP1 | 1.39 | GWAS 0.54; mouse; atlas partial | mac |
| 42 | RELA | 1.38 | effector; animal model; atlas partial | mono |
| 43 | SOCS1 | 1.38 | GWAS 0.53; mouse; atlas partial | mono |
| 44 | TNIP1 | 1.34 | GWAS 0.49; mouse; atlas partial | mono |
| 45 | PTPRC | 1.33 | GWAS 0.62; animal model; DE, both methods | mono |
| 46 | TNFRSF14 | 1.32 | GWAS 0.33; mouse; no atlas signal | mac |
| 47 | SLC9A8 | 1.32 | GWAS 0.47; mouse; atlas partial | mono |
| 48 | TGFB1 | 1.30 | rare variant; mouse; no atlas signal | mono |
| 49 | ADAM17 | 1.30 | rare variant; mouse; no atlas signal | mono |
| 50 | TNFSF11 | 1.25 | phase 2-3, outcome unknown; GWAS 0.60; atlas partial | fib |
| 51 | TAGAP | 1.25 | effector; atlas partial | mono |
| 52 | SP140 | 1.25 | effector; atlas partial | mono |
| 53 | SLC39A8 | 1.25 | effector; atlas partial | mac |
| 54 | CARD9 | 1.25 | effector; atlas partial | mac |
| 55 | IL18RAP | 1.25 | effector; atlas partial | mono |
| 56 | NCF4 | 1.25 | effector; atlas partial | mono |
| 57 | OSMR | 1.25 | effector; atlas partial | fib |
| 58 | VDR | 1.25 | phase 2-3, outcome unknown; mouse; atlas partial | mono |
| 59 | ATG4C | 1.25 | effector; atlas partial | mac |
| 60 | IFIH1 | 1.25 | effector; atlas partial | mono |
| 61 | ETS2 | 1.25 | effector; atlas partial | mono |
| 62 | IL6 | 1.25 | phase 2-3, outcome unknown; mouse; atlas partial | fib |
| 63 | PPIF | 1.25 | effector; atlas partial | mono |
| 64 | IL18 | 1.25 | phase 2-3, outcome unknown; mouse; atlas partial | mac |
| 65 | NLRP3 | 1.25 | mouse; atlas partial | mac |
| 66 | FFAR2 | 1.25 | mouse; atlas partial | mono |
| 67 | SDF2L1 | 1.25 | effector; atlas partial | mac |
| 68 | IER3 | 1.25 | mouse; atlas partial | mono |
| 69 | CCR5 | 1.25 | mouse; atlas partial | mac |
| 70 | CD209 | 1.25 | mouse; atlas partial | mac |
| 71 | PTAFR | 1.25 | effector; atlas partial | mono |
| 72 | CCR2 | 1.25 | mouse; atlas partial | mac |
| 73 | RASGRP4 | 1.25 | mouse; atlas partial | mono |
| 74 | EBI3 | 1.25 | mouse; atlas partial | mac |
| 75 | SLC15A4 | 1.25 | mouse; atlas partial | mono |
| 76 | BTBD8 | 1.25 | mouse; atlas partial | fib |
| 77 | SLAMF8 | 1.25 | effector; atlas partial | mac |
| 78 | DOK2 | 1.25 | effector; atlas partial | mac |
| 79 | ATP5IF1 | 1.25 | mouse; atlas partial | fib |
| 80 | PLCG2 | 1.25 | effector; atlas partial | fib |
| 81 | STX2 | 1.25 | mouse; atlas partial | fib |
| 82 | VSIG4 | 1.25 | mouse; atlas partial | mac |
| 83 | ZNF362 | 1.25 | mouse; atlas partial | fib |
| 84 | CSF2RB | 1.25 | phase 2-3, outcome unknown; GWAS 0.60; atlas partial | mono |
| 85 | SHARPIN | 1.23 | effector; animal model; no atlas signal | fib |
| 86 | MAP3K8 | 1.22 | GWAS 0.72; animal model; atlas partial | mono |
| 87 | FCGR2A | 1.21 | GWAS 0.57; animal model; DE, both methods | mono |
| 88 | EGFR | 1.21 | rare variant; animal model; atlas partial | fib |
| 89 | TRIM22 | 1.20 | rare variant; DE, both methods | mono |
| 90 | FMNL2 | 1.20 | rare variant; DE, both methods | mac |
| 91 | SYK | 1.20 | rare variant; DE, both methods | mac |
| 92 | SOX4 | 1.19 | GWAS 0.56; animal model; DE, both methods | fib |
| 93 | IL2RG | 1.18 | active trials; animal model; atlas partial | mono |
| 94 | COL7A1 | 1.18 | rare variant; animal model; atlas partial | fib |
| 95 | FGFR2 | 1.17 | active trials; animal model; atlas partial | fib |
| 96 | IRF1 | 1.14 | GWAS 0.64; DE, both methods | mono |
| 97 | RHBDF2 | 1.11 | rare variant; animal model; atlas partial | mono |
| 98 | DENND1B | 1.11 | GWAS 0.61; DE, both methods | mac |
| 99 | ADAMDEC1 | 1.10 | mouse; DE, both methods | fib |
| 100 | LRBA | 1.10 | mouse; DE, both methods | fib |
