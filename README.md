# Public record first (branch `leif`)

Rank Crohn's targets from published genetic, clinical and experimental evidence. The atlas cross-checks and scopes; it does not nominate.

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

Filter: not a hard negative; in scope; not failed on efficacy; clinical or genetic evidence.

Score = C + G + 0.5 A, each 0 to 1. Designed targets of approved Crohn's drugs first. Ties: mouse evidence, then Open Targets CD score. Mouse never qualifies or scores a gene.

| Term | Value |
|---|---|
| C clinical | approved 1.0; secondary or active 0.7; mixed 0.5; outcome unknown 0.4; phase 1 0.2 |
| G genetic | max of GWAS score, effector gene 1.0, rare variant 0.7 |
| A atlas | DE confirmed by both methods 1.0; any DE or specific expression 0.5 |
| E mouse (tie-break) | mutation protects 1.0; other phenotype 0.6; 0.5 x Open Targets animal score |

Pool 711. Top 100: clinical 21, genetic 89, atlas support 91 (30 confirmed by both DE methods). Effector genes in scope 36, in top 100: 36. Approved 6 of 6. Shared with Open Targets CD top 100: 55.

| Change | Top 100 kept |
|---|---|
| No clinical | 85 |
| No genetic | 21 |
| No mouse tie-break | 95 |
| Mouse as a full class | 67 |
| No atlas | 81 |
| No cell-type scope | 87 |

The list is genetics-led. Clinical-only targets in active trials (IL1B, IL1A, CSF3R) score 0.7 to 0.95 and fall near or below the cut.

## Limits

- Hidden list unknown. Crohn's only and three cell types only are our choices; the scope filter drops IL23R, S1PR1, MADCAM1, PTPN22, FUT2.
- Trials that completed and missed their endpoint carry no stop reason; 54 targets have unknown outcome.
- Experimental evidence is mouse only and is a tie-break; human functional evidence enters only through the effector list.
- Weights are untuned. No pathway-diversity constraint. No foundation model.
- `approved_crohns_drugs.tsv` and 9 of 25 rows in `manual_drug_target_curation.tsv` are from memory, unverified.
- Steps 01-05 and 07-11 ran in a working folder, not from this layout; steps 06 and 12-14 were re-run here and give the same top 100.
- Publisher files, the atlas and raw Amass responses are not committed.

## Top 100

| # | Gene | Score | Evidence | Cell |
|---|---|---|---|---|
| 1 | ITGA4 | 2.50 | approved; effector; DE, both methods | mac |
| 2 | IL12B | 1.93 | approved; GWAS 0.93; no atlas signal | mac |
| 3 | ITGB7 | 1.50 | approved; DE, both methods; (mouse) | mac |
| 4 | IL23A | 1.25 | approved; atlas partial; (mouse) | mac |
| 5 | TNF | 1.25 | approved; atlas partial; (mouse) | mac |
| 6 | JAK1 | 1.25 | approved; atlas partial | mono |
| 7 | JAK2 | 2.20 | approved drug, secondary; effector; DE, both methods | mac |
| 8 | IL2RA | 1.95 | active trials; effector; atlas partial; (mouse) | mac |
| 9 | TNFSF15 | 1.86 | active trials; GWAS 0.91; atlas partial | fib |
| 10 | TYK2 | 1.70 | approved drug, secondary; effector; no atlas signal | mono |
| 11 | IL10RA | 1.50 | effector; DE, both methods; (mouse) | mac |
| 12 | ITGAV | 1.50 | effector; DE, both methods; (mouse) | fib |
| 13 | STAT3 | 1.50 | effector; DE, both methods | mono |
| 14 | LRRK2 | 1.50 | effector; DE, both methods | mono |
| 15 | IFNGR2 | 1.43 | phase 2-3, outcome unknown; GWAS 0.78; atlas partial | mono |
| 16 | NFKBIA | 1.34 | GWAS 0.84; DE, both methods; (mouse) | mono |
| 17 | MMP9 | 1.32 | phase 2-3, outcome unknown; GWAS 0.68; atlas partial; (mouse) | mono |
| 18 | PTPN2 | 1.31 | GWAS 0.81; DE, both methods; (mouse) | mac |
| 19 | TNFSF11 | 1.25 | phase 2-3, outcome unknown; GWAS 0.60; atlas partial | fib |
| 20 | NOD2 | 1.25 | effector; atlas partial; (mouse) | mono |
| 21 | IL10 | 1.25 | effector; atlas partial; (mouse) | mac |
| 22 | TNFAIP3 | 1.25 | effector; atlas partial; (mouse) | mono |
| 23 | CCR7 | 1.25 | effector; atlas partial; (mouse) | mac |
| 24 | RELA | 1.25 | effector; atlas partial; (mouse) | mono |
| 25 | TAGAP | 1.25 | effector; atlas partial | mono |
| 26 | SP140 | 1.25 | effector; atlas partial | mono |
| 27 | SLC39A8 | 1.25 | effector; atlas partial | mac |
| 28 | CARD9 | 1.25 | effector; atlas partial | mac |
| 29 | IL18RAP | 1.25 | effector; atlas partial | mono |
| 30 | NCF4 | 1.25 | effector; atlas partial | mono |
| 31 | OSMR | 1.25 | effector; atlas partial | fib |
| 32 | ATG4C | 1.25 | effector; atlas partial | mac |
| 33 | IFIH1 | 1.25 | effector; atlas partial | mono |
| 34 | ETS2 | 1.25 | effector; atlas partial | mono |
| 35 | PPIF | 1.25 | effector; atlas partial | mono |
| 36 | SDF2L1 | 1.25 | effector; atlas partial | mac |
| 37 | PTAFR | 1.25 | effector; atlas partial | mono |
| 38 | SLAMF8 | 1.25 | effector; atlas partial | mac |
| 39 | DOK2 | 1.25 | effector; atlas partial | mac |
| 40 | PLCG2 | 1.25 | effector; atlas partial | fib |
| 41 | CSF2RB | 1.25 | phase 2-3, outcome unknown; GWAS 0.60; atlas partial | mono |
| 42 | TRIM22 | 1.20 | rare variant; DE, both methods | mono |
| 43 | FMNL2 | 1.20 | rare variant; DE, both methods | mac |
| 44 | SYK | 1.20 | rare variant; DE, both methods | mac |
| 45 | IRF1 | 1.14 | GWAS 0.64; DE, both methods | mono |
| 46 | PTPRC | 1.12 | GWAS 0.62; DE, both methods; (mouse) | mono |
| 47 | NFKB1 | 1.12 | GWAS 0.62; DE, both methods; (mouse) | mono |
| 48 | DENND1B | 1.11 | GWAS 0.61; DE, both methods | mac |
| 49 | CIITA | 1.10 | GWAS 0.60; DE, both methods | mac |
| 50 | LACC1 | 1.10 | GWAS 0.85; atlas partial | mac |
| 51 | APOE | 1.09 | GWAS 0.59; DE, both methods | fib |
| 52 | AKAP11 | 1.08 | GWAS 0.58; DE, both methods | mac |
| 53 | FCGR2A | 1.07 | GWAS 0.57; DE, both methods; (mouse) | mono |
| 54 | LITAF | 1.07 | GWAS 0.57; DE, both methods | mono |
| 55 | SP110 | 1.07 | GWAS 0.57; DE, both methods | mono |
| 56 | RNASET2 | 1.07 | GWAS 0.57; DE, both methods | mac |
| 57 | CD40 | 1.06 | GWAS 0.81; atlas partial | mac |
| 58 | SH2B3 | 1.06 | GWAS 0.81; atlas partial | mac |
| 59 | CPEB4 | 1.06 | GWAS 0.56; DE, both methods | mono |
| 60 | SOX4 | 1.06 | GWAS 0.56; DE, both methods; (mouse) | fib |
| 61 | FOSL2 | 1.05 | GWAS 0.80; atlas partial | mono |
| 62 | CDKAL1 | 1.05 | GWAS 0.80; atlas partial | mac |
| 63 | PRKCB | 1.04 | GWAS 0.54; DE, both methods | mono |
| 64 | FOXP1 | 1.04 | GWAS 0.54; DE, both methods | mono |
| 65 | RUNX3 | 1.02 | GWAS 0.77; atlas partial; (mouse) | mac |
| 66 | GALC | 1.01 | GWAS 0.76; atlas partial | mono |
| 67 | CUL1 | 1.01 | GWAS 0.51; DE, both methods | mac |
| 68 | FOS | 1.00 | GWAS 0.75; atlas partial | mono |
| 69 | SMAD3 | 1.00 | effector; no atlas signal; (mouse) | fib |
| 70 | ATG16L1 | 1.00 | effector; no atlas signal; (mouse) | mac |
| 71 | MST1 | 1.00 | effector; no atlas signal; (mouse) | fib |
| 72 | TMEM258 | 1.00 | effector; no atlas signal; (mouse) | fib |
| 73 | SHARPIN | 1.00 | effector; no atlas signal; (mouse) | fib |
| 74 | ADCY7 | 1.00 | effector; no atlas signal | mac |
| 75 | PDLIM5 | 1.00 | effector; no atlas signal | mac |
| 76 | IRF5 | 1.00 | GWAS 0.75; atlas partial | mac |
| 77 | ZBTB38 | 0.99 | GWAS 0.74; atlas partial | fib |
| 78 | GPR65 | 0.99 | GWAS 0.74; atlas partial | mono |
| 79 | NDFIP1 | 0.99 | GWAS 0.74; atlas partial | mac |
| 80 | IL27 | 0.99 | GWAS 0.74; atlas partial | mac |
| 81 | UBE2L3 | 0.98 | GWAS 0.48; DE, both methods | mac |
| 82 | SKAP2 | 0.98 | GWAS 0.48; DE, both methods | mono |
| 83 | MAP3K8 | 0.97 | GWAS 0.72; atlas partial; (mouse) | mono |
| 84 | TNFSF8 | 0.97 | GWAS 0.72; atlas partial | mac |
| 85 | CCL2 | 0.97 | GWAS 0.72; atlas partial; (mouse) | fib |
| 86 | KSR1 | 0.96 | GWAS 0.71; atlas partial | mac |
| 87 | BCL2L11 | 0.96 | GWAS 0.71; atlas partial | mac |
| 88 | KLF3 | 0.96 | GWAS 0.71; atlas partial | mac |
| 89 | CCDC122 | 0.95 | GWAS 0.70; atlas partial | fib |
| 90 | JAK3 | 0.95 | approved drug, secondary; atlas partial; (mouse) | mono |
| 91 | PTGS2 | 0.95 | active trials; atlas partial; (mouse) | mono |
| 92 | PTGS1 | 0.95 | active trials; atlas partial; (mouse) | mac |
| 93 | IL10RB | 0.95 | GWAS 0.15; atlas partial; (mouse) | mono |
| 94 | EGFR | 0.95 | rare variant; atlas partial; (mouse) | fib |
| 95 | IL2RG | 0.95 | active trials; atlas partial; (mouse) | mono |
| 96 | COL7A1 | 0.95 | rare variant; atlas partial; (mouse) | fib |
| 97 | FGFR2 | 0.95 | active trials; atlas partial; (mouse) | fib |
| 98 | RHBDF2 | 0.95 | rare variant; atlas partial; (mouse) | mono |
| 99 | TGFBR1 | 0.95 | active trials; atlas partial; (mouse) | mac |
| 100 | ITGB1 | 0.95 | approved drug, secondary; atlas partial | fib |
