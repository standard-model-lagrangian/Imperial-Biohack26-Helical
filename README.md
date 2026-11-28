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
| 06 | `06_clinical_targets.py` | Drop broad and supportive drugs; verdict per target from trial outcomes | 90 targets |
| 07 | `07_paper_evidence.py` | Source paper's DE, replicated in both cohorts | 659 genes |
| 08 | `08_pseudobulk.py` | Sum counts per donor and cell type | 16,511 profiles |
| 09 | `09_de_inputs.py` | DE inputs: 5 cell groups, per cohort, 10 label permutations | 39 designs |
| 10 | `10_de_splits.py` | 10 random half-splits per group | 100 designs |
| 11 | `11_run_de.sh` | PyDESeq2 via ClawBio, `~ sex + age + cohort + condition` | 139 fits |
| 12 | `12_stability.py` | Share of splits where a gene holds in both halves | per-gene score |
| 13 | `13_compile.py` | One row per gene, one column per list, cell-type scope | 8,988 genes |
| 14 | `14_rank.py` | Filter, score, cut to 100 | `results/top100.csv` |
| 15 | `15_verify_targets.py` | Audit: drugs, IBD trials and published results per gene, Amass | 142 gene-drug pairs |

## Candidate lists (step 13)

| List | Genes | In scope |
|---|---|---|
| L1 Crohn's trials, disease-directed drugs | 90 | see results |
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

Dropped before scoring: broad conventional drugs (aminosalicylates, steroids, thiopurines, methotrexate, calcineurin inhibitors), drugs with more than 5 targets, and supportive or comorbidity drugs (analgesics, antihistamines, statins, bisphosphonates, growth factors, GLP-1 class). 90 targets remain.

| Verdict | Targets |
|---|---|
| Approved in Crohn's (designed target) | 6: TNF, IL12B, IL23A, ITGA4, ITGB7, JAK1 |
| Approved drug, secondary target | 5 |
| Active phase 2-3 | 18 |
| Phase 2-3 done, outcome not recorded | 23 |
| Failed on efficacy (excluded) | 22 |
| Mixed | 1: CCR9 |
| Phase 1 only | 15 |

Failed = a registry stop reason citing efficacy or futility, or a drug in `sources/known_negative_trials.tsv` (each row checked against its published result, PMID given).

Step 15 audits every top-100 gene: drugs that target it, their IBD trials, published results. 73 of 100 have no drug in any IBD phase 2-3 trial. Flags it raised, not acted on: OSMR (vixarelimab stopped for futility in UC), IL2RA (inhibitors failed in UC; agonists in trials), TYK2 (deucravacitinib failed; others in trials). See `results/verify_targets.tsv`.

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

Order: tier, then score, then mouse evidence, then Open Targets CD score.

| Tier | Rule | In pool | In top 100 |
|---|---|---|---|
| Approved | designed target of an approved Crohn's drug | 6 | 6 |
| Clinical | reached phase 2 in Crohn's, not failed | 23 | 23 |
| Genetic | genetic evidence only | 649 | 71 |

Score = C + G + 0.5 A, each 0 to 1. Mouse never qualifies or scores a gene.

| Term | Value |
|---|---|
| C clinical | approved 1.0; secondary or active 0.7; mixed 0.5; outcome unknown 0.4; phase 1 0.2 |
| G genetic | max of GWAS score, effector gene 1.0, rare variant 0.7 |
| A atlas | DE confirmed by both methods 1.0; any DE or specific expression 0.5 |
| E mouse (tie-break) | mutation protects 1.0; other phenotype 0.6; 0.5 x Open Targets animal score |

Pool 678. Top 100: clinical 29, genetic 78, atlas support 87 (31 confirmed by both DE methods). Effector genes in scope 36, in top 100: 36. Shared with Open Targets CD top 100: 47.

| Change | Top 100 kept |
|---|---|
| No clinical | 76 |
| No genetic | 29 |
| Clinical not ranked first | 88 |
| No mouse tie-break | 100 |
| Mouse as a full class | 70 |
| No atlas | 81 |
| No cell-type scope | 74 |

## Limits

- Hidden list unknown. Crohn's only and three cell types only are our choices; the scope filter drops IL23R, S1PR1, MADCAM1, PTPN22, FUT2.
- Trials that completed and missed their endpoint carry no stop reason; 54 targets have unknown outcome.
- Experimental evidence is mouse only and is a tie-break; human functional evidence enters only through the effector list.
- Weights are untuned. No pathway-diversity constraint. No foundation model.
- `approved_crohns_drugs.tsv`, the supportive-drug list and 9 of 25 rows in `manual_drug_target_curation.tsv` are from memory, unverified.
- Steps 01-05 and 07-11 ran in a working folder, not from this layout; steps 06 and 12-14 were re-run here and give the same top 100.
- Publisher files, the atlas and raw Amass responses are not committed.

## Top 100

| # | Gene | Tier | Score | Evidence | Cell |
|---|---|---|---|---|---|
| 1 | ITGA4 | approved | 2.50 | approved; effector; DE, both methods | mac |
| 2 | IL12B | approved | 1.93 | approved; GWAS 0.93; no atlas signal | mac |
| 3 | ITGB7 | approved | 1.50 | approved; DE, both methods; (mouse) | mac |
| 4 | IL23A | approved | 1.25 | approved; atlas partial; (mouse) | mac |
| 5 | TNF | approved | 1.25 | approved; atlas partial; (mouse) | mac |
| 6 | JAK1 | approved | 1.25 | approved; atlas partial | mono |
| 7 | JAK2 | clinical | 2.20 | approved drug, secondary; effector; DE, both methods | mac |
| 8 | IL2RA | clinical | 1.95 | active trials; effector; atlas partial; (mouse) | mac |
| 9 | TNFSF15 | clinical | 1.86 | active trials; GWAS 0.91; atlas partial | fib |
| 10 | TYK2 | clinical | 1.70 | approved drug, secondary; effector; no atlas signal | mono |
| 11 | CSF2RB | clinical | 1.25 | phase 2-3, outcome unknown; GWAS 0.60; atlas partial | mono |
| 12 | JAK3 | clinical | 0.95 | approved drug, secondary; atlas partial; (mouse) | mono |
| 13 | IL2RG | clinical | 0.95 | active trials; atlas partial; (mouse) | mono |
| 14 | TGFBR1 | clinical | 0.95 | active trials; atlas partial; (mouse) | mac |
| 15 | ITGB1 | clinical | 0.95 | approved drug, secondary; atlas partial | fib |
| 16 | NCBP1 | clinical | 0.95 | active trials; atlas partial | mac |
| 17 | IL1B | clinical | 0.95 | active trials; atlas partial | mono |
| 18 | CD52 | clinical | 0.95 | active trials; atlas partial | mac |
| 19 | IL1A | clinical | 0.95 | active trials; atlas partial | mono |
| 20 | CXCL10 | clinical | 0.90 | phase 2-3, outcome unknown; DE, both methods | mac |
| 21 | NCBP2 | clinical | 0.70 | active trials; no atlas signal | mac |
| 22 | IL6 | clinical | 0.65 | phase 2-3, outcome unknown; atlas partial; (mouse) | fib |
| 23 | IL18 | clinical | 0.65 | phase 2-3, outcome unknown; atlas partial; (mouse) | mac |
| 24 | CSF2RA | clinical | 0.65 | phase 2-3, outcome unknown; atlas partial | mac |
| 25 | RARA | clinical | 0.65 | phase 2-3, outcome unknown; atlas partial | mono |
| 26 | IL11RA | clinical | 0.65 | phase 2-3, outcome unknown; atlas partial | fib |
| 27 | CX3CL1 | clinical | 0.40 | phase 2-3, outcome unknown; no atlas signal | fib |
| 28 | DHODH | clinical | 0.40 | phase 2-3, outcome unknown; no atlas signal | fib |
| 29 | LANCL2 | clinical | 0.40 | phase 2-3, outcome unknown; no atlas signal | fib |
| 30 | IL10RA | genetic | 1.50 | effector; DE, both methods; (mouse) | mac |
| 31 | ITGAV | genetic | 1.50 | effector; DE, both methods; (mouse) | fib |
| 32 | STAT3 | genetic | 1.50 | effector; DE, both methods | mono |
| 33 | LRRK2 | genetic | 1.50 | effector; DE, both methods | mono |
| 34 | NFKBIA | genetic | 1.34 | GWAS 0.84; DE, both methods; (mouse) | mono |
| 35 | PTPN2 | genetic | 1.31 | GWAS 0.81; DE, both methods; (mouse) | mac |
| 36 | NOD2 | genetic | 1.25 | effector; atlas partial; (mouse) | mono |
| 37 | IL10 | genetic | 1.25 | effector; atlas partial; (mouse) | mac |
| 38 | TNFAIP3 | genetic | 1.25 | effector; atlas partial; (mouse) | mono |
| 39 | CCR7 | genetic | 1.25 | effector; atlas partial; (mouse) | mac |
| 40 | RELA | genetic | 1.25 | effector; atlas partial; (mouse) | mono |
| 41 | TAGAP | genetic | 1.25 | effector; atlas partial | mono |
| 42 | SP140 | genetic | 1.25 | effector; atlas partial | mono |
| 43 | SLC39A8 | genetic | 1.25 | effector; atlas partial | mac |
| 44 | CARD9 | genetic | 1.25 | effector; atlas partial | mac |
| 45 | IL18RAP | genetic | 1.25 | effector; atlas partial | mono |
| 46 | NCF4 | genetic | 1.25 | effector; atlas partial | mono |
| 47 | OSMR | genetic | 1.25 | effector; atlas partial | fib |
| 48 | ATG4C | genetic | 1.25 | effector; atlas partial | mac |
| 49 | IFIH1 | genetic | 1.25 | effector; atlas partial | mono |
| 50 | ETS2 | genetic | 1.25 | effector; atlas partial | mono |
| 51 | PPIF | genetic | 1.25 | effector; atlas partial | mono |
| 52 | SDF2L1 | genetic | 1.25 | effector; atlas partial | mac |
| 53 | PTAFR | genetic | 1.25 | effector; atlas partial | mono |
| 54 | SLAMF8 | genetic | 1.25 | effector; atlas partial | mac |
| 55 | DOK2 | genetic | 1.25 | effector; atlas partial | mac |
| 56 | PLCG2 | genetic | 1.25 | effector; atlas partial | fib |
| 57 | TRIM22 | genetic | 1.20 | rare variant; DE, both methods | mono |
| 58 | FMNL2 | genetic | 1.20 | rare variant; DE, both methods | mac |
| 59 | SYK | genetic | 1.20 | rare variant; DE, both methods | mac |
| 60 | IRF1 | genetic | 1.14 | GWAS 0.64; DE, both methods | mono |
| 61 | PTPRC | genetic | 1.12 | GWAS 0.62; DE, both methods; (mouse) | mono |
| 62 | NFKB1 | genetic | 1.12 | GWAS 0.62; DE, both methods; (mouse) | mono |
| 63 | DENND1B | genetic | 1.11 | GWAS 0.61; DE, both methods | mac |
| 64 | CIITA | genetic | 1.10 | GWAS 0.60; DE, both methods | mac |
| 65 | LACC1 | genetic | 1.10 | GWAS 0.85; atlas partial | mac |
| 66 | APOE | genetic | 1.09 | GWAS 0.59; DE, both methods | fib |
| 67 | AKAP11 | genetic | 1.08 | GWAS 0.58; DE, both methods | mac |
| 68 | FCGR2A | genetic | 1.07 | GWAS 0.57; DE, both methods; (mouse) | mono |
| 69 | LITAF | genetic | 1.07 | GWAS 0.57; DE, both methods | mono |
| 70 | SP110 | genetic | 1.07 | GWAS 0.57; DE, both methods | mono |
| 71 | RNASET2 | genetic | 1.07 | GWAS 0.57; DE, both methods | mac |
| 72 | CD40 | genetic | 1.06 | GWAS 0.81; atlas partial | mac |
| 73 | SH2B3 | genetic | 1.06 | GWAS 0.81; atlas partial | mac |
| 74 | CPEB4 | genetic | 1.06 | GWAS 0.56; DE, both methods | mono |
| 75 | SOX4 | genetic | 1.06 | GWAS 0.56; DE, both methods; (mouse) | fib |
| 76 | FOSL2 | genetic | 1.05 | GWAS 0.80; atlas partial | mono |
| 77 | CDKAL1 | genetic | 1.05 | GWAS 0.80; atlas partial | mac |
| 78 | PRKCB | genetic | 1.04 | GWAS 0.54; DE, both methods | mono |
| 79 | FOXP1 | genetic | 1.04 | GWAS 0.54; DE, both methods | mono |
| 80 | IFNGR2 | genetic | 1.03 | GWAS 0.78; atlas partial | mono |
| 81 | RUNX3 | genetic | 1.02 | GWAS 0.77; atlas partial; (mouse) | mac |
| 82 | GALC | genetic | 1.01 | GWAS 0.76; atlas partial | mono |
| 83 | CUL1 | genetic | 1.01 | GWAS 0.51; DE, both methods | mac |
| 84 | FOS | genetic | 1.00 | GWAS 0.75; atlas partial | mono |
| 85 | SMAD3 | genetic | 1.00 | effector; no atlas signal; (mouse) | fib |
| 86 | ATG16L1 | genetic | 1.00 | effector; no atlas signal; (mouse) | mac |
| 87 | MST1 | genetic | 1.00 | effector; no atlas signal; (mouse) | fib |
| 88 | TMEM258 | genetic | 1.00 | effector; no atlas signal; (mouse) | fib |
| 89 | SHARPIN | genetic | 1.00 | effector; no atlas signal; (mouse) | fib |
| 90 | ADCY7 | genetic | 1.00 | effector; no atlas signal | mac |
| 91 | PDLIM5 | genetic | 1.00 | effector; no atlas signal | mac |
| 92 | IRF5 | genetic | 1.00 | GWAS 0.75; atlas partial | mac |
| 93 | ZBTB38 | genetic | 0.99 | GWAS 0.74; atlas partial | fib |
| 94 | GPR65 | genetic | 0.99 | GWAS 0.74; atlas partial | mono |
| 95 | NDFIP1 | genetic | 0.99 | GWAS 0.74; atlas partial | mac |
| 96 | IL27 | genetic | 0.99 | GWAS 0.74; atlas partial | mac |
| 97 | UBE2L3 | genetic | 0.98 | GWAS 0.48; DE, both methods | mac |
| 98 | SKAP2 | genetic | 0.98 | GWAS 0.48; DE, both methods | mono |
| 99 | MAP3K8 | genetic | 0.97 | GWAS 0.72; atlas partial; (mouse) | mono |
| 100 | TNFSF8 | genetic | 0.97 | GWAS 0.72; atlas partial | mac |
| # | Gene | Tier | Evidence | Highest in |
|---|---|---|---|---|
| 1 | ITGA4 | approved | approved; effector gene; atlas confirmed | macrophage |
| 2 | IL12B | approved | approved; GWAS 0.93; no atlas signal | macrophage |
| 3 | ITGB7 | approved | approved; atlas confirmed | macrophage |
| 4 | TNF | approved | approved; atlas partial | macrophage |
| 5 | IL23A | approved | approved; atlas partial | macrophage |
| 6 | JAK1 | approved | approved; atlas partial | monocyte |
| 7 | JAK2 | clinical | approved drug, secondary target; effector gene; atlas confirmed | macrophage |
| 8 | IL2RA | clinical | active trials; effector gene; atlas partial | macrophage |
| 9 | TNFSF15 | clinical | active trials; GWAS 0.91; atlas partial | fibroblast |
| 10 | TYK2 | clinical | approved drug, secondary target; effector gene; no atlas signal | monocyte |
| 11 | CSF2RB | clinical | phase 2-3, outcome unknown; GWAS 0.60; atlas partial | monocyte |
| 12 | ITGB1 | clinical | approved drug, secondary target; atlas partial | fibroblast |
| 13 | JAK3 | clinical | approved drug, secondary target; atlas partial | monocyte |
| 14 | NCBP1 | clinical | active trials; atlas partial | macrophage |
| 15 | IL2RG | clinical | active trials; atlas partial | monocyte |
| 16 | IL1B | clinical | active trials; atlas partial | monocyte |
| 17 | CD52 | clinical | active trials; atlas partial | macrophage |
| 18 | IL1A | clinical | active trials; atlas partial | monocyte |
| 19 | TGFBR1 | clinical | active trials; atlas partial | macrophage |
| 20 | NCBP2 | clinical | active trials; no atlas signal | macrophage |
| 21 | CSF2RA | clinical | phase 2-3, outcome unknown; atlas partial | macrophage |
| 22 | IL6 | clinical | phase 2-3, outcome unknown; atlas partial | fibroblast |
| 23 | CXCL10 | clinical | phase 2-3, outcome unknown; atlas partial | macrophage |
| 24 | RARA | clinical | phase 2-3, outcome unknown; atlas partial | monocyte |
| 25 | IL11RA | clinical | phase 2-3, outcome unknown; atlas partial | fibroblast |
| 26 | IL18 | clinical | phase 2-3, outcome unknown; atlas partial | macrophage |
| 27 | CX3CL1 | clinical | phase 2-3, outcome unknown; no atlas signal | fibroblast |
| 28 | DHODH | clinical | phase 2-3, outcome unknown; no atlas signal | fibroblast |
| 29 | LANCL2 | clinical | phase 2-3, outcome unknown; no atlas signal | fibroblast |
| 30 | STAT3 | effector gene | effector gene; atlas confirmed | monocyte |
| 31 | LRRK2 | effector gene | effector gene; atlas confirmed | monocyte |
| 32 | ITGAV | effector gene | effector gene; atlas confirmed | fibroblast |
| 33 | NOD2 | effector gene | effector gene; atlas partial | monocyte |
| 34 | IL10 | effector gene | effector gene; atlas partial | macrophage |
| 35 | TAGAP | effector gene | effector gene; atlas partial | monocyte |
| 36 | SP140 | effector gene | effector gene; atlas partial | monocyte |
| 37 | SLC39A8 | effector gene | effector gene; atlas partial | macrophage |
| 38 | CARD9 | effector gene | effector gene; atlas partial | macrophage |
| 39 | IL18RAP | effector gene | effector gene; atlas partial | monocyte |
| 40 | NCF4 | effector gene | effector gene; atlas partial | monocyte |
| 41 | OSMR | effector gene | effector gene; atlas partial | fibroblast |
| 42 | TNFAIP3 | effector gene | effector gene; atlas partial | monocyte |
| 43 | ATG4C | effector gene | effector gene; atlas partial | macrophage |
| 44 | IFIH1 | effector gene | effector gene; atlas partial | monocyte |
| 45 | ETS2 | effector gene | effector gene; atlas partial | monocyte |
| 46 | PPIF | effector gene | effector gene; atlas partial | monocyte |
| 47 | SDF2L1 | effector gene | effector gene; atlas partial | macrophage |
| 48 | IL10RA | effector gene | effector gene; atlas partial | macrophage |
| 49 | PTAFR | effector gene | effector gene; atlas partial | monocyte |
| 50 | CCR7 | effector gene | effector gene; atlas partial | macrophage |
| 51 | RELA | effector gene | effector gene; atlas partial | monocyte |
| 52 | SLAMF8 | effector gene | effector gene; atlas partial | macrophage |
| 53 | DOK2 | effector gene | effector gene; atlas partial | macrophage |
| 54 | PLCG2 | effector gene | effector gene; atlas partial | fibroblast |
| 55 | SMAD3 | effector gene | effector gene; no atlas signal | fibroblast |
| 56 | ATG16L1 | effector gene | effector gene; no atlas signal | macrophage |
| 57 | ADCY7 | effector gene | effector gene; no atlas signal | macrophage |
| 58 | MST1 | effector gene | effector gene; no atlas signal | fibroblast |
| 59 | TMEM258 | effector gene | effector gene; no atlas signal | fibroblast |
| 60 | SHARPIN | effector gene | effector gene; no atlas signal | fibroblast |
| 61 | PDLIM5 | effector gene | effector gene; no atlas signal | macrophage |
| 62 | NFKBIA | genetics + atlas | GWAS 0.84; atlas confirmed | monocyte |
| 63 | PTPN2 | genetics + atlas | GWAS 0.81; atlas confirmed | macrophage |
| 64 | TRIM22 | genetics + atlas | rare variant; atlas confirmed | monocyte |
| 65 | FMNL2 | genetics + atlas | rare variant; atlas confirmed | macrophage |
| 66 | SYK | genetics + atlas | rare variant; atlas confirmed | macrophage |
| 67 | IRF1 | genetics + atlas | GWAS 0.64; atlas confirmed | monocyte |
| 68 | PTPRC | genetics + atlas | GWAS 0.62; atlas confirmed | monocyte |
| 69 | NFKB1 | genetics + atlas | GWAS 0.62; atlas confirmed | monocyte |
| 70 | CIITA | genetics + atlas | GWAS 0.60; atlas confirmed | macrophage |
| 71 | APOE | genetics + atlas | GWAS 0.59; atlas confirmed | fibroblast |
| 72 | AKAP11 | genetics + atlas | GWAS 0.58; atlas confirmed | macrophage |
| 73 | FCGR2A | genetics + atlas | GWAS 0.57; atlas confirmed | monocyte |
| 74 | LITAF | genetics + atlas | GWAS 0.57; atlas confirmed | monocyte |
| 75 | SP110 | genetics + atlas | GWAS 0.57; atlas confirmed | monocyte |
| 76 | RNASET2 | genetics + atlas | GWAS 0.57; atlas confirmed | macrophage |
| 77 | CPEB4 | genetics + atlas | GWAS 0.56; atlas confirmed | monocyte |
| 78 | PRKCB | genetics + atlas | GWAS 0.54; atlas confirmed | monocyte |
| 79 | FOXP1 | genetics + atlas | GWAS 0.54; atlas confirmed | monocyte |
| 80 | CUL1 | genetics + atlas | GWAS 0.51; atlas confirmed | macrophage |
| 81 | S100A8 | single source (atlas) | atlas confirmed | monocyte |
| 82 | GPR35 | single source (GWAS) | GWAS 0.89; no atlas signal | macrophage |
| 83 | S100A9 | single source (atlas) | atlas confirmed | monocyte |
| 84 | LACC1 | single source (GWAS) | GWAS 0.85; atlas partial | macrophage |
| 85 | G0S2 | single source (atlas) | atlas confirmed | monocyte |
| 86 | CD40 | single source (GWAS) | GWAS 0.81; atlas partial | macrophage |
| 87 | CXCL1 | single source (atlas) | atlas confirmed | fibroblast |
| 88 | SH2B3 | single source (GWAS) | GWAS 0.81; atlas partial | macrophage |
| 89 | ADGRE2 | single source (atlas) | atlas confirmed | monocyte |
| 90 | JAZF1 | single source (GWAS) | GWAS 0.81; no atlas signal | fibroblast |
| 91 | GK | single source (atlas) | atlas confirmed | monocyte |
| 92 | FOSL2 | single source (GWAS) | GWAS 0.80; atlas partial | monocyte |
| 93 | FCGR3A | single source (atlas) | atlas confirmed | monocyte |
| 94 | CDKAL1 | single source (GWAS) | GWAS 0.80; atlas partial | macrophage |
| 95 | IDO1 | single source (atlas) | atlas confirmed | macrophage |
| 96 | IFNGR2 | single source (GWAS) | GWAS 0.78; atlas partial | monocyte |
| 97 | CXCL9 | single source (atlas) | atlas confirmed | macrophage |
| 98 | NKX2-3 | single source (GWAS) | GWAS 0.78; no atlas signal | fibroblast |
| 99 | MMP12 | single source (atlas) | atlas confirmed | macrophage |
| 100 | RUNX3 | single source (GWAS) | GWAS 0.77; atlas partial | macrophage |
