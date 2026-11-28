# Public record first (branch `leif`)

Rank Crohn's disease targets from published clinical and genetic evidence, then let the single-cell atlas confirm, scope and nominate.

Run: `pipeline/run.sh` (all steps) or `pipeline/run.sh 13 14`. Inputs and versions: `sources/sources.tsv`.

## Steps

| # | File | Does | Output |
|---|---|---|---|
| 01 | `01_open_targets.py` | Open Targets associations for IBD, Crohn's disease, ulcerative colitis | 12,057 genes |
| 02 | `02_negatives.py` | Non-targets: pseudogenes, non-coding, antibody and T-cell receptor segments, ribosomal, histone, mitochondrial | 26,473 hard; 3,435 soft flags |
| 03 | `03_genetics.py` | Open Targets genetic evidence split by source | 903 genes with Crohn's GWAS evidence |
| 04 | `04_ctgov_trials.py` | Every Crohn's drug trial, ClinicalTrials.gov | 833 trials |
| 05 | `05_amass_trials.py` | Trial drugs to mechanism targets, Amass | 569 drugs |
| 06 | `06_clinical_targets.py` | Drop broad and supportive drugs; verdict per target from trial outcomes | 90 targets |
| 07 | `07_paper_evidence.py` | Atlas paper's differential expression, replicated in both cohorts | 659 genes |
| 08 | `08_pseudobulk.py` | Sum counts per donor and cell type | 16,511 profiles |
| 09 | `09_de_inputs.py` | Differential expression inputs: 5 cell groups, per cohort, 10 label permutations | 39 designs |
| 10 | `10_de_splits.py` | 10 random half-splits per group | 100 designs |
| 11 | `11_run_de.sh` | PyDESeq2 via ClawBio, `~ sex + age + cohort + condition` | 139 fits |
| 12 | `12_stability.py` | Share of splits where a gene holds in both halves | per-gene score |
| 13 | `13_compile.py` | One row per gene, one column per list, cell-type scope | 8,892 genes |
| 14 | `14_rank.py` | Filter, tier, cut to 100 | `results/top100.csv` |
| 15 | `15_verify_targets.py` | Audit: drugs, IBD trials and published results per gene, Amass | 142 gene-drug pairs |

## Candidate lists (step 13)

| List | What it is | Genes | In scope |
|---|---|---|---|
| Clinical trials | Targets of disease-directed drugs tested in Crohn's disease | 90 | 55 |
| Open Targets top 500 | Top 500 genes by Open Targets' overall Crohn's disease score | 496 | 368 |
| GWAS | Genes Open Targets links to a Crohn's disease GWAS signal | 889 | 617 |
| Rare variant | Genes where rare, usually damaging variants cause or raise risk of IBD (ClinVar, gene-burden tests, Genomics England panels, Orphanet, ClinGen) | 48 | 32 |
| Effector genes | 45 genes the atlas authors curated at IBD GWAS loci: a fine-mapped coding variant, functional follow-up, or a pathway an IBD drug already hits (Krzak 2026, Fig. 4) | 45 | 36 |
| Atlas paper differential expression | Inflamed Crohn's disease vs healthy, per-cell mixed model, significant in both cohorts with the same sign (Krzak 2026, Supp. Table 4) | 659 | 649 |
| Our differential expression | Same contrast, per-donor pseudobulk, FDR 5%, any focus cell group | 7,922 | 7,012 |
| Focus-specific expression | At least twice the level of every other lineage in fibroblasts, macrophages or monocytes | 1,552 | 1,552 |

In scope: at least 3 counts per million in fibroblasts, macrophages or monocytes, and at least a quarter of the level in the highest other lineage.

GWAS data: Open Targets "GWAS credible sets", release 26.09. It covers 98 Crohn's disease GWAS (GWAS Catalog studies, FinnGen R12, UK Biobank), fine-maps each signal, assigns it to genes with its locus-to-gene model, and gives one score per gene from 0 to 1.

Prior evidence only 495 genes, atlas only 7,852, both 545.

## Clinical verdicts (step 06)

Dropped before scoring: broad conventional drugs (aminosalicylates, steroids, thiopurines, methotrexate, calcineurin inhibitors), drugs with more than 5 targets, and supportive or comorbidity drugs (analgesics, antihistamines, statins, bisphosphonates, growth factors, GLP-1 class).

| Verdict | Targets |
|---|---|
| Approved in Crohn's disease (designed target) | 6: TNF, IL12B, IL23A, ITGA4, ITGB7, JAK1 |
| Approved drug, secondary target | 5 |
| Active phase 2-3 | 18 |
| Phase 2-3 done, outcome not recorded | 23 |
| Failed on efficacy (excluded) | 22 |
| Mixed | 1: CCR9 |
| Phase 1 only | 15 |

Failed = a registry stop reason citing efficacy or futility, or a drug in `sources/known_negative_trials.tsv` (each row checked against its published result, PMID given).

Step 15 audits every top-100 gene. Flags raised, not acted on: OSMR (vixarelimab stopped for futility in ulcerative colitis), IL2RA (blocking antibodies failed in ulcerative colitis; activating drugs in trials), TYK2 (deucravacitinib failed; others in trials). See `results/verify_targets.tsv`.

## Differential expression robustness (steps 09-12)

Contrast: inflamed Crohn's disease vs healthy donors.

| Group | Donors healthy / inflamed | Up | Down | Replicated across cohorts | Stable in 80% of splits | Paper's replicated genes recovered |
|---|---|---|---|---|---|---|
| Fibroblast | 104 / 48 | 393 | 264 | 22% | 417 of 1,616 | 89 / 90 |
| Macrophage, pooled | 222 / 64 | 712 | 1,002 | 56% | 2,638 of 6,761 | n/a |
| Macrophage CD163-lo | 177 / 60 | 197 | 28 | 32% | 210 of 602 | 102 / 102 |
| Macrophage CD163-hi | 148 / 57 | 462 | 356 | 48% | 1,301 of 3,782 | 249 / 249 |
| Macrophage ITGA4+ | 93 / 60 | 200 | 216 | 37% | 401 of 1,863 | 208 / 223 |

Shuffled labels: median 0 significant genes (max 23) against 1,616 and 6,761 real. Direction agrees with the paper for every shared gene. Monocytes: too few healthy donors to test.

Atlas confirmed = same direction in the paper's per-cell model and our pseudobulk, both replicated across cohorts, and stable in at least 80% of random splits. Fold-change sizes are not compared; they differ in scale between methods. 509 genes in scope, 351 of them up.

## Tiers and the cut to 100 (step 14)

Filter: not a hard negative; in scope; not failed on efficacy.

| Tier | Meaning | In pool | In top 100 |
|---|---|---|---|
| 1 Approved | Designed target of a drug approved for Crohn's disease | 6 | 6 |
| 2 Clinical | Target of a disease-directed drug that reached phase 2 in Crohn's disease and has not failed | 23 | 23 |
| 3 Effector gene | Curated causal gene at an IBD GWAS locus | 32 | 32 |
| 4 Genetics + atlas | GWAS score of 0.5 or more, or a rare variant, and atlas confirmed | 19 | 19 |
| 5 Single source | Either GWAS evidence alone or an atlas nomination alone; the two alternate | 831 | 20 |

Atlas nomination: up in inflamed tissue, atlas confirmed, no clinical or genetic evidence, and not a housekeeping or dissociation-stress gene. 241 genes qualify; ordered by our fold change.

Within tiers 1 to 4, order by score = C + G + 0.5 A, ties by Open Targets Crohn's disease score.

| Term | Value |
|---|---|
| C clinical | approved 1.0; secondary target or active trials 0.7; mixed 0.5; outcome unknown 0.4; phase 1 0.2 |
| G genetic | max of GWAS score, effector gene 1.0, rare variant 0.7 |
| A atlas | atlas confirmed 1.0; any differential expression or focus-specific expression 0.5 |

Top 100: clinical evidence 29, genetic 68, atlas confirmed 35, no atlas signal 16. All 36 in-scope effector genes are in. Shared with Open Targets' Crohn's disease top 100: 41. Highest in: macrophage 42, monocyte 40, fibroblast 18.

| Input removed | Top 100 kept |
|---|---|
| Clinical | 77 |
| Genetic | 41 |
| Atlas | 75 |
| Cell-type scope | 68 |

## Limits

- Hidden list unknown. Crohn's disease only and three cell types only are our choices; the scope filter drops IL23R, S1PR1, MADCAM1, PTPN22, FUT2.
- Trials that completed and missed their endpoint carry no stop reason; 23 targets have unknown outcome.
- Monocytes cannot nominate: no testable contrast.
- Weights and tier order are untuned. No pathway-diversity constraint. No foundation model.
- `approved_crohns_drugs.tsv`, the supportive-drug list and 9 of 25 rows in `manual_drug_target_curation.tsv` are from memory, unverified.
- Steps 01, 02, 04, 05 and 07-11 ran in a working folder, not from this layout; steps 03, 06 and 12-14 were re-run here.
- Publisher files, the atlas and raw Amass responses are not committed.

## Top 100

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
