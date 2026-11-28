# Public record first (branch `leif`)

Rank Crohn's disease targets from published clinical and genetic evidence, then let the single-cell atlas confirm, scope and nominate.

Run: `pipeline/run.sh` (all steps) or `pipeline/run.sh 13 14`. Inputs and versions: `sources/sources.tsv`.

## Steps

| # | File | Does | Output |
|---|---|---|---|
| 01 | `01_open_targets.py` | Open Targets associations for IBD, Crohn's disease, ulcerative colitis | 12,057 genes |
| 02 | `02_negatives.py` | Non-targets: pseudogenes, non-coding, antibody and T-cell receptor segments, ribosomal, histone, mitochondrial | 26,473 hard; 3,435 soft flags |
| 03 | `03_genetics.py` | Open Targets genetic evidence split by source | 903 genes with Crohn's GWAS evidence |
| 04 | `04_ctgov_trials.py` | Every Crohn's disease and ulcerative colitis drug trial, ClinicalTrials.gov | 833 + 896 trials |
| 05 | `05_amass_trials.py` | Trial drugs to mechanism targets, Amass | 569 drugs |
| 06 | `06_clinical_targets.py` | Drop broad and supportive drugs; verdict per target from trial outcomes, per disease | 81 + 98 targets |
| 07 | `07_paper_evidence.py` | Atlas paper's differential expression, replicated in both cohorts | 659 genes |
| 08 | `08_pseudobulk.py` | Sum counts per donor and cell type | 16,511 profiles |
| 09 | `09_de_inputs.py` | Differential expression inputs: 5 cell groups, per cohort, 10 label permutations | 39 designs |
| 10 | `10_de_splits.py` | 10 random half-splits per group | 100 designs |
| 11 | `11_run_de.sh` | PyDESeq2 via ClawBio, `~ sex + age + cohort + condition` | 139 fits |
| 12 | `12_stability.py` | Share of splits where a gene holds in both halves | per-gene score |
| 13 | `13_compile.py` | One row per gene, one column per list, cell-type scope | 8,898 genes |
| 14 | `14_rank.py` | Filter, tier, cut to 100 | `results/top100.csv` |
| 15 | `15_verify_targets.py` | Audit: drugs, IBD trials and published results per gene, Amass | 142 gene-drug pairs |

## Candidate lists (step 13)

| List | What it is | Genes | In scope |
|---|---|---|---|
| Clinical trials, Crohn's disease | Targets of disease-directed drugs tested in Crohn's disease | 81 | 49 |
| Clinical trials, ulcerative colitis | Same, for ulcerative colitis | 98 | 69 |
| Open Targets top 500 | Top 500 genes by Open Targets' overall Crohn's disease score | 496 | 368 |
| GWAS | Genes Open Targets links to a Crohn's disease GWAS signal | 889 | 617 |
| Rare variant | Genes where rare, usually damaging variants cause or raise risk of IBD (ClinVar, gene-burden tests, Genomics England panels, Orphanet, ClinGen) | 48 | 32 |
| Effector genes | 45 genes the atlas authors curated at IBD GWAS loci: a fine-mapped coding variant, functional follow-up, or a pathway an IBD drug already hits (Krzak 2026, Fig. 4) | 45 | 36 |
| Atlas paper differential expression | Inflamed Crohn's disease vs healthy, per-cell mixed model, significant in both cohorts with the same sign (Krzak 2026, Supp. Table 4) | 659 | 649 |
| Our differential expression | Same contrast, per-donor pseudobulk, FDR 5%, any focus cell group | 7,922 | 7,012 |
| Focus-specific expression | At least twice the level of every other lineage in fibroblasts, macrophages or monocytes | 1,552 | 1,552 |

In scope: at least 3 counts per million in fibroblasts, macrophages or monocytes, and at least a quarter of the level in the highest other lineage.

GWAS data: Open Targets "GWAS credible sets", release 26.09. It covers 98 Crohn's disease GWAS (GWAS Catalog studies, FinnGen R12, UK Biobank), fine-maps each signal, assigns it to genes with its locus-to-gene model, and gives one score per gene from 0 to 1.

Prior evidence only 501 genes, atlas only 7,840, both 557.

## Clinical verdicts (step 06)

Trial coverage: Amass holds 488 of 514 Crohn's disease and 546 of 549 ulcerative colitis phase 2-3 drug trials listed on ClinicalTrials.gov.

Dropped before scoring: broad conventional drugs (aminosalicylates, steroids, thiopurines, methotrexate, calcineurin inhibitors), drugs with more than 5 targets, supportive or comorbidity drugs (analgesics, antihistamines, statins, bisphosphonates, growth factors, GLP-1 class) and probe drugs from interaction studies (caffeine, dextromethorphan, warfarin).

| Verdict | Crohn's disease | Ulcerative colitis |
|---|---|---|
| Approved (designed target) | 6 | 8 |
| Approved drug, secondary target | 5 | 5 |
| Active phase 2-3 | 16 | 12 |
| Phase 2-3 done, outcome not recorded | 23 | 40 |
| Failed on efficacy | 22 | 20 |
| Mixed | 1 | 0 |
| Phase 1 only | 8 | 13 |

Failed = a registry stop reason citing efficacy or futility, or a drug in `sources/known_negative_trials.tsv` (each row checked against its published result, PMID given).

Excluded from the list: failed in Crohn's disease; or failed in ulcerative colitis without an approved or active Crohn's disease programme. The second rule removes OSMR (vixarelimab, futility) and DHODH.

Step 15 audits every top-100 gene against drugs, IBD trials and published results. Flags not acted on: IL2RA (blocking antibodies and an activating drug both failed in ulcerative colitis; kept for its active Crohn's disease trials), TYK2 (deucravacitinib failed; others in trials). See `results/verify_targets.tsv`.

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

Filter: not a hard negative; in scope; not failed (rule above). No gene enters on GWAS evidence alone.

| Tier | Meaning | In pool | In top 100 |
|---|---|---|---|
| 1 Approved | Designed target of a drug approved for Crohn's disease | 6 | 6 |
| 2 Clinical | Target of a disease-directed drug tested in Crohn's disease, any phase, not failed | 24 | 24 |
| 3 Clinical in ulcerative colitis + atlas | Same for ulcerative colitis, and differentially expressed in our data in both cohorts | 6 | 6 |
| 4 Effector gene | Curated causal gene at an IBD GWAS locus | 31 | 31 |
| 5 Genetics + atlas | GWAS score of 0.5 or more, or a rare variant, and atlas confirmed | 19 | 19 |
| 6 Atlas + literature | Atlas nomination, ordered by the number of IBD papers naming the gene | 241 | 14 |

Atlas nomination: up in inflamed tissue, atlas confirmed, no clinical or genetic evidence, and not a housekeeping or dissociation-stress gene.

Literature: Amass BiomedCore, query "<gene> inflammatory bowel disease Crohn colitis", 8 papers per gene, counted only if the title or abstract names the gene (`results/gene_literature.tsv`).

Within tiers 1 to 5, order by score = C + G + 0.5 A, ties by Open Targets Crohn's disease score.

| Term | Value |
|---|---|
| C clinical | approved 1.0; secondary target or active trials 0.7; mixed 0.5; outcome unknown 0.4; phase 1 0.2 |
| G genetic | max of GWAS score, effector gene 1.0, rare variant 0.7 |
| A atlas | atlas confirmed 1.0; any differential expression or focus-specific expression 0.5 |

Top 100: clinical evidence 36, genetic 59, atlas confirmed 39, no atlas signal 13. Effector genes in scope 36, in top 100: 35 (OSMR excluded). Shared with Open Targets' Crohn's disease top 100: 34. Highest in: monocyte 44, macrophage 39, fibroblast 17.

| Input removed | Top 100 kept |
|---|---|
| Clinical | 68 |
| Genetic | 60 |
| Atlas | 61 |
| Cell-type scope | 65 |

## Limits

- Hidden list unknown. The three-cell-type scope is our choice; it drops IL23R, S1PR1, MADCAM1, PTPN22, FUT2.
- Trials that completed and missed their endpoint carry no stop reason: 23 Crohn's disease and 40 ulcerative colitis targets have unknown outcome. In tier 3 only MAP3K8 is in an active trial; the other five are unknown or phase 1.
- Literature counts favour well-studied genes; 25 of 241 atlas nominations were not searched.
- Monocytes cannot nominate: no testable contrast.
- Weights and tier order are untuned. No pathway-diversity constraint. No foundation model.
- `approved_crohns_drugs.tsv`, `approved_uc_drugs.tsv`, the supportive-drug list and 9 of 25 rows in `manual_drug_target_curation.tsv` are from memory, unverified.
- Steps 01, 02, 05 and 07-11 ran in a working folder, not from this layout; steps 03, 04 (ulcerative colitis), 06 and 12-14 were re-run here.
- Publisher files, the atlas and raw Amass responses are not committed.

## Top 100

| # | Gene | Tier | Evidence | Highest in |
|---|---|---|---|---|
| 1 | ITGA4 | approved | Crohn's: approved; effector gene; atlas confirmed | macrophage |
| 2 | IL12B | approved | Crohn's: approved; GWAS 0.93; no atlas signal | macrophage |
| 3 | ITGB7 | approved | Crohn's: approved; atlas confirmed | macrophage |
| 4 | TNF | approved | Crohn's: approved; atlas partial | macrophage |
| 5 | IL23A | approved | Crohn's: approved; atlas partial | macrophage |
| 6 | JAK1 | approved | Crohn's: approved; atlas partial | monocyte |
| 7 | JAK2 | clinical | Crohn's: approved drug, secondary target; effector gene; atlas confirmed | macrophage |
| 8 | IL2RA | clinical | Crohn's: active trials; effector gene; atlas partial | macrophage |
| 9 | TNFSF15 | clinical | Crohn's: active trials; GWAS 0.91; atlas partial | fibroblast |
| 10 | TYK2 | clinical | Crohn's: approved drug, secondary target; effector gene; no atlas signal | monocyte |
| 11 | CSF2RB | clinical | Crohn's: phase 2-3, outcome unknown; GWAS 0.60; atlas partial | monocyte |
| 12 | ITGB1 | clinical | Crohn's: approved drug, secondary target; atlas partial | fibroblast |
| 13 | JAK3 | clinical | Crohn's: approved drug, secondary target; atlas partial | monocyte |
| 14 | NCBP1 | clinical | Crohn's: active trials; atlas partial | macrophage |
| 15 | IL2RG | clinical | Crohn's: active trials; atlas partial | monocyte |
| 16 | IL1B | clinical | Crohn's: active trials; atlas partial | monocyte |
| 17 | CD52 | clinical | Crohn's: active trials; atlas partial | macrophage |
| 18 | IL1A | clinical | Crohn's: active trials; atlas partial | monocyte |
| 19 | TGFBR1 | clinical | Crohn's: active trials; atlas partial | macrophage |
| 20 | NCBP2 | clinical | Crohn's: active trials; no atlas signal | macrophage |
| 21 | CSF2RA | clinical | Crohn's: phase 2-3, outcome unknown; atlas partial | macrophage |
| 22 | IL6 | clinical | Crohn's: phase 2-3, outcome unknown; atlas partial | fibroblast |
| 23 | CXCL10 | clinical | Crohn's: phase 2-3, outcome unknown; atlas partial | macrophage |
| 24 | RARA | clinical | Crohn's: phase 2-3, outcome unknown; atlas partial | monocyte |
| 25 | IL11RA | clinical | Crohn's: phase 2-3, outcome unknown; atlas partial | fibroblast |
| 26 | IL18 | clinical | Crohn's: phase 2-3, outcome unknown; atlas partial | macrophage |
| 27 | TNFSF14 | clinical | Crohn's: phase 1; atlas partial | monocyte |
| 28 | CX3CL1 | clinical | Crohn's: phase 2-3, outcome unknown; no atlas signal | fibroblast |
| 29 | LANCL2 | clinical | Crohn's: phase 2-3, outcome unknown; no atlas signal | fibroblast |
| 30 | PPARG | clinical | Crohn's: phase 1; no atlas signal | fibroblast |
| 31 | MAP3K8 | clinical in ulcerative colitis + atlas | ulcerative colitis: active trials; GWAS 0.72; atlas partial | monocyte |
| 32 | PTGER4 | clinical in ulcerative colitis + atlas | ulcerative colitis: phase 2-3, outcome unknown; GWAS 0.70; atlas partial | fibroblast |
| 33 | GPR84 | clinical in ulcerative colitis + atlas | ulcerative colitis: phase 2-3, outcome unknown; atlas partial | monocyte |
| 34 | ADORA3 | clinical in ulcerative colitis + atlas | ulcerative colitis: phase 2-3, outcome unknown; atlas partial | macrophage |
| 35 | ITGA2 | clinical in ulcerative colitis + atlas | ulcerative colitis: phase 2-3, outcome unknown; atlas partial | fibroblast |
| 36 | SIRT1 | clinical in ulcerative colitis + atlas | ulcerative colitis: phase 1; atlas partial | macrophage |
| 37 | STAT3 | effector gene | effector gene; atlas confirmed | monocyte |
| 38 | LRRK2 | effector gene | effector gene; atlas confirmed | monocyte |
| 39 | ITGAV | effector gene | effector gene; atlas confirmed | fibroblast |
| 40 | NOD2 | effector gene | effector gene; atlas partial | monocyte |
| 41 | IL10 | effector gene | effector gene; atlas partial | macrophage |
| 42 | TAGAP | effector gene | effector gene; atlas partial | monocyte |
| 43 | SP140 | effector gene | effector gene; atlas partial | monocyte |
| 44 | SLC39A8 | effector gene | effector gene; atlas partial | macrophage |
| 45 | CARD9 | effector gene | effector gene; atlas partial | macrophage |
| 46 | IL18RAP | effector gene | effector gene; atlas partial | monocyte |
| 47 | NCF4 | effector gene | effector gene; atlas partial | monocyte |
| 48 | TNFAIP3 | effector gene | effector gene; atlas partial | monocyte |
| 49 | ATG4C | effector gene | effector gene; atlas partial | macrophage |
| 50 | IFIH1 | effector gene | effector gene; atlas partial | monocyte |
| 51 | ETS2 | effector gene | effector gene; atlas partial | monocyte |
| 52 | PPIF | effector gene | effector gene; atlas partial | monocyte |
| 53 | SDF2L1 | effector gene | effector gene; atlas partial | macrophage |
| 54 | IL10RA | effector gene | effector gene; atlas partial | macrophage |
| 55 | PTAFR | effector gene | effector gene; atlas partial | monocyte |
| 56 | CCR7 | effector gene | effector gene; atlas partial | macrophage |
| 57 | RELA | effector gene | effector gene; atlas partial | monocyte |
| 58 | SLAMF8 | effector gene | effector gene; atlas partial | macrophage |
| 59 | DOK2 | effector gene | effector gene; atlas partial | macrophage |
| 60 | PLCG2 | effector gene | effector gene; atlas partial | fibroblast |
| 61 | SMAD3 | effector gene | effector gene; no atlas signal | fibroblast |
| 62 | ATG16L1 | effector gene | effector gene; no atlas signal | macrophage |
| 63 | ADCY7 | effector gene | effector gene; no atlas signal | macrophage |
| 64 | MST1 | effector gene | effector gene; no atlas signal | fibroblast |
| 65 | TMEM258 | effector gene | effector gene; no atlas signal | fibroblast |
| 66 | SHARPIN | effector gene | effector gene; no atlas signal | fibroblast |
| 67 | PDLIM5 | effector gene | effector gene; no atlas signal | macrophage |
| 68 | NFKBIA | genetics + atlas | GWAS 0.84; atlas confirmed | monocyte |
| 69 | PTPN2 | genetics + atlas | GWAS 0.81; atlas confirmed | macrophage |
| 70 | TRIM22 | genetics + atlas | rare variant; atlas confirmed | monocyte |
| 71 | FMNL2 | genetics + atlas | rare variant; atlas confirmed | macrophage |
| 72 | SYK | genetics + atlas | rare variant; atlas confirmed | macrophage |
| 73 | IRF1 | genetics + atlas | GWAS 0.64; atlas confirmed | monocyte |
| 74 | PTPRC | genetics + atlas | GWAS 0.62; atlas confirmed | monocyte |
| 75 | NFKB1 | genetics + atlas | GWAS 0.62; atlas confirmed | monocyte |
| 76 | CIITA | genetics + atlas | GWAS 0.60; atlas confirmed | macrophage |
| 77 | APOE | genetics + atlas | GWAS 0.59; atlas confirmed | fibroblast |
| 78 | AKAP11 | genetics + atlas | GWAS 0.58; atlas confirmed | macrophage |
| 79 | FCGR2A | genetics + atlas | GWAS 0.57; atlas confirmed | monocyte |
| 80 | LITAF | genetics + atlas | GWAS 0.57; atlas confirmed | monocyte |
| 81 | SP110 | genetics + atlas | GWAS 0.57; atlas confirmed | monocyte |
| 82 | RNASET2 | genetics + atlas | GWAS 0.57; atlas confirmed | macrophage |
| 83 | CPEB4 | genetics + atlas | GWAS 0.56; atlas confirmed | monocyte |
| 84 | PRKCB | genetics + atlas | GWAS 0.54; atlas confirmed | monocyte |
| 85 | FOXP1 | genetics + atlas | GWAS 0.54; atlas confirmed | monocyte |
| 86 | CUL1 | genetics + atlas | GWAS 0.51; atlas confirmed | macrophage |
| 87 | S100A8 | atlas + literature | atlas confirmed; 8 IBD papers | monocyte |
| 88 | S100A9 | atlas + literature | atlas confirmed; 8 IBD papers | monocyte |
| 89 | CXCL9 | atlas + literature | atlas confirmed; 8 IBD papers | macrophage |
| 90 | GBP5 | atlas + literature | atlas confirmed; 8 IBD papers | monocyte |
| 91 | HIF1A | atlas + literature | atlas confirmed; 8 IBD papers | monocyte |
| 92 | PFKFB3 | atlas + literature | atlas confirmed; 8 IBD papers | monocyte |
| 93 | FPR1 | atlas + literature | atlas confirmed; 8 IBD papers | monocyte |
| 94 | GCA | atlas + literature | atlas confirmed; 8 IBD papers | monocyte |
| 95 | CD68 | atlas + literature | atlas confirmed; 8 IBD papers | macrophage |
| 96 | CXCL1 | atlas + literature | atlas confirmed; 7 IBD papers | fibroblast |
| 97 | STAT1 | atlas + literature | atlas confirmed; 7 IBD papers | monocyte |
| 98 | CYBB | atlas + literature | atlas confirmed; 7 IBD papers | macrophage |
| 99 | FCGR3A | atlas + literature | atlas confirmed; 6 IBD papers | monocyte |
| 100 | MMP12 | atlas + literature | atlas confirmed; 6 IBD papers | macrophage |
