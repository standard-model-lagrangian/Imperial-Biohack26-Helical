# Public record first (branch `leif`)

Rank Crohn's disease targets from the public record: clinical trials first, then curated and GWAS genetics, then the Open Targets ranking. The single-cell atlas scopes every gene and verifies the genetic and Open Targets ones.

Run: `pipeline/run.sh` (all steps, needs the atlas and API access) or `pipeline/run.sh 00 14` (rebuilds the top 100 from the committed tables alone). Inputs and versions: `sources/sources.tsv`. Rationale: `RATIONALE.md`.

## Pipeline in brief

Filters, applied to every gene:
- Start: all atlas genes (33,538).
- Remove non-targets: pseudogenes, non-coding, antibody and T-cell receptor segments, ribosomal, histone, mitochondrial (−6,928).
- Keep only genes expressed in fibroblasts, macrophages or monocytes (−13,986; 12,624 remain).
- Remove targets whose Crohn's disease trials failed on efficacy (−22).
- Remove targets that failed in ulcerative colitis with no live Crohn's disease programme (−2: OSMR, DHODH).
- Ignore trials of broad, supportive or probe drugs (833 trials → 333 counted).

Sources, in rank order; a gene takes the first it qualifies for:
1. Designed targets of drugs approved for Crohn's disease (6).
2. Targets in Crohn's disease trials, any phase, not failed (24).
3. Curated effector genes from the atlas paper (31).
4. Open Targets Crohn's disease ranking, kept only if differentially expressed in the atlas in both the paper's analysis and ours (261 qualify; top 39 used).

Total: 100.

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
| 14 | `14_rank.py` | Filter, assign source, cut to 100 | `results/top100.csv` |
| 15 | `15_verify_targets.py` | Audit: drugs, IBD trials and published results per gene, Amass | 142 gene-drug pairs |

## Candidate lists (step 13)

| List | What it is | Genes | In scope |
|---|---|---|---|
| Clinical trials, Crohn's disease | Targets of disease-directed drugs tested in Crohn's disease | 81 | 49 |
| Clinical trials, ulcerative colitis | Same, for ulcerative colitis. Used only to exclude failures | 98 | 69 |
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

Excluded from the list: failed in Crohn's disease; or failed in ulcerative colitis without an approved or active Crohn's disease programme. The second rule removes OSMR (vixarelimab, futility) and DHODH. Ulcerative colitis trials add no targets.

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

## Sources and the cut to 100 (step 14)

Filter: not a hard negative; in scope; not failed (rule above). A gene takes the first source it qualifies for.

| # | Source | Rule | Order within | Available | In top 100 |
|---|---|---|---|---|---|
| 1 | Approved in Crohn's disease | Designed target of an approved drug | clinical + genetic score | 6 | 6 |
| 2 | Clinical, Crohn's disease | Target of a disease-directed drug in any trial phase, not failed | clinical + genetic score | 24 | 24 |
| 3 | Effector gene | Curated causal gene at an IBD GWAS locus (Krzak 2026) | Open Targets score, atlas-verified first | 31 | 31 |
| 4 | Open Targets + atlas | Any Open Targets Crohn's disease score, and atlas verified | Open Targets score | 261 | 39 |

The Open Targets overall score already contains GWAS evidence as one component, alongside literature, clinical and animal-model evidence, so GWAS is not a separate source. Of the 39 genes from source 4, 18 have a GWAS score of 0.5 or more or a rare variant.

Atlas verified: differentially expressed between inflamed Crohn's disease and healthy tissue, same direction in the paper's per-cell model and our pseudobulk, each replicated across cohorts, and stable in at least 80% of random half-splits. Either direction counts.

Sources 1 to 3 do not require atlas verification; TNF, IL12B, IL23A, JAK1 and NOD2 are not differentially expressed.

Clinical score: approved 1.0; secondary target or active trials 0.7; mixed 0.5; outcome unknown 0.4; phase 1 0.2. Genetic score: max of GWAS score, effector gene 1.0, rare variant 0.7.

Top 100: atlas verified 45 (32 up, 13 down). Effector genes in scope 36, in top 100: 35 (OSMR excluded). Shared with Open Targets' Crohn's disease top 100: 32. Source 4 reaches Open Targets rank 854. Highest in: monocyte 45, macrophage 34, fibroblast 21.

| Source removed | Top 100 kept |
|---|---|
| Clinical | 75 |
| Effector genes | 71 |
| Open Targets + atlas | 61 |
| Cell-type scope | 65 |

## Limits

- Hidden list unknown. The three-cell-type scope is our choice; it drops IL23R, S1PR1, MADCAM1, PTPN22, FUT2.
- Trials that completed and missed their endpoint carry no stop reason: 23 Crohn's disease targets have unknown outcome.
- Open Targets' score counts trials of drugs we filter as broad or supportive, so source 4 re-admits ALOX5 (mesalazine), FKBP1A (tacrolimus) and GLP2R (teduglutide).
- 18 genes in the list carry a housekeeping or dissociation-stress flag.
- Monocytes have no testable contrast; atlas verification comes from fibroblasts and macrophages.
- Order within sources is untuned. No pathway-diversity constraint. No foundation model.
- `approved_crohns_drugs.tsv`, `approved_uc_drugs.tsv`, the supportive-drug list and 9 of 25 rows in `manual_drug_target_curation.tsv` are from memory, unverified.
- Steps 01, 02, 05 and 07-11 ran in a working folder, not from this layout; steps 03, 04 (ulcerative colitis), 06 and 12-14 were re-run here.
- Publisher files, the atlas and raw Amass responses are not committed.

## Top 100

| # | Gene | Source | Evidence | Highest in |
|---|---|---|---|---|
| 1 | ITGA4 | approved in Crohn's disease | approved; effector gene; atlas verified (down) | macrophage |
| 2 | IL12B | approved in Crohn's disease | approved; GWAS 0.93; not atlas verified | macrophage |
| 3 | TNF | approved in Crohn's disease | approved; not atlas verified | macrophage |
| 4 | IL23A | approved in Crohn's disease | approved; not atlas verified | macrophage |
| 5 | ITGB7 | approved in Crohn's disease | approved; atlas verified (down) | macrophage |
| 6 | JAK1 | approved in Crohn's disease | approved; not atlas verified | monocyte |
| 7 | TYK2 | clinical, Crohn's disease | approved drug, secondary target; effector gene; not atlas verified | monocyte |
| 8 | JAK2 | clinical, Crohn's disease | approved drug, secondary target; effector gene; atlas verified (up) | macrophage |
| 9 | IL2RA | clinical, Crohn's disease | active trials; effector gene; not atlas verified | macrophage |
| 10 | TNFSF15 | clinical, Crohn's disease | active trials; GWAS 0.91; not atlas verified | fibroblast |
| 11 | CSF2RB | clinical, Crohn's disease | phase 2-3, outcome unknown; GWAS 0.60; not atlas verified | monocyte |
| 12 | ITGB1 | clinical, Crohn's disease | approved drug, secondary target; not atlas verified | fibroblast |
| 13 | JAK3 | clinical, Crohn's disease | approved drug, secondary target; not atlas verified | monocyte |
| 14 | NCBP1 | clinical, Crohn's disease | active trials; not atlas verified | macrophage |
| 15 | NCBP2 | clinical, Crohn's disease | active trials; not atlas verified | macrophage |
| 16 | IL2RG | clinical, Crohn's disease | active trials; not atlas verified | monocyte |
| 17 | IL1B | clinical, Crohn's disease | active trials; not atlas verified | monocyte |
| 18 | CD52 | clinical, Crohn's disease | active trials; not atlas verified | macrophage |
| 19 | IL1A | clinical, Crohn's disease | active trials; not atlas verified | monocyte |
| 20 | TGFBR1 | clinical, Crohn's disease | active trials; not atlas verified | macrophage |
| 21 | CSF2RA | clinical, Crohn's disease | phase 2-3, outcome unknown; not atlas verified | macrophage |
| 22 | IL6 | clinical, Crohn's disease | phase 2-3, outcome unknown; not atlas verified | fibroblast |
| 23 | CXCL10 | clinical, Crohn's disease | phase 2-3, outcome unknown; not atlas verified | macrophage |
| 24 | CX3CL1 | clinical, Crohn's disease | phase 2-3, outcome unknown; not atlas verified | fibroblast |
| 25 | RARA | clinical, Crohn's disease | phase 2-3, outcome unknown; not atlas verified | monocyte |
| 26 | IL11RA | clinical, Crohn's disease | phase 2-3, outcome unknown; not atlas verified | fibroblast |
| 27 | IL18 | clinical, Crohn's disease | phase 2-3, outcome unknown; not atlas verified | macrophage |
| 28 | LANCL2 | clinical, Crohn's disease | phase 2-3, outcome unknown; not atlas verified | fibroblast |
| 29 | PPARG | clinical, Crohn's disease | phase 1; not atlas verified | fibroblast |
| 30 | TNFSF14 | clinical, Crohn's disease | phase 1; not atlas verified | monocyte |
| 31 | STAT3 | effector gene | effector gene; atlas verified (up) | monocyte |
| 32 | NOD2 | effector gene | effector gene; not atlas verified | monocyte |
| 33 | LRRK2 | effector gene | effector gene; atlas verified (up) | monocyte |
| 34 | IL10 | effector gene | effector gene; not atlas verified | macrophage |
| 35 | SMAD3 | effector gene | effector gene; not atlas verified | fibroblast |
| 36 | ITGAV | effector gene | effector gene; atlas verified (up) | fibroblast |
| 37 | TAGAP | effector gene | effector gene; not atlas verified | monocyte |
| 38 | SP140 | effector gene | effector gene; not atlas verified | monocyte |
| 39 | ATG16L1 | effector gene | effector gene; not atlas verified | macrophage |
| 40 | ADCY7 | effector gene | effector gene; not atlas verified | macrophage |
| 41 | MST1 | effector gene | effector gene; not atlas verified | fibroblast |
| 42 | SLC39A8 | effector gene | effector gene; not atlas verified | macrophage |
| 43 | CARD9 | effector gene | effector gene; not atlas verified | macrophage |
| 44 | IL18RAP | effector gene | effector gene; not atlas verified | monocyte |
| 45 | NCF4 | effector gene | effector gene; not atlas verified | monocyte |
| 46 | TNFAIP3 | effector gene | effector gene; not atlas verified | monocyte |
| 47 | ATG4C | effector gene | effector gene; not atlas verified | macrophage |
| 48 | IFIH1 | effector gene | effector gene; not atlas verified | monocyte |
| 49 | ETS2 | effector gene | effector gene; not atlas verified | monocyte |
| 50 | PPIF | effector gene | effector gene; not atlas verified | monocyte |
| 51 | TMEM258 | effector gene | effector gene; not atlas verified | fibroblast |
| 52 | SDF2L1 | effector gene | effector gene; not atlas verified | macrophage |
| 53 | IL10RA | effector gene | effector gene; not atlas verified | macrophage |
| 54 | SHARPIN | effector gene | effector gene; not atlas verified | fibroblast |
| 55 | PTAFR | effector gene | effector gene; not atlas verified | monocyte |
| 56 | CCR7 | effector gene | effector gene; not atlas verified | macrophage |
| 57 | RELA | effector gene | effector gene; not atlas verified | monocyte |
| 58 | SLAMF8 | effector gene | effector gene; not atlas verified | macrophage |
| 59 | DOK2 | effector gene | effector gene; not atlas verified | macrophage |
| 60 | PDLIM5 | effector gene | effector gene; not atlas verified | macrophage |
| 61 | PLCG2 | effector gene | effector gene; not atlas verified | fibroblast |
| 62 | NFKBIA | Open Targets + atlas | GWAS 0.84; Open Targets rank 22; atlas verified (up) | monocyte |
| 63 | PTPN2 | Open Targets + atlas | GWAS 0.81; Open Targets rank 26; atlas verified (up) | macrophage |
| 64 | TRIM22 | Open Targets + atlas | rare variant; Open Targets rank 37; atlas verified (up) | monocyte |
| 65 | IRF1 | Open Targets + atlas | GWAS 0.64; Open Targets rank 85; atlas verified (up) | monocyte |
| 66 | PTPRC | Open Targets + atlas | GWAS 0.62; Open Targets rank 92; atlas verified (up) | monocyte |
| 67 | NFKB1 | Open Targets + atlas | GWAS 0.62; Open Targets rank 96; atlas verified (up) | monocyte |
| 68 | ALOX5 | Open Targets + atlas | Open Targets rank 108; atlas verified (down) | monocyte |
| 69 | CIITA | Open Targets + atlas | GWAS 0.60; Open Targets rank 121; atlas verified (down) | macrophage |
| 70 | APOE | Open Targets + atlas | GWAS 0.59; Open Targets rank 131; atlas verified (up) | fibroblast |
| 71 | FCGR2A | Open Targets + atlas | GWAS 0.57; Open Targets rank 135; atlas verified (up) | monocyte |
| 72 | AKAP11 | Open Targets + atlas | GWAS 0.58; Open Targets rank 139; atlas verified (down) | macrophage |
| 73 | RNASET2 | Open Targets + atlas | GWAS 0.57; Open Targets rank 143; atlas verified (down) | macrophage |
| 74 | LITAF | Open Targets + atlas | GWAS 0.57; Open Targets rank 145; atlas verified (up) | monocyte |
| 75 | SP110 | Open Targets + atlas | GWAS 0.57; Open Targets rank 152; atlas verified (up) | monocyte |
| 76 | CPEB4 | Open Targets + atlas | GWAS 0.56; Open Targets rank 163; atlas verified (up) | monocyte |
| 77 | PRKCB | Open Targets + atlas | GWAS 0.54; Open Targets rank 179; atlas verified (up) | monocyte |
| 78 | FOXP1 | Open Targets + atlas | GWAS 0.54; Open Targets rank 182; atlas verified (down) | monocyte |
| 79 | CUL1 | Open Targets + atlas | GWAS 0.51; Open Targets rank 203; atlas verified (up) | macrophage |
| 80 | UBE2L3 | Open Targets + atlas | GWAS 0.48; Open Targets rank 220; atlas verified (up) | macrophage |
| 81 | SKAP2 | Open Targets + atlas | GWAS 0.48; Open Targets rank 228; atlas verified (up) | monocyte |
| 82 | FOXO1 | Open Targets + atlas | GWAS 0.45; Open Targets rank 261; atlas verified (down) | macrophage |
| 83 | FMNL2 | Open Targets + atlas | rare variant; Open Targets rank 280; atlas verified (up) | macrophage |
| 84 | ACTN1 | Open Targets + atlas | GWAS 0.35; Open Targets rank 326; atlas verified (down) | monocyte |
| 85 | CREM | Open Targets + atlas | GWAS 0.32; Open Targets rank 351; atlas verified (up) | monocyte |
| 86 | VCAM1 | Open Targets + atlas | GWAS 0.31; Open Targets rank 359; atlas verified (up) | fibroblast |
| 87 | HMGB1 | Open Targets + atlas | GWAS 0.28; Open Targets rank 387; atlas verified (down) | fibroblast |
| 88 | MCL1 | Open Targets + atlas | GWAS 0.24; Open Targets rank 423; atlas verified (up) | monocyte |
| 89 | FKBP1A | Open Targets + atlas | Open Targets rank 499; atlas verified (up) | monocyte |
| 90 | GLP2R | Open Targets + atlas | Open Targets rank 519; atlas verified (down) | fibroblast |
| 91 | EPSTI1 | Open Targets + atlas | GWAS 0.14; Open Targets rank 575; atlas verified (up) | monocyte |
| 92 | IL6ST | Open Targets + atlas | GWAS 0.12; Open Targets rank 629; atlas verified (up) | fibroblast |
| 93 | S100A8 | Open Targets + atlas | Open Targets rank 669; atlas verified (up) | monocyte |
| 94 | S100A9 | Open Targets + atlas | Open Targets rank 672; atlas verified (up) | monocyte |
| 95 | PGK1 | Open Targets + atlas | Open Targets rank 687; atlas verified (up) | monocyte |
| 96 | FPR1 | Open Targets + atlas | Open Targets rank 753; atlas verified (up) | monocyte |
| 97 | TRAF3 | Open Targets + atlas | Open Targets rank 761; atlas verified (up) | monocyte |
| 98 | CXCL1 | Open Targets + atlas | Open Targets rank 795; atlas verified (up) | fibroblast |
| 99 | POSTN | Open Targets + atlas | Open Targets rank 800; atlas verified (down) | fibroblast |
| 100 | ADAMDEC1 | Open Targets + atlas | Open Targets rank 854; atlas verified (down) | fibroblast |
