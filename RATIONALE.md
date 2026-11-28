# Biological rationale

The atlas is Crohn's disease terminal ileum, so we rank Crohn's disease targets. Public evidence nominates; the atlas scopes and verifies.

## Filters

- Start: all 33,538 genes measured in the atlas.
- Remove non-targets: pseudogenes, non-coding, antibody and T-cell receptor segments, ribosomal, histone, mitochondrial (−6,928).
- Keep genes expressed in fibroblasts, macrophages or monocytes (−13,986). Monocytes are included because they are recruited into inflamed gut and become macrophages.
- Remove targets whose Crohn's disease trials failed on efficacy (−22).
- Remove targets that failed in ulcerative colitis with no live Crohn's disease programme (−2: OSMR, DHODH).
- Ignore trials of broad, supportive or probe drugs (833 trials → 333 counted).

## Ranking

A gene takes the first source it qualifies for.

1. Designed targets of approved Crohn's disease drugs (6).
2. Targets in Crohn's disease trials, any phase, not failed (24).
3. Curated effector genes at IBD GWAS loci, from the atlas paper (31).
4. Open Targets Crohn's disease ranking, kept only if differentially expressed between inflamed and healthy tissue (39).

## Data use

Differential expression is per-donor pseudobulk (DESeq2; sex, age, cohort). A gene counts only if it agrees in direction with the published per-cell analysis, replicates in both cohorts, and holds in 80% of random donor splits. Shuffled labels give zero hits.

## Model use

No foundation model drives the ranking. We chose measured evidence over simulated perturbation.

## Example: TNFSF15 (TL1A), rank 10

Three antibodies are in Phase 3 (tulisokibart, duvakitug, afimkibart; 12 Crohn's disease trials, 9 active). Its GWAS score is 0.91 and it ranks 15th in Open Targets for Crohn's disease. In the atlas it is highest in fibroblasts (30 counts per million, three times any other lineage), which places a clinically advanced target in a focus cell type.
