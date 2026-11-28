# Run 1: Geneformer-only ranking (28 Nov 2026, ~19:49)

Produced by the foundation-model target-ranking pipeline (`pipeline/s00`–`s43`) on the H100 box. scGPT was stopped part-way (too slow with the old code), so the model layer here uses Geneformer only.

This replaces an earlier version of the same run (19:38) that had a scoring bug: pandas read the edit role `null` as missing, so the 525 random-gene controls were lost and no knockout, knockdown or overexpression edit could earn model support. Fixed in `s20`, `s30`, `runner` and `s12` (`keep_default_na=False`).

| File | What |
|---|---|
| `top100.csv` | Submission format: `rank,gene` (100 rows) |
| `top100_annotated.csv` | Per gene: tier, cell types, direction, mechanism, IBD pathways, evidence layers, model score, druggability |
| `evaluation.csv` | Offline check on 49 held-out clinical targets and pathway coverage, vs the DE baseline |

Offline evaluation (data + model vs DE baseline): 9 vs 2 held-out hits, AP@100 0.041 vs 0.002, weighted IBD pathway coverage 95% vs 56%.

Geneformer screen: 721 candidate genes tested; 211 edits beat the random-gene controls (z > 2); 53 genes have strong model support, 16 stand out (JAK–STAT, TNF/TL1A/NF-κB, OSMR/IL6ST, and new fibroblast knockout hits such as CD63, HGF, NAMPT, HIF1A). 19 of the 100 have model support.

Known issues before submitting: some lower-ranked genes are likely poor targets (e.g. TP53, BAX, PTEN, AKT1, APP, RHOA, SRC, proteasome subunits); OSMR's drug failed in trials.
