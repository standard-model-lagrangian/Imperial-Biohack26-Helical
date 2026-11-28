# Run 1: Geneformer-only ranking (28 Nov 2026, ~19:38)

Produced by the foundation-model target-ranking pipeline (`pipeline/s00`–`s43`) on the H100 box. scGPT was stopped part-way (too slow with the old code), so the model layer here uses Geneformer only.

| File | What |
|---|---|
| `top100.csv` | Submission format: `rank,gene` (100 rows) |
| `top100_annotated.csv` | Per gene: tier, cell types, direction, mechanism, IBD pathways, evidence layers, model score, druggability |
| `evaluation.csv` | Offline check on 49 held-out clinical targets and pathway coverage, vs the DE baseline |

Offline evaluation (data + model vs DE baseline): 10 vs 2 held-out hits, AP@100 0.047 vs 0.002, weighted IBD pathway coverage 96% vs 56%.

Known issues before submitting: about 10 lower-ranked genes are poor targets (TP53, BAX, PTEN, AKT1, APP, RHOA, SRC, NDUFA13, PSMD5, PSMD10), and clinical targets not expressed in fibroblasts or macrophages (e.g. ITGA4, IL23A) are missing.
