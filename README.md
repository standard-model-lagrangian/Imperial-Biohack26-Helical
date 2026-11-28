# Crohn's / IBD: GO pathways of within-cell-type DE genes

Only the current pipeline is here. Everything earlier is in `archive/`.

- **Pipeline:** [`go_pipeline/`](go_pipeline/README.md)
- **DE data:** `results/de_pool/gene_label_evidence.tsv.gz` from branch `frederick`, commit `9896a2a` (Frederick's Stage 05 limma-voom, Discovery and Replication fitted separately within each cell type). A copy is in `go_pipeline/input/`.
- **Genes:** a gene is kept if, within one macrophage subtype (CD163-hi, CD163-lo or ITGA4+), FDR < 0.05 in one cohort, the other cohort has the same sign or is not significant, and |log2FC| >= 1. That gives 182 genes (112 up, 70 down).
- **Pathways:** 69 up and 2 down at FDR < 0.05. After curation, 34 disease-relevant pathways remain (`go_pipeline/output/pathways_curated.csv`).