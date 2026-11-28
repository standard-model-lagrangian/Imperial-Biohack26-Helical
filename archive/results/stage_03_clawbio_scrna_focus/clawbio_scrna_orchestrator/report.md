# scRNA Orchestrator Report

**Date**: 2026-11-28 15:39 UTC
**Skill**: scrna-orchestrator
**Version**: 
**Mode**: input
**Input format**: h5ad
**Cells (before QC)**: 68796
**Cells (after QC)**: 63094
**Genes (after QC)**: 28868
**Leiden clusters**: 22
**HVG selected**: 3000
**Graph basis**: pca
**Doublet method**: none
**Annotation backend**: none
**Demo source**: n/a
**Input files**:
- `IBDverse_focus_69k_doublet_filtered_raw.h5ad`: `37147767cb1ae1d7b8159ebb442ddbd5682a857d1017a2fdd2a77b1655991827`

---
## Summary

- Cells before QC: **68796**
- Cells after QC: **63094**
- Genes before QC: **33538**
- Genes after QC: **28868**
- HVGs selected: **3000**
- Leiden clusters: **22**

## Core Figures

![QC Violin](figures/qc_violin.png)
![UMAP Leiden](figures/umap_leiden.png)
![Marker Dotplot](figures/marker_dotplot.png)

## Tables

- `tables/cluster_summary.csv`
- `tables/markers_top.csv`
- `tables/markers_top.tsv`
- `tables/contrastive_markers_full.csv`
- `tables/contrastive_markers_top.csv`
- `tables/within_cluster_contrastive_markers_full.csv`
- `tables/within_cluster_contrastive_markers_top.csv`

## Dataset-Level Contrastive Markers

- Grouping column: `condition`
- Pairwise comparisons run: **3**
- Genes in full table: **86604**
- Full table: `tables/contrastive_markers_full.csv`
- Top table: `tables/contrastive_markers_top.csv`

Top dataset-level contrastive marker genes by score:
- `NAMPT`
- `SRGN`
- `SOD2`
- `PTPRC`
- `GK`
- `S100A9`
- `LYN`
- `LITAF`
- `NEAT1`
- `S100A8`
- Downstream visualization: use `python clawbio.py run diffviz --mode scrna --input <scrna_output_dir>`.

## Within-Cluster Contrastive Markers

- Grouping column: `condition`
- Cluster column: `label`
- Valid cluster/comparison pairs: **21**
- Clusters with results: **7**
- Skipped cluster/comparison pairs: **0**
- Genes in full table: **606228**
- Full table: `tables/within_cluster_contrastive_markers_full.csv`
- Top table: `tables/within_cluster_contrastive_markers_top.csv`

Top within-cluster contrastive marker genes by score:
- `MT-ND3`
- `NNMT`
- `SOD2`
- `HLA-A`
- `MT-CO2`
- `HLA-B`
- `SOCS3`
- `STAT1`
- `LSAMP`
- `GBP1`
- Downstream visualization: use `diff-visualizer` for cluster/comparison panels from the exported tables.

## Methods

- QC/filtering: `min_genes=200`, `min_cells=3`, `max_mt_pct=20.0`
- Normalisation: total-count normalisation (`target_sum=1e4`) + `log1p`
- Feature selection: `n_top_hvg=3000`
- Graph construction: PCA (`n_pcs=50`) + neighbors (`n_neighbors=15`) + UMAP
- Clustering: Leiden `resolution=0.8`
- Marker analysis: `scanpy.tl.rank_genes_groups` (Wilcoxon, cluster-vs-rest) on normalized full-gene expression
- Dataset-level contrasts: `scanpy.tl.rank_genes_groups` (Wilcoxon, all pairwise contrasts across `groupby=condition`)
- Within-cluster contrasts: `scanpy.tl.rank_genes_groups` (Wilcoxon, all pairwise contrasts across `groupby=condition` inside each `label` partition)
- Within-cluster skip rule: comparisons are skipped when either group has fewer than 2 cells in a cluster

## Reproducibility

See:
- `reproducibility/commands.sh`
- `reproducibility/environment.yml`
- `reproducibility/checksums.sha256`
---

## Disclaimer

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
