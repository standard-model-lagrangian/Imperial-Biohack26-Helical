# GO / pathway enrichment of the ClawBio DESeq2 genes

Curated copy of the local `results_go_enrichment/` output from `clawbio_deseq2/go_enrichment.py`. The run used CD_inflamed vs Healthy, combined scope, across the 4 primary groups. The artefact filter was on, and the cached Enrichr gene-set GMTs are not included.

- `SUMMARY.md`: top terms and driver genes for each gene list, plus the preranked GSEA results.
- `tables/gene_table.csv`: per-gene log2FC/padj in each group, significance counts, Stouffer z and artefact flag.
- `tables/gene_lists.txt`: strict and relaxed up/down/all gene lists.
- `tables/artefacts_removed_from_lists.csv`: genes removed by the artefact filter.
- `tables/ora_all.csv`: all hypergeometric ORA results, one row per gene list × library × term (filter on `gene_list` / `library`). They are tested against the tested-gene background with BH correction within each list × library.
- `tables/gsea_prerank_<library>.csv` and `tables/prerank_stouffer_z.rnk`: preranked GSEA results and the ranking.
- `plots/`: ORA dotplots (FDR < 0.05) and GSEA NES barplots.

- `go_enrichment.py`: copy of the script (canonical copy is `clawbio_deseq2/go_enrichment.py`).

Reproduce from the repo root:

    .venv-atlas\Scripts\python.exe clawbio_deseq2\go_enrichment.py

If you run this copy instead, pass the paths explicitly: `--de-dir results_clawbio_deseq2 --outdir results_go_enrichment`.
