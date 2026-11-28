# GO / pathway enrichment of Frederick's Stage 05 limma-voom DE

This is the same pipeline as `results/go_enrichment/` (`clawbio_deseq2/go_enrichment.py --source fred`), applied to Frederick's donor-level DE in `results/stage_05_donor_de/`.

- Input: `full/primary.tsv.gz`, inflamed vs healthy, CD163-hi, CD163-lo and ITGA4+ macrophages. Discovery and Replication were fitted separately, so there are 6 fits. Fibroblasts are excluded because they only have a Replication fit.
- Strict genes: `replicated.tsv` (FDR < 0.05 in both cohorts, same direction). After the artefact filter that leaves 172 up and 126 down.
- Relaxed genes: Discovery FDR < 0.05 with the same sign in Replication. That leaves 423 up and 360 down.
- Genes with opposite directions in different labels are dropped.
- Background: 9,412 genes tested in at least one fit.
- The artefact filter is on (Ig, RPL/RPS, MT-, REG1A, IL7R, immediate-early genes).

Files have the same layout as `results/go_enrichment/`: `SUMMARY.md`, `plots/` and `tables/` (`ora_all.csv`, `gsea_prerank_*.csv`, `gene_lists.txt`, `gene_table.csv`).

Reproduce from the repo root:

    .venv-atlas\Scripts\python.exe clawbio_deseq2\go_enrichment.py --source fred --offline

This published subset includes the summary, exact gene lists, plots, and a copy of the enrichment script. Other tables listed above are generated when rerunning.

To run the included script from the repository root:

    python results/go_enrichment_fred/go_enrichment.py --source fred --de-dir results/stage_05_donor_de --outdir results_go_enrichment_fred --gmt-dir results_go_enrichment/gene_sets

Add --offline if the required GMT files are already cached.

