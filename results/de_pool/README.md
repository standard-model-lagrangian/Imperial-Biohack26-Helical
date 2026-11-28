# Differential expression and donor expression evidence

The join key for genes is Ensembl gene ID. Keep the released cell label when interpreting a result. The DE evidence includes the strict primary macrophage analysis and two exploratory fibroblast specifications. The 892-gene pool is the union of the 859 discovery-significant direction-concordant primary genes and 43 fibroblast genes supported in both exploratory specifications.

| File | Rows and use |
|---|---|
| [Gene index](gene_index.tsv.gz) | All 33,538 atlas genes with candidate flags and primary DE availability. |
| [Gene–label DE evidence](gene_label_evidence.tsv.gz) | Paired cohort estimates, intervals, FDRs and sample sizes by test specification. |
| [Pair robustness](pair_robustness.tsv.gz) | The 997 primary pool pairs with their signed effects, fixed-weight donor-deletion ranges and chip-lot status. |
| [Pair sensitivities](pair_sensitivities.tsv.gz) | Estimates, intervals, FDR and direction status for each of those 997 pairs in nine technical sensitivity analyses. |

## Expression coverage

[Coverage summaries](../expression_coverage/coverage.tsv.gz) include the 892 pool genes and five paper sentinels across all 57 released labels, three conditions and two cohorts. A donor is measured when at least one of their sampled cells has the label. Detection means at least one UMI. Cell detection fractions use sampled cells as the denominator. Donor CPM quartiles include zeros and use the complete donor–label library UMI total as denominator. An empty donor group has missing fractions and quartiles. The pack kept every focus cell, and capped and balanced the non-focus cells, so non-focus coverage describes the sampled atlas.

[Donor expression matrices](../expression_coverage/donor_expression.npz) are two arrays, `umi_counts` and `cells_detected`. Rows follow [donor profiles](../expression_coverage/donor_profiles.tsv.gz) and columns follow [genes](../expression_coverage/genes.tsv.gz), both in file order starting at zero. Divide the UMI counts by the profile's `library_umi` and multiply by one million for individual donor CPM. Divide detected cells by the profile's `n_cells` for individual donor cell detection. A measured profile with a zero in the matrix is a non-detection. Profiles are present only where the atlas contains cells for that donor and label.

## Reproduce and verify

Verify the committed outputs with `shasum -a 256 -c results/downstream_evidence.sha256` before rebuilding. Run from the repository using the DE workflow's Python environment and an R environment with edgeR, limma and statmod. Use the verified count export from Stage 05 as `COUNTS_DIR`. That directory can be rebuilt from the released and strict H5ADs with `pipeline/prepare_donor_de.py`.

```bash
python pipeline/build_de_pool.py
python pipeline/build_expression_coverage.py --out results/expression_coverage_replay
python pipeline/summarize_donor_de.py COUNTS_DIR
Rscript pipeline/fit_shared_chip_lot.R COUNTS_DIR results/shared_chip_lot_replay
python pipeline/join_de_robustness.py --chip results/shared_chip_lot_replay/effects.tsv.gz
```

The replay commands for the atlas and chip-lot fits use fresh output folders. The two DE pool builders write their named exports into the destination directory. The checksum manifest records the committed outputs.
