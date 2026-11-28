# IBDverse TI atlas (300k subsample): data guide

Released single-cell RNA-seq from IBDverse, Crohn's disease (CD) terminal ileum. Nothing has been analysed, filtered or re-annotated beyond the changes listed below.

## Source

- **Paper:** *Single-cell RNA sequencing of terminal ileal biopsies identifies signatures of Crohn's disease pathogenesis.* Nature Genetics (2026), doi:10.1038/s41588-026-02634-7
- **Public data:** ArrayExpress E-MTAB-16999 (released 2026-04-28), `Full_cohort.h5ad` (1,185,861 cells, ~25.5 GB), downloaded from EMBL-EBI BioStudies on 2026-11-20
- **Controlled data (not included):** raw reads, EGA EGAD00001015692
- **Cohort:** 343 individuals, one terminal-ileum biopsy each: 232 healthy controls and 111 CD (64 actively inflamed at sampling, 47 not). **No ulcerative colitis patients.**

## Changes made to the released data

1. Subsampled to 300,000 cells, keeping every fibroblast, macrophage and monocyte (the focus cell types).
2. Gene names are symbols, with Ensembl IDs kept alongside.
3. Added `condition` (relabelling of `disease_status` + `ti_ses_inflamed`) and `cohort` (from the sample-mapping table).
4. Joined released sample metadata onto every cell by `individual_id`, so the h5ad is self-contained and needs no separate metadata tables.

## Files

| File | Description |
|---|---|
| `IBDverse_TI_atlas_300k_cells.h5ad` | AnnData, 300,000 cells × 33,538 genes |
| `provenance/atlas_source_row_indices_300k_focus.npy` | 0-based source row numbers of the kept cells, in source order |

## h5ad layout

### `X`
- Raw UMI counts, copied unchanged from the source `X` (identical to source `layers['counts']`).
- float32, all values whole numbers.
- 10x Genomics 3′ v3/v3.1; CellRanger 7.2.0; GRCh38 / Ensembl 93.
- Not normalised or log-transformed.

### `var`
- `var_names`: gene symbols. 24 symbols are shared by two Ensembl genes; the second occurrence gets a `-1` suffix (e.g. `RGS5`, `RGS5-1`).
- `gene_ids`: Ensembl ID for every gene (needed by tools such as Geneformer).
- `feature_types`: copied from the source.

### `obs`
`obs_names` are the original cell barcodes.

| Column | Values / meaning |
|---|---|
| `individual_id` | Donor ID |
| `disease_status` | `Healthy` or `CD` |
| `ti_ses_inflamed` | `inflamed` / `uninflamed`: macroscopic (endoscopic) inflammation at sampling, by SES-CD. All healthy donors are `uninflamed`, so `uninflamed` mixes healthy and non-inflamed CD |
| `condition` | **Added.** `Healthy`, `CD_uninflamed`, `CD_inflamed`. Use this to compare the three clinical groups |
| `sex` | `male` / `female` |
| `age_binned_10` | Age in 10-year bins (20, 30, 40, 50, 60, 70) |
| `cohort` | **Added.** `Discovery` or `Replication`: the paper's split into discovery and independent replication donors |
| `category` | Major lineage (8 values) |
| `label` | Fine cell type (57 values), as released |

Sample metadata (added, copied unchanged from E-MTAB-16999, joined by `individual_id`):

| Column | Notes |
|---|---|
| `sanger_sample_id` | Sample ID |
| `atlas` | `atlas70` / `not_atlas70`, as released |
| `biopsy_type` | `terminal ileum` for all samples |
| `bead_version`, `bead_lot`, `chip_version`, `chip_lot`, `enzyme_lot_BLP`, `gem_lot` | 10x reagent versions/lots; useful technical/batch covariates. Missing values are the string `"NA"` |
| `f2_f1_ratio` | As released; values look time-formatted in the source (e.g. `04:01:00`); `NA` for 274 of 343 samples |

Other clinical variables (smoking, treatment, etc.) are not in the public metadata.

## Subsampling

- **Focus cell types, kept in full (69,005 cells):**

  | Label | Cells |
  |---|---|
  | Fibroblasts | 7,738 |
  | Macrophages CD163-lo | 20,343 |
  | Macrophages CD163-hi | 11,336 |
  | Macrophages ITGA4+ | 12,298 |
  | Macrophages CCL3/4+ CXCL9/10+ | 2,373 |
  | Monocytes S100A8/9+ | 12,496 |
  | Monocytes SOD2+ | 2,421 |

- **Other 50 labels (230,995 cells):** within each condition, each label is capped at 1,915 cells (rarer labels keep all). Within each condition × label, cells are spread as evenly as possible across individuals, then drawn at random (seed 20261112).
- All 343 donors and all 57 labels are present, with 128–4,496 cells per donor (median 520).
- **Consequence:** focus cells follow their natural proportions across donors and conditions, while the other cell types are balanced. Cell-type abundance is therefore **not** meaningful for non-focus labels, and composition comparisons should be restricted to the focus types.

## Cells and donors per condition and cohort

| Condition | Discovery donors | Replication donors | Cells (Discovery / Replication) |
|---|---|---|---|
| Healthy | 114 | 118 | 104,694 (51,969 / 52,725) |
| CD_uninflamed | 28 | 19 | 87,463 (50,866 / 36,597) |
| CD_inflamed | 29 | 35 | 107,843 (46,843 / 61,000) |

## Caveats

- **Unit of replication is the donor.** One biopsy per donor gives 343 independent samples, not 300,000 cells. Cells from the same donor are not independent, so use donor-aware approaches (e.g. pseudobulk per donor × cell type) for differential testing.
- Some cell types are present in few donors in the CD groups.
- Batch covariates (reagent lots, chip/bead versions) are provided and may be confounded with condition.
- Gene symbol suffixes (`-1`) mark duplicates; use `var['gene_ids']` when mapping to Ensembl-keyed resources.

## Checksums (SHA-256)

```
cf1fbbb1115745fc4e7515f873e0c7a93c0cd9fde1c2c52379ff5f265dba979a  IBDverse_TI_atlas_300k_cells.h5ad
32aa6cf91e31aefa4bec55fec1a6715f22be7d61889d717fd0ddcaf2644c60e7  provenance/atlas_source_row_indices_300k_focus.npy
```
