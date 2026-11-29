# Pipeline

Run from the repository root. Outputs go to `results/<stage>/`, each with a manifest, checksums and the exact command used (`reproducibility/`).

## QC (stages 00–04, run on CX3 via `hpc/run_qc_pipeline.pbs`)

| Script | Does |
|---|---|
| `stage_00_input_verify.py` | Checks the input `.h5ad` SHA-256 and that `X` holds raw counts. |
| `stage_01_cell_qc_doublets.py` | Cell and gene QC, lineage-aware mitochondrial thresholds, per-donor Scrublet doublets. |
| `stage_02_donor_qc_triage.py` | Donor sex concordance, batch confounding, ClawBio `sample-qc-triage`. |
| `stage_03_clawbio_scrna_focus.py` | ClawBio `scrna-orchestrator` on the focus cell types (cell-level marker screen, not the DE used for ranking). |
| `stage_04_trace_verify.py` | Builds the provenance DAG (`results/pipeline_trace.json`) and checksum ledger. |
| `verify_trace.py` | Re-checks every stage hash and link; exits non-zero on any mismatch. |
| `provenance.py` | Shared hashing and manifest helpers. |

Summary: [results/QC_ANALYSIS_REPORT.md](../results/QC_ANALYSIS_REPORT.md).

## Donor-level DE (stage 05)

`run_donor_de.sh` runs the whole stage: `prepare_donor_de.py` builds donor × cell-type count profiles, `fit_donor_de.R` fits TMM/voom/limma separately in Discovery and Replication, and `summarize_donor_de.py` joins the cohorts and checks sensitivity. `fit_shared_chip_lot.R` is a batch sensitivity check within shared 10x chip lots.

Output: [results/stage_05_donor_de/](../results/stage_05_donor_de/), reviewed in [results/DE_REVIEW.md](../results/DE_REVIEW.md).

## Downstream exports

| Script | Writes |
|---|---|
| `build_de_pool.py` | `results/de_pool/`: focus-cell DE evidence for joins, without ranking. |
| `join_de_robustness.py` | Adds donor-deletion and batch sensitivity to the DE pool. |
| `build_expression_coverage.py` | `results/expression_coverage/`: donor-level detection of candidate genes across the atlas. |
