# Helical challenge — Crohn's disease target ranking

Work from the Helical hackathon (28–29 November 2026). The task: rank 100 candidate drug targets for Crohn's disease from the IBDverse terminal-ileum single-cell atlas (300,000 cells, 343 donors), with foundation models available through the Helical platform.

**Start with [STORY.md](STORY.md)** — a plain-English walk through what we did and found, with links to the evidence behind each number.

## Results in brief

- **Submission 1** ([list](submission1/submission1_top100.csv), [method](submission1/README.md)): 45.63 points, 36 hits, rank 8 of 14. The DE-only baseline gets 2 hits. Targets are ranked mainly on external clinical and genetic evidence, filtered and ordered with our donor-level differential expression.
- **Donor-level DE** ([review](results/DE_REVIEW.md)): each person is one sample, and the Discovery and Replication cohorts are fitted separately. 333 macrophage gene–cell-type pairs replicate in both; all 134 comparable pairs agree in direction with the published study.
- **Foundation models** (Geneformer, scGPT, TranscriptFormer, STATE): they separate inflamed from healthy cells, but candidate knockouts score no better than random genes once DE is accounted for (AUROC 0.50–0.57). Repeated on the Helical platform with the same result. See [hpc/nemo_ibd_fm](hpc/nemo_ibd_fm/README.md) and [backfill/helical_isp](backfill/helical_isp/README.md).
- **Perturbation footprints** (PROGENy, CollecTRI, CytoSig): a pre-registered test failed its control gate, so it was not used for ranking. See [backfill/RESULTS.md](backfill/RESULTS.md).
- **Submission 2** ([list](submission2/submission2_top100.csv), [draft rationale](submission2/RATIONALE.md)): submission 1 with one tail swap (EPSTI1 → CDH11). A 7-swap alternative ([E_surgical7](backfill/submission2_candidates/E_surgical7_top100.csv)) was under team review; [HANDOVER.md](HANDOVER.md) records the decision.

## Repository layout

| Path | Contents |
|---|---|
| [`data/`](data/README.md) | Data provenance and column guide. The `.h5ad` itself is not committed (see below). |
| [`pipeline/`](pipeline/README.md) | QC, doublet removal and donor-level DE (Python + R), each stage SHA-256 checksummed. |
| [`results/`](results/) | Pipeline outputs, QC report, DE review and checksum manifests. |
| [`hpc/`](hpc/) | Cluster job scripts: CX3 (PBS) for QC, Crick NEMO (Slurm) for the four foundation models. |
| [`submission1/`](submission1/README.md) | First submission: evidence join, consensus DE and selection of ranks 62–100 ([runbook](submission1/FREDERICK_DE_LAST_39.md)). |
| [`backfill/`](backfill/README.md) | Work after submission 1: footprint test, Helical knockout screen, model diagnostics, tractability and submission-2 candidates. |
| [`submission2/`](submission2/) | Second submission list, build script and rationale draft. |
| [`literature/`](literature/) | Cell–cell communication notes. The source paper is doi:10.1038/s41588-026-02634-7; the hackathon brief is not included. |
| [`HANDOVER.md`](HANDOVER.md) | Detailed dated work log and current state, kept for handover between people and agents. |

## Data

The atlas (`IBDverse_TI_atlas_300k_cells.h5ad`, 2.0 GB) is not in git. Download it into `data/`:

```bash
curl -o data/IBDverse_TI_atlas_300k_cells.h5ad https://helicalpackage.s3.eu-west-2.amazonaws.com/cookbooks/hackathon/IBDverse_TI_atlas_300k_cells.h5ad
```

Its SHA-256 and the source study (Krzak et al., *Nature Genetics* 2026; ArrayExpress E-MTAB-16999) are in [data/README.md](data/README.md). Large derived files (`*.h5ad`, `*.npz`, full DE tables) are gitignored; their checksums are in `results/*.sha256`.

## Running things

Run scripts from the repository root. The backfill and submission scripts give their exact [uv](https://docs.astral.sh/uv/) command in the docstring, for example:

```bash
uv run --no-project --with pandas,numpy,scipy,statsmodels python -I backfill/select.py
```

- **QC (stages 00–04):** needs ClawBio at the commit pinned in [results/QC_ANALYSIS_REPORT.md](results/QC_ANALYSIS_REPORT.md); run on Imperial CX3 via [hpc/run_qc_pipeline.pbs](hpc/run_qc_pipeline.pbs).
- **Donor-level DE (stage 05):** needs R with `edgeR` and `limma`; run [pipeline/run_donor_de.sh](pipeline/run_donor_de.sh).
- **Foundation models:** need GPUs; [hpc/nemo_ibd_fm/README.md](hpc/nemo_ibd_fm/README.md) covers environment setup and job order.

Cluster paths in the job scripts are specific to our accounts and need editing to run elsewhere.

## Team branches

This branch (`frederick`) holds the pipeline, DE, submissions and backfill. Parallel work is on `leif` (literature-first target list), `szonja` (evidence prior and target assessment) and `fung` (a separate Geneformer pipeline).

## License

[MIT](LICENSE).
