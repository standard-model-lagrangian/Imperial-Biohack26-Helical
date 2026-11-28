# Helical hackathon — handover notes

Shared log for any agent (or person) picking up work in this folder. **Append an entry to the log for everything you do**, newest at the bottom, with the date, what changed and what is left.

## Current state (keep this section up to date)

- **Git repository & branch:** Initialized local git connected to `standard-model-lagrangian/Helical-challenge-maxxing` (`main` untouched at `b6039e4`). Active work is on branch **`frederick`**.
- **Helical plugin:** `helical-platform@helical-marketplace` v1.0.6 installed at user scope from `helicalAI/heli-plugin#main`. It contains skills only (no hooks): `compute-embeddings`, `fine-tune-model`, `in-silico-perturbation`, `check-credits`, `reconnect-helical`.
- **Helical MCP server:** `plugin:helical-platform:helical` → `https://api.helical.bio/mcp`. OAuth sign-in done by the user on 2026-11-28; first tool call still needs one-time AgentCore approval / coupon `QBJBV7ZX` redemption.
- **Data:** `data/IBDverse_TI_atlas_300k_cells.h5ad` (300,000 × 33,538 raw integer UMI counts; SHA-256 `cf1fbbb...`). Raw FASTQ/BAM reads are controlled-access on EGA (`EGAD00001015692`) and not included.
- **QC & Deterministic ClawBio Baseline (COMPLETED on CX3):**
  - Full 5-stage deterministic pipeline in `pipeline/` executed on Imperial CX3 (`50313.pbs-8`, exit 0) using pinned `ClawBio/ClawBio` (`45498629f6ca93ef21785c22f875b734382ce0f3`).
  - **Stage 00 (`994162a1c7d90b6f`):** Input SHA-256 & ClawBio raw-count integrity verified.
  - **Stage 01 (`70a47512649b2059`):** 300k cell/gene QC + per-donor Scrublet (`343/343` donors in `auto` mode, `920` doublets / `0.31%`). Lineage-aware atlas retention: `273,242 / 300,000` (`91.08%`). Focus subset strict QC retention (`min_genes=200`, `max_mt=20%`, `hb<=5%`, no doublets): **`63,094 / 69,005` (`91.43%`)** × `28,868` genes.
  - **Stage 02 (`dd4889c34fe25f6b`):** **343/343** donors sex-concordant (`XIST` vs `chrY`). ClawBio `sample-qc-triage` ran cleanly (`334` pass, `9` flagged `batch_shift` due to high epithelial MT% >15%). **Important:** 10x reagent lots (`chip_lot`, `bead_lot`, `gem_lot`, `enzyme_lot_BLP`, `atlas`) are strongly confounded with `condition` (`p < 1.4e-4`), so downstream DE/embeddings must adjust for batch + donor ID.
  - **Stage 03 (`1c8d25263383a006`):** ClawBio `scrna-orchestrator` ran on `68,796` doublet-filtered focus cells → `63,094` clean cells, `22` Leiden clusters, dataset + within-label `condition` Wilcoxon contrasts.
  - **Stage 04 (`PASS`):** Full cryptographic DAG & checksums verified in `results/pipeline_trace.json`, `results/checksums.sha256`, and `results/cx3_large_artifacts.sha256`.
  - **CX3 clean `.h5ad` artifacts (`/rds/general/user/fas324/home/helical-hack-26/artifacts/`):**
    - `IBDverse_focus_69k_qc_clean.h5ad` (`63,094 × 28,868`, SHA-256 `7a257745da6812e10426624cfea58e9542ab0e52e06e1792195aaf27e1c46370`) — ready for Geneformer / scVI / target ranking.
    - `IBDverse_TI_atlas_300k_qc_annotated.h5ad` (`300,000 × 33,538`, SHA-256 `cbcdd49e1c7c25feddc0e6d60f6a8dd7f9d52eebef849bfaea43c295a5bc22bf`).
  - See `results/QC_ANALYSIS_REPORT.md` for full summary.

## Files

| Path | What |
|---|---|
| `data/IBDverse_TI_atlas_300k_cells.h5ad` | 300,000 cells × 33,538 genes, raw UMI counts in `X` (float32). SHA-256 `cf1fbbb1115745fc4e7515f873e0c7a93c0cd9fde1c2c52379ff5f265dba979a`. |
| `data/README.md` | Data provenance and `obs` column guide. |
| `pipeline/` | Deterministic, SHA-256 chained stages (`stage_00`..`stage_04`, `provenance.py`, `verify_trace.py`). |
| `hpc/run_qc_pipeline.pbs` | CX3 PBS batch script (8 CPUs, 96 GB RAM, `$TMPDIR` NVMe staging). |
| `results/QC_ANALYSIS_REPORT.md` | Executive summary of reads/QC status, lineage/donor findings, batch confounding, and ClawBio baseline. |
| `results/pipeline_trace.json`, `results/checksums.sha256` | Cryptographic stage DAG and `shasum -a 256 -c` manifest (50 files). |
| `results/cx3_large_artifacts.sha256` | SHA-256 ledger for multi-GB `.h5ad` and `*_full.csv` outputs on CX3. |

Sources:
- Data: https://helicalpackage.s3.eu-west-2.amazonaws.com/cookbooks/hackathon/IBDverse_TI_atlas_300k_cells.h5ad
- README: https://helicalpackage.s3.eu-west-2.amazonaws.com/cookbooks/hackathon/README.md
- Plugin: https://github.com/helicalAI/heli-plugin
- MCP docs: https://www.helical.bio/plugin/docs#connect

## Dataset quick facts (from data/README.md)

- IBDverse, Crohn's disease terminal ileum (Nature Genetics 2026). 343 donors, one biopsy each.
- Key `obs` columns: `condition` (`Healthy` / `CD_uninflamed` / `CD_inflamed`), `disease_status`, `ti_ses_inflamed`, `individual_id`, `cohort` (`Discovery` / `Replication`), `category` (8 lineages), `label` (57 fine types), `sex`, `age_binned_10`, plus 10x reagent lot fields (batch covariates).
- Gene symbols are in `var_names`. Ensembl IDs are in `var['gene_ids']`, which Geneformer needs.
- Focus cell types (kept in full): Fibroblasts, Macrophages (CD163-lo, CD163-hi, ITGA4+, CCL3/4+ CXCL9/10+), Monocytes (S100A8/9+, SOD2+).
- Treat the donor (343), not the cell, as the unit of replication.

## Log

### 2026-11-28 — setup (Claude Code session)
- Installed the Helical plugin via `claude plugin marketplace add helicalAI/heli-plugin#main` + `claude plugin install helical-platform@helical-marketplace`.
- Ran `claude mcp login plugin:helical-platform:helical`, and the user completed the OAuth sign-in in the browser.
- Downloaded the README and h5ad into `data/`, then checked the h5ad's SHA-256.
- Open: redeem coupon `QBJBV7ZX`; run `whoami` from the Helical tools to confirm the account and credit balance.
- Later the same day: the user reconnected Helical via `/mcp`, and the `helical___*` tools loaded. The first `whoami`/`health` call returned "Authorization required" with a single-use AgentCore link. That link is a second, one-time approval, separate from the `/mcp` sign-in. It was relayed to the user and is waiting on their approval. If a future agent hits the same message, follow the `reconnect-helical` skill (case 2).

### 2026-11-28 — QC & ClawBio deterministic pipeline on CX3 (branch `frederick`)
- Connected local workspace to `standard-model-lagrangian/Helical-challenge-maxxing` and created branch `frederick`.
- Built `pipeline/` (Stages 00–04 + `provenance.py` + `verify_trace.py`) with SHA-256 stage chaining and `hpc/run_qc_pipeline.pbs`.
- Executed full QC + per-donor Scrublet + ClawBio `sample-qc-triage` + ClawBio `scrna-orchestrator` on CX3 (`50313.pbs-8`, `01:11:05`, exit 0).
- Verified all 50 git-tracked outputs via `shasum -a 256 -c results/checksums.sha256` and `verify_trace.py --skip-large`, wrote `results/QC_ANALYSIS_REPORT.md`, and pushed branch `frederick`.
- Open for next agent: run Helical foundation model embeddings / in-silico perturbations / donor-level target ranking on `IBDverse_focus_69k_qc_clean.h5ad` (on CX3 or via Helical MCP once AgentCore approval + coupon `QBJBV7ZX` are completed).
