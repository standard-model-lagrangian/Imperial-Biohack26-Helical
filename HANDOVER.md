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
  - **Stage 02 (`dd4889c34fe25f6b`):** **343/343** donors sex-concordant (`XIST` vs `chrY`). ClawBio `sample-qc-triage` ran cleanly (`334` pass, `9` flagged `batch_shift` due to high epithelial MT% >15%). The triage adapter substitutes constants or UMI-derived proxies for read-level metrics. The DE review below supersedes its donor-pass interpretation and the earlier batch-adjustment advice.
  - **Stage 03 (`1c8d25263383a006`):** ClawBio `scrna-orchestrator` ran on `68,796` doublet-filtered focus cells → `63,094` clean cells, `22` Leiden clusters, dataset + within-label `condition` Wilcoxon contrasts.
  - **Stage 04 (`PASS`):** Full cryptographic DAG & checksums verified in `results/pipeline_trace.json`, `results/checksums.sha256`, and `results/cx3_large_artifacts.sha256`.
  - **CX3 clean `.h5ad` artifacts (`/rds/general/user/fas324/home/helical-hack-26/artifacts/`):**
    - `IBDverse_focus_69k_qc_clean.h5ad` (`63,094 × 28,868`, SHA-256 `7a257745da6812e10426624cfea58e9542ab0e52e06e1792195aaf27e1c46370`) — ready for Geneformer / scVI / target ranking.
    - `IBDverse_TI_atlas_300k_qc_annotated.h5ad` (`300,000 × 33,538`, SHA-256 `cbcdd49e1c7c25feddc0e6d60f6a8dd7f9d52eebef849bfaea43c295a5bc22bf`).
  - See `results/QC_ANALYSIS_REPORT.md` for the original run summary and [the DE review](results/DE_REVIEW.md) for corrected source QC provenance, donor support and next-run priorities. Stage 03 is a cell-level marker screen. The completed [Stage 05 cohort-supported DE table](results/stage_05_donor_de/replicated.tsv) contains 333 macrophage gene–label pairs from separate donor-level fits in the two published cohorts.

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
- Completed adversarial `/swarm` audit across methodology, code, provenance, and figures/results, saved in `results/gemini_de_audit.md` (key actionables: replace Stage 03 cell-level Wilcoxon DE with donor-level batch/sex-adjusted pseudobulk, hold out `Replication`, decontaminate ambient Ig/epithelial RNA + drop Clusters 14/15/16/21 contaminants, key on `var['gene_ids']` Ensembl IDs, and add Helical foundation-model ranking for the top-100 target deliverable).
- Open for next agent: address `results/gemini_de_audit.md` priorities and run Helical foundation model embeddings / in-silico perturbations / donor-level target ranking on CX3 or via Helical MCP once AgentCore approval + coupon `QBJBV7ZX` are completed.


### 2026-11-28 — source metadata and DE review

- Reconciled the 300k H5AD metadata against the three public E-MTAB-16999 metadata tables and checked the local analysis against Krzak et al. and the pinned ClawBio implementation.
- Added [the DE review](results/DE_REVIEW.md) and [a comparison of 1,400 local marker rows with the published cohort-level MAST statistics](results/DE_REVIEW_paper_comparison.csv). The review gives donor-support bounds, QC corrections, the proposed count model and ordered fixes.
- Next DE run: export donor-by-label counts and exact eligibility from the clean count H5AD. Start with inflamed CD versus healthy in ITGA4+, CD163-hi and CD163-lo macrophages. Fit and compare Discovery and Replication separately. Fibroblasts have lower chemistry-matched donor support. The historical stage outputs remain the record of the earlier run.


### 2026-11-28 — integrated DE audits and completed donor-level run

- Integrated Claude DE review 1 and the Gemini DE audit in [the DE review](results/DE_REVIEW.md), including conflicting QC, annotation, coverage and batch recommendations.
- Retrieved the checksum-matched Stage 01 strict H5AD to `artifacts/`. Implemented and ran [the donor DE workflow](pipeline/run_donor_de.sh) on the 69,005 released and 63,094 strict focus cells. Verified the 26 Stage 05 output hashes. Exact count inputs are under `artifacts/donor_de_work/run.8kCSJr/counts`.
- The primary chip-g, age/sex-adjusted limma-voom comparisons yielded [333 cohort-supported gene–label pairs](results/stage_05_donor_de/replicated.tsv), covering 311 genes across CD163-hi, CD163-lo and ITGA4+ macrophages in inflamed CD versus healthy. Six CD163-lo pairs retained FDR support under all eight sensitivities. Lot overlap limits the other two labels. Use the [eligibility register](results/stage_05_donor_de/fit_summary.tsv) when interpreting fibroblast and sparse-label results.

### 2026-11-28 — published DE comparison

- Matched the 997 discovery-significant, direction-concordant primary pairs to the paper's two MAST cohort tables by Ensembl ID and label for inflamed CD versus healthy. Saved the [effect sizes, FDRs and within-label ranks](results/DE_donor_vs_paper.tsv). Of 430 comparable pairs, 422 agreed in sign in both published cohorts. Of 134 comparable pairs from the stricter 333, all 134 agreed in sign and 132 passed published FDR in both.

### 2026-11-28 — DE evidence pool for track ranking

- Built the 33,538-Ensembl-ID index and focus-label evidence table in `results/de_pool/` with `pipeline/build_de_pool.py`. The proposed starting set contains 892 distinct genes across 859 discovery-significant direction-concordant primary genes and 43 exploratory fibroblast genes supported under both alternative specifications. Downstream genetics, ligand–receptor and model evidence remain to be joined.

### 2026-11-28 — expression coverage, shared chip lots and downstream evidence

- Exported donor and cell detection for 892 proposed pool genes and five paper sentinels across 57 labels, three conditions and two cohorts. The release has 16,511 observed donor–label profiles and 306,774 summary rows. Verified the aggregate sums and spot-checked STAT1, OSM and OSMR against the H5AD. Non-focus coverage reflects the capped and donor-balanced release.
- Fit the age-, sex- and chip-lot-adjusted sensitivity in both cohorts for CD163-hi, CD163-lo and ITGA4+ macrophages. All six designs were full rank and each retained at least eight donors per arm. Of the 333 primary two-cohort pairs, 327 retained direction, 41 also passed FDR in both chip-lot fits and six were unavailable. The wider 997-pair table records chip-lot status, donor-deletion ranges and all nine sensitivity estimates.
- Preserved the two external audits, source-study comparisons, runnable Stage 05 scripts and downstream outputs in the branch. See [DE audit and decision log](results/DE_REVIEW.md), [evidence file definitions](results/de_pool/README.md) and [downstream checksums](results/downstream_evidence.sha256). Downstream genetics, communication and foundation-model analyses remain separate follow-on work.

### 2026-11-28 — foundation-model target ranking pipeline merged from `harvey`

- Merged branch `harvey` into `fung`. It adds the target-ranking pipeline `pipeline/s00_prepare.py` … `pipeline/s43_annotate.py` (separate from the `stage_0*` QC scripts; no file names overlap), its config `pipeline/config.yaml`, and `PLAN.md`, `PIPELINE.md`, `DATA.md`, `pipeline/README.md`. Run with `bash pipeline/run_pipeline.sh cpu | smoke | gpu | score`; GPU setup in `pipeline/setup_gpu.sh` (Python 3.12, torch 2.3.1 cu121).
- What it does: donor pseudobulk DESeq2 replicated across Discovery/Replication, Open Targets priors, four biology layers (PROGENy/CollecTRI footprint activity, LIANA+ ligand-receptor axes, OmniPath network propagation with degree correction, data-derived IBD pathway reference), Geneformer V2-104M and scGPT in-silico perturbation with null and positive controls, biology-gated model credit, tiered diversity-aware selection with fibroblast/myeloid quotas, offline evaluation incl. weighted functional recall, and an annotated top 100.
- Status: `cpu` and `smoke` stages completed on the H100 box (exit 0); full `gpu` run in progress; `score` not yet run. Outputs go to `outputs/` (gitignored).
- Diagram: https://claude.ai/artifact/H8Dqe8DaEx2nGXT2No7z96 · references: `REFERENCES.md` (verified against PubMed via Amass on 2026-11-28).
- Note: this pipeline reads the raw atlas from the repo root (`config.yaml: h5ad`), not `data/`. It does its own pseudobulk DE (`s01`), independent of the Stage 05 donor DE here; comparing the two is an open task.
- Conflicts resolved: `.gitignore` (union of both) and `CLAUDE.md` (handover rule kept first, challenge context appended).

### 2026-11-28 — faster GPU stage for the next run (not yet used)

- `runner.py` pools edited cells from many edits into one `encode()` call (`runner.flush_cells: 2048`) instead of one call per edit.
- `s10_geneformer.py`: ranking/tokenising on the GPU (stable sort, same order as before), pooling on the GPU so one vector per cell is copied back, SDPA attention, batch size 8 → 64. Checked against the previous encoder on CPU: max difference 7e-6 (float rounding) for base, knockout and programme readout.
- `s11_scgpt.py`: `<cls>` and programme-gene pooling on the GPU; batch size 32 → 128.
- The run in progress on the H100 box uses the previous code; copy these files over only after it finishes. The scGPT change still needs a check on the GPU box (scgpt is not installed locally).
