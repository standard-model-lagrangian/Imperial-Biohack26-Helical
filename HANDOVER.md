# Helical hackathon — handover notes

Shared log for any agent (or person) picking up work in this folder. **Append an entry to the log for everything you do**, newest at the bottom, with the date, what changed and what is left.

## Current state (keep this section up to date)

- **Git repository & branch:** Initialized local git connected to `standard-model-lagrangian/Helical-challenge-maxxing` (`main` untouched at `b6039e4`). Active work is on branch **`frederick`**.
- **Helical plugin:** `helical-platform@helical-marketplace` v1.0.6 installed at user scope from `helicalAI/heli-plugin#main`. It contains skills only (no hooks): `compute-embeddings`, `fine-tune-model`, `in-silico-perturbation`, `check-credits`, `reconnect-helical`.
- **Helical MCP server:** `plugin:helical-platform:helical` → `https://api.helical.bio/mcp`. Working as of 2026-11-29. 4.05 free credits left after the knockout screen (renew 2026-12-01). Dataset `1d86e1da-59b6-4f35-8fbd-521ef5ec859c` holds the final-list knockout panel. Never approve a run without the user's yes on the platform quote.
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
- **Submission 1 (scored 45.63, 36 hits, rationale 7/25):** [submission1/submission1_top100.csv](submission1/submission1_top100.csv). It is external-evidence-first: Leif's literature list, Szonja's evidence prior and Open Targets, filtered and ordered with the Stage 05 × PyDESeq2 consensus DE. It has no FM or LR score in the ranking. [submission1/README.md](submission1/README.md) holds the method, the pre-registered probe (expected hits under eight hidden-list hypotheses), the decision rules for submission 2 and a rationale draft.

- **Backfill footprint test (2026-11-29, done): gate failed.** See [backfill/RESULTS.md](backfill/RESULTS.md). PROGENy, CollecTRI and CytoSig reversal against the Stage 05 signatures cannot separate positive from negative clinical controls in Replication (AUROC 0.67; IL-10 scores like IL-6). Reversal is therefore report-only, with no weight and no veto. The selector retains a four-scFM tie-break. Removing it changes only rank 100 (CD274 to TNFSF8) in each proposed list. Under the hidden-list hypotheses, the score-led 20-swap set gains under H3–H5 and loses under H1–H2, and 7 of its incoming genes fail a biology check. Candidate lists are in `backfill/submission2_candidates/`. No decision on submission 2 yet.

- **Helical platform knockout screen (2026-11-29, complete).** Geneformer and scGPT tested 49 distinct set-D genes across three cell types. The three two-model null hits were in macrophage labels where both models missed the 0.60 disease-visibility threshold. No gene met the full interpretation criteria. Geneformer exceeded PCA on disease AUROC by 0.003–0.018. [Scoring results](backfill/helical_isp/isp_summary.tsv)

- **Submission 2 list chosen (2026-11-29 09:30): submission 1 ranks 1–99, with CDH11 replacing EPSTI1 at rank 100.** The file is [submission2/submission2_top100.csv](submission2/submission2_top100.csv), built by `submission2/build_submission2.py`. It ties submission 1 on eight of the nine hidden-list proxies (H7 26 → 25). It has not been uploaded or scored yet, and the rationale is still to write. Background: commit `2e68bdb` recommended set D after the Szonja-52 check retained 38 of the 39 submitted tail genes under the original evidence score. A later review favours keeping ranks 1–99 of submission 1 and replacing EPSTI1 with CDH11 at 100. The human Crohn’s evidence favours keeping RNASET2, and CPEB4 replicates in both macrophage cohorts. The review and the tractability supplement are in [RESULTS §11](backfill/RESULTS.md#11-review-of-the-final-list-candidates-at-commit-2e68bdb). Submission 1 is the only scored list documented here.

- **Review candidate `E_surgical7` is waiting for a team decision.** It makes 7 tail swaps on submission 1: [list](backfill/submission2_candidates/E_surgical7_top100.csv), [RESULTS §13](backfill/RESULTS.md#13-post-hoc-surgical-7-swap-hedge-surgical_focus_swappy-review-candidate-e_surgical7). After review it replaces `E_surgical8` from commit `0d5a48d` (SKAP2 → STAT1 dropped, IL18 drug name corrected). RESULTS §13 also gives a lower-risk core-four option. `submission2/submission2_top100.csv` is unchanged.

- **Report-only tractability scan complete.** [Evidence table](backfill/tractability_scan.tsv) and [five-target review](backfill/RESULTS.md#7-tractability-and-translational-evidence) cover the submitted 100 and four proposed additions. CCR1 has two CCR1 antagonist probes. RHBDF2 has an anti-iRhom2 antibody in a registered Phase 1b rheumatoid arthritis trial. The tacrolimus precedent is for calcineurin inhibition via the tacrolimus–FKBP12 complex. SRT2104 had limited clinical activity in its exploratory UC study.

- **Frederick's DE for the last 39.** Start with the [last-39 runbook](submission1/FREDERICK_DE_LAST_39.md). The [candidate pool](submission1/leif39_candidate_pool.tsv) contains 383 eligible genes. The [39 picks](submission1/leif39_reselected.tsv) use Frederick’s cohort evidence and enrichment for ranking. The [alternative top 100](submission1/alt_leif_top100_reselected39.csv) preserves Leif's first 61 ranks.

- **Crick NEMO 4-FM Pipeline (completed, outputs mirrored locally):** See [hpc/nemo_ibd_fm/README.md](hpc/nemo_ibd_fm/README.md) for full cluster paths (`/nemo/project/proj-datachallenge/shared/ext-steinmf-ibd/`), `$HOME` 5 GB cap rules, venv/module setup, and NPZ schema. `Geneformer-V2-104M`, `STATE SE-600M`, `STATE ST-SE-Replogle`, and `TranscriptFormer tf_sapiens` are complete and mirrored locally under `artifacts/nemo_ibd_fm/`; `scGPT` (`65265830`) + `06_score_rank` (`65265831`) also completed and their outputs were pulled. NEMO had no queued or running jobs for the project user at 01:56 UTC on 2026-11-29. The original Geneformer job exited 1 after saving embeddings, and the coverage repair job exited 0. All 214 KO blocks have zero post-edit token coverage in each of Geneformer, scGPT and TranscriptFormer, invalidating the cluster cosine-rank calibration for those models.

- **Frozen embedding probe reviewed (2026-11-29).** The [local probe](hpc/nemo_ibd_fm/isp_probe_check.py) and [ensemble](hpc/nemo_ibd_fm/isp_probe_ensemble.py) reproduced all 16 tables from the three-model run before scGPT was added. The 52-gene panel overlaps eight of Frederick's selected 39. STATE SE fails the repeated-input check, and a chip-g Discovery-to-Replication sensitivity gives positive-control AUROC 0.47 for the three-model ensemble. The later four-model run gives positive-control AUROC 0.608 before DE adjustment and 0.508 after. Treat the current ranks as exploratory.

## Files

| Path | What |
|---|---|
| `data/IBDverse_TI_atlas_300k_cells.h5ad` | 300,000 cells × 33,538 genes, raw UMI counts in `X` (float32). SHA-256 `cf1fbbb1115745fc4e7515f873e0c7a93c0cd9fde1c2c52379ff5f265dba979a`. |
| `data/README.md` | Data provenance and `obs` column guide. |
| `pipeline/` | Deterministic, SHA-256 chained stages (`stage_00`..`stage_04`, `provenance.py`, `verify_trace.py`). |
| `hpc/run_qc_pipeline.pbs` | CX3 PBS batch script (8 CPUs, 96 GB RAM, `$TMPDIR` NVMe staging). |
| `hpc/nemo_ibd_fm/` | Crick NEMO 4-FM perturbation pipeline (`README.md` runbook, Python runners, `setup_nemo_envs.sh`, Slurm `.sbatch` scripts, and `inputs/` from `origin/szonja@2ca2dad`). |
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

### 2026-11-28 — CCC literature review (LIANA+ / CellPhoneDB)

- Searched the literature on LIANA+, CellPhoneDB v5, NicheNet/MultiNicheNet, foundation-model perturbation benchmarks and target-success evidence. Saved the summary and a proposed pipeline in [CCC notes](literature/CCC_LIANA_CellPhoneDB_notes.md).
- Recommendation: use LIANA+ with the consensus resource, which includes the CellPhoneDB database, as a re-ranking and druggability layer. Join the Stage 05 donor limma stats with `li.multi.df_to_lr`, or aggregate per donor, and do not use pooled-cell permutations. Combine it with donor DE, an IBD genetic prior, Helical in-silico perturbation on a shortlist and tractability in a weighted rank aggregation. The rationale example is OSM→OSMR (macrophage/monocyte→fibroblast).
- Open: liana is not installed locally (scanpy 1.12.4 is). No CCC analysis has been run yet.

### 2026-11-28 — Szonja branch comparison

- Reviewed `origin/szonja` at `9f43e9c` against Stage 05 and joined the committed outputs by Ensembl ID and released label. Szonja’s combined PyDESeq2 fit agreed in direction for all 333 Stage 05 two-cohort pairs, with within-group adjusted P <0.05 for 332. Her DE top 100 overlapped 68 of the 892 starting genes and 47 of the 311 Stage 05 two-cohort genes.
- The PyDESeq2 screen uses released cells, continuous mitochondrial fraction and gene-detection covariates, and broader donor eligibility. Stage 05 adds chemistry restriction and shared-lot sensitivity. Of 43 fibroblast genes supported by both Stage 05 alternatives, 39 also passed the combined PyDESeq2 fibroblast threshold. The Szonja commit contains a run summary and combined gene tables. Per-cohort gene tables were unavailable for comparison.
- The external evidence table joins to 611/892 starting genes by Ensembl ID. FCGR2A has both a high external prior and replicated CD163-lo support in the shared chip lots. The GWAS P values in the merged evidence file are rounded to zero, UC-only GWAS hits bypass the documented discount, and the top IL12B drug annotation credits the IL-23 complex. Reconcile those fields before using the composite in a target ranking.

### 2026-11-28 — candidate pool sizing for the two submissions

- Checked the participant brief and joined Stage 05 to the Szonja combined DE export by Ensembl ID. Proposed 1,773 DE candidates: retain all 892 Stage 05 starting genes, add 810 new genes significant at FDR <0.05 in at least two of Szonja’s four primary labels, then add 71 new fibroblast hits at FDR <0.01 and absolute log2FC ≥0.5. Requiring three labels for the breadth rule gives a 1,103-gene alternative.
- The 1,773 include 45 of the 100 literature-first genes on `origin/leif` (`8190660`). Keep an explicit prior-evidence route for directly supported targets outside the DE pool. The current expression export lacks 879 of the 1,773 genes. `pipeline/build_expression_coverage.py --extra-ids` can expand coverage before CCC or foundation-model selection.
- Proposed using verified clinical, genetic and mechanistic evidence to lead the first ranking, with atlas evidence and a measured model result where available. Use donor-resolved CCC and GO to annotate the broad pool, then limit foundation-model perturbations to a smaller set of detectable gene–label pairs. This was a sizing pass. No submission or model run was made.

### 2026-11-28 — submission 1: external-evidence list with consensus DE, built as a probe

- Crossed Leif's 39 "Open Targets + atlas" genes (`origin/leif` `2033d2c`) with a new consensus DE ([submission1/consensus_de.py](submission1/consensus_de.py)), which combines Stage 05 limma-voom with Szonja's PyDESeq2 (`origin/szonja` `63f69e5`). 7 replicated in both analyses, 6 more agree in direction, 9 have PyDESeq2 multi-label support only, 15 have one label only and 2 have no call. After removing PGK1, CUL1 and FKBP1A, 10 remain, and all 10 are in submission 1.
- Built [submission 1](submission1/submission1_top100.csv) with [build_submission1.py](submission1/build_submission1.py). It uses a noisy-OR of clinical, genetic, experimental and atlas evidence, max-blended with the Open Targets overall association. Exclusions cover failed IBD mechanisms, supportive and off-mechanism drug targets, NSAID targets, HLA, housekeeping/reference/essential and non-coding genes. The list has 13 approved-mechanism and 7 late-stage pipeline genes, 41 Krzak effector genes and 27 consensus-DE-confirmed genes; 85 are expressed in the focus cells and 59 overlap Leif's top 100.
- [probe.py](submission1/probe.py) pre-registers expected overlaps. Against external-evidence hypotheses, submission 1 should beat both DE-baseline proxies 5–28× (65–82 hits against 4–9). FM- and LR-bias emulations recover 6–23 under the same hypotheses and win only if the hidden list is atlas-DE-derived. The 15 genes not expressed in the focus cells probe cell-type restriction. The decision rules for submission 2 are in the README.
- Open: submit the CSV and record the leaderboard score next to the DE baseline, then apply the decision rules. The LR tag is a regex proxy; install LIANA for the real resource before submission 2. Run Helical ISP on the atlas-visible genes. Verify the curated drug calls (sargramostim/CSF2RB, navarixin/CXCR1-2) and the RNASET2–TL1A reference before quoting them.

### 2026-11-28 — DE agreement check for Leif's genes in submission 1

- Only 14 of Leif's 39 "Open Targets + atlas" genes are in submission 1. [submission1/de_agreement.py](submission1/de_agreement.py) compares all of their DE results for inflamed CD versus healthy (output in `submission1/de_agreement_leif14*.tsv`). Sources: Stage 05 limma-voom per cohort with nine sensitivities and the shared-chip-lot fit, Szonja's and Leif's PyDESeq2, and the paper's MAST.
- No significant result contradicts another in the same label, between cohorts or between methods, and no sensitivity analysis flips direction. Only small, non-significant inconsistencies remain. NFKBIA trends down in ITGA4+ macrophages (−0.5 in both cohorts) while it is up in fibroblasts and pooled myeloid cells; it is also a dissociation-stress gene, so do not use it as atlas evidence. SKAP2 is slightly down in fibroblasts but up in CD163-hi macrophages. PRKCB and RNASET2 point the other way in the CD163-lo Replication cohort.
- Nothing in the list changed. Open: same as the previous entry.

### 2026-11-28 — atlas reservoir from the consensus DE, with Szonja's GO comparison

- Szonja pushed `269edb5`: Frederick's GO enrichment plus a GO comparison with hers. Programme-level agreement is high (preranked NES Spearman 0.88–0.94, 285 ORA terms shared, no genes moving in opposite directions). Gene-level list overlap is modest (Jaccard 0.15–0.30).
- Added [submission1/atlas_reservoir.py](submission1/atlas_reservoir.py). It takes the consensus A/B genes, applies the target filters and removes GO-dominant non-target programmes, which leaves 609. 27 of those are in submission 1; the other 582 have almost no public evidence. The remainder is ranked by atlas robustness, tractability and coverage of the shared GO programmes ([atlas_reservoir.tsv](submission1/atlas_reservoir.tsv)).
- [atlas_swap_tradeoff.tsv](submission1/atlas_swap_tradeoff.tsv) pre-registers the swap cost. Swapping 15 costs about 5 external hits and adds 20 GO programmes; swapping 40 costs about 23 and adds 43. Submission 1 covers 115 of the 261 programmes. Submission 2 should take k from the submission 1 ratio to the DE baseline.
- Open: run LIANA and Helical ISP on the top ~60 of the reservoir before choosing the swap genes.

### 2026-11-28 — Leif's 39 re-selected for shared GO programme coverage

- [submission1/reselect_leif39.py](submission1/reselect_leif39.py) re-selects Leif's tier 4 ("Open Targets + atlas", 261-gene pool). It drops our exclusions, housekeeping genes and five generic hubs, which leaves 211. Programmes come from the 285 GO terms that Szonja's and Frederick's enrichments share (`269edb5`). Machinery genes (proteasome, MHC-I loading, OXPHOS, ribosome, chaperones) are stripped from the terms first, and non-IBD disease, cell-cycle and developmental terms are dropped; redundant terms are merged into 102 programmes weighted by the weaker of the two FDRs. 25 genes are picked by greedy weighted coverage, and the remaining 14 are the highest Open Targets genes left.
- Result ([leif39_reselected.tsv](submission1/leif39_reselected.tsv), [leif39_programme_coverage.tsv](submission1/leif39_programme_coverage.tsv)): 22 of the old 39 are kept and 17 are new (STAT1/2, LYN, NCF2, HIF1A, TNFSF13B, F13A1, CTSB, RUNX1, GBP4, CASP4, FCGR3A, ENPP2, CASP1, LY96, CYBB, CTSC). Programmes covered rise from 64 to 84, and consensus A/B genes from 11 to 25. In Leif's top 100 the probe hits move as follows: OT100 34→34, OT300 54→51, curated 70→69, atlas 23→35.
- A pure coverage pick of all 39 would cover 94 programmes but costs 13 OT300 hits and pulls in signalling hubs. All shared programmes are up-regulated, so down-regulated genes (FOXP1, RNASET2, CIITA) enter only through their Open Targets score.
- Submission 1 is unchanged. Open: decide whether Leif's list or submission 2 adopts the re-selected 39.

### 2026-11-28 — biology check of the re-selected 39

- Someone added `REVIEW_DROP` (NCF2, CYBB, ALOX5, PTPRC, ACTN1, APOE, WAS) and an ISG effector-family filter to [reselect_leif39.py](submission1/reselect_leif39.py), then reran it (19:31). I reviewed the resulting 39 against the GO programmes and known biology. No changes were made.
- Genes where blocking goes the wrong way, the same reasoning as the CGD drops: LILRB2 (inhibitory receptor), SQSTM1 (autophagy receptor), SERPING1 (C1 inhibitor), F13A1 (factor XIII substitution was tried as a UC therapy) and HIF1A (the IBD strategy stabilises HIF). All have Open Targets scores ≤0.04, so dropping them costs no public-evidence hits. PTPN2, NFKB1 and NFKBIA also lose function in disease, but they are strong GWAS genes (Open Targets 0.39–0.51), so keep them and present them as pathway nodes, not as genes to block.
- The current rules are applied inconsistently: TRIM22 and STAT2 are interferon effectors like the dropped families, and FMNL2 is a cytoskeletal gene like the dropped ACTN1. RUNX1 and ENPP2 enter only through generic GO terms (RUNX transcription, AU-rich mRNA stability).

### 2026-11-28 — review drops applied; submission 1 CSV updated

- Added the reviewed genes to `REVIEW_DROP` in [reselect_leif39.py](submission1/reselect_leif39.py) and to a matching exclusion in [build_submission1.py](submission1/build_submission1.py): LILRB2, SQSTM1, SERPING1, F13A1, HIF1A, STAT2, TRIM22, FMNL2, RUNX1, ENPP2, plus the earlier NCF2, CYBB, ALOX5, PTPRC, ACTN1, APOE and WAS. Reran the builder, probe, DE agreement, reservoir and re-selection.
- [submission1_top100.csv](submission1/submission1_top100.csv) is validated and ready to submit: 100 unique HGNC symbols, ranks 1–100, none of the dropped genes. The only change from before is that TRIM22 is out and CCL20 is in at rank 94. Probe expectations: OT100 65, OT300 82, curated 79.
- The re-selection script now also writes [alt_leif_top100_reselected39.csv](submission1/alt_leif_top100_reselected39.csv), Leif's top 100 with tier 4 replaced. It is weaker on the external hypotheses (OT100 32, curated 67) and its Open Targets fill pulls in S100A8/S100A9 (calprotectin, a biomarker). Do not submit it as is.
- Nothing committed.

### 2026-11-28 — Either-cohort DE eligibility for the 39 open slots

- Rebuilt the Open Targets + atlas tier using a same-sign effect within a cell type and family FDR below 0.05 in either cohort. Missing or zero effects cannot qualify a pair. Genes with opposite directions among qualifying labels are excluded. Exploratory fibroblast calls must qualify with the same direction and significant cohort in both released20 and strict10.
- The 25 programme-coverage and 14 Open Targets picks use the existing shared enrichment terms. For programme picks the weight remains 60% scaled Open Targets and 40% DE. Each eligible label gets 0.6 DE support, plus 0.2 for both cohorts clearing FDR and 0.2 for same-label, same-direction Szonja support. The best label sets the gene's DE weight. The consensus columns retain their historical submission 1 definitions.
- Verified all 464 supporting label records for 383 candidates against the original fits and checked all 100 ranks against Leif's fixed 61 plus the new tail. Twelve of the 39 qualify solely through Replication FDR, and 18 qualify in both cohorts in at least one label. Eleven are absent from Szonja's relaxed list in the matching direction. The programme table is the original enrichment comparison at 269edb5. The open task is to score proposed perturbations in their supported cell types.

### 2026-11-28 — Frederick-only DE ranking for the 39

- Removed PyDESeq2 and shared-term weighting from the selector. It uses the same either-cohort screen and ranks with Frederick’s cohort significance, Frederick’s archived enrichment, and the existing Open Targets evidence. The local enrichment snapshot includes significant Frederick-only terms from the archived run.
- Added the [last-39 runbook](submission1/FREDERICK_DE_LAST_39.md) and linked it from the repo README. The 383 candidates produce 39 baseline picks, including 24 with both-cohort significance in at least one cell label and nine qualifying through Replication alone. Follow-on model scores are a separate step.

### 2026-11-28 — Crick NEMO 4-FM perturbation pipeline staged for Szonja's 52 targets

- Staged a NEMO-compliant Slurm + Python pipeline under [hpc/nemo_ibd_fm/](hpc/nemo_ibd_fm/) and `/nemo/project/proj-datachallenge/shared/ext-steinmf-ibd/` (`$HOME` kept at `19M / 5.0G` quota) to evaluate Szonja's 52 curated up-regulated macrophage genes from `origin/szonja@2ca2dad` (`go_pipeline/output/pathways_curated.csv`, `keep == 'keep'`, 68 macrophage DE pairs across `cd163_hi`=36, `itga4`=23, `cd163_lo`=9, plus 30 expressed `Fibroblasts` checks).
- Built 3 isolated Python 3.11.5 venvs (`gf_scgpt`, `transcriptformer`, `state`) and pre-downloaded all 4 model checkpoints (`Geneformer-V2-104M` 409M, `scGPT_human` 198M, `TranscriptFormer tf_sapiens` 1.9G, `STATE SE-600M` + `ST-SE-Replogle` 53G) in NEMO setup job `65265516` (`SETUP_EXIT=0`).
- Ran `00_build_inputs.sbatch` (`65265575`, exit 0) on `IBDverse_focus_69k_qc_clean.h5ad` across the 4 primary labels (`Fibroblasts`, `Macrophages CD163-hi`, `Macrophages CD163-lo`, `Macrophages ITGA4+`), generating `unperturbed_panel.h5ad` (`2,000` cells: 300 `Healthy` + 200 `CD_inflamed` per label) and `perturbed_panel.h5ad` (`87,600 × 28,868`, 2.4 GB, `428` KO/OE edit blocks covering all 52 candidates, 60 neutral `null_bg` blocks/direction, and 56 positive/negative IBD controls/direction).
- Verified `ST-SE-Replogle` (`pert_onehot_map.pt`, 2,024 genes) overlaps only `3/52` Szonja targets (`IFITM2`, `IFITM3`, `MT2A`) + `TYK2`, so equal-weighted scoring uses the 4 full-coverage models (`Geneformer-V2-104M`, `scGPT`, `TranscriptFormer tf_sapiens`, `STATE SE-600M`) with `ST-SE-Replogle` + a 2-minute PCA diagnostic reported alongside. All downstream Slurm scripts (`01`–`06`) passed `sbatch --test-only` on `ga100`/`ncpu`. Launch command: `ssh nemo 'bash /nemo/project/proj-datachallenge/shared/ext-steinmf-ibd/slurm/submit_all.sh --skip-build'`.

### 2026-11-29 — NEMO outputs pulled locally + cluster runbook added

- Completed `STATE SE-600M` (`65265590`, `24m37s`), `STATE ST-SE-Replogle` (`65265591`, `1m40s`), `Geneformer-V2-104M` (`65265587` + `geneformer_coverage.tsv` via `65265821`), and `TranscriptFormer tf_sapiens` (`65265826`, `22m22s`, after adding `obs['assay'] = "10x 3' v3"` and `observed=True` fixes).
- Pulled all completed outputs (`geneformer_emb.npz`, `geneformer_coverage.tsv`, `state_se_emb.npz`, `state_st_jurkat_scores.tsv`, `state_st_vocab_overlap.tsv`, `transcriptformer_emb.npz`, `transcriptformer_coverage.tsv`) plus `unperturbed_panel.h5ad`, `edit_manifest.tsv`, `szonja_52_targets.tsv`, and `szonja_52_pairs.tsv` into gitignored `artifacts/nemo_ibd_fm/`.
- Added [hpc/nemo_ibd_fm/README.md](hpc/nemo_ibd_fm/README.md) documenting cluster access, the 5 GB `$HOME` cap, ESS paths, Python 3.11 module/venv rules, solved dependency/schema traps, NPZ schema, and copy-paste rsync/resubmit commands.
- Open on NEMO: `scGPT` (`65265830`, `ga101`) is finishing, followed by `06_score_rank` (`65265831`, `ncpu`); pull remaining outputs with `rsync -rvltoD nemo:/nemo/project/proj-datachallenge/shared/ext-steinmf-ibd/outputs/ artifacts/nemo_ibd_fm/outputs/`.

### 2026-11-29 — submission 1 leaderboard read-out (we are UMImaxxing, rank 8/14)

- Submission 1 (`submission1_top100.csv`) scored 45.63: 36 hits (overlap 12.60 = 0.35 per hit), ranking quality 8.18, functional 17.86 (5/7, same as 9 other teams), rationale 7/25 (lowest on the board: model use 0, example target 0, ranking logic 1). The DE baseline has 2 hits, so R = 20.6 and the scorer rewards external evidence; the two most model/atlas-heavy teams (panacea, Unravel) have 2–4 hits but the top rationale scores.
- 36 hits is about half the pre-registered H1–H4 expectations (65–82), so the hidden list is not Open Targets top-N or our curated set. The nearest prediction is H5 (curated ∩ FM-visible, 41).
- Ranking quality is not binary nDCG@100 (several teams exceed its maximum), so it likely weights hits by hidden-list rank. Our 0.227 points per hit is the best among teams with 30+ hits: the top of the list is right, breadth is the problem.
- Cheapest gains: rationale (median model use 2 and example target 3 would add ~5 points), then more hits in ranks 21–100. Candidate tail changes: drop the atlas-only consensus genes at 95–100 and test whether the excluded IBD efficacy failures (IL17A, IFNG, IL13, SMAD7, ICAM1 …) are in the hidden list.
- No files changed apart from this log.

### 2026-11-29 — cost check for the planned bottom-39 swap (DE → Szonja GO filter → FM ensemble)

- Probe hypotheses applied to the bottom 39: submission 1 ranks 62–100 carry about a third of its expected hits (H3 24/79, H5 13/41), which scales to roughly 8–12 of the observed 36. Frederick's current 39 DE picks score H3 8, H5 5, so the swap costs an estimated 5–10 hits (about 2–3.5 overlap points plus ranking quality) against about 2–5 model-use rationale points. Of the 383-gene DE pool, only 27 are in the curated (H3) set and 38 in Open Targets top 300.
- Advice given: keep submission 1's top 61, not Leif's (Leif OT100 34 against 65); put an external-evidence floor on the FM-ranked pool or order externally supported picks first; leave ST-SE-Replogle (3/52 coverage) out of the ensemble average; rank-normalise per model against the null_bg blocks; check the positive controls; control for expression. No files changed apart from this log.

### 2026-11-29 — frozen Geneformer ISP with a linear disease probe (local, no cluster jobs)

- Reviewed local state: new `AGENTS.md` (same instructions as CLAUDE.md), updated `hpc/nemo_ibd_fm/README.md` runbook (scGPT was still running and `06_score_rank` pending at last check), `origin/fung` (Harvey: Geneformer-only run 1 top 100, null-control NA bug fix) and `origin/szonja@2ca2dad` (GO pipeline on Frederick's DE).
- Added [isp_probe_check.py](hpc/nemo_ibd_fm/isp_probe_check.py). It reads the mirrored `artifacts/nemo_ibd_fm/outputs/geneformer_emb.npz`, fits a per-label L2 logistic regression (healthy vs CD_inflamed) on the 2,000 unperturbed panel cells with 5 donor-grouped folds, and scores each edited cell with the fold model that never saw its source donor. Score = change in logit from source to edited cell (KO on cells that expressed the gene). z is against the 15 null_bg genes per label and edit type. The DE score is from donor pseudobulk on the full strict focus H5AD. Outputs in `results/isp_probe_check/` (blocks, probe AUROC, Spearman, controls).
- Probe: donor AUROC 0.76–0.85 (cell 0.72–0.79). Among healthy cells the same embeddings predict chip lot at AUROC 0.59–0.75, so batch is in the embedding; cohort is not (0.53–0.57).
- Effect size: the median candidate KO moves 0.7% of the healthy–inflamed logit gap; the best moves 6–9%. The null 5–95% range is −2.7% to +1.4%.
- DE echo: Spearman of the ISP score with DE is 0.2–0.56 (KO −0.33 signed, 0.41 absolute; OE 0.57). That is below 0.8, so it is not just repeating DE, but there is little independent signal: after regressing out DE, Szonja's candidate KOs no longer beat null (AUROC 0.54, p 0.19).
- Controls: cell-intrinsic positive KOs (JAK1/2, TYK2, MAP3K8, TNF, TNFSF15) beat null weakly (AUROC 0.63, p 0.04; 0.61, p 0.08 after removing DE). Negative controls do not move healthy-ward (0.37; 0.33 after DE), and SQSTM1 KO moves inflamed-ward in two macrophage labels. NR3C1 and ITGB7 KO move inflamed-ward, but both genes are lower in inflamed tissue, so that is the DE direction, not drug biology.
- Top candidate KOs are the interferon programme (LAP3, GBP5, GBP1, IFITM3, TAP1, CXCL9, STAT1, VAMP5), plus NAMPT, PIM1, PDCD1LG2 and IL2RA. The ISG effectors are the family the biology review dropped; STAT1/JAK is the druggable node.
- Reading: frozen Geneformer separates positive from negative controls a little and adds a small signal beyond DE. Fine-tuning would sharpen the classifier (probe AUROC has room) but not the size of a single-gene KO shift, so it is low priority for ranking. Open: run the same probe on TranscriptFormer and STATE SE (embeddings already mirrored) and scGPT when it lands, then rank by agreement.

### 2026-11-29 — linear-probe ISP on TranscriptFormer and STATE SE, plus a 3-model ensemble

- `isp_probe_check.py` now takes `--model` (geneformer, transcriptformer, state_se, scgpt) and writes `<model>_*.tsv`. Added [isp_probe_ensemble.py](hpc/nemo_ibd_fm/isp_probe_ensemble.py): mean null-calibrated z across models, re-calibrated against the null genes, plus agreement counts and the same control and DE-residual tests. Outputs in `results/isp_probe_check/ensemble_*.tsv`.
- Probes: TranscriptFormer donor AUROC 0.77–0.84, STATE SE 0.80–0.83, Geneformer 0.76–0.85. Chip lot among healthy cells: TranscriptFormer 0.41–0.76, STATE SE 0.44–0.64.
- DE echo: Spearman with DE is 0.05–0.59 for every model, so none is above 0.8. After regressing out DE, candidate KOs no longer beat null in any model (AUROC 0.50–0.54) or in the ensemble (0.51).
- Controls: only Geneformer separated the cell-intrinsic positive KOs from null (0.63). TranscriptFormer 0.55, STATE SE 0.48, ensemble 0.59 (p 0.12) and 0.52 after DE. NR3C1 OE moves healthy-ward in the ensemble (0.85, n 4) but loses it after DE.
- Model agreement is low: pairwise Spearman of candidate KO z is 0.20–0.35, and 0.14–0.30 after DE.
- The consistent result is the IFN-γ/JAK–STAT1 programme in ITGA4+ and CD163-lo macrophages. Ensemble top 10: GBP1, STAT1, LAP3, GBP5, VAMP5, IFITM3, CXCL10, NAMPT, CR1, F13A1. All three models agree (z < −1) on GBP1, STAT1, VAMP5, F13A1, CXCL9 and PDE4B. F13A1 is review-dropped and PDE4 inhibitors failed in IBD trials.
- Reading: the frozen-FM ensemble does not add a ranking signal beyond DE and does not recover the positive controls. Use it for the model-use rationale and as a tie-break, not for selection. STAT1 is the defensible example (JAK inhibitors are approved in IBD). Open: add scGPT when its embeddings land (rerun both scripts).

### 2026-11-29 — Local embedding probe validation

- Replayed the three probe runs and ensemble in a scratch directory. All 16 tables matched byte for byte. Each archive held 87,600 finite embeddings with matching metadata and 428 edit blocks. Compared with Frederick's shortlist and candidate pool, the 52 genes overlap 8 of 39 and 22 of 383 respectively.
- Geneformer and TranscriptFormer returned identical embeddings for all 26,290 zero-count KO rows and their unedited sources. STATE SE differed for every one. Median relative embedding change was 8.54%. Applied to the same probe, the median absolute no-op block score was roughly half the median absolute expressed-KO block score. The public STATE loader randomly orders tied counts, which could explain the variation. The installed build used on NEMO still needs to be checked. Excluding STATE SE from the existing ensemble increased descriptive positive-control AUROC from 0.589 to 0.604 and changed four of its top ten genes.
- Ran a separate sensitivity with fold-local scaling, donor-weighted fitting and donor-averaged edit scores. With chip-g-only Discovery training and Replication evaluation, the three-model KO ensemble scored 0.469 for the script's selected positives versus nulls. A logistic probe trained on log-normalized counts and scored on the same one-gene zeroing operation scored 0.650. These are descriptive values because gene–label blocks share donors and genes.
- The current probe also pools expression-quintile nulls within each label and edit type, scores targets without verifying pre-edit token coverage, and ranks by the most extreme cell type. The open corrections are deterministic paired tokenization with no-op checks, a coverage and cell-identity check, and a matched baseline with cohort validation. Probe code and result tables were preserved.

### 2026-11-29 — scGPT added; 4-model probe ensemble

- NEMO (read-only, via the guardrails skill): scGPT job `65265830` COMPLETED 0:0 in 36 min, and scoring job `65265831` COMPLETED. Pulled `scgpt_emb.npz` (86 MB), `scgpt_coverage.tsv`, `nemo_fm_52_ranked.csv`, `nemo_fm_per_pair_scores.tsv` and `nemo_fm_diagnostics.md` to `artifacts/nemo_ibd_fm/outputs/`. Nothing was written on the cluster.
- The cluster's cosine-shift scoring (`score_and_rank.py`) wrote `nan` control z and PCA correlations for Geneformer, scGPT and TranscriptFormer in `nemo_fm_diagnostics.md`, probably because the KO in-window gate makes them NA. Do not use `nemo_fm_52_ranked.csv` until that is fixed; use `results/isp_probe_check/ensemble_candidate_ranking.tsv`.
- scGPT probe: donor AUROC 0.79–0.82, but it predicts chip lot among healthy cells at 0.57–0.87 (0.87 in CD163-lo), the most batch of the four. It repeats DE the most (Spearman 0.41–0.61; KO absolute 0.60). Its null genes barely move (5–95% −0.7% to +0.5% of the gap), so its z values are inflated (to −21). Cell-intrinsic positive KOs 0.53, and 0.36 after removing DE.
- The ensemble now caps each model's z at ±5 before averaging, so scGPT cannot dominate. Four models: cell-intrinsic positive KOs AUROC 0.61 (p 0.08) and 0.51 after DE; candidate KOs 0.76 and 0.57 (p 0.07) after DE; negative controls 0.51 and 0.43. Pairwise agreement on candidate KO z is 0.20–0.41; scGPT agrees best with Geneformer (0.41).
- Ensemble top 10: GBP1, VAMP5, LAP3, GBP5, IFITM3, TAP1, MT2A, CR1, STAT1, CXCL9, all IFN-γ/JAK–STAT1 programme in ITGA4+, CD163-hi and CD163-lo macrophages except CR1. All four models agree (z < −1) on GBP1, VAMP5, STAT1, CXCL9, F13A1 and PDE4B. STAT1 has 3 labels below z −2.
- Conclusion is unchanged from three models: no ranking signal beyond DE and no recovery of the positive controls. Use the ensemble for the model-use rationale and as a tie-break; STAT1 is the example target.

### 2026-11-29 — critique of the "scFM pivot" proposal and backfill plan

- Reviewed an external proposal (drop scFM fine-tuning, use the 0.65 log-count LR probe as disease axis, project public perturbation signatures, scFM context gating, safety and bootstrap) against results on `frederick`, `origin/fung`, `origin/szonja` and `origin/leif`. Saved the critique and a stepwise build plan in [backfill/PLAN.md](backfill/PLAN.md).
- Main corrections: 0.47 vs 0.65 is within noise (about six positive genes sharing donors, 0.47 from a three-model run that includes the non-deterministic STATE SE). The robust result is no signal beyond DE in any of four models. Zeroing a gene in a linear log-count probe is −w·x, which is a DE proxy, so use the Stage 05 cohort-split limma signatures as the disease axis. Replogle and LINCS barely cover this pool (ST-SE-Replogle 3/52), so use PROGENy, CollecTRI and CytoSig footprints. Cut scFM context gating, since one reference per class leaves ranks unchanged. The leaderboard rewards external evidence, so the reversal score orders and vetoes only within external-evidence tiers.
- Pool to score: 391 genes (Frederick's 383 ∪ Szonja keep-52, minus submission 1). Nothing has been run. Open: Steps 1–7 in the plan; pre-register the positive-control gate and the probe.py swap cost before choosing the 39.

### 2026-11-29 — backfill proposal checked against completed benchmarks

- Verified the four-model control results, the 391 possible additions, the scoring brief and Harvey’s offline data-only versus data-plus-model comparison. The latter increased held-out hits in the top 20 from 4 to 6 while total hits in the top 100 went from 10 to 9. This supports keeping model evidence in the rationale and testing ordering separately from target selection.
- Recommended auditing coverage and distinct footprints before scoring, validating within mapped mechanism classes, and bootstrapping the Stage 05 fit with its covariates. A failed validation gate should disable reversal-based vetoes as well as ranking weights. The decision on individual tail swaps remains open. No model jobs, footprint scoring or submission changes were made.

### 2026-11-29 01:35 — backfill pre-registration frozen (before any scoring)

- Revised [backfill/PLAN.md](backfill/PLAN.md) after review and wrote [backfill/PREREGISTRATION.md](backfill/PREREGISTRATION.md). Footprints were downloaded to `backfill/refs/`: PROGENy top 500, CollecTRI and CytoSig 43 cytokines.
- SHA-256 before scoring: PREREGISTRATION.md `f826d5632b2f0e5662d3246bea6aa4d408d37e67c25d35d7fa94916e84374984`, footprint_map.tsv `65c2846e0e1124fc50ae41ac5d6991b5f94c679f984f46839322da251e015bc1`, controls.tsv `dea4359a7298b60417612eb3078438899b7b7c9c28bfc14566ab12a2867a29c2`.

### 2026-11-29 — backfill footprint reversal run (pre-registered)

- Ran `backfill/build_pool.py`, `reversal.py`, `bootstrap.py`, `safety.py` and `select.py` (shared code in `fplib.py`). Pool: 391 genes. 42 have a footprint, sharing 35 distinct footprints; 6 mappings have outside direction evidence (3 support, 3 contradict). Atlas coverage for the pool was rebuilt in `backfill/expression_coverage/` (1,081 genes).
- The gate failed in Replication (AUROC 0.67 against the required 0.78). Bootstrap intervals confirm that all controls are robustly on. The Python re-fit of Stage 05 matches limma at ρ ≥ 0.999. DE echo is 0.18. Five essential genes were removed and 78 epithelial bystanders flagged.
- Swaps against submission 1 ranks 62–100: A = B (one swap, EPSTI1 → CD274; do not use, because PD-L1 blockade causes colitis). C (20 swaps) is H1 65→59, H2 82→73, H3 79→93, H5 41→53, H6 28→32, H7 26→25. Amendment 1 (Open Targets as the final tie-break) is recorded in PREREGISTRATION.md.
- Open: decide whether to submit a reviewed subset of C (✔ swaps CCR1, FKBP1A, RHBDF2, SIRT1; check why FKBP1A was excluded earlier) or keep the submission 1 tail. Any reviewed subset is post-hoc and needs probe counts. Paste the rationale draft from RESULTS §6. Nothing committed.

### 2026-11-29 — STORY.md added

- Added [STORY.md](STORY.md), a plain-English, step-by-step summary of the project (QC → donor DE → submission 1 → four-scFM probe → pre-registered footprint test → swap options), with the key numbers and links. Nothing committed.

### 2026-11-29 — latest commit, compute status and model tie-break audit

- Reviewed local commit `eb51dde` and fetched remote branch tips. The NEMO user queue was empty at 01:56 UTC. Accounting confirmed final scoring completed, and the remote outputs included Geneformer embeddings and repaired coverage. No matching local analysis process was visible. CX3 refused noninteractive SSH, so current PBS queue status is unverified; its recorded QC run finished earlier.
- Replayed swap selection from the committed scored pool, reproduced all three ranked CSVs, then removed only the scFM tie-break. All three changed at exactly one rank: CD274 at 100 became TNFSF8. Only 22 of 365 eligible additions had an scFM value. With signature reversal already disabled and no independent recovery advantage for gene zeroing, the remaining decision is evidence review for submission 2. The STAT1 example is an ensemble rank of nine. No new training, cluster jobs or candidate list edits.

### 2026-11-29 — tractability proposal reviewed

- Cross-checked the submitted 100 against the saved evidence export. All 100 matched, and 84 already have at least one modality label. The backfill safety script reads Open Targets essentiality and healthy epithelial expression for the candidate pool. It does not independently query DepMap.
- A focused report-only audit could verify the exact drug or probe, mechanism and intended direction for JAK1 and proposed swaps. Pharos Tchem alone does not establish probe quality. gnomAD v4.1.1 recommends LOEUF below 0.45 if a cutoff is needed. Tissue expression and germline constraint can flag follow-up questions. Neither establishes a therapeutic window. No new scan or ranking was run. Submission 2 remains undecided.

### 2026-11-29 — tractability scan completed

- Joined the submitted 100 and CCR1, FKBP1A, RHBDF2 and SIRT1 to Open Targets 26.09, Pharos, HPA v26, gnomAD v4.1.1, GTEx v8, DepMap 24Q4 and regenerated IBDverse coverage. The submitted list has 14 targets with a curated high-quality probe, 17 with LOEUF below 0.45 and 20 with an epithelial expression flag. Six genes lack a LOEUF estimate.
- Added the evidence table and manually reviewed intervention direction for JAK1 and the four additions against primary sources. Verified that table rows 1–100 match the ranked CSV exactly. Raw downloads and the join script are in the gitignored `artifacts/tractability/` directory. Submission 2 remains undecided.

### 2026-11-29 — set D: 3-swap functional-bucket gamble

- Added `backfill/hyp.py`, which holds the probe hypotheses and matches `select.py` exactly (checked by assertion against `swap_probe.tsv`). Also added `backfill/bucket_swap.py`, which builds [submission2_candidates/D_top100.csv](backfill/submission2_candidates/D_top100.csv): submission 1 with ranks 98–100 (CPEB4, RNASET2, EPSTI1) replaced by RHBDF2, C5AR1 (complement) and CDH11 (fibroblast).
- Change in hits against submission 1: H1 0, H2 −2, H3/H3b/H4 +1, H5 0, H6 0, H7 −3, H8 −1. No loss under the hypotheses nearest the observed score. The possible gain is one or two functional buckets (3.57 points each) if complement or fibrosis is missing; the bucket definitions are unknown. Recorded as post-hoc amendment 3 in PREREGISTRATION.md and as section 8 of RESULTS.md.
- Open: choose between submission 1 and D (or C) for submission 2, and paste the rationale. The other session's tractability work (RESULTS §7, `tractability_scan.tsv`) is not committed yet.

### 2026-11-29 — tiling tree of discovery approaches (read-only)

- Added [backfill/TILING_TREE.md](backfill/TILING_TREE.md), which maps every target-discovery route and marks it done, failed or not done. Main gaps:
  - the Helical platform and `helical` package were never used (no imports in any branch);
  - the inflamed-vs-uninflamed and uninflamed-vs-healthy contrasts were fitted in Stage 05 but never used;
  - no cell-composition or genetics × cell-type analysis;
  - the rationale's example target (TL1A) scored 0, probably because its evidence chain didn't run through our own analysis.
- Recommended order: rebuild the rationale around one example with a complete evidence chain, test one Helical MCP call, then the within-CD contrast and composition checks if time allows. No analysis run and no list changes.

### 2026-11-29 — Helical platform: final-list knockout panel uploaded, runs awaiting approval

- Helical MCP works: authenticated, 5 free credits (renew 2026-12-01), 23 base models. `backfill/helical_isp/build_isp_file.py` built one combined knockout file from the strict focus H5AD. For each of ITGA4+ macrophages, CD163-hi macrophages and fibroblasts it holds 150 healthy reference cells, 100 inflamed control cells, and knockout copies (counts set to 0) for up to 30 expressed set-D genes plus 5 detection-matched null genes. That is 49 distinct final-list genes and 11,250 cells. The manifest is `backfill/helical_isp/isp_manifest.tsv`; the H5AD is in gitignored `artifacts/helical_isp/`.
- Uploaded and registered as Helical dataset `1d86e1da-59b6-4f35-8fbd-521ef5ec859c`. Two embedding runs are queued, waiting for the user's approval: Geneformer gf-12L-104M-i4096 (confirmation `4570bfbd-…`, at most 0.4575 credits) and scGPT (`f988b820-…`, at most 0.49). Both expire 2026-11-30 02:31 UTC.
- Next: after approval, poll `getRunDetails`, download the embeddings and score the shift towards the healthy centroid against the nulls, within each cell type, with the identity check (skill step 6).

### 2026-11-29 07:55 — Helical knockout screen run and scored

- After the user approved the quotes, ran both embeddings on the Helical platform. Geneformer gf-12L-104M-i4096 ran as `mcp-2026-11-29T07-45-21-488Z-qbu7hz` and scGPT as `mcp-2026-11-29T07-45-22-519Z-288uix`. Both succeeded in about 3 minutes, for 0.9475 credits in total. The embeddings are bare 11,250-row `.npy` files in gitignored `artifacts/helical_isp/`. Row order was checked: edited copies land nearest their own unedited cell in 100% (Geneformer) and 45–86% (scGPT) of cases, against 1% by chance.
- Wrote the scoring rules into `backfill/helical_isp/README.md` before the download (SHA-256 `c31ff5ab745dd87c5811a20381948336bcbd0a52363c4342930b64c19616c31a`). The rules cover:
  - the visibility AUROC (must be ≥ 0.6);
  - the shift towards the healthy centroid;
  - beating all 5 nulls with z > 1.64;
  - the identity check;
  - a two-model hit rule;
  - a no-model PCA baseline;
  - a DE echo check.
- Implemented the scoring in `backfill/helical_isp/score_isp.py` (SHA-256 `c66af06a…`). Outputs: `isp_summary.tsv`, `isp_scores.tsv` and `isp_hits.tsv`.
- Result: null.
  - Both macrophage types fail the visibility bar in both models.
  - Shifts are at most 0.12% (Geneformer). Every scGPT macrophage knockout moves cells away from healthy.
  - The 3 two-model genes (JAK1 and PTAFR in ITGA4+, FCGR2A in CD163-hi) are at chance level, and none counts as a hit under the rules.
  - Docs updated: B5b is marked done in `backfill/TILING_TREE.md`; added `backfill/RESULTS.md` §9 and a paragraph in `STORY.md` step 4.
- Still open: choose the submission 2 list (submission 1, D or C), and write the rationale. The suggested model-use sentence is in the helical_isp README. Nothing is committed yet: HANDOVER, `TILING_TREE.md`, `STORY.md`, `RESULTS.md` and `backfill/helical_isp/`.

### 2026-11-29 08:10 — Can the Helical scores rank or back-validate the top of the list? No

- **How the lists were ordered.** These are two different schemes:
  - **Leif** (`origin/leif` `pipeline/14_rank.py`) uses first-match tiers in this order: approved Crohn's targets (6), Crohn's trials that did not fail (24), Krzak effector genes (31), then Open Targets + atlas-verified DE (39). Inside a tier he sorts by C+G for the clinical tiers, OT + 0.5×atlas for effector genes and OT for the last tier.
  - **Submission 1** (`submission1/build_submission1.py`) orders all 100 by the noisy-OR score P. Its tiers are labels only.
- **P is compressed.** 92 of 100 genes sit within 0.01 of their neighbour in P, so the order inside the list is close to a tie almost everywhere.
- **Back-validation (post hoc, no credits).** Within the 49 Helical genes, clinical-tier genes (ITGA4, ITGB1, JAK1, JAK2, MAP3K8, NR3C1, TGFBR1) score slightly higher than the rest: AUROC 0.50–0.74 across models and cell types. The no-model PCA baseline does as well or better (0.46–0.78; 0.78 in ITGA4+ macrophages). Correlation with submission 1's P is between −0.15 and 0.19. The weak preference is therefore expression, not the model.
- **Recommendation given:** do not use the Helical scores, alone or with DE, to rank or tie-break. DE is already inside P (atlas term), and the model signal failed its own visibility check. Keep the submission 1 order. Put the tested-and-rejected reranker in the rationale's ranking-logic and model-use paragraphs. No files changed apart from this log.

### 2026-11-29 08:30 — Szonja's 52 GO-curated genes checked as tail fill

- Added `backfill/szonja52_priority.py`. Outputs: `szonja52_vs_tail.tsv`, `szonja52_probe.tsv` and `submission2_candidates/D2_top100.csv`. The 52 come from `hpc/nemo_ibd_fm/inputs/pathways_curated.csv` (keep rows) ∩ DE. Of these, 5 are already in submission 1 and 22 are eligible after the existing exclusions.
- Ranking the submission 1 tail (62–100) together with the 22 by submission 1's P keeps 38 of 39. Only CD274 enters, and it is rejected because PD-L1 is a brake. A hand-annotated drug-direction and failed-axis check (in the script, from public knowledge; verify before quoting) leaves C5AR1, MMP12 and PLA2G7.
- Built D+2: set D plus FOXP1 → MMP12 (96) and SKAP2 → PLA2G7 (97). Under the hypotheses, H2 goes from 80 to 78 and everything else matches D. Logged as amendment 4 in `backfill/PREREGISTRATION.md` and as `backfill/RESULTS.md` §10.
- Advice given: do not redo the bottom 39 wholesale from the 52. Pick submission 1, D or D+2. Still open: the user's choice, the rationale, and a commit of everything since `ba2fe50`.

### 2026-11-29 08:56 — Zero-credit KO/OE asymmetry and k-NN manifold/identity diagnostics (local)

- Added [backfill/isp_manifold_asymmetry.py](backfill/isp_manifold_asymmetry.py) and ran it locally on cached embeddings (0 credits, no list changes). Outputs in `backfill/isp_diagnostics/` (`nemo_ko_oe_asymmetry_{summary,controls,pairs,ensemble}.tsv`, `manifold_identity_{summary,blocks}.tsv`).
- **KO vs OE directional asymmetry (NEMO 4-FM, 214 gene–label pairs):** the three deterministic models are strongly anti-symmetric (`Geneformer` ρ = −0.71, `TranscriptFormer` ρ = −0.76, `scGPT` ρ = −0.81; 76–83% opposite sign), while `STATE SE` drops to ρ = −0.37 (52% on nulls), confirming its stochastic tie-breaking noise. Even using the KO−OE contrast (`delta_dir_z`), cell-intrinsic positive controls do not separate from nulls after regressing out DE (4-FM ensemble AUROC 0.623 raw → 0.556 residual, p = 0.23; `NR3C1` OE control n = 4 scores 0.879 residual).
- **k-NN manifold ($k=15$, self-excluded), orthogonal excursion & identity preservation:** across both Helical MCP (`gf-12L-104M-i4096`, `scGPT`) and NEMO deterministic models, edited cells stay on-manifold (Helical Geneformer max ΔkNN ratio +0.0029, Helical scGPT +0.102) with ≤1% cell-type identity drop (0% on NEMO KO; STATE SE hits 6.3% drop on nulls with 23× larger random shifts). However, directional purity $|\Delta_\parallel|/\|\Delta\phi\|_2$ is only 5.6–20.8% (80–95% orthogonal to the Healthy–Inflamed axis) and matches nulls in magnitude.
- Ready to paste into the Submission 2 rationale's model-use paragraph; submission 2 list choice and commit remain open.

### 2026-11-29 08:55 — Szonja-52 write-up corrected after an outside review

- The user pasted a review of the 08:30 entry. I checked each claim against the data and the literature.
- **The review was right on these points:**
  - 35 of the 39 tail genes (not 38) outscore every Szonja gene. 38 stay in a P-ranked top 39.
  - The 25 ineligible genes include 17 removed by backfill-only filters (interferon effectors, no Open Targets CD score, housekeeping, not in focus cells), which the first write-up did not mention.
  - The chat table mislabelled H5 (it is "curated, FM-visible"; H4 is "expressed in focus cells").
  - PLA2G7 is not a sane block-target: it inactivates PAF, and darapladib had excess diarrhoea and odour in phase 3.
  - The P re-rank is partly circular.
  - D+2 is weakly dominated by D.
- **The review was wrong on one point:** STAT4 is not in H2 (our Open Targets rank is 329 against a cut-off of 300). Even under submission 1's own looser exclusions, STAT4 does not enter (P 0.62 against 0.67).
- **Changes made:**
  - `szonja52_priority.py` now writes the exclusion reasons (`szonja52_ineligible.tsv`) and the looser-rule check, and builds D+1 (FOXP1 → MMP12, `D1_top100.csv`).
  - Deleted `D2_top100.csv`.
  - Rewrote `backfill/RESULTS.md` §10 with sources, and revised amendment 4 in `PREREGISTRATION.md`.
- Recommendation now: D. Still open: the user's choice and the rationale.
- 09:00: committed all of the above and pushed it to `origin/frederick`, together with the two earlier unpushed commits (`eb51dde`, `ba2fe50`).


### 2026-11-29 — final-list review of `frederick@2e68bdb`

- Verified the local and remote commit and reproduced the seven D/D+1 list and comparison files byte-for-byte in a temporary directory. Szonja’s stricter and looser eligibility checks each admit only CD274 to the P-ranked tail. The comparison reuses submission 1’s own score.
- Compared all three D substitutions with donor-level evidence and primary studies. Human Crohn’s data support RNASET2, the EU revoked avacopan’s authorisation, and two intestinal fibrosis studies support CDH11. The review favours just EPSTI1 → CDH11 at 100. This costs one H7 overlap (26 to 25) and ties on the other eight proxies. The hidden functional categories and submission 2 score remain unknown. This review made no edits to ranked submission files.
- Added three Open Targets 26.09 and Pharos records to the report-only review, with the same gnomAD v4.1.1, HPA v26, GTEx v8, DepMap 24Q4 and atlas criteria used for the original 104. The two tables together cover all 100 unique genes in each candidate list. [Additional target data](backfill/tractability_tail_review.tsv) · [Decision review and primary sources](backfill/RESULTS.md#11-review-of-the-final-list-candidates-at-commit-2e68bdb)
- Confirmed zero qualifying Helical hits and an empty live NEMO queue for the project user. For the rationale, describe the pre-set gate and the actual panel size. In the Szonja comparison, `szonja52_priority.py` forces `replicated_both=True` for all 39 historical tail rows, including 16 classified `Z_none`. This field does not enter the P sort. The final list choice and submission rationale remain open.
- A concurrent local D+1 revision replaces SKAP2 at 97 instead of FOXP1 at 96. Its nine proxy counts match committed D+1. The tractability supplement labels its rank columns with the reviewed commit. New local knockout versus overexpression diagnostics report DE-adjusted ensemble AUROC 0.689 for the selected candidates versus null and 0.556 for the positive knockout controls versus null. The latter provides little support for using this diagnostic to select targets.

### 2026-11-29 09:20 — Second review reconciled; D+1 drops SKAP2; C5AR1 downgraded

- A teammate's review had checked `origin/frederick` before the 09:00 push, so `backfill/` was missing for them. It is on GitHub now (`eb51dde`, `ba2fe50`, `2e68bdb`).
- **Filter counts reconcile.** Their split of 16 failing / 31 eligible reproduces exactly using the exclude column, housekeeping, REVIEW_DROP and the interferon families. Our 25/22 also applies the focus-cell and Open Targets CD filters from `backfill/select.py`. With 22, 31 or 39 eligible genes, only CD274 enters the tail; the script now prints all three.
- **Where they were right:**
  - STAT4 (G 0.50) and IL21R (G 0.42) have genetic support similar to CD274's (0.44). My chat claim that only CD274 had outside support was wrong; RESULTS §10 now says so.
  - RNASET2 and CPEB4 score below SKAP2 and FOXP1 in submission 1. Set D has already removed both.
- **Where they were wrong:** they called darapladib's phase 3 safe. STABILITY showed excess diarrhoea (12% vs 6%) and odour (13% vs 2%).
- **D+1 fixed.** It now swaps SKAP2 → MMP12 at rank 97, because SKAP2 (P 0.698) is the lowest left after D (FOXP1 is 0.738). The hit counts are unchanged, since both genes are in H2, H7 and H8.
- **From the parallel review above (§11):**
  - Fixed `replicated_both`, which was forced to True for tail rows. It is now blank for them and was never used in the P sort.
  - Verified the avacopan point. In June 2026 the EMA's CHMP recommended revoking Tavneos's EU authorisation over unreliable ADVOCATE data; the European Commission decision is unconfirmed. C5AR1 is downgraded to weak in the script, RESULTS §10 and amendment 4.
  - RESULTS §10 now points to §11's single swap (EPSTI1 → CDH11) as the conservative choice. I did not edit §11 or the current-state bullets that the parallel review wrote.
- Not pushed. The working tree also holds the parallel review's uncommitted files: `backfill/isp_diagnostics/`, `backfill/isp_manifold_asymmetry.py` and `backfill/tractability_tail_review.tsv`.
- 09:25: the user pasted the parallel review's recommendation (keep submission 1 ranks 1–99, swap only EPSTI1 → CDH11). It agrees with everything above.
  - Checked against our data: CPEB4 replicates in both cohorts (cd163_hi), and RHBDF2 is significant in Replication only.
  - CDH11 is up in fibroblasts in both cohorts in the exploratory fits (released20 and strict10). The primary Discovery fit has no inflamed fibroblasts.
  - RESULTS §10 now endorses the single swap. Its list file is not built yet, and nothing is pushed.

### 2026-11-29 09:30 — Submission 2 list built and pushed

- The user chose the single swap. Added `submission2/build_submission2.py`, which asserts EPSTI1 at rank 100 and CDH11 absent, and writes `submission2/submission2_top100.csv` (`rank,gene`, 100 unique symbols). Only rank 100 differs from submission 1. Against submission 1, the H1–H8 counts change only in H7 (26 → 25).
- Updated `backfill/RESULTS.md` §10 (decision line), `STORY.md` step 6 and the current-state bullet.
- Committed the whole working tree and pushed it to `origin/frederick`. That includes the parallel review's files (`backfill/isp_diagnostics/`, `backfill/isp_manifold_asymmetry.py`, `backfill/tractability_tail_review.tsv`, RESULTS §11), which the RESULTS and HANDOVER text link to.
- Still open: upload submission 2, write the half-page rationale (7/25 last time), then record the score.

### 2026-11-29 09:18 — Reproducible scFM forensic audit added (`backfill/isp_forensic_audit.py`)

- Added [backfill/isp_forensic_audit.py](backfill/isp_forensic_audit.py) and outputs in `backfill/isp_diagnostics/forensic_*.tsv`, documented in `backfill/RESULTS.md` §12 (0 Helical credits, no change to `submission2/submission2_top100.csv`).
- Showed why the blanket "zero scFM signal" reading over-generalised: (1) `score_isp.py`'s 1-class radial distance hid Helical Geneformer disease visibility (donor-CV linear probe AUROC `0.72–0.80` across all 3 labels, recovering `JAK1` in top-5 healthy-ward KOs in `CD163-hi` and `Fibroblasts` and `NFKB1` inflamed-ward in all 3); (2) Helical `scGPT` has `||ΔU|| = 0` on no-ops but `0.12–0.15` on any expressed KO (per-cell re-binning artifact); (3) NEMO `TranscriptFormer` dropped 40–97% of expressed control KOs outside its 2,047-gene window; (4) directly comparing the 6 cell-intrinsic positive vs 8 negative clinical controls, NEMO `Geneformer-V2-104M` alone achieves gene-level AUROC `0.854` ($p = 0.015$) raw/DE-residualized and `0.875` ($p = 0.010$) residualized on a plain log-count LR baseline (plain DE `0.313`, log-count LR `0.438`; `chip-g` gene-level `0.875`; Discovery→Replication block-level `0.646`, $p = 0.049$), rejecting 8/8 upregulated negative controls while scoring flat-DE `JAK1` healthy-ward.
- List stays unchanged (`submission2/submission2_top100.csv`) because frozen co-expression still promotes ISG effectors and checkpoint brakes (`GBP1`, `LAP3`, `PDCD1LG2`, `CR1`); upgrades the Submission 2 rationale (`Model use` and `Example target = JAK1`). Still open: upload submission 2, paste rationale, record score.

### 2026-11-29 09:50 — Was the scFM null a geometry artefact? Mostly no

- **Question.** The user asked whether the scFM null came from methods that distort relative geometry (clustering, UMAP). None of the scoring used UMAP or clusters. Every score was computed in the full embedding space: raw cosine for Helical, a linear probe for NEMO, and kNN with a disease axis for `isp_manifold_asymmetry.py`.
- **Real geometry issue found.** Raw cosine on these anisotropic embeddings hides the disease axis (scGPT: control and reference are both 0.016 from the healthy centroid). Added `backfill/helical_isp/axis_rescore.py` (post hoc, no credits). It whitens the embeddings with a 30-component PCA fitted on reference and control cells, learns a healthy-vs-inflamed axis with logistic regression, and scores each knockout's shift as a fraction of the control-to-healthy gap.
- **Effect on disease separation.** Geneformer goes from AUROC 0.58–0.60 (cosine) to 0.79–0.80 in macrophages (donor-grouped cross-validation), matching the NEMO probe (0.76–0.85). scGPT stays weak (0.54–0.63).
- **Knockouts still barely move cells.** Geneformer's median shift is under 0.25% of the gap, and the largest is 1.8% (IRF1, ITGA4+). The scGPT numbers are larger but rest on an axis it barely sees, and they are noisy. 85–90% of each edit's displacement is off-axis (direction purity 0.12–0.15). The two models disagree on which genes move cells (Spearman −0.03 to 0.24).
- **Conclusion unchanged.** The models respond coherently: knockout and overexpression move cells in opposite directions (ρ −0.7 to −0.8 in `isp_diagnostics`), and the response tracks DE. They do not separate positive controls. The untested route is a disease-fine-tuned Geneformer before the knockout (B5c), which is Geneformer's own recommended workflow. No list changes.

### 2026-11-29 09:38 — NEMO Geneformer-V2-104M side-run on Leif's 83 unscored Tier 2 genes (119/119 scored)

- Evaluated `origin/leif@44f8e77`'s `submission2/tier2_pool_to_score.tsv` (120 Szonja macrophage DE genes: 36 scored + 84 unscored) on the side, leaving `submission2/submission2_top100.csv` untouched.
- Checked all 120 against DepMap 24Q4 (`1,523` common-essential genes) and Open Targets essentiality: `WARS` removed as core-essential, leaving **119 eligible** (**83 unscored**: 38 up/KO, 45 down/OE, 89 gene–label blocks = `17,800` cells).
- Added [hpc/nemo_ibd_fm/build_tier2_84_h5ad.py](hpc/nemo_ibd_fm/build_tier2_84_h5ad.py) and [hpc/nemo_ibd_fm/slurm/07_tier2_83_geneformer.sbatch](hpc/nemo_ibd_fm/slurm/07_tier2_83_geneformer.sbatch). Ran NEMO job `65278297` on `ga101` (`COMPLETED 00:05:26`, exit `0`, 0 Helical credits) using exact `unperturbed_panel.h5ad` base cells and `oe_q99`; pulled `geneformer_tier2_83_emb.npz` (`17,800 × 768`, 25 MB) into gitignored `artifacts/nemo_ibd_fm/outputs/`.
- Scored all 119/119 genes apples-to-apples on the same 5-fold donor-CV NEMO Geneformer probe and `null_bg` calibration via [backfill/leif_tier2_gf/score_tier2_119_gf.py](backfill/leif_tier2_gf/score_tier2_119_gf.py) (outputs in `backfill/leif_tier2_gf/`):
  - 27 of the top 39 come from the 83 new non-GO genes (`20 OE`, `19 KO`): top new hits are `TYMP` (KO, `z = −21.2`), `CLEC9A` (OE, `−9.5`), `SCN4B` (OE, `−7.5`), `PLD4` (OE, `−7.3`), `MRC1` (KO, `−6.5`), `FAM20A`, `FCGR3A` (KO, `−5.2`), `CLEC4F`, `FCER1A`. Only **1** gene in the top 39 (`F13A1`, review-dropped) sits in H1–H5 (0 valid H1–H5 genes in the clean top 39).
  - Side-by-side proxy counts (`backfill/leif_tier2_gf/candidate_lists_comparison.tsv`):
    - Current `submission2_top100.csv` (`CDH11`@100): `H1=65, H2=82, H3=79, H4=66, H5=41, H6=28, H7=25, H8=26` (`99/100` overlap with Sub 1).
    - Leif `44f8e77` (T1 DE + T2 GF top 39): `H1=26, H2=34, H3=62, H4=62, H5=33, H6=26, H7=22, H8=45` (`45/100` overlap with Sub 1).
    - Hybrid (`Sub1[1..61]` + T2 GF top 39): `H1=49, H2=56, H3=56, H4=47, H5=29, H6=22, H7=26, H8=49` (`61/100` overlap with Sub 1).
- Confirms keeping `submission2/submission2_top100.csv` (with `leif_plan_gf_top100.csv` and `hybrid_sub1_61_gf_clean_top100.csv` saved under `backfill/leif_tier2_gf/` for comparison). Still open: upload submission 2 and submit the rationale.

### 2026-11-29 09:55 — Post-hoc surgical 8-swap focus-cell review candidate (`E_surgical8_top100.csv`)

- Built [backfill/surgical_focus_swap.py](backfill/surgical_focus_swap.py) → [backfill/submission2_candidates/E_surgical8_top100.csv](backfill/submission2_candidates/E_surgical8_top100.csv), `swaps_E_surgical8.tsv`, `swap_probe_E_surgical8.tsv`, and documented in `backfill/RESULTS.md` §13 (`submission2/submission2_top100.csv` left untouched for team review).
- Keeps Submission 1 ranks 1–61 and all §11-defended genes (`CARMIL2`, `HNF4A`, `INAVA`, `RNASET2`, `CPEB4`) fixed; swaps 8 weak non-focus or non-H3 `Tbio` tail genes (`EPSTI1`, `SKAP2`, `CCL20`, `RASGRP1`, `OTUD3`, `GALC`, `IRGM`, `CDKAL1`) for 8 high-conviction focus-cell IBD targets under-scored by Open Targets: `CDH11`, `STAT1` (Geneformer #5/119 `z = −7.53`), `RIPK2`, `IL18`, `TNFSF14`, `NLRP3`, `CARD8`, `CCR1`.
- Fact-checked live: 0/8 DepMap 24Q4 or OT essential, 0/8 healthy-epithelium bystanders verified directly on the 300k atlas, 0/8 failed IBD trials (`EGLN1`/GB004 explicitly dropped after SHIFT-UC Phase 2 failure; `IL6` skipped for `0.0` median focus CPM + `IL6R` already at 67).
- Proxy comparison vs Submission 1 (`swap_probe_E_surgical8.tsv`): `H1 −4`, `H2 −4`, `H3/H3b +4` (`79→83`), `H4 +5` (`66→71`), `H5 +3` (`41→44`), `H6 +3` (`28→31`), `H7 +2` (`26→28`), `H8 +3` (`26→29`), `92/100` overlap with Submission 1. Still open: team review (`submission2_top100.csv` vs `E_surgical8_top100.csv`), final upload and rationale.

### 2026-11-29 — review of `E_surgical8` (commit `0d5a48d`), no list changes

- Reran `surgical_focus_swap.py` in a scratch copy, and all three outputs matched byte for byte. The script needs the gitignored `artifacts/tractability/depmap_24Q4.csv`.
- Checked each DE claim against `results/stage_05_donor_de/full/`. Every quoted effect matches, but support varies by gene:
  - RIPK2 and STAT1 replicate in both cohorts.
  - CCR1 passes in Discovery only, in CD163-hi; in Replication it is +0.36 (q 0.11).
  - CARD8 passes in Discovery only, in ITGA4+ (−0.26, family q 0.04).
  - IL18 passes in Replication only, in CD163-hi (+0.47, family q 0.012); in Discovery it is +0.05.
  - TNFSF14 and NLRP3 have no DE call.
  - For STAT1 and CDH11 in fibroblasts, the "both cohorts" results come from the exploratory released20 and strict10 fits.
- Checked the drug claims:
  - `camoteskimab (GSK-1070806)` is wrong. GSK1070806 is aletekitug; camoteskimab is a separate antibody (CERC-007/MEDI2338).
  - CDAID and PEGASUS are real. CDAID (Crohn's) was completed but downsized and reported no efficacy readout. PEGASUS (UC, phase 1b) started in October 2026.
  - OD-001 had a positive phase 2a in UC (UEG 2026), and AC-101 has phase 1b/2a data.
  - The BI 706321 Crohn's phase 2a was terminated by company decision, with no results.
  - The quisovalimab Crohn's phase 1b (CERC-002) was open label.
  - The ZYIL1 (usnoflast) UC phase 2 is completed; no results were found.
- The bystander flags and CPM values are hardcoded in the script. Five incoming genes trace to `backfill/safety.tsv`. IL18, TNFSF14 and NLRP3 have no committed bystander check.
- Recommendation given:
  - Drop SKAP2 → STAT1. It loses H2 and gains no other proxy. IFNG is in our own exclusion list as an IBD efficacy failure, and the Geneformer z is the IFN echo that §12 says not to use for selection.
  - Without that swap (E7), the counts are H1 61, H2 79, H3 83, H4 71, H5 44, H6 31.
  - A lower-risk core four (CDH11, CCR1, RIPK2, CARD8) gives H1 63, H2 82, H3 80, H4 68, H5 43, H6 29.
  - TNFSF14 and NLRP3 are clinical hedges, not focus-cell atlas targets.
  - The incoming genes took the outgoing slots, so ranks 74–97 no longer follow P.
- Only this log and the current-state bullet changed. Still open:
  - the team's choice between submission 2, E7 and core four;
  - the IL18 drug-name fix in `surgical_focus_swap.py` and RESULTS §13;
  - the upload and the rationale.

### 2026-11-29 — `E_surgical8` fixed as `E_surgical7`

- At the user's request, applied the review fixes. `backfill/surgical_focus_swap.py` now builds `E_surgical7` with 7 swaps, and SKAP2 stays at rank 97. The `E_surgical8` outputs were deleted; they are still in commit `0d5a48d`.
- Corrected the notes:
  - IL18 now names aletekitug (GSK1070806).
  - RIPK2 says BI 706321 was terminated.
  - TNFSF14 and NLRP3 are marked as clinical evidence only, with no DE call.
  - CARD8 and CCR1 are marked as one cohort only.
  - The NLRP3 genetic-direction point is checked against Villani 2009: risk alleles lower NLRP3 expression and IL-1β.
- Added `backfill/surgical_swap_coverage.tsv.gz`. It holds the 14 swapped genes' rows from a fresh `pipeline/build_expression_coverage.py` run on the 300k atlas, which took 28 s.
  - The script applies the `safety.py` bystander rule and asserts a match with `safety.tsv` for the 4 shared genes (CARD8, CCR1, CDH11, RIPK2).
  - It now computes the focus CPMs and a primary-fit DE summary instead of hardcoding them; the old CPM values for IL18, TNFSF14 and NLRP3 were correct, only uncommitted.
  - No incoming gene is flagged; 4 of 7 outgoing genes are.
- Proxy counts: H1 61, H2 79, H3 83, H4 71, H5 44, H6 31, H7 28, H8 29, with 93/100 overlap with submission 1. Rewrote RESULTS §13 and the current-state bullet. Two consecutive runs gave identical outputs.
- Committed and pushed to `origin/frederick`. The script still needs the gitignored `artifacts/tractability/depmap_24Q4.csv`. Still open: the team's choice between submission 2, `E_surgical7` and the core four; the upload; the rationale.

### 2026-11-29 — first-draft rationale merging Leif's `RATIONALE.docx` (not committed)

- Added [submission2/RATIONALE.md](submission2/RATIONALE.md), written for `E_surgical7`. It merges Leif's curation sources, filters and JAK2 example into this branch's pipeline, presented as staged and rerunnable. It covers the four-step ranking, donor-level DE, model use and the example target. Model use covers the Helical platform and the four HPC models: null and control calibration, Geneformer approved-vs-failed AUROC 0.85 against 0.31 for DE, and models used as validation only.
- Removed three claims from Leif's draft that do not fit our list: no Open Targets in the ranking, the top 61 ordered by fold change, and the tail picked by Geneformer.
  - JAK2 numbers now come from Stage 05: Replication CD163-hi +0.38 and ITGA4+ +0.46; Discovery CD163-hi only in the released20 fit; STAT1 2.1–3.4-fold.
- The form text is about 550 words, longer than half a page; the file lists the cut order. The 833-trials figure from Leif was not rechecked.
- Still open: trim the text, get team sign-off, choose the list, upload.
- Later the same day: trimmed the form text to about 380 words. The cut material is listed in the file's notes so it can be put back: the QC clause, covariates, the footprint test, the safety paragraph and the full JAK inhibitor list. Committed and pushed to `origin/frederick`.
- Later: the model-use sentence now labels the Geneformer 0.85 as a post-hoc check on 6 vs 8 controls and notes that the pre-registered four-model test did not separate them (0.61). Committed and pushed to `origin/frederick`.
- Later: model use now describes the prospective attempt: 135 atlas genes on NEMO (Szonja's 52 plus Leif's widened 119) and 49 on Helical were scored before any selection. Candidate knockouts were at null after removing DE (AUROC 0.50–0.57), no gene passed the Helical criteria, and the top hits were excluded interferon effectors, so no gene was selected on model score. Replaces the "validate and order atlas genes" line, which overstated what the final list does. Then tightened the wording throughout to about 410 words without dropping any claim. Committed and pushed to `origin/frederick`.

### 2026-11-29 — repository tidy for outside readers

- Rewrote `README.md` as the entry point: summary, headline results, layout table, data download, how to run, team branches. It points readers to `STORY.md` first.
- Added `pipeline/README.md` (stage table) and `backfill/README.md` (reading order and folder index).
- Renamed `literature stuff/` to `literature/` and fixed the two links to it (this log, `results/gemini_de_audit.md`). Neither file is in a checksum manifest.
- Added `.claude/` to `.gitignore`.
- No code, results or submission files changed.
- Still open: `literature/` holds the published paper PDF and the Helical participant brief, and the repository is public; decide whether they should stay. `submission2/RATIONALE.md` is written for `E_surgical7` while `submission2/submission2_top100.csv` is the one-swap list; reconcile once the team picks.
- Later: at the user's request, untracked the two PDFs in `literature/` (the Krzak et al. paper and the Helical participant brief) and gitignored `literature/*.pdf`. The local copies are kept. They remain in earlier commits on `origin/frederick`; history was not rewritten. The README now cites the paper DOI, and `results/gemini_de_audit.md` names the brief without linking it.
