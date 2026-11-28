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
- **Submission 1 (built, not yet submitted):** [submission1/submission1_top100.csv](submission1/submission1_top100.csv). It is external-evidence-first: Leif's literature list, Szonja's evidence prior and Open Targets, filtered and ordered with the Stage 05 × PyDESeq2 consensus DE. It has no FM or LR score in the ranking. [submission1/README.md](submission1/README.md) holds the method, the pre-registered probe (expected hits under eight hidden-list hypotheses), the decision rules for submission 2 and a rationale draft.

- **Frederick's DE for the last 39.** Start with the [last-39 runbook](submission1/FREDERICK_DE_LAST_39.md). The [candidate pool](submission1/leif39_candidate_pool.tsv) contains 383 eligible genes. The [39 picks](submission1/leif39_reselected.tsv) use Frederick’s cohort evidence and enrichment for ranking. The [alternative top 100](submission1/alt_leif_top100_reselected39.csv) preserves Leif's first 61 ranks.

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

### 2026-11-28 — CCC literature review (LIANA+ / CellPhoneDB)

- Searched the literature on LIANA+, CellPhoneDB v5, NicheNet/MultiNicheNet, foundation-model perturbation benchmarks and target-success evidence. Saved the summary and a proposed pipeline in [CCC notes](literature%20stuff/CCC_LIANA_CellPhoneDB_notes.md).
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
