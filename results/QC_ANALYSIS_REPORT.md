# IBDverse 300k scRNA-seq — Read & QC Analysis Report

**Branch:** `frederick` | **Compute:** Imperial CX3 (`cx3-6-28`, PBS job `50313.pbs-8`, walltime `01:11:05`, peak RAM `15.5 GB`)  
**Trace Status:** `PASS` (`4/4` stages verified; `50/50` tracked files verified via `results/checksums.sha256`)

---

## 1. Status of Reads & QCs (Pre-Analysis Audit)

1. **Raw reads (FASTQ/BAM):** Not present in this repository or hackathon pack. Raw sequencing reads are controlled-access on EGA (`EGAD00001015692`; 10x Genomics 3′ v3/v3.1, CellRanger 7.2.0, GRCh38 / Ensembl 93).
2. **Packaged matrix on disk:** [`data/README.md`](../data/README.md) documents `data/IBDverse_TI_atlas_300k_cells.h5ad` (2,159,736,193 bytes; SHA-256 `cf1fbbb1115745fc4e7515f873e0c7a93c0cd9fde1c2c52379ff5f265dba979a`), subsampled from public ArrayExpress `E-MTAB-16999` (`Full_cohort.h5ad`, *Nature Genetics* 2026) across **343 donors** (232 `Healthy`, 47 `CD_uninflamed`, 64 `CD_inflamed`), keeping all **69,005** hackathon focus cells (`Fibroblasts`, 4 Macrophage subtypes, 2 Monocyte subtypes).
3. **Prior QC status:** **Unprocessed and unaudited.** Stage 00 ([`input_audit.json`](stage_00_input_verify/tables/input_audit.json)) confirmed:
   - `X` holds raw integer UMI counts (`csr_matrix`, `float32`, `nnz=908,402,738`, min `1.0`, max `236,074.0`, max fractional diff `0.0`), passing ClawBio's `detect_processed_input_reason` guardrail.
   - `layers`, `obsm`, `obsp`, `varm`, and `varp` are all empty; no cell-level QC metrics, doublet calls, or donor sex/batch checks existed in `obs`.

---

## 2. Cryptographic Stage Provenance & ClawBio Determinism

Every stage verifies upstream input SHA-256 digests before executing and writes a canonical content-addressed `stage_run_id` into `reproducibility/stage_manifest.json` and `reproducibility/checksums.sha256` ([`pipeline_trace.md`](pipeline_trace.md)):

| Stage | Script / Skill | Run ID (16) | Parent Run ID | Key Outputs |
|---|---|---|---|---|
| `stage_00_input_verify` | `stage_00_input_verify.py` + ClawBio `scrna_io` | `994162a1c7d90b6f` | — | `input_audit.json`, `obs_schema.csv` |
| `stage_01_cell_qc_doublets` | `stage_01_cell_qc_doublets.py` (Scanpy + per-donor Scrublet, `seed=42`) | `70a47512649b2059` | `994162a1c7d90b6f` | 7 QC CSVs, 4 PNGs, 3 `.h5ad` artifacts on CX3 |
| `stage_02_donor_qc_triage` | `stage_02_donor_qc_triage.py` + ClawBio `sample-qc-triage` (`4549862`) | `dd4889c34fe25f6b` | `70a47512649b2059` | `donor_sex_concordance.csv`, `batch_confounding_audit.csv`, ClawBio triage pack |
| `stage_03_clawbio_scrna_focus` | `stage_03_clawbio_scrna_focus.py` + ClawBio `scrna-orchestrator` (`4549862`) | `1c8d25263383a006` | `70a47512649b2059` | Leiden UMAP, 22 clusters, dataset & within-label DE tables |
| `stage_04_trace_verify` | `stage_04_trace_verify.py` + `verify_trace.py` | — | DAG verified `PASS` | `pipeline_trace.json`, `checksums.sha256`, `cx3_large_artifacts.sha256` |

> **Pinned ClawBio commit:** `45498629f6ca93ef21785c22f875b734382ce0f3` (`ClawBio/ClawBio`).  
> **Verify locally:** `shasum -a 256 -c results/checksums.sha256 && python3 pipeline/verify_trace.py --results-dir results --skip-large`

---

## 3. Key Cell & Gene QC Findings (300,000 Cells × 33,538 Genes)

From [`qc_summary_overall.csv`](stage_01_cell_qc_doublets/tables/qc_summary_overall.csv), [`qc_summary_by_category.csv`](stage_01_cell_qc_doublets/tables/qc_summary_by_category.csv), [`qc_summary_by_label.csv`](stage_01_cell_qc_doublets/tables/qc_summary_by_label.csv), and [`qc_attrition_table.csv`](stage_01_cell_qc_doublets/tables/qc_attrition_table.csv):

- **Global medians:** 6,541 UMIs/cell, 2,539 genes/cell, `7.12%` MT, `8.47%` ribosomal.
- **Lineage-dependent mitochondrial fraction (do NOT apply a global 20% MT cutoff to epithelial cells):**
  - `Enterocyte` (59,548 cells): median `19.03%` MT (`45.47%` > 20% MT, `2.99%` > 50% MT).
  - `Stem cell` (12,042 cells): median `17.74%` MT (`41.25%` > 20% MT, `5.32%` > 50% MT).
  - `Secretory` (37,907 cells): median `10.49%` MT (`19.51%` > 20% MT, `3.99%` > 50% MT).
  - In contrast, stromal/immune lineages have low MT%: `Mesenchymal` (`4.90%`), `Myeloid` (`3.95%`), `T cell` (`5.52%`), `B cell` (`4.39%`), `Plasma B cell` (`2.01%`).
  - Applying a **lineage-aware filter** (`min_genes >= 200`, `total_counts >= 500`, `pct_mt <= 50%` for epithelial vs `<= 20%` otherwise, `pct_hb <= 5%`, and removing per-donor Scrublet doublets) retains **273,242 / 300,000 cells (91.08%)** across all **343/343 donors**.
- **Focus cell types (69,005 cells — kept in full in the atlas) & low-RNA monocytes:**
  - `Fibroblasts` (7,738 → **7,218** clean; 93.3%): med 2,646.5 genes, `4.62%` MT.
  - `Macrophages CD163-hi` (11,336 → **10,000**; 88.2%): med 4,153 genes, `6.33%` MT.
  - `Macrophages CD163-lo` (20,343 → **18,252**; 89.7%): med 626 genes, `4.05%` MT.
  - `Macrophages ITGA4+` (12,298 → **11,867**; 96.5%): med 4,179.5 genes, `4.73%` MT.
  - `Macrophages CCL3/4+ CXCL9/10+` (2,373 → **2,317**; 97.6%): med 2,619 genes, `4.95%` MT.
  - `Monocytes S100A8/9+` (12,496 → **11,364**; 90.9%): med **448 genes**, 774 UMIs, `0.37%` MT.
  - `Monocytes SOD2+` (2,421 → **2,076**; 85.7%): med **379 genes**, 783 UMIs, `0.90%` MT.
  - **Critical pitfall avoided:** A naive `min_genes >= 500` filter would discard >50% of both monocyte populations; `min_genes >= 200` + `pct_mt <= 20%` + `pct_hb <= 5%` + per-donor Scrublet retains **63,094 / 69,005 focus cells (91.43%)** across **28,868 expressed genes** (`>=3` cells).
- **Per-donor Scrublet doublet detection:** Auto-thresholding succeeded on **343 / 343 donors** (`auto` mode; 0 fallbacks), identifying **920 predicted doublets (`0.31%` overall)** with donor median `0.23%` (max `3.33%`).
- **Hemoglobin gene regex hygiene:** Using `^HB[ABDEGMQZ][0-9]*$` matched the 10 true hemoglobin genes and avoided false positives on `HBEGF`, `HBS1L`, and `HBP1`. Only **25 cells** (`0.008%`) had `>5%` hemoglobin UMIs.

---

## 4. Donor Sex Concordance, ClawBio Triage & Batch Confounding (`stage_02`)

From [`donor_sex_concordance.csv`](stage_02_donor_qc_triage/tables/donor_sex_concordance.csv), [`batch_confounding_audit.csv`](stage_02_donor_qc_triage/tables/batch_confounding_audit.csv), and ClawBio [`sample-qc-triage` report](stage_02_donor_qc_triage/clawbio_sample_qc_triage/report.md):

1. **Transcriptional sex concordance:** **343 / 343 donors (100%)** match annotated `sex` (`XIST` vs Y-chromosome panel `RPS4Y1/DDX3Y/UTY/EIF1AY/KDM5D`), with **0 mismatches** and **0 ambiguous** donors.
2. **ClawBio `sample-qc-triage`:** **334 / 343 pass**; **9 donors** (`1B93467884F246`, `3CAB97F5A5AC13`, `939E6C0628D2F6`, `99BA080922C136`, `9A7D25A773FFF1`, `A98723092B1FB1`, `C8C810F414301E`, `F211C1C8D550EC`, `FD5121B50F5FAB`) are flagged solely for `batch_shift` because their whole-biopsy donor median MT% (`15.30%`–`23.88%`) exceeds ClawBio's generic `15%` cutoff—driven by higher epithelial capture rather than poor library complexity (`0.84–0.93`) or contamination (doublet rate `0.39%`–`1.56%`).
3. **Strong reagent-lot confounding with clinical `condition` (CRITICAL):**
   - `cohort` (`p = 0.309`, Cramér's V = `0.0828`) and `sex` (`p = 0.185`, V = `0.0992`) are balanced across `Healthy` / `CD_uninflamed` / `CD_inflamed`.
   - **All 10x technical covariates are strongly associated with `condition`**: `chip_lot` (`p = 1.63e-5`, V = `0.4577`), `bead_lot` (`p = 8.47e-5`, V = `0.4461`), `gem_lot` (`p = 3.14e-5`, V = `0.4175`), `enzyme_lot_BLP` (`p = 5.92e-5`, V = `0.2885`), `chip_version` (`p = 3.10e-8`, V = `0.2436`), `bead_version` (`p = 3.98e-7`, V = `0.2424`), `atlas` (`p = 1.38e-4`, V = `0.2277`), and `age_binned_10` (`p = 5.26e-5`, V = `0.2328`).
   - Donor median `% MT` also differs by condition (`Kruskal H = 25.89`, `p = 2.38e-6`: lower in `CD_inflamed` `5.7%` vs `Healthy` `8.1%` due to immune infiltration / epithelial loss).
   - **Downstream implication:** Never run unadjusted cell-level DE as the sole ranking signal; adjust for `gem_lot`/`chip_lot` + `individual_id` (donor-level pseudobulk / mixed models) and leverage foundation model embeddings (Geneformer / scGPT / scVI) + Discovery/Replication splits.

---

## 5. ClawBio `scrna-orchestrator` Focus Baseline (`stage_03`)

Running ClawBio's deterministic `scrna-orchestrator` on the 68,796 doublet-filtered focus cells (`min_genes=200`, `min_cells=3`, `max_mt_pct=20.0`, `n_top_hvg=3000`, `n_pcs=50`, `leiden_resolution=0.8`, `random_state=42`):
- **Analyzed:** `63,094` cells × `28,868` genes → **22 Leiden clusters** ([`cluster_summary.csv`](stage_03_clawbio_scrna_focus/clawbio_scrna_orchestrator/tables/cluster_summary.csv), [`umap_leiden.png`](stage_03_clawbio_scrna_focus/clawbio_scrna_orchestrator/figures/umap_leiden.png)).
- **Dataset-level `condition` contrasts (3 pairs):** Top genes include `NAMPT`, `SRGN`, `SOD2`, `PTPRC`, `GK`, `S100A9`, `LYN`, `LITAF`, `NEAT1`, `S100A8`.
- **Within-label `condition` contrasts (7 labels × 3 pairs = 21 contrasts, 0 skipped):**
  - `Fibroblasts` (`CD_inflamed` vs `Healthy`): `NNMT`, `STAT1`, `B2M`, `HLA-B`, `EPSTI1`, `JUNB`, `SOD2`, `VMP1`
  - `Macrophages CCL3/4+ CXCL9/10+`: `C15orf48`, `LITAF`, `DOCK4`, `IDO1`, `PTGS2`, `VEGFA`, `MT2A`, `ELL2`
  - `Macrophages CD163-hi`: `STAT1`, `LAP3`, `TYMP`, `VMP1`, `CTSB`, `LAMP1`, `GBP1`, `FCGR3A`
  - `Macrophages CD163-lo`: `SELENOP`, `STAT1`, `CTSC`, `CTSB`, `SLC40A1`, `HLA-B`, `MRC1`, `FCGR3A`
  - `Macrophages ITGA4+`: `STAT1`, `TYMP`, `LAP3`, `WARS`, `GBP1`, `PSME2`, `VAMP5`, `GK`
  - `Monocytes S100A8/9+` / `Monocytes SOD2+`: `NAMPT`, `SAT1`, `SRGN`, `G0S2`, `GK`, `FTH1`, `PLEK`, `HCAR3`

---

## 6. Clean Artifacts Available on CX3 for Downstream Target Discovery

Stored in `/rds/general/user/fas324/home/helical-hack-26/artifacts/` (SHA-256s in [`cx3_large_artifacts.sha256`](cx3_large_artifacts.sha256)):
1. `IBDverse_focus_69k_qc_clean.h5ad` (`63,094` × `28,868`, raw integer UMI counts in `X`, `var['gene_ids']` Ensembl IDs intact) — **recommended primary input** for Helical / Geneformer / scVI / target ranking (`SHA-256: 7a257745da6812e10426624cfea58e9542ab0e52e06e1792195aaf27e1c46370`).
2. `IBDverse_TI_atlas_300k_qc_annotated.h5ad` (`300,000` × `33,538`, all QC metrics, lineage-aware flags, and per-donor Scrublet scores in `obs`, raw counts untouched) — use `obs['qc_pass_lineage_aware']` (`273,242` cells) if modeling the full tissue context (`SHA-256: cbcdd49e1c7c25feddc0e6d60f6a8dd7f9d52eebef849bfaea43c295a5bc22bf`).
3. `IBDverse_focus_69k_doublet_filtered_raw.h5ad` (`68,796` × `33,538`, doublet & high-HB filtered pre-threshold focus input) (`SHA-256: 37147767cb1ae1d7b8159ebb442ddbd5682a857d1017a2fdd2a77b1655991827`).
