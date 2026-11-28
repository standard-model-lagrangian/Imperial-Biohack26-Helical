# Pipeline Provenance & Checksum Trace

- **Generated (UTC):** 2026-11-28T15:40:01.396077+00:00
- **Verification status:** `PASS`

## Stage DAG

| Stage | Run ID (short) | Parent Run IDs | Script SHA-256 (16) | Duration (s) | Outputs |
|---|---|---|---|---:|---:|
| `stage_00_input_verify` | `994162a1c7d90b6f` | — | `5dfe5f8448dbfc9b` | 36.8 | 2 |
| `stage_01_cell_qc_doublets` | `70a47512649b2059` | `stage_00_input_verify:994162a1c7d90b6f` | `9c31a3c8ff921c5e` | 2146.3 | 14 |
| `stage_02_donor_qc_triage` | `dd4889c34fe25f6b` | `stage_01_cell_qc_doublets:70a47512649b2059` | `a12a864d12a3025d` | 12.1 | 10 |
| `stage_03_clawbio_scrna_focus` | `1c8d25263383a006` | `stage_01_cell_qc_doublets:70a47512649b2059` | `dfd7f2ede7f97b4e` | 1571.5 | 15 |

## Large Artifacts Stored on CX3 RDS (Excluded from Git)

| File | Stage | Size (bytes) | SHA-256 |
|---|---|---:|---|
| `IBDverse_TI_atlas_300k_qc_annotated.h5ad` | `stage_01_cell_qc_doublets` | 2,127,692,318 | `cbcdd49e1c7c25feddc0e6d60f6a8dd7f9d52eebef849bfaea43c295a5bc22bf` |
| `IBDverse_focus_69k_doublet_filtered_raw.h5ad` | `stage_01_cell_qc_doublets` | 342,408,656 | `37147767cb1ae1d7b8159ebb442ddbd5682a857d1017a2fdd2a77b1655991827` |
| `IBDverse_focus_69k_qc_clean.h5ad` | `stage_01_cell_qc_doublets` | 328,059,349 | `7a257745da6812e10426624cfea58e9542ab0e52e06e1792195aaf27e1c46370` |
| `contrastive_markers_full.csv` | `stage_03_clawbio_scrna_focus` | 13,018,469 | `4c4701fe3179eccdf9f432c7c5432a9fd83ff88d4489550982a7b6e60a4adfea` |
| `within_cluster_contrastive_markers_full.csv` | `stage_03_clawbio_scrna_focus` | 97,554,336 | `735d6916829d79c91527c1e7944996678b916a7049cf765f5904cfc723b69b57` |

## Verification Commands

```bash
shasum -a 256 -c results/checksums.sha256
python3 pipeline/verify_trace.py --results-dir results --skip-large
```
