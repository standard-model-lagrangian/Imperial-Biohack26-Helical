#!/usr/bin/env bash
# Stage: stage_03_clawbio_scrna_focus (1c8d25263383a006)
# Generated: 2026-11-28T15:39:41.221134+00:00
set -euo pipefail
/rds/general/user/fas324/home/venvs/helical-qc/bin/python3 stage_03_clawbio_scrna_focus.py --input /var/tmp/pbs.50313.pbs-8/ibdverse_work/artifacts/IBDverse_focus_69k_doublet_filtered_raw.h5ad --parent-manifest /var/tmp/pbs.50313.pbs-8/ibdverse_work/results/stage_01_cell_qc_doublets/reproducibility/stage_manifest.json --clawbio-dir /rds/general/user/fas324/home/helical-hack-26/third_party/ClawBio --output-dir /var/tmp/pbs.50313.pbs-8/ibdverse_work/results/stage_03_clawbio_scrna_focus --random-state 42 --repo-root /rds/general/user/fas324/home/helical-hack-26
