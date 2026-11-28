#!/usr/bin/env bash
# Stage: stage_01_cell_qc_doublets (70a47512649b2059)
# Generated: 2026-11-28T15:11:01.158797+00:00
set -euo pipefail
/rds/general/user/fas324/home/venvs/helical-qc/bin/python3 stage_01_cell_qc_doublets.py --input /var/tmp/pbs.50313.pbs-8/ibdverse_work/data/IBDverse_TI_atlas_300k_cells.h5ad --parent-manifest /var/tmp/pbs.50313.pbs-8/ibdverse_work/results/stage_00_input_verify/reproducibility/stage_manifest.json --output-dir /var/tmp/pbs.50313.pbs-8/ibdverse_work/results/stage_01_cell_qc_doublets --artifacts-dir /var/tmp/pbs.50313.pbs-8/ibdverse_work/artifacts --clawbio-dir /rds/general/user/fas324/home/helical-hack-26/third_party/ClawBio --random-state 42 --repo-root /rds/general/user/fas324/home/helical-hack-26
