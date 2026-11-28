#!/usr/bin/env bash
# Stage: stage_00_input_verify (994162a1c7d90b6f)
# Generated: 2026-11-28T14:32:38.201509+00:00
set -euo pipefail
/rds/general/user/fas324/home/venvs/helical-qc/bin/python3 stage_00_input_verify.py --input /var/tmp/pbs.50313.pbs-8/ibdverse_work/data/IBDverse_TI_atlas_300k_cells.h5ad --expected-sha256 cf1fbbb1115745fc4e7515f873e0c7a93c0cd9fde1c2c52379ff5f265dba979a --readme /var/tmp/pbs.50313.pbs-8/ibdverse_work/data/README.md --clawbio-dir /rds/general/user/fas324/home/helical-hack-26/third_party/ClawBio --output-dir /var/tmp/pbs.50313.pbs-8/ibdverse_work/results/stage_00_input_verify --repo-root /rds/general/user/fas324/home/helical-hack-26
