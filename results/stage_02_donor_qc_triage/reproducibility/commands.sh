#!/usr/bin/env bash
# Stage: stage_02_donor_qc_triage (dd4889c34fe25f6b)
# Generated: 2026-11-28T15:13:17.534297+00:00
set -euo pipefail
/rds/general/user/fas324/home/venvs/helical-qc/bin/python3 stage_02_donor_qc_triage.py --donor-table /var/tmp/pbs.50313.pbs-8/ibdverse_work/results/stage_01_cell_qc_doublets/tables/qc_summary_by_donor.csv --parent-manifest /var/tmp/pbs.50313.pbs-8/ibdverse_work/results/stage_01_cell_qc_doublets/reproducibility/stage_manifest.json --clawbio-dir /rds/general/user/fas324/home/helical-hack-26/third_party/ClawBio --output-dir /var/tmp/pbs.50313.pbs-8/ibdverse_work/results/stage_02_donor_qc_triage --repo-root /rds/general/user/fas324/home/helical-hack-26
