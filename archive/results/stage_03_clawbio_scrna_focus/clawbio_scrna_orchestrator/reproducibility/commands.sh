#!/usr/bin/env bash
# Reproducibility script — ClawBio scRNA Orchestrator
# Generated: 2026-11-28 15:39 UTC

set -euo pipefail

python skills/scrna-orchestrator/scrna_orchestrator.py --input /var/tmp/pbs.50313.pbs-8/ibdverse_work/artifacts/IBDverse_focus_69k_doublet_filtered_raw.h5ad --output /var/tmp/pbs.50313.pbs-8/ibdverse_work/results/stage_03_clawbio_scrna_focus/clawbio_scrna_orchestrator --n-top-hvg 3000 --leiden-resolution 0.8 --random-state 42 --top-markers 20 --contrast-groupby condition --contrast-scope both --contrast-clusterby label --contrast-top-genes 100
