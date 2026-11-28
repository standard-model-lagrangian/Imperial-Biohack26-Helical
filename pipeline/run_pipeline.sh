#!/usr/bin/env bash
# Run the pipeline end to end. From the repo root:
#   bash pipeline/run_pipeline.sh            # everything
#   bash pipeline/run_pipeline.sh cpu        # stages that need no GPU (s00-s09)
#   bash pipeline/run_pipeline.sh smoke      # tiny GPU test on one label
#   bash pipeline/run_pipeline.sh gpu        # model runs only (s10, s11)
#   bash pipeline/run_pipeline.sh score      # scoring, combining, ranking, evaluation (s20-s42)
set -euo pipefail
cd "$(dirname "$0")"
[ -f ../.venv/bin/activate ] && source ../.venv/bin/activate
MODE=${1:-all}

cpu() {
  [ -f ../outputs/metacells.h5ad ] || python s00_prepare.py
  [ -f ../outputs/de/replicated.csv ] || python s01_de.py
  [ -f ../outputs/opentargets/targets.csv ] || python s02_opentargets.py
  python s06_activity.py || echo "activity stage failed (needs decoupler/internet); continuing"
  python s07_signalling.py || echo "signalling stage failed (needs liana); continuing"
  python s08_network.py || echo "network stage failed (needs omnipath/internet); continuing"
  python s09_reference.py || echo "reference pathway stage failed (needs internet); continuing"
  python s03_candidates.py
  python s04_design.py
  python s05_build_inputs.py
}
gpu() {
  python s10_geneformer.py
  python s11_scgpt.py || echo "scGPT run failed; continuing with Geneformer only"
}
score() {
  python s20_score.py
  python s30_combine.py
  python s13_amass.py || echo "amass annotation skipped/failed"   # before s40: s40 reads amass/genecore.csv
  python s40_rank.py
  python s41_evaluate.py
  python s42_enrichment.py || echo "enrichment failed (needs internet for Enrichr libraries)"
  python s43_annotate.py || echo "annotation table failed"
}

case "$MODE" in
  cpu) cpu ;;
  smoke) python s10_geneformer.py --smoke; python s11_scgpt.py --smoke ;;
  gpu) gpu ;;
  score) score ;;
  all) cpu; gpu; score ;;
  *) echo "unknown mode $MODE"; exit 1 ;;
esac
