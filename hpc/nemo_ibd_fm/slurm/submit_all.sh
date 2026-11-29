#!/usr/bin/env bash
# Submit the 4-FM + PCA perturbation inference & ranking DAG on Crick NEMO.
# Usage:
#   bash submit_all.sh               # run 00_build -> {01,02,03,04} -> 05 -> 06
#   bash submit_all.sh --skip-build  # run {01,02,03,04} -> 05 -> 06 (after 00 already ran)
set -euo pipefail

SLURM_DIR=/nemo/project/proj-datachallenge/shared/ext-steinmf-ibd/slurm
SKIP_BUILD=false
if [[ "${1:-}" == "--skip-build" ]]; then
  SKIP_BUILD=true
fi

DEP_OPT=""
if ! $SKIP_BUILD; then
  J0=$(sbatch --parsable "$SLURM_DIR/00_build_inputs.sbatch")
  echo "Submitted 00_build_inputs: $J0"
  DEP_OPT="--dependency=afterok:$J0"
fi

J1=$(sbatch --parsable $DEP_OPT "$SLURM_DIR/01_geneformer.sbatch")
J2=$(sbatch --parsable $DEP_OPT "$SLURM_DIR/02_scgpt.sbatch")
J3=$(sbatch --parsable $DEP_OPT "$SLURM_DIR/03_transcriptformer.sbatch")
J4=$(sbatch --parsable $DEP_OPT "$SLURM_DIR/04_state_se.sbatch")
echo "Submitted GPU jobs: GF=$J1 scGPT=$J2 TF=$J3 STATE_SE=$J4"

J5=$(sbatch --parsable --dependency=afterok:$J4 "$SLURM_DIR/05_state_st.sbatch")
echo "Submitted 05_state_st (after $J4): $J5"

# Run final scoring once all 4 primary FM jobs complete (05_state_st is optional/additive if overlap is partial)
J6=$(sbatch --parsable --dependency=afterok:$J1:$J2:$J3:$J4,afterany:$J5 "$SLURM_DIR/06_score_rank.sbatch")
echo "Submitted 06_score_rank: $J6"
