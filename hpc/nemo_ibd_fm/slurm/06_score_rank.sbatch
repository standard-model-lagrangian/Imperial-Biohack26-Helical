#!/usr/bin/env bash
#SBATCH --job-name=ibd_06_score
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=00:30:00
#SBATCH --output=/nemo/project/proj-datachallenge/shared/ext-steinmf-ibd/logs/%x_%j.out
#SBATCH --error=/nemo/project/proj-datachallenge/shared/ext-steinmf-ibd/logs/%x_%j.err
set -euo pipefail

BASE=/nemo/project/proj-datachallenge/shared/ext-steinmf-ibd
export PYTHONPATH="$BASE/code:${PYTHONPATH:-}"

JOB_TMP="/tmp/${SLURM_JOB_ID}_score"
mkdir -p "$JOB_TMP"
trap 'rm -rf "$JOB_TMP"' EXIT
cp "$BASE/data/perturbed_panel.h5ad" "$JOB_TMP/perturbed_panel.h5ad"

module purge
module load Python/3.11.5-GCCcore-13.2.0
source "$BASE/envs/gf_scgpt/bin/activate"
python "$BASE/code/score_and_rank.py" \
  --h5ad "$JOB_TMP/perturbed_panel.h5ad" \
  --targets-tsv "$BASE/data/szonja_52_targets.tsv" \
  --outputs-dir "$BASE/outputs"
