#!/usr/bin/env bash
#SBATCH --job-name=ibd_03_tf
#SBATCH --partition=ga100
#SBATCH --gres=gpu:a100_sxm4_80g:1
#SBATCH --cpus-per-task=12
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=/nemo/project/proj-datachallenge/shared/ext-steinmf-ibd/logs/%x_%j.out
#SBATCH --error=/nemo/project/proj-datachallenge/shared/ext-steinmf-ibd/logs/%x_%j.err
set -euo pipefail

BASE=/nemo/project/proj-datachallenge/shared/ext-steinmf-ibd
export HF_HOME="$BASE/cache/hf"
export HF_HUB_OFFLINE=1
export TRANSFORMERS_OFFLINE=1
export TORCH_HOME="$BASE/cache/torch"
export XDG_CACHE_HOME="$BASE/cache/xdg"
export PYTHONPATH="$BASE/code:${PYTHONPATH:-}"

JOB_TMP="/tmp/${SLURM_JOB_ID}_tf"
mkdir -p "$JOB_TMP/work"
trap 'rm -rf "$JOB_TMP"' EXIT
cp "$BASE/data/perturbed_panel.h5ad" "$JOB_TMP/perturbed_panel.h5ad"

module purge
module load Python/3.11.5-GCCcore-13.2.0
source "$BASE/envs/transcriptformer/bin/activate"
python "$BASE/code/run_transcriptformer.py" \
  --h5ad "$JOB_TMP/perturbed_panel.h5ad" \
  --ckpt-dir "$BASE/checkpoints/transcriptformer/tf_sapiens" \
  --out-npz "$BASE/outputs/transcriptformer_emb.npz" \
  --out-cov "$BASE/outputs/transcriptformer_coverage.tsv" \
  --work-dir "$JOB_TMP/work" \
  --batch-size 32
