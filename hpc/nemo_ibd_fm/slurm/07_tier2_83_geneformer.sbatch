#!/usr/bin/env bash
#SBATCH --job-name=ibd_07_t2_gf
#SBATCH --partition=ga100
#SBATCH --gres=gpu:a100_sxm4_80g:1
#SBATCH --cpus-per-task=12
#SBATCH --mem=64G
#SBATCH --time=00:45:00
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

JOB_TMP="/tmp/${SLURM_JOB_ID}_t2_gf"
mkdir -p "$JOB_TMP"
trap 'rm -rf "$JOB_TMP"' EXIT

module purge
module load Python/3.11.5-GCCcore-13.2.0
source "$BASE/envs/gf_scgpt/bin/activate"

python "$BASE/code/build_tier2_84_h5ad.py" \
  --focus-h5ad "$BASE/data/IBDverse_focus_69k_qc_clean.h5ad" \
  --unperturbed-h5ad "$BASE/data/unperturbed_panel.h5ad" \
  --pool-tsv "$BASE/inputs/tier2_pool_checked.tsv" \
  --out-h5ad "$JOB_TMP/tier2_83.h5ad"

python "$BASE/code/run_geneformer.py" \
  --h5ad "$JOB_TMP/tier2_83.h5ad" \
  --ckpt-dir "$BASE/checkpoints/geneformer" \
  --out-npz "$BASE/outputs/geneformer_tier2_83_emb.npz" \
  --out-cov "$BASE/outputs/geneformer_tier2_83_coverage.tsv" \
  --batch-size 64
