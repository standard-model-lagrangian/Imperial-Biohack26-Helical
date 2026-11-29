#!/usr/bin/env bash
#SBATCH --job-name=ibd_00_build
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=00:30:00
#SBATCH --output=/nemo/project/proj-datachallenge/shared/ext-steinmf-ibd/logs/%x_%j.out
#SBATCH --error=/nemo/project/proj-datachallenge/shared/ext-steinmf-ibd/logs/%x_%j.err
set -euo pipefail

BASE=/nemo/project/proj-datachallenge/shared/ext-steinmf-ibd
export PYTHONPATH="$BASE/code:${PYTHONPATH:-}"
module purge
module load Python/3.11.5-GCCcore-13.2.0
source "$BASE/envs/gf_scgpt/bin/activate"

python "$BASE/code/extract_szonja_52.py" \
  --inputs-dir "$BASE/inputs" \
  --sub1-dir "$BASE/inputs" \
  --out-dir "$BASE/data"

python "$BASE/code/build_perturbed_h5ad.py" \
  --h5ad "$BASE/data/IBDverse_focus_69k_qc_clean.h5ad" \
  --targets-tsv "$BASE/data/szonja_52_targets.tsv" \
  --pairs-tsv "$BASE/data/szonja_52_pairs.tsv" \
  --out-dir "$BASE/data"
