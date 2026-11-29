#!/usr/bin/env bash
# Setup isolated Python virtualenvs and pre-download all 4 FM checkpoints on Crick NEMO.
# Designed to run inside an `ncpu` Slurm job (compute nodes have outbound internet) so
# login nodes stay light and $HOME (5.0 GB quota) stays untouched.
set -euo pipefail

BASE=${BASE:-/nemo/project/proj-datachallenge/shared/ext-steinmf-ibd}
mkdir -p "$BASE"/{bin,envs,checkpoints/{geneformer,scGPT_human,transcriptformer,state/SE-600M,state/ST-SE-Replogle},cache/{hf,torch,pip,uv,xdg,tmp}}

export TMPDIR="$BASE/cache/tmp"
export PIP_CACHE_DIR="$BASE/cache/pip"
export UV_CACHE_DIR="$BASE/cache/uv"
export HF_HOME="$BASE/cache/hf"
export TORCH_HOME="$BASE/cache/torch"
export XDG_CACHE_HOME="$BASE/cache/xdg"

module purge
module load Python/3.11.5-GCCcore-13.2.0

if [ ! -x "$BASE/bin/uv" ]; then
  curl -LsSf https://astral.sh/uv/install.sh | env UV_INSTALL_DIR="$BASE/bin" UV_NO_MODIFY_PATH=1 sh
fi
export PATH="$BASE/bin:$PATH"

echo "=== [1/4] Building gf_scgpt venv (Geneformer-V2-104M + scGPT + Scanpy/AnnData) ==="
if [ ! -d "$BASE/envs/gf_scgpt" ]; then
  uv venv --python "$(which python3)" "$BASE/envs/gf_scgpt"
fi
UV_PY1="$BASE/envs/gf_scgpt/bin/python"
uv pip install --python "$UV_PY1" "torch==2.3.1" --index-url https://download.pytorch.org/whl/cu121
uv pip install --python "$UV_PY1" \
  "numpy<2" "pandas>=2.1" "scipy>=1.11" "anndata>=0.10" "h5py" \
  "transformers>=4.40,<4.47" "accelerate" "huggingface_hub" \
  "torchtext==0.18.0" "einops" "datasets<3.3" "pyarrow<20" "gdown" "ipython" "orbax-checkpoint<0.6"
# scgpt pins legacy deps; install --no-deps on top of pinned torch 2.3.1 + torchtext 0.18.0
uv pip install --python "$UV_PY1" --no-deps scgpt

echo "=== Downloading Geneformer-V2-104M & dictionaries ==="
"$UV_PY1" - <<'PY'
import os
from pathlib import Path
from huggingface_hub import snapshot_download

base = Path(os.environ.get("BASE", "/nemo/project/proj-datachallenge/shared/ext-steinmf-ibd"))
gf_dir = base / "checkpoints" / "geneformer"
snapshot_download(
    repo_id="ctheodoris/Geneformer",
    local_dir=str(gf_dir),
    allow_patterns=["Geneformer-V2-104M/*", "geneformer/*.pkl"],
)
print("Geneformer downloaded:", list((gf_dir / "geneformer").glob("*.pkl")))
PY

echo "=== Downloading scGPT_human checkpoint ==="
SCGPT_DIR="$BASE/checkpoints/scGPT_human"
if [ ! -f "$SCGPT_DIR/best_model.pt" ]; then
  "$BASE/envs/gf_scgpt/bin/gdown" --folder \
    "https://drive.google.com/drive/folders/1oWh_-ZRdhtoGQ2Fw24HP41FgLoomVo-y" \
    -O "$SCGPT_DIR" || echo "WARN: gdown failed for scGPT_human; mirror manually if Drive is blocked"
fi

echo "=== [2/4] Building transcriptformer venv & downloading TF-Sapiens ==="
if [ ! -d "$BASE/envs/transcriptformer" ]; then
  uv venv --python "$(which python3)" "$BASE/envs/transcriptformer"
fi
UV_PY2="$BASE/envs/transcriptformer/bin/python"
if [ ! -d "$BASE/code/transcriptformer_repo" ]; then
  git clone --depth 1 https://github.com/czi-ai/transcriptformer.git "$BASE/code/transcriptformer_repo"
fi
uv pip install --python "$UV_PY2" -e "$BASE/code/transcriptformer_repo"
if [ ! -d "$BASE/checkpoints/transcriptformer/tf_sapiens" ]; then
  "$BASE/envs/transcriptformer/bin/transcriptformer" download tf-sapiens \
    --checkpoint-dir "$BASE/checkpoints/transcriptformer"
fi
echo "=== Verifying transcriptformer inference CLI ==="
"$BASE/envs/transcriptformer/bin/transcriptformer" inference --help | head -n 45

echo "=== [3/4] Building arc-state venv & downloading SE-600M + ST-SE-Replogle ==="
if [ ! -d "$BASE/envs/state" ]; then
  uv venv --python "$(which python3)" "$BASE/envs/state"
fi
UV_PY3="$BASE/envs/state/bin/python"
uv pip install --python "$UV_PY3" arc-state huggingface_hub
"$UV_PY3" - <<'PY'
import os
from pathlib import Path
from huggingface_hub import snapshot_download

base = Path(os.environ.get("BASE", "/nemo/project/proj-datachallenge/shared/ext-steinmf-ibd"))
snapshot_download(
    repo_id="arcinstitute/SE-600M",
    local_dir=str(base / "checkpoints" / "state" / "SE-600M"),
)
snapshot_download(
    repo_id="arcinstitute/ST-SE-Replogle",
    local_dir=str(base / "checkpoints" / "state" / "ST-SE-Replogle"),
    allow_patterns=["zeroshot/jurkat/*", "zeroshot/k562/*", "README.md", "benchmark/model_index.json"],
)
print("STATE checkpoints downloaded.")
PY

echo "=== [4/4] Verifying state CLI flags ==="
"$BASE/envs/state/bin/state" emb --help | head -n 30 || true
"$BASE/envs/state/bin/state" emb transform --help | head -n 35 || true
"$BASE/envs/state/bin/state" tx infer --help | head -n 45 || true

echo "=== Setup complete. HOME usage check: ==="
du -sh ~
