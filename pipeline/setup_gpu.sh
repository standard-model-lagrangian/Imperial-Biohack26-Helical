#!/usr/bin/env bash
# One-time setup on a Linux GPU machine. Run from the repo root:  bash pipeline/setup_gpu.sh
set -euo pipefail

PY=${PYTHON:-python3.11}
$PY -m venv .venv
source .venv/bin/activate
pip install -U pip wheel

# torch first, matched to CUDA 12.1 (change the index URL for other CUDA versions)
pip install torch==2.3.1 --index-url https://download.pytorch.org/whl/cu121
pip install -r pipeline/requirements.txt
# keep torch pinned: torchtext otherwise pulls the newest torch
pip install -r pipeline/requirements-gpu.txt torch==2.3.1 --extra-index-url https://download.pytorch.org/whl/cu121
# scGPT pins old versions of several packages; install it without its dependency list
pip install scgpt --no-deps

# scGPT whole-human checkpoint (args.json, vocab.json, best_model.pt).
# Folder ID from the scGPT README; check it there if the download fails.
mkdir -p .cache/scGPT_human
if [ ! -f .cache/scGPT_human/best_model.pt ]; then
  gdown --folder https://drive.google.com/drive/folders/1oWh_-ZRdhtoGQ2Fw24HP41FgLoomVo-y -O .cache/scGPT_human
fi

python -c "import torch; print('torch', torch.__version__, 'cuda', torch.cuda.is_available(), torch.cuda.get_device_name(0) if torch.cuda.is_available() else '')"
cd pipeline
python s10_geneformer.py --check
python s11_scgpt.py --check || echo "scGPT check failed: see the error above (often a missing import; pip install it)"
