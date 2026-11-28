#!/usr/bin/env bash
# Run a ClawBio skill script. CLAWBIO = path to a ClawBio checkout (default third_party/ClawBio).
set -euo pipefail
C="${CLAWBIO:-$(cd "$(dirname "$0")/.." && pwd)/third_party/ClawBio}"
script="$1"; shift
PYTHONPATH="$C" exec uv run --no-project --with pandas --with numpy --with matplotlib --with scikit-learn --with pydeseq2 \
  --with anndata --with pyyaml python "$C/skills/$script" "$@"
