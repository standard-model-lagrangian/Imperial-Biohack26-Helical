#!/usr/bin/env bash
# From any directory: run_donor_de.sh [new output directory]
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
destination=${1:-"$root/results/stage_05_donor_de"}
mkdir -p "$(dirname "$destination")" "$root/artifacts/donor_de_work"
destination=$(cd "$(dirname "$destination")" && pwd)/$(basename "$destination")
if [[ -e "$destination" ]]; then echo "Choose a new output directory: $destination" >&2; exit 1; fi
mkdir "$destination.lock"
trap 'rmdir "$destination.lock"' EXIT
work=$(mktemp -d "$root/artifacts/donor_de_work/run.XXXXXX")
staging=$(mktemp -d "$(dirname "$destination")/.donor-de.XXXXXX")
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python_bin=${PYTHON:-python3}
r_bin=${RSCRIPT:-Rscript}
"$python_bin" "$root/pipeline/prepare_donor_de.py" \
    --released "$root/data/IBDverse_TI_atlas_300k_cells.h5ad" \
    --clean "$root/artifacts/IBDverse_focus_69k_qc_clean.h5ad" --out "$work/counts"
"$python_bin" "$root/pipeline/summarize_donor_de.py" "$work/counts"
"$r_bin" "$root/pipeline/fit_donor_de.R" "$work/counts" "$staging/results"
"$python_bin" "$root/pipeline/summarize_donor_de.py" "$work/counts" "$staging/results"
(cd "$staging/results" && shasum -a 256 -c checksums.sha256)
mv "$staging/results" "$destination"
rmdir "$staging"
