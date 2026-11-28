#!/bin/bash
# =============================================================================
# run_clawbio_deseq2.sh - cluster job for clawbio_deseq2_pipeline.py
# (IBDverse donor pseudobulk DESeq2, DE step run by ClawBio's rnaseq-de skill)
#
# USAGE
#   1. Uses the existing clawbio environment directly; no compute-node activation.
#      Install requirements on the login node with this environment's Python:
#        /rds/general/user/ss11123/home/miniforge3/envs/clawbio/bin/python -m pip install -r requirements.txt
#   2. Put clawbio_deseq2_pipeline.py in the same folder as this script.
#      Edit H5AD/OUTDIR below.
#   3. Submit:   PBS:   qsub run_clawbio_deseq2.sh
#                SLURM: sbatch run_clawbio_deseq2.sh  (comment out #PBS, uncomment #SBATCH)
#   4. Watch:    tail -f $OUTDIR/clawbio_deseq2.log
#
#   Quick test first (one group, one contrast, a few minutes):
#        EXTRA_ARGS="--groups Fibroblasts --contrasts CD_inflamed:Healthy --scopes combined" qsub -V run_clawbio_deseq2.sh
#   Re-submitting skips finished runs (add --overwrite to redo).
#   Rebuild the summary tables only:  python clawbio_deseq2_pipeline.py --outdir $OUTDIR --collect-only
#
# OUTPUTS (in $OUTDIR) - same table names as deseq2_pseudobulk.py
#   gene_summary_CD_inflamed_vs_Healthy_combined.csv   per-gene summary across cell types (KEY FILE)
#   replication_hits.csv / replication_all.csv.gz      Discovery vs Replication, same direction
#   all_results_long.csv.gz, run_summary.csv, cells_per_donor_group.csv, clawbio_deseq2.log
#   runs/<group>__<contrast>__<scope>/
#       results.csv            harmonised DE table
#       clawbio_report/        ClawBio report.md, PCA/volcano/MA plots, QC, result.json,
#                              reproducibility/ (commands.sh, checksums)
#       inputs/                counts.csv + metadata.csv given to ClawBio
#       backend_notes.txt      continuous-QC adapter reproduction note
#
# Resources are GUESSES: peak RAM well under 16 GB; 64 GB is headroom.
# ~1-3 h on 8 cores for 10 groups x 2 contrasts x 3 scopes.
# =============================================================================

# ---- PBS Pro (Imperial RCS default) -----------------------------------------
#PBS -N clawbio_deseq2
#PBS -l select=1:ncpus=8:mem=64gb
#PBS -l walltime=06:00:00
#PBS -j oe
#PBS -o clawbio_deseq2.log

# ---- SLURM equivalent (uncomment these and delete the #PBS block) -----------
##SBATCH --job-name=clawbio_deseq2
##SBATCH --cpus-per-task=8
##SBATCH --mem=64G
##SBATCH --time=06:00:00
##SBATCH --output=clawbio_deseq2_%j.log
##SBATCH --partition=<your_partition>   # GUESS: set if your cluster needs one

set -euo pipefail

# ---- Edit these ---------------------------------------------------------------
WORKDIR="${PBS_O_WORKDIR:-${SLURM_SUBMIT_DIR:-$PWD}}"
H5AD="${H5AD:-$WORKDIR/IBDverse_TI_atlas_300k_cells.h5ad}"
OUTDIR="${OUTDIR:-$WORKDIR/results_clawbio_deseq2_qc}"
EXTRA_ARGS="${EXTRA_ARGS:-}"
# -------------------------------------------------------------------------------

cd "$WORKDIR"
NCPUS="${NCPUS:-${SLURM_CPUS_PER_TASK:-8}}"

# Use the existing environment without relying on conda or module commands.
CLAWBIO_ENV="/rds/general/user/ss11123/home/miniforge3/envs/clawbio"
export PATH="$CLAWBIO_ENV/bin:$PATH"
PYTHON="$CLAWBIO_ENV/bin/python"
if [ ! -x "$PYTHON" ]; then
    echo "Environment Python not found or not executable: $PYTHON" >&2
    exit 1
fi

# ClawBio calls PyDESeq2 without a CPU limit, so cap joblib/BLAS to the allocation
export LOKY_MAX_CPU_COUNT="$NCPUS"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLBACKEND=Agg

echo "Host: $(hostname)  CPUs: $NCPUS  Start: $(date)"
echo "H5AD: $H5AD"
echo "OUT : $OUTDIR"
"$PYTHON" -c "import clawbio, pydeseq2, anndata; print('clawbio', clawbio.__version__, 'pydeseq2', pydeseq2.__version__, 'anndata', anndata.__version__)"

# Defaults: 7 focus labels + pooled Macrophages_all / Monocytes_all / Myeloid_all,
# contrasts CD_inflamed:Healthy and CD_uninflamed:Healthy, scopes Discovery Replication combined,
# covariates continuous mean mitochondrial % + mean genes/cell + age bin + sex (+ cohort).
"$PYTHON" clawbio_deseq2_pipeline.py \
    --h5ad "$H5AD" \
    --outdir "$OUTDIR" \
    --min-cells 10 \
    --min-donors 5 \
    $EXTRA_ARGS

echo "Finished: $(date)"
