#!/usr/bin/env bash
# Usage: pipeline/run.sh [step ...]   (default: 01-15; 00 restores committed snapshots). Work dir: $WORK (default ./work, untracked).
# Needs: work/data/atlas.h5ad, work/papers/41588_2026_2634_MOESM5_ESM.xlsx, AMASS_API_KEY (step 05), a ClawBio checkout (step 11).
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"; P="$ROOT/pipeline"; W="${WORK:-$ROOT/work}"
PY="uv run --no-project --with anndata --with pandas --with openpyxl --with scipy python -I"
mkdir -p "$W"/{tables,raw/hgnc,raw/hk,raw/ot_sources,literature/amass,literature/ctgov,results/final,results/rigor/inputs,results/stability/inputs,data}
cd "$W"; cp "$ROOT"/sources/*.tsv tables/
get() { [ -f "$2" ] || curl -sSL -o "$2" "$1"; }
step() {
  case "$1" in
    00) # restore committed snapshots, so later steps run without the APIs or the atlas (00 14 reproduces the list)
        gzip -dc "$ROOT/sources/open_targets_26.09_associations.tsv.gz" > tables/candidates_open_targets.tsv
        gzip -dc "$ROOT/sources/open_targets_26.09_by_source.tsv.gz" > tables/causal_evidence.tsv
        gzip -dc "$ROOT/results/master_candidates.tsv.gz" > tables/master_candidates.tsv
        cp "$ROOT"/results/{de_stability,crohns_clinical_targets,uc_clinical_targets}.tsv tables/ ;;
    01) python3 "$P/01_open_targets.py" raw tables ;;
    02) get https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt raw/hgnc/hgnc_complete_set.txt
        get https://www.tau.ac.il/~elieis/HKG/HK_genes.txt raw/hk/HK_genes.txt
        $PY "$P/02_negatives.py" raw/hgnc/hgnc_complete_set.txt raw/hk/HK_genes.txt tables ;;
    03) $PY "$P/03_genetics.py" raw tables ;;
    04) python3 "$P/04_ctgov_trials.py" literature/ctgov "Crohn Disease" crohn
        python3 "$P/04_ctgov_trials.py" literature/ctgov "Colitis, Ulcerative" uc ;;
    05) python3 "$P/05_amass_trials.py" literature/amass ;;
    06) $PY "$P/06_clinical_targets.py" . crohns; $PY "$P/06_clinical_targets.py" . uc ;;
    07) $PY "$P/07_paper_evidence.py" papers tables ;;
    08) $PY "$P/08_pseudobulk.py" data/atlas.h5ad data/pseudobulk_donor_label.h5ad ;;
    09) $PY "$P/09_de_inputs.py" data/pseudobulk_donor_label.h5ad results/rigor/inputs 10 ;;
    10) $PY "$P/10_de_splits.py" results/rigor/inputs results/stability/inputs 10 ;;
    11) "$P/11_run_de.sh" results/rigor/inputs results/rigor/runs; "$P/11_run_de.sh" results/stability/inputs results/stability/runs ;;
    12) $PY "$P/12_stability.py" results/stability/runs results/rigor/runs tables/de_stability.tsv ;;
    13) $PY "$P/13_compile.py" data/pseudobulk_donor_label.h5ad . ;;
    14) $PY "$P/14_rank.py" tables/master_candidates.tsv results/final tables/de_stability.tsv
        cp results/final/{top100.csv,top100_evidence.tsv,ranked_all.tsv} tables/{crohns_clinical_targets,uc_clinical_targets,de_stability}.tsv "$ROOT/results/"
        gzip -9 -n -c tables/master_candidates.tsv > "$ROOT/results/master_candidates.tsv.gz" ;;
    15) cut -d, -f2 results/final/top100.csv | tail -n +2 > literature/amass/verify_genes.txt
        python3 "$P/15_verify_targets.py" literature/amass literature/amass/verify_genes.txt literature/amass/ibd_trials.tsv literature/amass/verify_targets
        cp literature/amass/verify_targets.tsv "$ROOT/results/" ;;
  esac
}
for s in ${@:-01 02 03 04 05 06 07 08 09 10 11 12 13 14 15}; do echo "== step $s"; step "$s"; done
