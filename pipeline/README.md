# Pipeline: IBD target ranking with a two-model perturbation layer

Implements [PIPELINE.md](../PIPELINE.md) (model layer) and steps 2–10 of [PLAN.md](../PLAN.md) (evidence, ranking, evaluation, submission). Visual overview: https://claude.ai/artifact/H8Dqe8DaEx2nGXT2No7z96

## Stages

| Script | Stage | Needs | Output (under `outputs/`) |
|---|---|---|---|
| `s00_prepare.py` | Subset focus cells, specificity across 57 labels, donor-pure metacells, batch report | CPU, ~5 min | `focus_cells.h5ad`, `metacells.h5ad`, `specificity.csv`, `gene_table.csv`, `prepare_report.json` |
| `s01_de.py` | Pseudobulk DESeq2 per label, Discovery/Replication replication, DE baseline, abundance | CPU | `de/` |
| `s02_opentargets.py` | Open Targets associations (IBD, Crohn's) + tractability, essentiality | Internet | `opentargets/` |
| `s03_candidates.py` | Candidate genes per label + programme genes | CPU | `candidates.csv`, `program_genes.json` |
| `s04_design.py` | Edits: KO/KD/OE, matched nulls, PROGENy pathway edits + set-nulls | CPU (+ internet for PROGENy) | `design/edits.csv` |
| `s05_build_inputs.py` | Donor-balanced reference + control metacells per label | CPU | `inputs/` |
| `s10_geneformer.py` | Geneformer embeddings with hooks A, B, E, F | **GPU** | `emb/geneformer/` |
| `s11_scgpt.py` | scGPT embeddings with hooks A, C, D, E, F | **GPU** | `emb/scgpt/` |
| `s12_mcp_fallback.py` | Build files for the Helical MCP / import its embeddings | CPU | `mcp/` |
| `s20_score.py` | Disease axis, go/no-go, null margin, identity, positives, bootstrap, linear baseline | CPU | `scores/` |
| `s30_combine.py` | Two-model ensemble, direction-aware druggability | CPU | `model_layer.csv` |
| `s40_rank.py` | Evidence tiers, strict filters, programme coverage, submission | CPU | `ranking_full.csv`, `submission/top100.csv` |
| `s41_evaluate.py` | Offline evaluation vs held-out clinical targets and the DE baseline | CPU | `evaluation.csv` |

All parameters are in `config.yaml`.

## Running on a GPU machine

```bash
git clone -b harvey <repo-url> && cd Helical-challenge-maxxing
# copy the data file (not in git) to the repo root:
#   scp IBDverse_TI_atlas_300k_cells.h5ad <gpu-host>:Helical-challenge-maxxing/
bash pipeline/setup_gpu.sh          # venv, torch (CUDA 12.1), model downloads, checks
bash pipeline/run_pipeline.sh cpu   # s00-s05 (or copy outputs/ from a machine that already ran them)
bash pipeline/run_pipeline.sh smoke # 6 cells per state, one label: checks both models end to end
bash pipeline/run_pipeline.sh gpu   # full model runs
bash pipeline/run_pipeline.sh score # s20-s41
```

Copying `outputs/` from the laptop (after `cpu`) saves the CPU stages: only `outputs/inputs/`, `outputs/design/`, `outputs/program_genes.json` and the files `s20`–`s41` read are needed.

## Known unknowns (check on first run)

- **Geneformer repo layout.** Checked 2026-11-28: `Geneformer-V2-104M/` plus `geneformer/gene_median_dictionary_gc104M.pkl` and `token_dictionary_gc104M.pkl`, downloaded to `.cache/geneformer/`. If the repo changes, `s10 --check` prints what it found; edit `config.yaml`.
- **scGPT install.** `scgpt` is installed with `--no-deps`; `s11 --check` reports missing imports. The checkpoint folder ID in `setup_gpu.sh` is from the scGPT README; verify it there if `gdown` fails.
- **Speed.** Measure with `smoke` first. Each label is roughly (300 reference + 150 control) + (edits × changed control cells) forward passes.
- **Ligand-block edits** are not implemented (PIPELINE.md lists them; needs the NicheNet matrix).
