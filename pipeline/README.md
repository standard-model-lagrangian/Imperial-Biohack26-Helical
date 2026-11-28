# Pipeline: IBD target ranking with a two-model perturbation layer

Implements [PIPELINE.md](../PIPELINE.md) (model layer) and steps 2–10 of [PLAN.md](../PLAN.md) (evidence, ranking, evaluation, submission).

**Start here:** the [interactive pipeline diagram](https://claude.ai/artifact/H8Dqe8DaEx2nGXT2No7z96) explains every stage, what it does and why it matters (open to anyone with the link). Papers behind each method: [REFERENCES.md](../REFERENCES.md).

Run order on a Linux GPU machine, from the repo root, with the atlas `.h5ad` in the repo root:

```bash
PYTHON=python3.12 bash pipeline/setup_gpu.sh   # once: venv, packages, model downloads, checks
bash pipeline/run_pipeline.sh cpu              # s00-s09: prepare, DE, Open Targets, biology layers, candidates, edits
bash pipeline/run_pipeline.sh smoke            # tiny GPU test of both models
bash pipeline/run_pipeline.sh gpu              # s10-s11: Geneformer and scGPT perturbation runs
bash pipeline/run_pipeline.sh score            # s20-s43: score, combine, rank, evaluate, annotate
```

The `s00`–`s43` scripts are separate from the `stage_00`–`stage_04` ClawBio QC scripts in this folder.

## Stages

| Script | Stage | Needs | Output (under `outputs/`) |
|---|---|---|---|
| `s00_prepare.py` | Subset focus cells, specificity across 57 labels, donor-pure metacells, batch report | CPU, ~5 min | `focus_cells.h5ad`, `metacells.h5ad`, `specificity.csv`, `gene_table.csv`, `prepare_report.json` |
| `s01_de.py` | Pseudobulk DESeq2 per label, Discovery/Replication replication, DE baseline, abundance | CPU | `de/` |
| `s02_opentargets.py` | Open Targets associations (IBD, Crohn's) + tractability, essentiality | Internet | `opentargets/` |
| `s03_candidates.py` | Candidate genes per label + programme genes | CPU | `candidates.csv`, `program_genes.json` |
| `s04_design.py` | Edits: KO/KD/OE, matched nulls, PROGENy pathway edits + set-nulls | CPU (+ internet for PROGENy) | `design/edits.csv` |
| `s05_build_inputs.py` | Donor-balanced reference + control metacells per label | CPU | `inputs/` |
| `s06_activity.py` | PROGENy pathway and CollecTRI TF footprint activity per donor; replicated dysregulated programmes and their druggable upstream genes | CPU + internet | `activity/` |
| `s07_signalling.py` | LIANA+ ligand-receptor axes between focus labels where the ligand rises with inflammation (replicated) | CPU + internet | `signalling/lr_axes.csv` |
| `s08_network.py` | OmniPath PPI network propagation of IBD genetics, degree-corrected | CPU + internet | `network/propagation.csv` |
| `s09_reference.py` | Data-derived IBD pathway reference (Reactome, GO BP, Hallmark), redundancy-filtered | CPU + internet | `reference/ibd_pathways.csv` |
| `s13_amass.py` | Optional Amass GeneCore/TrialCore annotation (needs `AMASS_API_KEY`); runs before `s40` | Internet | `amass/genecore.csv` |
| `s10_geneformer.py` | Geneformer embeddings with hooks A, B, E, F | **GPU** | `emb/geneformer/` |
| `s11_scgpt.py` | scGPT embeddings with hooks A, C, D, E, F | **GPU** | `emb/scgpt/` |
| `s12_mcp_fallback.py` | Build files for the Helical MCP / import its embeddings | CPU | `mcp/` |
| `s20_score.py` | Disease axis, go/no-go, null margin, identity, positives, bootstrap, linear baseline | CPU | `scores/` |
| `s30_combine.py` | Two-model ensemble, direction-aware druggability | CPU | `model_layer.csv`, `model_by_label.csv` |
| `s40_rank.py` | Evidence tiers, strict filters, programme cap, fibroblast/myeloid quotas, programme coverage, model-contribution report, submission | CPU | `ranking_full.csv`, `submission/top100.csv`, `submission/balance.json`, `submission/model_contribution.json` |
| `s41_evaluate.py` | Offline evaluation vs held-out clinical targets and the DE baseline: hit recovery and balance per variant | CPU | `evaluation.csv` |
| `s42_enrichment.py` | Reactome / GO / KEGG over-representation of the submission vs the DE baseline (functional score check) | Internet | `enrichment/` |
| `s43_annotate.py` | One row per submitted gene: cell types, direction, mechanism, IBD pathways, evidence layers, druggability | CPU | `submission/top100_annotated.csv` |

### Balancing hit recovery against biology

`s40` stops the list from being only well-known immune targets:
- **Programme cap** (`rank.programme_cap`, 15): no single IBD programme, such as JAK-STAT, can fill the list.
- **Cell-type quotas** (`rank.cell_groups`): at least 15 fibroblast-supported and 30 myeloid-supported genes.
- **Coverage swaps**: every curated programme with an eligible gene gets one.
- **Model-contribution report**: what the model layer added, removed and moved, for the rationale.

Check the trade-off in `evaluation.csv` (hits vs balance per variant) and `enrichment/enrichment_summary.json` (breadth of pathways) before choosing a submission.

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
