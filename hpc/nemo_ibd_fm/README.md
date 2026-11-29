# Crick NEMO 4-FM Perturbation Pipeline — Runbook for Future Agents

Everything needed to inspect, re-run, or pull results from the Francis Crick Institute **NEMO** cluster (`ext-steinmf`) is documented here.

---

## 1. Cluster Access & Storage Rules (Read Before Running Anything)

- **SSH host alias:** `ssh nemo` (resolves via `~/.ssh/config` to login node `login007`, user `ext-steinmf`, Slurm account `u_datachallenge`).
- **CRITICAL — `$HOME` 5.0 GB Hard Cap:** `/camp/home/ext-steinmf` (`/nemo/homefs/home/ext-steinmf`) is strictly limited to **5.0 GB** (currently `19 MB` used). **Never** create virtualenvs, install packages, or store HuggingFace/PyTorch/pip/uv caches or `.h5ad` files in `~`.
- **Active Cluster Workspace (`BASE`):**
  ```
  /nemo/project/proj-datachallenge/shared/ext-steinmf-ibd/
  ```
  (`2.8 TB` available on `/nemo/project` ESS storage; `/flask/scratch/ext-steinmf` does not exist.)

| Cluster Path (`$BASE/...`) | Contents |
|---|---|
| `data/` | `IBDverse_focus_69k_qc_clean.h5ad` (313 MB), `unperturbed_panel.h5ad` (56 MB, `2,000 × 28,868`), `perturbed_panel.h5ad` (2.4 GB, `87,600 × 28,868`), `szonja_52_targets.tsv`, `szonja_52_pairs.tsv`, `edit_manifest.tsv`, `unperturbed_state_se.h5ad` |
| `inputs/` | `pathways_curated.csv`, `de_genes.csv`, `target_assessment.md` (from `origin/szonja@2ca2dad`), plus `submission1/` reference tables (`leif39_candidate_pool.tsv`, `gene_scores.tsv.gz`, `submission1_evidence.tsv`) |
| `code/` | Python runners (`extract_szonja_52.py`, `build_perturbed_h5ad.py`, `common_io.py`, `run_geneformer.py`, `run_scgpt.py`, `run_transcriptformer.py`, `run_state_se.py`, `run_state_st.py`, `score_and_rank.py`), `setup_nemo_envs.sh`, and cloned `transcriptformer_repo/` |
| `slurm/` | `00_build_inputs.sbatch` .. `06_score_rank.sbatch` + `submit_all.sh` |
| `envs/` | 3 isolated Python 3.11.5 venvs: `gf_scgpt/` (`8.8G`), `transcriptformer/` (`4.6G`), `state/` (`1.1G`) |
| `checkpoints/` | `geneformer/` (`409M`, `Geneformer-V2-104M` + `gc104M` `.pkl`s), `scGPT_human/` (`198M`, `args.json`/`vocab.json`/`best_model.pt`), `transcriptformer/tf_sapiens/` (`1.9G`), `state/SE-600M/` (`28G`) & `state/ST-SE-Replogle/` (`zeroshot/jurkat`, `zeroshot/k562`) |
| `cache/` | `hf/`, `torch/`, `pip/`, `uv/`, `xdg/`, `tmp/` |
| `outputs/` | `geneformer_emb.npz` (`122M`), `geneformer_coverage.tsv`, `transcriptformer_emb.npz` (`321M`), `transcriptformer_coverage.tsv`, `state_se_emb.npz` (`315M`), `state_st_vocab_overlap.tsv`, `state_st_jurkat_scores.tsv`, and (once `scGPT` + `06_score_rank` finish) `scgpt_emb.npz`, `scgpt_coverage.tsv`, `nemo_fm_52_ranked.csv`, `nemo_fm_per_pair_scores.tsv`, `nemo_fm_diagnostics.md` |
| `logs/` | Slurm `.out` / `.err` logs for all jobs |
| `bin/` | `uv` binary |

- **Gitignored Local Mirror:** Completed outputs pulled to your Mac live under `artifacts/nemo_ibd_fm/{outputs,data}/` (ignored by `.gitignore` `artifacts/`).

---

## 2. NEMO Compute, Modules & Environment Gotchas

1. **Always load Python 3.11.5 BEFORE activating any venv:**
   ```bash
   module purge
   module load Python/3.11.5-GCCcore-13.2.0
   source /nemo/project/proj-datachallenge/shared/ext-steinmf-ibd/envs/<venv>/bin/activate
   ```
   Without `module load Python/3.11.5-GCCcore-13.2.0`, compute/login nodes fail with `libpython3.11.so.1.0: cannot open shared object file`.
2. **Interactive jobs & internet:** Interactive `srun` is rejected on `ncpu` — always use `-p nint` for interactive shells. Compute nodes (`ncpu`, `nint`, `ga100`) **do** have outbound internet, while GPU inference scripts set `HF_HUB_OFFLINE=1` / `TRANSFORMERS_OFFLINE=1` to run purely from `$BASE/checkpoints/`.
3. **GPU Partition & Local Scratch Staging:**
   - `gh100` and `gl40` were saturated/reserved; **`ga100`** (`--gres=gpu:a100_sxm4_80g:1`, 80 GB VRAM, 340 GB local `/tmp`) schedules immediately.
   - Every GPU `.sbatch` copies `perturbed_panel.h5ad` to `/tmp/${SLURM_JOB_ID}_*` (cleaned up on `EXIT` via `trap`) so concurrent GPU jobs never contend on `/nemo/project` ESS storage.
4. **Solved Dependency & Schema Traps (Already Fixed in `code/`):**
   - **scGPT (`envs/gf_scgpt`):** Requires `torch==2.3.1+cu121`, `torchtext==0.18.0`, `numpy==1.26.4` (`<2`), `matplotlib`, `scanpy`, `scikit-learn`, `pyarrow<20`, `datasets<3.3`, and `scgpt --no-deps`. Upgrading `torch` breaks `libtorchtext.so`.
   - **TranscriptFormer (`tf_sapiens`):** Requires `adata.obs["assay"] = "10x 3' v3"` (matching `tf_sapiens/vocabs/assay_vocab.json` token `31`) and `adata.var["ensembl_id"]` (from `var['gene_ids']`).
   - **AnnData / Pandas 3.0 Strings:** Write `obs`/`var` string/categorical columns as numpy `object` dtype so older/strict `anndata` readers don't hit `allow_write_nullable_strings` errors.
   - **Categorical `groupby` & `"null"` Strings:** Always pass `observed=True` to `groupby(...)` (prevents `1,216,800`-row Cartesian explosion) and `keep_default_na=False, na_values=[""]` when reading TSVs (`role` uses `"null_bg"`, never `"null"`).
   - **STATE `ST-SE-Replogle`:** `state tx infer --embed-key X_state` writes predicted embeddings into `adata.obsm["X_state"]` (leaving `.X` untouched), requires `cell_type` in `cell_type_onehot_map.torch` (`"jurkat"`) and `gem_group` in `batch_onehot_map.torch` (`"1"`), and its `2,024`-gene KO vocabulary only covers **3/52** Szonja targets (`IFITM2`, `IFITM3`, `MT2A`) + `TYK2`. Therefore equal-weighted ranking uses the **4 full-coverage FMs** (`geneformer`, `scgpt`, `transcriptformer`, `state_se`) with `state_st` and PCA reported as separate diagnostics.

---

## 3. Data & Target Provenance

- **Targets (`szonja_52_targets.tsv` / `szonja_52_pairs.tsv`):** Extracted by `extract_szonja_52.py` from `origin/szonja@2ca2dad` (`go_pipeline/output/pathways_curated.csv` where `keep == 'keep'`, joined to `de_genes.csv` where `direction == 'up'`): **52 unique up-regulated genes** across **68 macrophage pairs** (`36` `Macrophages CD163-hi`, `23` `Macrophages ITGA4+`, `9` `Macrophages CD163-lo`), plus **30** expressed `Fibroblasts` checks (`det >= 5%`).
- **Cells (`perturbed_panel.h5ad`, `87,600 × 28,868`, raw float32 counts):** Built by `build_perturbed_h5ad.py` from strict-QC `IBDverse_focus_69k_qc_clean.h5ad` (`seed=42`, donor-balanced across `Discovery` and `Replication`) for the 4 primary labels (`Fibroblasts`, `Macrophages CD163-hi`, `Macrophages CD163-lo`, `Macrophages ITGA4+`):
  - `2,000` unperturbed cells (`300` `Healthy` + `200` `CD_inflamed` per label; also saved separately as `unperturbed_panel.h5ad`).
  - `428` edit blocks × `200` `CD_inflamed` cells (`KO = 0` and `OE = 99th percentile`): `196` candidate blocks (`98` KO + `98` OE), `120` expression-stratified neutral `null_bg` blocks (`15` genes/label × KO/OE), `62` positive IBD control blocks, and `50` negative/wrong-way IBD control blocks.

---

## 4. Embedding NPZ Schema (`outputs/*_emb.npz`)

Every `*_emb.npz` (`geneformer_emb.npz`, `scgpt_emb.npz`, `transcriptformer_emb.npz`, `state_se_emb.npz`) contains aligned `87,600`-row arrays:
- `emb`: `float16` cell embeddings (`(87600, 768)` Geneformer, `(87600, 512)` scGPT, `(87600, 2048)` TranscriptFormer, `(87600, 2058)` STATE SE-600M)
- `obs_names`, `orig_cell_id`, `individual_id`, `cohort`, `chip_version`, `label`, `condition`, `role` (`healthy_ref`, `inflamed_base`, `candidate`, `null_bg`, `pos_ctrl`, `neg_ctrl`), `target_gene`, `target_ensembl`, `edit_type` (`none`, `KO`, `OE`), `qualifying_de` (`bool`), `edit_scope` (`baseline`, `macrophage_de`, `fibro_check`, `control`, `neutral_null`), `orig_total`, `gene_expressed_before` (`bool`), plus `in_window` (`bool`, GF/scGPT/TF token-window membership).

---

## 5. Run Ledger

| Job ID | Script | Partition | Status | Notes |
|---|---|---|---|---|
| `65265516` | `setup_nemo_envs.sh` | `ncpu` | `COMPLETED` | Built 3 venvs + downloaded all checkpoints |
| `65265575` | `00_build_inputs.sbatch` | `ncpu` | `COMPLETED` | Built `unperturbed_panel.h5ad` & `perturbed_panel.h5ad` (`87,600 × 28,868`) |
| `65265587` | `01_geneformer.sbatch` | `ga100` | `emb saved` (`22m10s`) | `geneformer_emb.npz` (`122M`) saved; `geneformer_coverage.tsv` written in `65265821` |
| `65265590` | `04_state_se.sbatch` | `ga100` | `COMPLETED` (`24m37s`) | `state_se_emb.npz` (`315M`) + `unperturbed_state_se.h5ad` |
| `65265591` | `05_state_st.sbatch` | `ga100` | `COMPLETED` (`1m40s`) | `state_st_jurkat_scores.tsv` (`20` covered pairs) + `state_st_vocab_overlap.tsv` |
| `65265826` | `03_transcriptformer.sbatch` | `ga100` | `COMPLETED` (`22m22s`) | `transcriptformer_emb.npz` (`321M`) + `transcriptformer_coverage.tsv` |
| `65265830` | `02_scgpt.sbatch` | `ga100` | `RUNNING` (at last check) | Node `ga101` |
| `65265831` | `06_score_rank.sbatch` | `ncpu` | `PENDING (Dependency)` | Runs `score_and_rank.py` + PCA check after `65265830` |

---

## 6. Useful Commands

Check cluster status & outputs:
```bash
ssh nemo 'squeue -u ext-steinmf; ls -lh /nemo/project/proj-datachallenge/shared/ext-steinmf-ibd/outputs/'
```

Pull remaining outputs (`scGPT` + final ranked CSV/diagnostics) to `artifacts/nemo_ibd_fm/outputs/`:
```bash
rsync -rvltoD --progress nemo:/nemo/project/proj-datachallenge/shared/ext-steinmf-ibd/outputs/ artifacts/nemo_ibd_fm/outputs/
```

Run scoring locally right now on whatever `*_emb.npz` files are present in `artifacts/nemo_ibd_fm/outputs/` (skips any missing model with a warning, requires `perturbed_panel.h5ad` for the PCA check — or run `score_and_rank.py` on NEMO via `06_score_rank.sbatch`):
```bash
ssh nemo 'sbatch /nemo/project/proj-datachallenge/shared/ext-steinmf-ibd/slurm/06_score_rank.sbatch'
```

Re-run the entire GPU + scoring pipeline from scratch after editing `hpc/nemo_ibd_fm/`:
```bash
rsync -rvltoD --exclude="inputs" --exclude="slurm" hpc/nemo_ibd_fm/ nemo:/nemo/project/proj-datachallenge/shared/ext-steinmf-ibd/code/
rsync -rvltoD hpc/nemo_ibd_fm/slurm/ nemo:/nemo/project/proj-datachallenge/shared/ext-steinmf-ibd/slurm/
ssh nemo 'bash /nemo/project/proj-datachallenge/shared/ext-steinmf-ibd/slurm/submit_all.sh --skip-build'
```
