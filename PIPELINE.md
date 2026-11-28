# Pipeline spec: two-model perturbation screen with flaw corrections (v1)

Status: design, not yet implemented (2026-11-28). This is the technical spec for the **model layer** of [PLAN.md](PLAN.md) (its step 4), plus the shared stages around it. Strategy, timeline and ranking tiers stay in PLAN.md.

Flaw numbers refer to the model flaws discussed on 2026-11-28:
1. Perturbation prediction not better than simple baselines.
2. Trained on observation, not experiments.
3. Drugs act on proteins, models read RNA.
4. One cell at a time (no cell-to-cell signalling).
5. Low-expressed genes poorly seen.
6. Embeddings carry donor and batch effects.
7. Training data mismatch with gut tissue.
8. Embeddings hard to interpret.

## Hardware and environment (checked 2026-11-28)

- GPU: NVIDIA RTX 4060 Laptop, 8 GB VRAM. System RAM: 55 GB.
- **8 GB VRAM** is fine for inference (forward passes) with both models in fp16 (half precision). Fine-tuning or continued pretraining of the 104M Geneformer at 4096 tokens will be tight. Use the 40M model, LoRA, or gradient checkpointing if we attempt it, or use the Helical MCP's `triggerFinetuning` instead.
- **Python is 3.15.** PyTorch and the single-cell packages may not ship wheels for it yet (not checked). Create a separate environment on **Python 3.11** (conda or uv) for this pipeline.
- scGPT's original repo depends on `flash-attn`, which is hard to install on Windows. Run it with PyTorch's built-in attention instead, or use Helical's `helical` Python package, which wraps Geneformer and scGPT. Its exact API is from memory and not checked; verify before relying on it.
- **Fallback:** if the local setup is not working within about 2 hours, run the Stage 1 forward passes through the Helical MCP. Stages 0, 2 and 3 are unchanged; only hooks A to F are lost (see the table at the end).

## Overview

```
STAGE 0  prepare (shared, CPU)
  0.1 load + subset focus labels        0.4 metacells
  0.2 exclusion lists                   0.5 candidate genes (lenient druggability + detection)
  0.3 reference / control states        0.6 controls (nulls, set-nulls, positive controls)
                                        0.7 perturbation design table
        │ edited count matrices (one block per condition)
        ▼
STAGE 1  run models (GPU; MCP fallback)
  Geneformer: normalise[A] → rank[B] → tokenise → layers[E] → pool[F]
  scGPT:      normalise[A] → bin[C] → tokens[D] → layers[E] → <cls>[F]
        │ cell embeddings + programme-gene embeddings per condition
        ▼
STAGE 2  score (shared, CPU)
  disease axis (donor-aware, go/no-go) → shift along axis → margin over null
  → identity check → positive-control calibration → donor bootstrap → linear baseline
        │ per gene × cell type × model: z-score, CI, flags
        ▼
STAGE 3  combine + filter (shared, CPU)
  Stouffer across models (same sign only) → direction-aware druggability → safety
        │ model_score per gene → PLAN.md step 7 (ranking tiers)
```

## Repository layout

```
pipeline/
  config.yaml              all parameters below, one place
  s00_prepare.py           0.1–0.4
  s01_candidates.py        0.5 (reads DE, Open Targets and signalling outputs)
  s02_design.py            0.6–0.7
  s03_build_edits.py       edited count blocks
  s10_geneformer.py        Stage 1 with hooks A, B, E, F
  s11_scgpt.py             Stage 1 with hooks A, C, D, E, F
  s12_mcp_fallback.py      builds the combined .h5ad for Helical's embedding runs
  s20_score.py             Stage 2
  s30_combine.py           Stage 3
outputs/                   gitignored
```

## Stage 0: prepare (shared)

**0.1 Load and subset.**
- Read the h5ad in backed mode.
- Keep the 7 focus labels, raw counts, and `var['gene_ids']`.
- Keep `individual_id`, `condition`, `cohort`, `sex`, `age_binned_10` and the reagent lot columns.

**0.2 Exclusion lists.** Exclude these from **candidates and nulls** only; they stay in the expression matrix so the models see normal cells.
- Mitochondrial (`MT-`), ribosomal (`RPL`/`RPS`), haemoglobin (`HB*`), immunoglobulin (`IGH`/`IGK`/`IGL`) genes.
- Dissociation and stress genes (O'Flanagan et al. 2019 core set, for example `FOS`, `JUN`, `EGR1`, `HSPA1A`, `DUSP1`, `ZFP36`).
- Sex-linked genes (`XIST`, `RPS4Y1`, `DDX3Y` and similar).
- Unannotated lncRNAs and antisense transcripts.

**0.3 States per fine label.**
- `reference` = `Healthy` cells; `control` = `CD_inflamed` cells. `CD_uninflamed` is kept as a secondary check.
- Labels with too few healthy donors (likely `Macrophages CCL3/4+ CXCL9/10+` and `Monocytes SOD2+`) use a **lineage-level reference**: all healthy macrophages or all healthy monocytes.

**0.4 Metacells** (flaw 5).
- Within each donor × label, group cells into metacells of about 15 similar cells. Use k-nearest neighbours on PCA of log-normalised expression. Sum their counts.
- Never mix donors in a metacell.
- Record the member cells of each metacell.
- Single cells are kept for the identity check and as a sensitivity run.

**0.5 Candidate genes.**
- Union of three sources:
  - replicated DE genes within the label (PLAN step 2)
  - prior-evidence genes (PLAN step 3)
  - receptors from significant ligand-receptor pairs (PLAN step 5)
- Lenient druggability pre-filter: keep a gene if Open Targets lists **any** tractability bucket (small molecule, antibody, PROTAC or other modality), or Amass GeneCore marks it tractable.
- Detection filter: the gene must be detected in at least 10% of `control` metacells of that label. A knockout of an absent gene does nothing.
- Expected size: about 100 to 200 genes in total. Each label only screens the genes detected in it.

**0.6 Controls.**
- **Null genes** (flaws 1 and 2): for each label, 5 random non-candidate genes per detection-rate quintile (25 in all), edited exactly like candidates. A **quintile** is one fifth of the genes sorted by detection rate. This means every candidate has nulls detected about as often as it is.
- **Set-nulls** (for the multi-gene edits below): random gene sets of the same size, shifted the same way. Without these, the multi-gene edits are circular: moving genes towards healthy levels moves the cell towards healthy by construction.
- **Positive controls**, where a knockout is expected to help: `TNF`, `JAK1`, `JAK2`, `TYK2`, `IL12B`, `IL23A`, `OSM` (senders), `OSMR` (receivers), `ITGA4`, `TNFSF15`, wherever they are detected. Loss-of-function risk genes such as `NOD2` and `IL10RA` are **not** knockout positives.

**0.7 Perturbation design table** (one row per gene × label × edit):

| Edit | How (on raw counts) | When | Fixes |
|---|---|---|---|
| `KO` knockout | Set the gene to 0 | Gene is up in CD | Baseline edit |
| `KD` knockdown | Multiply counts by 0.25 | Gene is up in CD; scored mainly by scGPT | Geneformer rank-only blind spot |
| `OE` overexpression | Raise to the gene's 90th percentile in `reference` metacells of that label | Gene is down in CD | Unrealistic overexpression |
| `PATHWAY` drug-like | Shift the target's pathway or regulon genes towards the reference median by fraction α = 0.5. Uses PROGENy pathway weights or CollecTRI transcription-factor targets via `decoupler` | Targets with a pathway mapping, for example `JAK1`/`JAK2`/`TYK2` → JAK-STAT, `TNF` → TNF-α | Flaw 3 |
| `LIGAND_BLOCK` paracrine | In **receiver** cells, shift the top 50 NicheNet target genes of the ligand towards the reference median by α = 0.5 | Significant ligand-receptor pairs between fibroblasts and myeloid cells | Flaw 4 |

`PATHWAY` and `LIGAND_BLOCK` are always scored against set-nulls of the same size and α, never against single-gene nulls.

## Stage 1: run the models

**Shared edit builder** (`s03_build_edits.py`): writes one block per condition (`reference`, `control`, each edit, each null) with `obs['perturbation']`, `obs['label']`, `obs['individual_id']`, and an `obs['orig_total']` column holding the **unedited** total counts.

**Geneformer** (`s10_geneformer.py`, model `gf-12L-104M-i4096`; fallback `gf-12L-40M-i2048`):

| Hook | Where | What | Fixes |
|---|---|---|---|
| A | Before tokenising | Normalise with `orig_total` (Geneformer's tokenizer reads `obs['n_counts']`; set it to the unedited total), so a knockout does not rescale every other gene | Arithmetic artefact |
| B | Ranking | `KD` re-ranks after scaling the normalised value; `OE` places the gene at its typical reference rank, not first | Rank-only and crude overexpression |
| E | Encoder output | Save cell embeddings from every layer; choose the layer in Stage 2 by donor-held-out separation | Flaw 8 |
| F | Pooling | Also save contextual embeddings of the **programme genes**: the top 20 replicated up-in-CD genes for that label | Mean-pooling dilution |

**scGPT** (`s11_scgpt.py`):

| Hook | Where | What | Fixes |
|---|---|---|---|
| A | Normalise | Use `orig_total` as the size factor | Arithmetic artefact |
| C | Binning | Compute bin edges from the **unedited** cell and reuse them for its edited copies | Edits shifting other genes' bins |
| D | Tokenising | Map genes by Ensembl ID to the scGPT vocabulary with a custom table; handle the 24 `-1` duplicates; log unmapped candidates | Symbol ambiguity |
| E | Encoder output | As Geneformer | Flaw 8 |
| F | `<cls>` | As Geneformer | Dilution |

**Optional, only if time and VRAM allow** (flaw 7): continued pretraining (masked-gene training) on the 300k atlas, or fine-tuning on `condition` with donor-held-out validation, for one model only. Otherwise use `triggerFinetuning` on the MCP.

**Compute estimate** (rough, unmeasured): about 150 control metacells per label × about 220 conditions per label (candidates, nulls, set-nulls), with each label only screening its detected genes. That is about 100k to 200k forward passes per model. Measure throughput on 1,000 passes first and cut genes if needed.

## Stage 2: score (shared)

1. **Disease axis per label and model** (flaws 6 and 8).
   - Average unperturbed embeddings per donor.
   - Fit a logistic regression `CD_inflamed` vs `Healthy` with **donor-held-out cross-validation** (5 folds by donor); report AUROC.
   - **Go/no-go:** AUROC of at least 0.70 on held-out donors. Below that, the model layer for that label gets weight 0 (or we fine-tune and retry).
   - Pick the layer with the best held-out AUROC.
2. **Shift.** For each control metacell and condition, compute the change in projection on the disease axis, towards healthy = positive. Also compute the cosine-to-reference-centroid shift and the programme-gene embedding shift (hook F) as secondary readouts.
3. **Margin over null.** Gene z-score = (mean shift − mean of the matched null shifts) / their SD. Use single-gene nulls for `KO`/`KD`/`OE` and set-nulls for `PATHWAY`/`LIGAND_BLOCK`.
4. **Identity check.** An edited cell must stay closest to its own label's centroid. Genes that fail in more than 10% of cells are flagged and not credited.
5. **Positive-control calibration** (flaws 1 and 2). If fewer than half the positive controls detected in a label beat the null's 95th percentile, cut that label's model weight in half and report it.
6. **Donor bootstrap.** Resample donors 200 times and recompute z-scores to get 95% confidence intervals. Credit a gene only if its CI excludes 0.
7. **Linear baseline.** Estimate the same knockout effect with a linear model fitted on our data: regress each label's disease-axis score on log expression across donors. The model layer must add information over it in the offline evaluation (PLAN step 8).

## Stage 3: combine and filter (shared)

1. **Ensemble.** Per gene × label × edit, combine the Geneformer and scGPT z-scores by Stouffer's method, `(z_GF + z_scGPT) / √2`, **only when both have the same sign**; otherwise flag "models disagree" and set to 0. For `KD` and `OE`, weight scGPT 2:1, because Geneformer cannot represent amount.
2. **Best edit per gene.** Keep the edit with the highest combined z, along with its direction (inhibit or activate).
3. **Direction-aware druggability.** Inhibition of enzymes, receptors or secreted proteins: full credit. Activation (agonist needed): halve, and halve again for intracellular targets.
4. **Safety.** Drop DepMap common-essential genes. Down-weight genes broadly expressed across tissues (GTEx or Human Protein Atlas specificity). Record Open Targets and Amass safety flags.
5. **Output** `outputs/model_layer.csv`:
   - `gene`, `ensembl_id`, `label`, `best_edit`, `direction`
   - `z_gf`, `z_scgpt`, `z_combined`, `ci_low`, `ci_high`
   - `identity_ok`, `go_nogo`, `positive_control_pass`, `flags`

   `z_combined` feeds PLAN.md step 7 as the model-support signal.

## Outputs kept for the rationale

- AUROC per label and model (does the model see disease at all?).
- Positive-control results (does it recover known targets?).
- Null and set-null distributions.
- Model agreement rate.
- Linear-baseline comparison.
- Counts of genes excluded at each filter and why.

## What works without the local GPU

| Component | Local GPU | Helical MCP fallback |
|---|---|---|
| Stage 0, including metacells, pathway and ligand-block edits | Yes | Yes (edits are on counts) |
| Hooks A–F | Yes | No (the platform runs the whole pipeline) |
| Stage 2 and Stage 3 | Yes | Yes |
| Fine-tuning | Tight on 8 GB | Yes (`triggerFinetuning`) |

## Build order

1. Python 3.11 environment. Smoke-test both models on 100 cells: load, embed, time it.
2. Stage 0 on one label (`Fibroblasts`), end to end through Stage 2 with about 10 candidates, the nulls and the positive controls. Check go/no-go before scaling.
3. Scale to all 7 labels and the full candidate list.
4. Stage 3, then hand `model_layer.csv` to the ranking.

## Known limits

- Flaw 2 cannot be fixed, only calibrated (nulls, positive controls, linear baseline).
- Flaw 3 is only approximated by `PATHWAY` edits.
- Metacells are outside the models' training distribution (higher depth). Single-cell runs are kept as a sensitivity check.
- All thresholds (10% detection, α = 0.5, AUROC 0.70, 15-cell metacells) are starting values to tune on one label, not tested settings.
