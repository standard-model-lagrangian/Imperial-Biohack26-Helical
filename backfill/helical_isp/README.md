# Helical platform in-silico knockout of the final list

We ran the organisers' own platform on our submitted genes. The rules below were written on 2026-11-29, after the two runs started and before any embedding was downloaded or looked at. The SHA-256 of this file as first written is recorded in `HANDOVER.md`. Results are added under "Results" and change nothing above it.

## What was run

- **Input** (`build_isp_file.py`): one file of 11,250 cells covering three cell types (ITGA4+ macrophages, CD163-hi macrophages, fibroblasts). For each cell type:
  - 150 healthy cells (`reference`), donor-balanced;
  - 100 inflamed-CD cells (`control`), donor-balanced;
  - one copy of the 100 control cells per final-list gene with that gene's counts set to 0. These are the set D genes detected in at least 10% of control cells, at most 30 per cell type, 49 distinct genes in total;
  - five copies with a random non-list gene set to 0 (`null_<gene>`). The null genes are matched to the candidates on detection rate.
- **Platform**: Helical dataset `1d86e1da-59b6-4f35-8fbd-521ef5ec859c`, embedded with two models:
  - Geneformer `gf-12L-104M-i4096` (run `mcp-2026-11-29T07-45-21-488Z-qbu7hz`);
  - scGPT (run `mcp-2026-11-29T07-45-22-519Z-288uix`).
- **Edit**: knockout to 0. Geneformer reads gene rank, so a partial knockdown might not change its input.

## Scoring (fixed before download)

All scoring is done in each model's own embedding space, with cosine distance, separately for each cell type.

1. **Can the model see the disease at all?** H is the centroid of the reference cells. Use each cell's distance to H to separate reference cells from control cells, and report the AUROC. If the AUROC is below 0.6, that model's shifts for that cell type are reported but not interpreted.
2. **Shift.** For each control cell i and knockout g: shift = (d(controlᵢ, H) − d(gᵢ, H)) / d(controlᵢ, H). A positive shift means the cell moved towards healthy. A gene's score is its mean shift over the 100 cells.
3. **Null.** The five null knockouts of the same cell type give the null. Margin = gene score − mean null score, and z = margin / SD of the null scores. A gene **beats the null** in a model if its score is above all five null scores and z > 1.64.
4. **Identity check.** Each perturbed cell should still be nearest the centroid of its own cell type, using the centroids of the three types' unedited cells. The check fails if the share of a gene's cells that stay nearest their own type is more than 2 points below the same share for the unedited control cells.
5. **Hit.** A gene is a hit if it beats the null and passes the identity check in both models for the same cell type. Two models are all we ran, so this is the skill's "at least two models" rule.

## Baselines and checks (fixed before download)

- **No-model baseline.** Repeat steps 2–3 in a plain expression space: library-size normalisation to 10,000, log1p, then the top 3,000 most variable genes plus every candidate and null gene, then 50 principal components fitted on the reference and control cells only. A model adds something only if its gene margins correlate with the baseline margins at Spearman below 0.5 in that cell type.
- **DE echo.** Spearman between a model's gene margins and the gene's Stage 05 signed z for inflamed CD vs healthy in that cell type. For macrophages this is the mean over Discovery and Replication; fibroblasts use Replication only, because Discovery has no fit. Knocking out a gene that is up in disease should move cells towards healthy if the model only reflects expression, so a positive correlation is expected. Above 0.8 we say the model mostly repeats DE.
- **Chance.** With five nulls, a gene beats all of them by chance with probability 1/6. That is about 5 of 30 genes per model and cell type, and about 1 per cell type in both models if the models were independent. They are not independent (both read the same counts), so chance agreement is higher.

## How it may be used (fixed before download)

- **Rationale claim only.** The submitted list does not change, whatever the result. This matches the earlier decision in `backfill/TILING_TREE.md`: our own four-model knockout (B5a) gave no signal beyond DE, so this one is planned as a reported result, not a ranking input.
- **Expected outcome:** small shifts, margins that track the no-model baseline and DE, and few or no two-model hits. A hit is reported as a hypothesis for experimental follow-up, not as validation.

## Results

Added 2026-11-29 at 07:55. Both runs succeeded in about 3 minutes and cost 0.9475 credits (4.05 of 5 left). Scored with `score_isp.py`; outputs are `isp_summary.tsv`, `isp_scores.tsv` and `isp_hits.tsv`. Embeddings are in `artifacts/helical_isp/` (not committed).

**Verdict: no usable signal, the same as our own four-model run (B5a).** Use it as an honest model-use paragraph, not as evidence for any gene.

**Row order.** The artifacts are bare 11,250-row matrices with no cell ids, so we assumed they follow the input order. A check supports this: each knocked-out copy lands nearest its own unedited cell in 100% of cases for Geneformer and 45–86% for scGPT. Chance is 1%. The lower scGPT figure suggests scGPT samples genes per cell, which adds noise; the nulls absorb it.

| Model | Cell type | Sees disease (AUROC, needs ≥ 0.6) | Genes beating null (of 30) | ρ vs no-model baseline | ρ vs DE |
|---|---|---|---|---|---|
| Geneformer | ITGA4+ macrophages | 0.60 (0.598, fails) | 3 | 0.67 | 0.26 |
| Geneformer | CD163-hi macrophages | 0.58 (fails) | 3 | 0.46 | 0.39 |
| Geneformer | Fibroblasts | 0.67 | 0 | 0.20 | 0.06 |
| scGPT | ITGA4+ macrophages | 0.56 (fails) | 5 | 0.17 | −0.09 |
| scGPT | CD163-hi macrophages | 0.57 (fails) | 1 | −0.07 | −0.15 |
| scGPT | Fibroblasts | 0.66 | 4 | 0.11 | −0.17 |
| No-model PCA | (all three) | 0.56–0.67 | 0–2 | – | 0.11–0.68 |

1. **Neither model separates healthy from inflamed cells within a cell type better than plain PCA.** Both macrophage types fail the pre-set bar in both models, so their shifts are reported but not interpreted.
2. **Knockouts barely move cells.**
   - Geneformer: the largest shift towards healthy is 0.12% of the distance.
   - scGPT: in macrophages every knockout, candidate or null, moves cells *away* from healthy (null mean −12% to −14%). "Beating the null" there means disturbing the cells less than a random gene, not moving them towards healthy. In fibroblasts, JAK1 is the only gene with a clear positive shift (+2.6%), and only 43% of cells move that way.
3. **Two-model hits: 3, about what chance gives.** If the two models were independent, chance gives about 2.5 across the three cell types. The three are JAK1 and PTAFR in ITGA4+ macrophages and FCGR2A in CD163-hi macrophages. All three sit in cell types where both models fail the visibility check, so under the rules above none counts as a hit. There are no hits in fibroblasts, the only cell type both models can see.
4. **Identity check:** no gene failed it.
5. **DE echo:** low (|ρ| ≤ 0.39), so the models are not simply repeating DE. With no signal to repeat, this does not count in their favour.

**For the rationale (one sentence):** "We ran Geneformer and scGPT on the Helical platform as an in-silico knockout screen of our final list. It used 100 inflamed cells per cell type, a healthy reference and expression-matched random knockouts as the null. Neither model separated healthy from inflamed cells better than a plain PCA, and no gene moved cells towards healthy beyond chance. So, as with our own four-model screen, the ranking rests on genetics, clinical evidence and replicated donor-level expression rather than on model predictions."

JAK1, the example target, is one of the three genes that beat the null in both models. That is consistent with its ranking, but it is not evidence for it, and the rationale should not claim it is.
