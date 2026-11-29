# Backfill plan: footprint reversal scoring for ranks 62–100

Revised 2026-11-29 after review. The exact rules, thresholds and baselines are fixed in [PREREGISTRATION.md](PREREGISTRATION.md), which was written before any score was computed. The results go in [RESULTS.md](RESULTS.md).

## Why this approach (short critique of the "scFM pivot" proposal)

**Kept from the proposal:**
- No scFM fine-tuning, and no scFM gene-zeroing as the scorer. Across four models (Geneformer, TranscriptFormer, STATE SE, scGPT), candidate knockouts stop beating random genes once DE is removed (AUROC 0.50–0.57).
- Present that negative result honestly in the rationale.
- Add controls, a donor bootstrap and safety flags.

**Changed:**
- **0.47 vs 0.65 cannot be told apart.** About six positive genes share donors, and the 0.47 run includes STATE SE, which fails the determinism check. The solid result is "no signal beyond DE".
- **Zeroing a gene in a linear log-count probe is a DE proxy**, because the change is weight × expression. The disease axis is therefore the Stage 05 donor-level limma signature, fitted separately in Discovery and Replication.
- **Perturbation references:** the 3/52 overlap refers to the **ST-SE-Replogle model vocabulary** specifically. Public K562 Perturb-seq also lacks most macrophage effector genes. We use PROGENy, CollecTRI and CytoSig footprints instead.
- **scFM context gating is cut.** With one reference per footprint, it cannot change ranks.
- **The leaderboard rewards external evidence**, so reversal can only order genes within tiers.

**Changes made after review:**
1. **Count distinct footprints first.** If JAK1, JAK2 and TYK2 all share the JAK–STAT footprint, a replicated result supports the programme but gives no basis to order those three genes. Each match therefore carries an evidence class (direct, receptor, pathway, inverse or none) and a prior-direction label.
2. **The gate governs every use of reversal.** Controls are counted as independent mechanisms on one comparable footprint type (CytoSig). If the gate fails, both the ranking weight and the wrong-direction veto are switched off. The bootstrap runs through the same age- and sex-adjusted Stage 05 design.
3. **No "≤0.5 expected hits" rule**, because `probe.py` has no calibrated probabilities. Instead, a few explicit swap sets are compared with the current tail under every hypothesis, for the whole revised list, with a clinical or genetic reason for each swap.
4. **Example target: JAK1** (submitted at rank 12, direct evidence), with the four-model STAT1 macrophage result kept separate as pathway-level support.

## Steps

All scripts are in `backfill/`. Downloaded references are in `backfill/refs/` and are read only as data. Run each step with `uv run --no-project --with pandas,numpy,scipy,statsmodels python -I backfill/<script>.py`.

| # | Script | Does | Writes |
|---|---|---|---|
| 0 | (done) | Downloaded PROGENy (top 500), CollecTRI and CytoSig | `refs/` |
| 1 | `build_pool.py` | Builds the 391-gene pool (Frederick's 383 ∪ Szonja keep-52, minus submission 1) and joins the hand-written `footprint_map.tsv`. Reports coverage, distinct footprints, evidence classes and prior direction. | `pool.tsv`, `footprint_summary.tsv` |
| 2 | `reversal.py` | Scores each footprint against every Stage 05 signature (ulm t, permutation z), then runs the gate and the DE-echo check. | `reversal_footprints.tsv`, `gate.tsv` |
| 3 | `bootstrap.py` | Python TMM + voom + weighted least squares on the Stage 05 donors and design. Runs the fidelity check, then 200 donor resamples. | `fidelity.tsv`, `bootstrap_ci.tsv` |
| 4 | `safety.py` | Flags essential genes, epithelial bystanders and loss-of-function risk. Coverage for pool genes missing from the 892-gene export is built with `pipeline/build_expression_coverage.py --extra-ids`. | `safety.tsv` |
| 5 | `select.py` | Merges everything, applies the pre-registered rules, builds up to three swap sets and runs the probe hypotheses on each whole revised list. | `pool_scored.tsv`, `swaps.tsv`, `swap_probe.tsv`, `submission2_candidates/*.csv` |
| 6 | `RESULTS.md` | Plain-English write-up: what passed, what failed, the recommended list, and rationale text. | |

**Out of scope:** scFM fine-tuning, context gating, LINCS, T-cell Perturb-seq, and Replogle K562. That last one is a possible later stretch; ask before downloading.
