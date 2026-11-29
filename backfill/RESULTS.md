# Backfill results: footprint reversal, gate, safety and swap comparison

Run on 2026-11-29 under [PREREGISTRATION.md](PREREGISTRATION.md) (hash recorded in `HANDOVER.md` before scoring). The steps are in [PLAN.md](PLAN.md). Every number below comes from the TSVs in this folder.

## Summary

- Only **42 of 391** pool genes have a perturbation footprint, and they share **35 distinct footprints**. Eight inflammasome genes share one IL-1β footprint, and three NF-κB genes share one pathway footprint. Only **6 mappings** have outside evidence for the intervention direction: 3 support it and 3 contradict it.
- **The validation gate failed.** In Replication, the positive controls (TNF, IL-12/23, IL-6) do not outrank the negative controls (IL-17A, IL-13, IL-10): AUROC 0.67 against the required 0.78. Almost every inflammatory footprint is switched on in inflamed macrophages. The median of all 43 CytoSig cytokines is z 5.8 in Discovery, so "blocking it reverses disease" is true of nearly any inflammatory signal, including the ones whose blockade failed or harmed patients.
- As pre-registered, reversal therefore has **no ranking weight and vetoes nothing**. It is reported only.
- The swap comparison is driven by external evidence alone. Only one tail gene (EPSTI1) is in none of the external-evidence hypotheses. The admissible score-led set (20 swaps) gains under the curated hypotheses (H3–H5) and loses under Open Targets top-N (H1–H2). Several of its incoming genes are biologically weak (see the table), so it needs a human pass before any submission.

## 1. Footprint coverage (before scoring)

| | n |
|---|---|
| Pool genes (Frederick's 383 ∪ Szonja keep-52, minus submission 1) | 391 |
| With any footprint | 42 |
| Best class: direct / receptor / pathway / inverse | 20 / 4 / 16 / 2 |
| Distinct footprints: CollecTRI / CytoSig / PROGENy | 17 / 14 / 4 (35 total) |
| Footprints shared by more than one gene | IL-1β (AIM2, CARD8, CARD16, CASP1, CASP4, GSDMD, MEFV, NLRP1); NF-κB (MAP3K14, PELI1, RIPK2); type I IFN (CGAS, TMEM173); PI3K (PIK3AP1, PIK3R5) |
| Outside evidence that the planned direction helps | STAT1 inhibit (JAK inhibitors), STAT4 inhibit (p40 blockade), SIRT1 activate |
| Outside evidence that the planned direction hurts | HGF (planned: inhibit; HGF aids mucosal repair), CXCL12 (planned: activate; CXCR4 blockade helps in models), NR1H3 (planned: inhibit; LXR agonists help in models) |

A shared footprint gives every gene that shares it the same score. Those genes cannot be ordered against each other on reversal (`reversal_genes.tsv`, column `n_genes_sharing`).

## 2. Validation gate (`gate.tsv`, `controls_scored.tsv`)

Values are reversal z if the mechanism is blocked, averaged over the three macrophage labels.

| Mechanism | Role | Discovery z | Replication z |
|---|---|---|---|
| TNF | positive | 8.2 | 4.4 |
| IL-12/23 p40 | positive | 12.4 | 6.3 |
| IL-6 | positive | 7.1 | 6.7 |
| IL-17A | negative | 7.4 | 3.2 |
| IL-13 | negative | 5.2 | 2.8 |
| IL-10 | negative | 6.1 | **6.8** |
| IFN-γ | reported | 12.9 | 12.5 |
| IL-1β | reported | 8.2 | 4.6 |
| JAK–STAT (PROGENy) | reported | 10.4 | 11.3 |

| Condition | Discovery | Replication |
|---|---|---|
| 1. AUROC positive vs negative ≥ 7/9 | 0.89 ✔ | 0.67 ✘ |
| 2. ≥ 2 of 3 positives with z > 1.64 | 3 ✔ | 3 ✔ |
| 3. Mean positive > median of all 43 CytoSig | 9.2 > 5.8 ✔ | 5.8 > 2.9 ✔ |
| **Gate** | pass | **fail** |

**Reading.** The footprint method detects that inflamed macrophages are cytokine-stimulated. It cannot tell a good drug target from a bad one. IL-10 is the clearest failure: blocking a protective cytokine scores as strongly "reversing" as blocking IL-6. Permutation z is also inflated, because reshuffling genes ignores gene–gene correlation (median CytoSig z 5.8). This mirrors the scFM result: both readouts track "inflamed vs not" and add no target-level information.

**DE echo:** Spearman between gene-level reversal and the gene's own absolute DE z is 0.18 (n 41), so reversal is not a DE repeat. It fails for a different reason: lack of specificity.

## 3. Donor bootstrap (`fidelity.tsv`, `bootstrap_ci.tsv`)

- **Fidelity:** the Python re-implementation of the Stage 05 fit (same donors, age + sex + condition design, tested genes, TMM, voom weights, weighted least squares, no empirical Bayes) matches Stage 05 limma at Spearman ρ ≥ 0.999 for signed z in all six label–cohort fits. This passes the pre-registered 0.95 check.
- **Intervals (200 donor resamples within condition, label-averaged ulm t; footprint activity, before applying the intervention sign):**
  - **The gate failure is not noise.** Every positive and negative control has a 95% interval above zero in both cohorts. Examples: IL-10 2.3–7.4 (Discovery) and 3.0–9.5 (Replication); IL-6 4.1–8.4 and 3.0–9.2; TNF 3.9–9.4 and 0.6–8.7. The intervals of positives and negatives overlap almost completely.
  - **Robustly on in both cohorts:** JAK–STAT 6.2–11.3 and 5.4–13.7; IFN-γ; type I IFN; IL-21; NF-κB; the TNF pathway; the STAT1 regulon 3.1–6.1 and 2.4–6.0.
  - **Robustly off:** the IL-4 response (−7.9 to −3.9 and −6.7 to −1.7). So, for IL4R as an inhibition target, the footprint points the wrong way.
  - **Unstable:** HGF in Replication (−3.0 to 3.9), M-CSF, TGF-β1, TRAIL, and most TF regulons (intervals cross zero).
  - Resampling with duplicates biases t downwards, so each point estimate sits near the top of its interval. Use the intervals for sign stability, not magnitude.
  - The veto stays disabled because the gate failed. Fidelity passed.

## 4. Safety (`safety.tsv`)

- **Essential (removed whatever the gate result):** IMPDH2, MT2A, IFITM3, FCGR1A, IFITM2.
- **Epithelial bystander (flag only):** 78 genes are detected in at least half of healthy donors in an epithelial or stem label, at a CPM at least as high as their best focus label. Examples: CASP1, GSDMD, TNFSF10, DNMT3A, LGALS3, PSMB8.
- **Contradicted direction (flag only):** HGF, CXCL12, NR1H3.

## 5. Swap comparison (`swap_probe.tsv`, `swaps.tsv`, `submission2_candidates/`)

Ranks 1–61 are fixed. Incoming genes are ordered by tier, then 0.3 × DE strength + 0.2 × (no bystander flag), then scFM ensemble z, then Open Targets score (amendment 1). 365 of the 391 genes pass the reused submission 1 exclusions. Only 34 of them are in any of H1–H5.

Whole-list hits under each hypothesis:

| List | swaps | H1 | H2 | H3 | H3b | H4 | H5 | H6 | H7 | H8 |
|---|---|---|---|---|---|---|---|---|---|---|
| Submission 1 (submitted; scored 36) | 0 | 65 | 82 | 79 | 79 | 66 | 41 | 28 | 26 | 26 |
| A small = B medium | 1 | 65 | 83 | 79 | 79 | 66 | 41 | 28 | 26 | 26 |
| C score-led | 20 | **59** | **73** | **93** | **93** | **82** | **53** | 32 | 25 | 25 |

The observed 36 hits are far below the H1–H4 predictions (65–82) and nearest H5 (41), H6 (28) and H7/H8 (26). Under those closest hypotheses, set C changes hits by +12, +4 and −1. Under the Open Targets top-N hypotheses, which the leaderboard result already argues against, it loses 6 and 9. These are counts under hypotheses, not probabilities.

**A/B (1 swap):** EPSTI1 (rank 100) → CD274. CD274 passes the rules but is a wrong-direction target: blocking PD-L1 causes checkpoint-inhibitor colitis. **Do not make this swap.** If one swap is wanted, take the next incoming gene, TNFSF8 (CD30L; OT 0.47, both-cohort CD163-hi DE). That substitution would be a post-hoc choice.

**C score-led (20 swaps)**, with a biology check of each incoming gene (my notes; not part of the pre-registered rules):

| Rank | Out (hypotheses) | In (hypotheses) | Evidence for incoming | Biology check |
|---|---|---|---|---|
| 100 | EPSTI1 (H7, H8) | CD274 (H2, H7, H8) | OT 0.39; DE CD163-hi both cohorts | ✘ PD-L1 blockade causes colitis |
| 99 | RNASET2 (H2, H7, H8) | CARD8 (H1–H5) | OT 0.51; restore (down in ITGA4+) | ~ NLRP3 brake; restoring it is coherent |
| 98 | CPEB4 (H2, H7, H8) | BIRC3 (H2–H5) | OT 0.41; TNF footprint | ~ cIAP2; SMAC mimetics are not IBD drugs |
| 97 | SKAP2 (H2, H7, H8) | CCR1 (H2–H8) | animal 0.60; CCR1 antagonists exist | ✔ plausible |
| 96 | FOXP1 (H2, H7, H8) | FKBP1A (H2–H5, H7, H8) | tacrolimus target (used in refractory UC) | ✔ but excluded earlier from Leif's tier; check why |
| 95 | LITAF (H2, H7, H8) | NFKBIZ (H3–H5, H7, H8) | animal 0.54; IL-17/IL-1 effector | ~ IL-17 axis failed in CD |
| 87 | OTUD3 (H2) | IL4R (H3–H8) | dupilumab | ~ IL-13 blockade failed in UC |
| 77 | IL18R1 (H2, H7, H8) | CD14 (H3–H6) | VB-201 phase 2 | ~ weak clinical signal |
| 94 | CCL20 (H1, H2) | PDE1A (H3–H5) | pentoxifylline (non-selective) | ✘ weak target rationale |
| 92 | RASGRP1 (H1, H2) | PDE10A (H3–H5) | pentoxifylline (non-selective) | ✘ weak target rationale |
| 88 | CIITA (H1, H2) | CTSL (H3–H5) | animal 0.55 | ~ |
| 85 | GALC (H1, H2) | ABCC4 (H3–H5) | animal 0.50; restore | ~ |
| 80 | CARMIL2 (H3, H3b) | TNFAIP8 (H3–H5) | animal 0.50 | ✘ drops a monogenic IBD gene |
| 78 | IFNGR2 (H1, H2) | ITPKB (H3, H3b, H4, H7, H8) | GWAS L2G 0.38; restore | ~ |
| 74 | CDKAL1 (H1, H2) | RHBDF2 (H3, H3b, H4) | iRhom2 controls TNF shedding | ✔ plausible |
| 66 | HNF4A (H3, H3b) | SIRT1 (H3, H3b, H4) | SRT2104 activator, phase 1 | ✔ direction supported |
| 63 | PLAU (H1, H2, H7, H8) | PKD1 (H3, H3b, H4) | restore, fibroblasts | ✘ no IBD rationale |
| 93 | SLAMF8 (H3, H3b, H4) | SEMA3E (H3, H3b, H4, H6) | restore, fibroblasts | ✘ no IBD rationale |
| 91 | DOK2 (H3, H3b, H4) | ADORA3 (H3, H3b, H4, H6) | restore; the listed drug is an antagonist | ~ |
| 75 | CCR7 (H3, H3b, H4, H6) | HDAC5 (H3, H3b, H4) | restore, but the listed drug is an inhibitor | ✘ drug opposes plan |

**Recommendation.** No swap is justified by the model or footprint layer, because the gate failed. On external-evidence hypotheses alone, set C points the right way under the hypotheses nearest the observed score. Seven of its 20 incoming genes fail the biology check (✘), and it drops CARMIL2 and IFNGR2. If you want to move, a reviewed C would keep only the ✔ swaps (CCR1, FKBP1A after checking why it was excluded, RHBDF2, SIRT1) and, optionally, the ~ swaps with a clear mechanism (CARD8, ITPKB). That reviewed set would be post-hoc, and its probe counts have not been computed. Otherwise, keep the submission 1 tail.

## 6. Rationale text (draft)

**Model use.** We benchmarked four frozen single-cell foundation models (Geneformer, TranscriptFormer, STATE SE, scGPT) as in-silico knockout engines on 52 macrophage targets, using null genes, positive and negative clinical controls, and a DE-residual test. The embeddings separate inflamed from healthy donors (AUROC 0.76–0.85). Single-gene knockouts, however, add no signal beyond DE (residual AUROC 0.50–0.57). One model failed a determinism check, and all four carry chip-lot batch effects. We then tested measured perturbation footprints (PROGENy, CollecTRI, CytoSig) against cohort-split, donor-level DE, with a pre-registered clinical-control gate. That gate also failed: blocking IL-10, which is protective, scored as well as blocking IL-6. We therefore used neither readout to rank targets. The ranking is driven by external clinical and genetic evidence, with atlas DE as support.

**Example target: JAK1** (rank 12). The direct evidence is approved JAK1-selective inhibitors in IBD (upadacitinib, filgotinib). The pathway-level support, kept separate, is that STAT1 in ITGA4+ and CD163-lo macrophages was the top knockout in all four scFMs (z < −1 in each), and that the JAK–STAT footprint is strongly switched on in inflamed macrophages in both cohorts (z 10.4 and 11.3).

## Files

`pool.tsv`, `footprint_map.tsv`, `controls.tsv`, `footprint_summary.tsv`, `reversal_footprints*.tsv`, `reversal_genes.tsv`, `gate.tsv`, `controls_scored.tsv`, `fidelity.tsv`, `bootstrap_ci.tsv`, `safety.tsv`, `pool_scored.tsv`, `tail_hypotheses.tsv`, `swaps.tsv`, `swap_probe.tsv`, `submission2_candidates/{A,B,C}_top100.csv`. Downloaded references are in `refs/`, and atlas coverage for the pool is in `expression_coverage/`.
