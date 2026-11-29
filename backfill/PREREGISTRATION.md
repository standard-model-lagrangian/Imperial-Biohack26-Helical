# Pre-registration: footprint reversal scoring for the backfill

Written on 2026-11-29, before any reversal score, bootstrap or swap comparison was computed. The SHA-256 of this file is recorded in `HANDOVER.md` at the same time. Any later change is listed under "Amendments" at the bottom, with its reason and time. The steps that use these rules are in [PLAN.md](PLAN.md).

## What we are testing

Question: if you block (or restore) a candidate gene, do the known downstream effects of that gene push inflamed macrophages back towards the healthy state?

Each such effect is represented by a published **footprint**, a list of genes that go up or down when a pathway, transcription factor or cytokine is switched on. Footprints come from three resources downloaded on 2026-11-29 into `backfill/refs/`:

- **PROGENy**: 14 signalling pathways, top 500 genes each. Each footprint is the consensus of many perturbation experiments.
- **CollecTRI**: transcription-factor target lists with signs. Only factors with at least 10 targets are used.
- **CytoSig**: response signatures for 43 cytokines, each measured across many treated-cell experiments.

Disease signature: Frederick's Stage 05 limma-voom results for inflamed Crohn's versus healthy (age- and sex-adjusted, chip-g only). Discovery and Replication are separate signatures, one per macrophage label (CD163-hi, CD163-lo, ITGA4+). Each gene's value is its signed z (direction of change × strength of evidence). Fibroblasts are reported but never enter the gate or the ranking, because Discovery has no inflamed fibroblast fit.

Score: for one footprint and one signature, regress the signature on the footprint weights across all genes and take the t-value. This is decoupler's "ulm" method. The target gene and the footprint's own anchor genes (the cytokine, its receptors, the transcription factor) are removed first, so a gene cannot score just because it is itself differentially expressed. A positive value means the footprint is switched on in inflamed tissue. **Reversal** is that value when the plan is to block the gene, and minus that value when the plan is to restore it. The score is converted to a z against 1,000 random reshuffles of the signature. The main number for a footprint is the average z over the three macrophage labels, given separately for Discovery and Replication.

## How genes are matched to footprints

Each candidate gets at most a few footprints and one evidence class. The class records how directly blocking the gene should produce the footprint:

- **direct**: the footprint is the gene's own (a transcription factor's target list, or a cytokine's response).
- **receptor**: the gene is a receptor for that cytokine.
- **pathway**: the gene is a signalling component upstream of the footprint (for example, inflammasome parts → IL-1β response). Pathway matches share footprints, so they cannot order genes against each other.
- **inverse**: the gene is a known brake on the footprint. These are reported only, never scored.
- **none**: no footprint. These are tagged "expression-only / no perturbation reference".

The matches are hand-written in `backfill/footprint_map.tsv` before scoring, each with a one-line reason. Each match also gets a **prior direction** label: does outside evidence (drugs, knockouts, genetics) say the planned intervention helps (`supports`), hurts (`contradicts`), or is unknown (`unknown`)?

**Reported before scoring:**
- how many of the 391 candidates have any footprint;
- how many distinct footprints they share;
- how many fall in each evidence class;
- how many have prior direction evidence.

## The validation gate (decides every later use of reversal)

Controls are clinically tested mechanisms, each counted **once** whatever the number of genes behind it. All of them use the same footprint type (CytoSig cytokine response), so they are comparable.

| Positive (blocking helped Crohn's or IBD in trials) | Negative (blocking failed or made it worse) |
|---|---|
| TNF (anti-TNF, approved) | IL-17A (secukinumab worsened Crohn's) |
| IL-12/IL-23 p40 (ustekinumab, approved), using the CytoSig IL12 response | IL-13 (tralokinumab and anrukinzumab failed in UC) |
| IL-6 (PF-04236921 phase 2 in Crohn's; olamkicept in UC) | IL-10 (IL-10 protects the gut; losing its signal causes very-early-onset IBD) |

There are 3 independent positive and 3 independent negative mechanisms. With 3 vs 3, a random ordering reaches AUROC ≥ 7/9 with probability 0.20 in one cohort, and about 0.04 in both if the cohorts are independent. The gate is a weak sanity check, not proof.

Reported but **not** in the gate: IFN-γ (fontolizumab missed its endpoint, but the drug question is unclear), IL-1β (no clear IBD trial), and JAK–STAT as a PROGENy pathway (JAK inhibitors are approved, but this is a different footprint type and covers three genes in one mechanism).

**Gate passes only if all three hold, in both Discovery and Replication:**
1. The three positives outrank the three negatives with AUROC ≥ 7/9.
2. At least 2 of the 3 positives have reversal z > 1.64.
3. The mean positive reversal z exceeds the median reversal z of all 43 CytoSig cytokines (not only the inflammatory ones).

**If the gate passes**, reversal can do two things:
- order genes within an external-evidence tier (see Selection);
- veto a gene whose planned intervention pushes the wrong way, defined as average reversal below zero with the bootstrap 95% interval excluding zero in both cohorts.

**If the gate fails**, reversal is reported in the table and the rationale and nothing else. It has no ranking weight, vetoes nothing and removes nothing.

Additional check, reported whichever way the gate goes: the Spearman correlation between candidates' reversal z and their absolute DE strength. If it is above 0.8, we say the score mostly repeats DE.

## Donor bootstrap

- Use the same donors, design (age decade, sex, condition), filtering and TMM + voom weighting as Stage 05. R is not installed locally, so this is a Python re-implementation without limma's empirical-Bayes step.
- **Fidelity check first:** on the full data, the Python signed z must correlate with the Stage 05 signed z at Spearman ≥ 0.95 for every label and cohort. If not, the bootstrap is labelled approximate and the veto is disabled even if the gate passes.
- Use 200 resamples of donors with replacement, within condition, separately per label and cohort. For each footprint and cohort, report the 95% interval of the label-averaged t-value and the share of resamples above zero.

## Safety flags

- **Essential**: Open Targets marks the gene as essential. This removes the gene whatever the gate does, because it does not depend on reversal.
- **Epithelial bystander**: in the atlas, the gene is detected in at least half of donors in any epithelial or stem label, with median CPM at least as high as its best focus label. This is a flag only.
- **Loss-of-function risk**: the gene is a GWAS gene whose disease allele loses function, or the prior direction is `contradicts`. It is shown as a pathway node, not a blocking target.

## Selection and swaps

- Ranks 1–61 of submission 1 stay fixed. The comparison is only about ranks 62–100.
- No probability threshold is used. `probe.py` counts overlaps under eight hypotheses (H1–H8) about how the hidden list was built, with no calibrated probabilities behind them.
- We will build at most three explicit swap sets (small, medium, and the score-led choice) and, for each **whole revised top 100**, report the hit count under every hypothesis next to submission 1's. Each swap names the outgoing and incoming gene and gives the clinical or genetic reason.

**A swap is admissible only if one of these holds:**
- the outgoing gene is in none of H1–H5 (the external-evidence hypotheses; the observed 36 hits sit closest to H5);
- the incoming gene is in at least as many of H1–H5 as the outgoing gene.

**Admissible incoming genes are ordered by:**
1. external-evidence tier (approved > late-stage > causal genetics > external + atlas > external);
2. within a tier, if the gate passed, `0.5 × reversal z × class weight + 0.3 × DE strength + 0.2 × (no bystander flag)`, with class weight direct = receptor = 1, pathway = 0.5, inverse or none = 0. If the gate failed, the reversal term is dropped;
3. as the final tie-break, the four-scFM ensemble z (only for the 22 pool genes that were in the 52-gene panel).

## Baselines we compare against

| Baseline | Use |
|---|---|
| Submission 1 as submitted | 36 observed hits, 45.63 points. Every swap set is compared with it under H1–H8. |
| DE baseline on the leaderboard | 2 hits. |
| Random footprints | Size-matched reshuffles, which give the null behind every reversal z. |
| All 43 CytoSig cytokines | Background for gate condition 3, so that "any inflammatory signal reverses" is caught. |
| Four-scFM ensemble | Already shown to add nothing beyond DE (residual AUROC 0.50–0.57). Used only as a tie-break and as the negative result in the rationale. |

## Rationale commitments

- **Example target**: JAK1, already submitted at rank 12. It has direct evidence (approved JAK1-selective upadacitinib and filgotinib). The STAT1 macrophage result (all four scFMs z < −1, IFN-γ/JAK–STAT footprint) is presented as pathway-level support and kept separate from JAK1's direct evidence.
- The "0.47 vs 0.65" comparison is described as indistinguishable, with the reason (about six positive genes sharing donors).

## Amendments

1. **2026-11-29, after the gate result and before any swap comparison was computed.** Added a final tie-break by Open Targets score, applied after the scFM tie-break. The pre-registered within-tier score takes only four values once the reversal term drops out (DE strength 0.6 or 1.0 × bystander yes or no), and the scFM z exists for only 22 genes. Without the extra step, most of the order would be file order. Open Targets is the same external evidence that defines the tiers.
2. **Observation, not a change.** Only one tail gene (EPSTI1) is in none of H1–H5, so swap sets A and B came out identical.
3. **2026-11-29, post-hoc set D, not pre-registered.** After seeing that submission 1 has no complement gene and few fibroblast-axis genes, we built a three-swap set aimed at possibly missing functional buckets. At ranks 98–100, CPEB4, RNASET2 and EPSTI1 are replaced by RHBDF2, C5AR1 and CDH11. It was chosen by hand and is reported as exploratory (`bucket_swap.py`).
4. **2026-11-29 08:30, post-hoc set D+1, not pre-registered (revised 08:55 after review).** `szonja52_priority.py` puts Szonja's 22 eligible GO-curated DE genes on the same evidence score (P) as the submission 1 tail. Only CD274 enters, and it is rejected because PD-L1 is a brake. A hand check of drug direction and failed axes leaves two sane block-targets: C5AR1 (already in D) and MMP12. D+1 is set D with SKAP2 → MMP12 at rank 97. SKAP2 is the lowest-P tail gene left after D's swaps (revised 09:15; the 08:55 version swapped the higher-scoring FOXP1). It is exploratory and weakly dominated by D under H1–H8 (−1 on H2). The first version also swapped SKAP2 → PLA2G7 (D+2). PLA2G7 was dropped because it inactivates PAF and darapladib had GI and odour adverse events. At 09:20, C5AR1 was downgraded to weak, because the EMA recommended revoking avacopan's EU authorisation (June 2026) over unreliable ADVOCATE data.
