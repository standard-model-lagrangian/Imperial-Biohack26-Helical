# Submission 1: external evidence first, atlas consensus as filter, built as a probe

File to submit: [submission1_top100.csv](submission1_top100.csv) (`rank,gene`, 100 HGNC symbols). Per-gene evidence: [submission1_evidence.tsv](submission1_evidence.tsv).

For the alternative ranking with Leif’s 61 fixed picks and Frederick’s DE for the last 39, start with the [last-39 runbook](FREDERICK_DE_LAST_39.md).

Submission 1 ranks targets by public clinical, genetic and experimental evidence. Leif's literature-first list is the base. The consensus DE from Stage 05 and Szonja's analysis decides which atlas-supported Open Targets genes enter. No foundation-model (FM) or ligand–receptor (LR) score enters the ranking, so the leaderboard result measures the external-evidence approach on its own. Every gene is tagged with whether an atlas, FM or LR analysis could have surfaced it, and [probe.py](probe.py) records the expected hits under each hypothesis about the hidden list before the score arrives.

## Leif's 39 "Open Targets + atlas" genes against the consensus DE

Consensus classes come from [consensus_de.py](consensus_de.py): Stage 05 limma-voom (cohorts fitted separately) crossed with Szonja's PyDESeq2 screen (combined fit plus Discovery/Replication replication). Full table: [leif39_x_consensus.tsv](leif39_x_consensus.tsv).

| Consensus class | n | Genes |
|---|---|---|
| A: both analyses, replicated in both cohorts | 7 | IRF1, FCGR2A, LITAF, CPEB4, FOXP1, SKAP2, EPSTI1 |
| B: both analyses, same direction | 6 | TRIM22, RNASET2, PRKCB, CUL1, FKBP1A, PGK1 |
| D: PyDESeq2 in ≥2 labels only | 9 | PTPN2, PTPRC, ALOX5, FOXO1, FMNL2, HMGB1, MCL1, IL6ST, CXCL1 |
| E: PyDESeq2 in one label only | 15 | NFKBIA, NFKB1, CIITA, APOE, AKAP11, SP110, UBE2L3, ACTN1, CREM, VCAM1, S100A9, FPR1, TRAF3, POSTN, ADAMDEC1 |
| Z: no DE call | 2 | GLP2R, S100A8 |

Leif's own "atlas verified" check (paper per-cell model plus his pseudobulk) is looser than the consensus. Only 13 of the 39 pass in both of our analyses. PGK1 (reference gene) and CUL1 (core-essential) are excluded, and FKBP1A is a conventional drug (tacrolimus) target, which leaves 10. TRIM22 was later dropped in the biology review (an interferon effector), so 9 are in submission 1 under an explicit integration rule. NFKBIA, PTPN2, NFKB1 and CIITA also enter on their genetic evidence, so 13 of the 39 are in.

The 14 that were in the list before the biology review were checked against every DE result we hold ([de_agreement.py](de_agreement.py); summary in [de_agreement_leif14.tsv](de_agreement_leif14.tsv), all values in [de_agreement_leif14_long.tsv](de_agreement_leif14_long.tsv)). The results compared were Stage 05 limma-voom per cohort with its nine sensitivities and the shared-chip-lot fit, Szonja's and Leif's PyDESeq2, and the paper's MAST. No significant result contradicts another, whether within a label, between cohorts or between methods, and no Stage 05 sensitivity flips direction. The only notable non-significant inconsistency is NFKBIA. It is up in fibroblasts and pooled myeloid cells but trends down in ITGA4+ macrophages in both Stage 05 cohorts (log2FC −0.56 and −0.52), and it is a dissociation-stress gene. Its place in the list rests on genetics, so do not cite it as atlas evidence.

## How the 100 were built

Run `uv run --no-project --with pandas python -I submission1/build_submission1.py`. It reads Leif's (`2033d2c`) and Szonja's (`63f69e5`) committed tables from git and Stage 05 from this branch.

1. **Exclusions.** These remove non-coding genes and pseudogenes, ribosomal, histone, mitochondrial and Ig genes, HLA genes, reference genes and dissociation-stress genes. They also remove DepMap core-essential genes with no IBD trial and NSAID targets (PTGS1/2, which can flare IBD). Efficacy failures in IBD are removed too: Leif's trial verdicts plus fontolizumab, anrukinzumab/tralokinumab, eldelumab, NNC0114-0006, GLPG1205, GLPG0974 and GSK2982772. A manual biology review (2026-11-28) also drops genes where blocking goes the wrong way or there is no target rationale: LILRB2, SQSTM1, SERPING1, F13A1, HIF1A, STAT2, TRIM22, FMNL2, RUNX1, ENPP2, NCF2, CYBB, ALOX5, PTPRC, ACTN1, APOE and WAS. Of these, only TRIM22 was in the list; CCL20 replaced it. The trial-failure rule excludes IFNG, IL13, CXCL10, IL21, GPR84, FFAR2 and RIPK1, as well as IL17A/IL17RA, SMAD7, ICAM1, MMP9, OSMR, TLR9, CD80/86 and the PDE4s. An approval in one IBD indication overrides a failure in the other (S1PR1). Targets of supportive, symptomatic or off-mechanism drugs get no clinical credit (antidepressants, opioids, ICIs, rituximab, alemtuzumab, adecatumumab).
2. **Evidence components**, each 0–1:
   - Clinical C: approved 1.0, active phase 2–3 0.8, secondary target 0.7, outcome unknown 0.45, phase 1 0.25. UC counts at 0.9×. Conventional immunosuppressant and 5-ASA targets are capped at 0.3, as is CSF2RB, whose sargramostim history is mixed.
   - Genetic G: Krzak effector gene 1.0, Open Targets CD credible-set score, Szonja's genetic score ×0.75, rare variant 0.5.
   - Experimental X: max of the Open Targets animal-model score and 0.6× literature.
   - Atlas A: consensus class (A 1.0 … E 0.25), ×0.6 if the gene is not expressed in the focus cells.
3. **Score.** S = 1 − (1−0.95C)(1−0.8G)(1−0.5X)(1−0.25A). Final P = max(S, ½S + ½·OT), where OT is the Open Targets overall CD/IBD association scaled to 0.5 = 1. Housekeeping genes without clinical or effector support get ×0.95. The max keeps trial targets with little Open Targets weight (IL1B, TGFBR1), while monogenic and GWAS genes that Open Targets ranks highly (IL10RB, ADAM17, IRF5) still enter.
4. **Integration rule.** Leif's 39 enter when both DE analyses confirm them (consensus A or B). The 100 are then ordered by P.

Composition: 13 approved-mechanism, 7 late-stage pipeline, 45 causal-genetics, 18 external+atlas and 17 other external-evidence genes. 41 are Krzak effector genes. 84 are expressed in the focus cells. 26 are consensus A/B. 59 of the 100 overlap Leif's list.

## The probe: what the score will tell us

| Expected overlap with each hidden-list hypothesis | Sub 1 | Leif | DE pseudobulk | DE cell-level | FM emulation | LR emulation | Size |
|---|---|---|---|---|---|---|---|
| H1 Open Targets top 100 | 65 | 34 | 4 | 4 | 6 | 8 | 100 |
| H2 Open Targets top 300 | 82 | 54 | 9 | 8 | 10 | 18 | 300 |
| H3 curated clinical + genetic + experimental | 80 | 70 | 5 | 8 | 10 | 23 | 548 |
| H4 H3 restricted to focus-cell-expressed genes | 67 | 70 | 4 | 8 | 10 | 23 | 294 |
| H5 H3 restricted to FM-visible genes (focus CPM ≥100) | 42 | 41 | 4 | 8 | 8 | 12 | 154 |
| H6 H3 restricted to ligands/receptors | 28 | 26 | 1 | 3 | 4 | 23 | 119 |
| H7 atlas consensus DE with any Open Targets link | 27 | 23 | 30 | 21 | 35 | 28 | 185 |
| H8 atlas consensus DE only | 27 | 23 | 66 | 39 | 79 | 42 | 820 |

The two DE columns stand in for the leaderboard baseline: Szonja's pseudobulk top 100, and the Stage 03 cell-level Wilcoxon top 100 for inflamed CD versus healthy. The FM emulation ranks consensus-DE genes in the focus cells by |log2FC| × log2(1+CPM), which is roughly what an in-silico deletion screen surfaces. The LR emulation ranks DE ligands and receptors, which is what a DE-to-LR LIANA run surfaces first. Full table: [probe_predictions.tsv](probe_predictions.tsv). The lists themselves: [probe_comparison_lists.tsv](probe_comparison_lists.tsv).

Read from the table:

- If the hidden list is any form of external evidence (H1–H6), submission 1 should beat the DE baseline by 5–28×. The FM emulation would recover only 6–10 genes and the LR emulation 8–23. Bending toward FM or LR biases costs hits in this regime.
- Only an atlas-derived hidden list (H7–H8) makes FM- or LR-style lists win (35–79 against 27).
- The 15 genes that are not expressed in the focus cells probe cell-type restriction: IL23R, S1PR1, NR5A2, PTPN22, FUT2, BACH2, RNF186, IL12A, HGFAC, INAVA, HNF4A, IL18R1, CARMIL2, IRGM, RASGRP1. They separate H3 from H4 (80 against 67).

### Decision rules for submission 2

Let R = submission 1 hit-recovery points ÷ DE-baseline hit-recovery points. If the leaderboard shows only totals, use the gap in total score.

| Outcome | Reading | Submission 2 |
|---|---|---|
| R ≥ 5 (or total far above baseline) | External evidence is what the scorer rewards (H1–H6) | Keep ≥85 of these genes. Use Helical ISP and LIANA on the atlas-visible genes to re-order within tiers and to swap ≤15 tail genes for genes that have both external and atlas/LR support (IL1A, TGFB1, TNFRSF1A, CD274, RIPK2, OSM). This adds model use without risking hits. |
| R ≥ 5 but absolute hits well below the H3 expectation | Cell-type-restricted list (H4) | Also drop the 15 atlas-invisible genes and refill from focus-expressed external genes |
| 1.5 ≤ R < 5 | Mixed: the hidden list carries substantial atlas or experimental content | Roughly 60 external core plus 40 from consensus DE ∩ LR ∩ FM ISP |
| R < 1.5 | Atlas-derived list (H7–H8) | Go atlas-first (consensus DE, FM ISP, LR) and use external evidence as a tie-break only |

## Rationale draft (about half a page, for the form)

> **Approach.** We asked which genes a pharma team would bet on, so the ranking starts from the public record of what has already been shown to work in IBD. Approved and late-stage IBD mechanisms come first: anti-TNF, IL-12/23, α4β7, JAK, S1P, corticosteroid, TL1A and IL-23R. Next come genes with causal genetic support, the 45 effector genes curated in the IBDverse paper (Krzak 2026) and fine-mapped Open Targets CD credible sets. Then come genes whose Open Targets association is confirmed in the atlas. We scored clinical, genetic and experimental evidence separately and combined them with a noisy-OR, so a gene supported by several independent routes ranks higher. Using the Open Targets overall association as a second view means strong monogenic and GWAS genes are not missed.
>
> **Data use.** Treating the donor as the unit, we ran two independent donor-level DE analyses of inflamed CD against healthy tissue in fibroblasts and CD163-hi, CD163-lo and ITGA4+ macrophages. One was limma-voom with cohorts fitted separately, the other PyDESeq2 with Discovery/Replication replication. A gene counts as atlas-confirmed only when both agree in direction. 26 of our 100 meet that bar and 84 are expressed in the focus cells. Atlas confirmation decides which Open Targets genes enter, for example FCGR2A, IRF1, RNASET2, SKAP2 and LITAF, which are up or down in inflamed macrophages in both analyses.
>
> **Avoided genes.** We excluded targets whose IBD trials failed on efficacy, including IL-17A/IL-17RA (which worsened CD), IFN-γ, IL-13, SMAD7, ICAM1, MMP9, CXCL10, TLR9, RIPK1 and OSMR. We also excluded COX enzymes (NSAIDs flare IBD), HLA genes and targets of supportive or off-mechanism drugs, along with housekeeping, ribosomal, mitochondrial, stress-response and core-essential genes.
>
> **Example target: TL1A (TNFSF15).** TNFSF15 is a CD GWAS locus (Open Targets CD credible-set score 0.91). It is in active phase 3 in CD and UC (tulisokibart, duvakitug, afimkibart). In our atlas it is higher in inflamed CD163-hi macrophages (PyDESeq2; the stricter limma-voom fit makes no call). TL1A from myeloid cells signals through DR3 on lymphocytes and fibroblasts to drive both inflammation and fibrosis, which links our two focus cell types.
>
> **Model use.** This submission deliberately uses no foundation-model score in the ranking, so it measures how far external evidence alone goes. Helical in-silico perturbation and LIANA ligand–receptor scoring are reserved for submission 2 and will be applied to the atlas-visible genes.

Optional addition: RNASET2, which is down in inflamed CD163-hi macrophages in both analyses, has been reported to regulate TL1A secretion. Verify the reference before adding that link.

## Caveats

- The hypothesis lists are built from the same sources as submission 1, so its expected overlaps are optimistic in absolute terms. Read them comparatively: the ratio to the DE baseline is the robust signal.
- The scoring formula is unknown (normalisation by hidden-list size, ranking-quality weight, whether totals include the rationale), so the R thresholds are approximate.
- The LR tag is a gene-family regex, not the LIANA consensus resource, which is not installed. FM visibility uses the best focus-lineage pseudobulk CPM as a stand-in for detection in Geneformer's rank-value input.
- Model use is absent by design. If the rationale is scored per submission, this one may lose model-use points.
- Szonja's curated drug map is guess-level for about 30 pipeline drugs. Leif's verdicts for approved CD/UC drugs and nine manual curation rows are from memory and unverified.
- Judgement calls that move genes are all listed at the top of `build_submission1.py`: supportive, off-mechanism, conventional, failed-extra, mixed and uncertain-target sets.

## Atlas reservoir for submission 2

[atlas_reservoir.py](atlas_reservoir.py) ranks the consensus-DE genes, the ones both DE analyses agree on (classes A/B), as the atlas arm. After target filters, 609 remain. It also removes the non-target programmes that dominate the GO enrichments: proteasome, MHC-I machinery, OXPHOS, ribosomal, ISG effectors, chaperones, ferritin and S100. 27 of the 609 are already in submission 1. The other 582 carry almost no public evidence: median external score 0.25, 53 with an Open Targets association above 0.1, 5 with any IBD trial. The two arms are therefore nearly disjoint.

The reservoir is ordered by consensus class, number of labels, effect size, tractability (antibody/small molecule, ligand–receptor) and FM visibility. A greedy bonus favours genes that cover GO programmes not yet covered. The programmes are the 285 ORA terms significant in both Szonja's and Frederick's enrichments (`origin/szonja` `269edb5`). The ranked list is in [atlas_reservoir.tsv](atlas_reservoir.tsv). Its top: FCGR3A, NAMPT, CD274, PIM1, F13A1, MMP12, CR1, STAT1, GBP1, GBP5, PDCD1LG2, SERPING1, CTSC, CASP4, LYN.

Swapping the bottom k genes of submission 1 for the top k of the reservoir ([atlas_swap_tradeoff.tsv](atlas_swap_tradeoff.tsv)). The last column counts the shared GO programmes covered, out of 261:

| k | H1 OT100 | H2 OT300 | H3 curated | H4 focus | H7 atlas+OT | H8 atlas | GO programmes |
|---|---|---|---|---|---|---|---|
| 0 | 65 | 82 | 80 | 67 | 27 | 27 | 115 |
| 15 | 60 | 72 | 75 | 62 | 30 | 35 | 135 |
| 40 | 49 | 57 | 57 | 48 | 33 | 53 | 158 |
| 100 (pure atlas) | 0 | 4 | 3 | 3 | 45 | 100 | 171 |

At the top, a swap costs about one external hit for every three genes. At k = 40 the cost rises to about one hit for every 1.7 genes. In return each swap adds atlas-hypothesis hits and GO coverage. Choose k from the submission 1 ratio, using the decision rules above.
