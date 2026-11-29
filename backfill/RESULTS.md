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

## 7. Tractability and translational evidence

This report-only review covers the submitted 100 in rank order and four potential additions. The [104-target evidence table](tractability_scan.tsv) records the source annotations by Ensembl ID. On the submitted list, Pharos classifies 22 targets as Tclin, 28 as Tchem and 50 as Tbio. Open Targets records 14 targets with at least one high-quality probe, 45 with a structure containing a ligand and 11 with a high-quality pocket. Although 85 have at least one positive PROTAC bucket, zero have a clinical PROTAC bucket. The affirmative buckets include supporting features such as ubiquitination and protein half-life. [Pharos definitions](https://opendata.ncats.nih.gov/public/pharos/pharos400_readme.html) · [Open Targets tractability](https://platform-docs.opentargets.org/target/tractability) · [Open Targets chemical probes](https://platform-docs.opentargets.org/target/chemical-probes-and-teps)

| Target and proposed action | Modality evidence | Pharos | Named agent and actual action | LOEUF | Gut and systemic observations |
|---|---|---|---|---:|---|
| **JAK1, inhibit** (rank 12) | Small molecule with approved IBD precedent | Tclin | **Upadacitinib**, a JAK inhibitor, has FDA indications in Crohn’s and ulcerative colitis. Open Targets lists filgotinib and itacitinib as high-quality probes. | 0.178 | Constrained. Detected in healthy goblet cells. GTEx shows expression across tissues. The FDA label carries boxed warnings. [FDA label](https://www.accessdata.fda.gov/drugsatfda_docs/label/2026/218347s008lbl.pdf) · [Open Targets](https://platform.opentargets.org/target/ENSG00000162434) |
| **CCR1, inhibit** | Small-molecule ligand structure, high-quality ligand and Phase II precedent in rheumatoid arthritis | Tchem | **BAY-3153** and **BI 639667** are CCR1 antagonist probes. MLN3897 had high receptor occupancy in rheumatoid arthritis, with ACR20 rates of 35% versus 33% for placebo. IBD efficacy remains unestablished in this review. | 17.54 | The LOEUF estimate is poorly informative with just 0.27 expected pLoF variants. The epithelial flag did not trigger. GTEx peak is whole blood. [BAY-3153 probe sheet](https://www.eubopen.org/sites/www.eubopen.org/files/chemical-probes/EUbOPEN_ProbeSheet_BAY_3153_v1_0.pdf) · [BI 639667](https://www.chemicalprobes.org/bi-639667) · [MLN3897 trial](https://doi.org/10.1002/art.24978) |
| **FKBP1A, inhibit** | Small-molecule binding, co-structure and approved drug precedent | Tclin | **Tacrolimus** binds FKBP12. The complex blocks calcineurin. The refractory-UC trial supports tacrolimus, and direct FKBP1A inhibition remains a separate hypothesis. | 0.743 | Epithelial flag in healthy BEST4+ enterocytes. Mean of cohort median CPM is 303 there versus 199 in the highest inflamed focus label. [Prescribing information, §12.1](https://www.accessdata.fda.gov/drugsatfda_docs/label/2024/206406s009lbl.pdf) · [Refractory UC trial](https://doi.org/10.1136/gut.2005.081794) |
| **RHBDF2, inhibit** | Target-directed monoclonal antibody with human trial precedent in rheumatoid arthritis | Tbio | **SR-878** targets iRhom2 to modulate ADAM17-dependent shedding. Phase 1b is registered in rheumatoid arthritis. IBD results cited by the sponsor are preclinical. | 0.523 | Detected in healthy crypt enterocytes at lower median CPM than the highest inflamed focus label. GTEx peak is spleen. [Sponsor mechanism and preclinical evidence](https://scirhom.com/wp-content/uploads/2024/06/20240612_SciRhom_CTA_Approval.pdf) · [Phase 1b registry](https://clinicaltrials.gov/study/NCT07433335) |
| **SIRT1, activate** | Small-molecule ligand structure and clinical development | Tchem | **SRT2104** was studied as an activator in an exploratory UC trial with two active doses. The investigators found no clear dose response and limited clinical activity. Open Targets lists no high-quality probe for this target in the queried release. | 0.497 | The epithelial flag did not trigger, although the healthy epithelial and inflamed focus peaks were close at 40 and 42 CPM. GTEx shows broad expression. [UC study](https://doi.org/10.1097/mib.0000000000000597) · [Trial registry](https://clinicaltrials.gov/study/NCT01453491) |

**Implication for the proposed swaps.** RHBDF2 has a human-stage antibody that acts in the proposed direction. CCR1 has two antagonist probes and mixed evidence for translation. The proposed FKBP1A inhibition claim still needs direct evidence. SRT2104 provides human UC exposure data and weak efficacy support. JAK1 remains the clinical example for the rationale.

**Source and coverage details.** Open Targets GraphQL release 26.09 supplied the exact modality, probe and essentiality fields. Pharos TDL came from target pages, with UniProt accession and Pharos-attributed PubChem records used when a symbol page was unavailable. HPA v26 supplied main, additional and extracellular locations and reliability. UniProt locations come via Open Targets. A localization entry supports accessibility only where the target has an exposed epitope. Clinical buckets can reflect indications outside IBD. The named-agent review covers the five targets above. Reported probe quality comes from the source catalogue. [Open Targets API](https://platform-docs.opentargets.org/data-access/graphql-api) · [Pharos](https://pharos.ncats.nih.gov/) · [HPA subcellular data](https://www.proteinatlas.org/humanproteome/subcellular/data)

For the submitted 100, gnomAD v4.1.1 gives 94 LOEUF estimates, of which 17 are below 0.45. The table uses MANE Select with the Ensembl canonical transcript as a fallback for PTPN22. The six missing values carry the source flag `no_exp_lof`. The IBDverse flag applies when a healthy epithelial or stem label has mean cohort donor detection of at least 50% and mean cohort median CPM at least as high as the maximum across fibroblast, macrophage and monocyte labels and conditions. Twenty submitted genes met it. The exported inflamed peaks use only inflamed focus cells. All 104 matched GTEx v8. Tau uses all 54 median-TPM columns, including cell-line entries. The heart and brain columns show the highest regional median, with liver and terminal ileum shown separately. Zero of the 104 targets are listed as essential by Open Targets or in the DepMap 24Q4 inferred common-essential list. Germline constraint, cancer-cell dependency and RNA abundance each address a different question. A therapeutic window would need dose-response, exposure and toxicity evidence. [gnomAD v4.1.1](https://gnomad.broadinstitute.org/news/2026-03-gnomad-v4-1-1/) · [GTEx v8 downloads](https://gtexportal.org/home/datasets/) · [DepMap 24Q4](https://doi.org/10.25452/figshare.plus.27993248.v1)

## 8. Post-hoc set D: three swaps aimed at missing functional buckets (amendment 3)

Submission 1 scored 5 of 7 on the functional measure, and the brief does not name the buckets. The list already covers epithelial barrier and autophagy. It has no complement gene, and its fibroblast and fibrosis coverage is thin. Set D replaces the three weakest tail genes, which appear only under the Open Targets top-300 and atlas-DE hypotheses. It was chosen by hand after seeing the data, so treat it as exploratory. List: [submission2_candidates/D_top100.csv](submission2_candidates/D_top100.csv). Script: `bucket_swap.py`.

| Rank | Out (hypotheses) | In (hypotheses) | Why |
|---|---|---|---|
| 98 | CPEB4 (H2, H7, H8) | RHBDF2 (H3, H3b, H4) | iRhom2 controls ADAM17/TNF shedding. The anti-iRhom2 antibody SR-878 is in phase 1b in RA. Up in CD163-hi macrophages (Replication). |
| 99 | RNASET2 (H2, H7, H8) | C5AR1 (H8) | Complement C5a receptor. Avacopan, a C5aR1 antagonist, is approved for ANCA vasculitis. Up in CD163-hi macrophages in both cohorts. |
| 100 | EPSTI1 (H7, H8) | CDH11 (H8) | Fibroblast cadherin-11. An anti-CDH11 antibody was tested in RA. Up in fibroblasts in both cohorts. |

Whole-list hits under each hypothesis:

| List | H1 | H2 | H3 | H3b | H4 | H5 | H6 | H7 | H8 |
|---|---|---|---|---|---|---|---|---|---|
| Submission 1 | 65 | 82 | 79 | 79 | 66 | 41 | 28 | 26 | 26 |
| D (3 swaps) | 65 | 80 | 80 | 80 | 67 | 41 | 28 | 23 | 25 |
| Change | 0 | −2 | +1 | +1 | +1 | 0 | 0 | −3 | −1 |

**Reading.** Under the hypotheses nearest our observed 36 hits (H5 and H6), set D costs nothing. The losses fall under H2 and the atlas-DE hypotheses (H7 and H8), and the DE baseline's 2 hits already argue against the latter. The upside is a possible sixth or seventh functional bucket, worth 3.57 points each, if complement or fibrosis is among the missing buckets. That premise is unverified. None of the three incoming genes has an epithelial bystander flag.

## 9. Helical platform knockout screen of the final list (B5b)

The full method, the pre-set rules and the results are in [helical_isp/README.md](helical_isp/README.md). That file was written before the embeddings were downloaded, with SHA-256 `c31ff5ab…`.

- **What we ran:** Geneformer gf-12L-104M-i4096 and scGPT on the Helical platform, over 11,250 cells. That is 49 set-D genes knocked out in 100 inflamed cells per cell type, with five detection-matched null genes per cell type. It cost 0.95 credits.
- **No usable signal:**
  - Neither model separates single healthy and inflamed cells within a cell type better than plain PCA (AUROC 0.56–0.67). Both macrophage types fail the pre-set 0.6 bar in both models.
  - The largest shift towards healthy is 0.12% (Geneformer). In scGPT, every macrophage knockout moves cells away from healthy.
  - Three genes beat the null in both models: JAK1 and PTAFR (ITGA4+ macrophages) and FCGR2A (CD163-hi). That is about what chance gives, and all three are in cell types below the visibility bar. There are none in fibroblasts.
- **Use:** model-use sentence in the rationale only. The list does not change.

## 10. Szonja's 52 GO-curated genes as tail fill (`szonja52_priority.py`, post hoc; corrected 08:55 and 09:15 after two reviews)

- **Where the 52 stand:** 5 are already in submission 1 (IL2RA, JAK3, CD40, IL1B, PLAU) and 22 are eligible. The other 25 are not eligible; reasons are in `szonja52_ineligible.tsv`:
  - **8 on submission 1's own exclusions:** IBD efficacy failures (CD80, PDE4B, CXCL10), core-essential genes (FCGR1A, IFITM2, IFITM3, MT2A) and the biology review (F13A1).
  - **17 on stricter backfill filters only:** interferon effector family (GBP1, GBP5, IFI27, IFI30, IFIT2); no Open Targets CD score (CR1L, GCH1, LMNB1, MGST2, PIM1, PLA2G4C, LAP3); housekeeping (NAMPT, VAMP5, LAP3); not in focus cells (STAT4, LGALS3, FBP1). LAP3 hits two filters.
  - **The count depends on the filter set.** Submission 1's own exclusions leave 39 eligible. Adding housekeeping, review-drop and interferon-family filters leaves 31; this is the 16/31 split a teammate reproduced before `backfill/select.py` was on GitHub. Adding the backfill's focus-cell and Open Targets CD filters leaves 22. Only CD274 enters the tail under all three.
  - Of the 22 eligible genes, only CD274 is in any of H1–H5. CD274 is not alone in having genetic support (component G 0.44): IL21R (eligible, G 0.42) and STAT4 (not in focus cells, G 0.50, CD GWAS 0.45) have similar support, but their P (0.54 and 0.62) is too low to enter. STAT4 (Open Targets CD rank 251) is in none of H1–H8, because H2 uses our own Open Targets rank, where STAT4 is 329 against a cut-off of 300.
- **Same score as ranks 1–61.** This check is partly circular. Submission 1 already holds the top-P genes, and only the integration-forced genes at ranks 95–100 (P 0.33–0.77) sit below its P cut-off of 0.81. So the check really asks whether any Szonja gene has external evidence that P missed.
  - Re-ranking the tail together with the 22 keeps 38 of 39 tail genes. Only CD274 enters, at rank 97, pushing out EPSTI1.
  - 35 of the 39 tail genes outscore every Szonja gene. CD274 outscores SKAP2, CPEB4, RNASET2 and EPSTI1, and 10 Szonja genes outscore EPSTI1 (P 0.33).
  - Using only submission 1's own exclusions (39 Szonja genes) gives the same result. The best gene that still misses out is STAT4 (P 0.62, against 0.67 for RNASET2).
  - CD274 is rejected anyway: PD-L1 is a brake on inflammation.
- **Biology shortlist** (replicated in both cohorts, a drug that blocks it, no failed axis):
  - **C5AR1 (downgraded to weak at 09:20).** Avacopan was approved for ANCA vasculitis. In June 2026, the EMA's CHMP recommended revoking its EU authorisation, because the ADVOCATE trial breached good clinical practice and its data could not be relied on ([EMA](https://www.ema.europa.eu/en/news/ema-recommends-revoking-marketing-authorisation-tavneos)). §11 cites the final EU revocation in August 2026 ([EMA referral](https://www.ema.europa.eu/en/medicines/human/referrals/tavneos)). The drug still exists, but the clinical case for blocking C5aR1 is now doubtful. Already in D.
  - **MMP12:** MMP-12 knockout mice, and mice given the oral inhibitor MMP408, get milder DSS colitis with a better-preserved tight-junction barrier ([Nighot 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8495490)). Aderamastat (FP-025) has completed phase 2a in asthma. TNBS data were not checked.
  - **Weak:** PLAUR, MEFV, STAT1.
  - **PLA2G7 was wrongly called a "yes" in the first version.** It encodes PAF acetylhydrolase, which inactivates PAF ([background](https://en.wikipedia.org/wiki/Lipoprotein-associated_phospholipase_A2)). PTAFR, the PAF receptor, is at rank 47, so blocking PLA2G7 may raise PAF in the gut. Darapladib failed in phase 3, with excess diarrhoea (12% vs 6%) and odour (13% vs 2%) in STABILITY ([pooled analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC5533343); check White 2014 NEJM before quoting). It has no CD GWAS support (Open Targets CD rank 1,569).
  - **Not sane:** brakes (CD274, PDCD1LG2, CR1, IL4I1), failed axes (IL21R, CXCL9), and the rest, which have no target rationale.
- **PDE4B** is the strongest Szonja gene on paper (P 0.75, in H2–H5). It is excluded because tetomilast failed in Crohn's. Apremilast's UC phase 2 was mixed: 30 mg gave 31.6% remission vs 12.1% on placebo (P = 0.01), and 40 mg was not significant ([Danese 2020](https://www.pharmacytimes.com/view/otezla-elicits-improvements-among-biologicnave-patients-with-ulcerative-colitis)). "Failed" is therefore not a clean refutation of the mechanism, but the exclusion follows our Crohn's rule and stays.
- **Probe:** D+1 (D with SKAP2 → MMP12 at rank 97) matches D everywhere except H2 (79 vs 80). SKAP2 is the lowest-P tail gene left after D's swaps (0.698, against 0.738 for FOXP1). The 08:55 version swapped FOXP1 instead; both genes are in H2, H7 and H8, so the hit counts are unchanged. The first version's D+2 (FOXP1 → MMP12 and SKAP2 → PLA2G7) scored 78 on H2 and has been deleted. Both are weakly dominated by D: they swap CD GWAS genes (SKAP2: L2G 0.48, Open Targets CD rank 228; FOXP1: 0.54, rank 182) for genes with no IBD GWAS (Open Targets CD rank above 1,500).
- **Recommendation (revised 09:20).** With avacopan's evidence in doubt, D's RNASET2 → C5AR1 swap no longer has a clear case. We agree with §11: keep ranks 1–99 of submission 1 and swap only EPSTI1 → CDH11 at rank 100. CPEB4 replicates in both macrophage cohorts, while RHBDF2 does so in Replication only. CDH11's both-cohort fibroblast support comes from the exploratory fits (released20 and strict10: Discovery log2FC 0.62, Replication 0.72, both P < 10⁻⁴); primary Discovery has no inflamed fibroblast fit. D remains the option that chases a complement bucket. D+1 (`submission2_candidates/D1_top100.csv`) adds only MMP12, at the cost of one H2 gene.
- **Decision (09:30).** The user chose the single swap. The file is [submission2/submission2_top100.csv](../submission2/submission2_top100.csv), built by `submission2/build_submission2.py`. It matches submission 1 on every proxy except H7 (26 → 25).

## 11. Review of the final-list candidates at commit `2e68bdb`

Submission 1 is the scored list (36 hidden hits, 5/7 functional categories, 7/25 for rationale). The commit recommends D. A replay of the two selection scripts reproduced D, D+1 and their comparison tables byte-for-byte. Matching an aggregate hit count under a proxy cannot identify which submitted genes scored. The identities of the two missing functional categories are unknown.

| Proposed change | Evidence bearing on the decision | Review |
|---|---|---|
| 98 · CPEB4 → RHBDF2 | CPEB4 passes the primary CD163-hi macrophage test in both cohorts. RHBDF2 passes in Replication only. Its antibody SR-878 is in a Phase 1b rheumatoid arthritis study. Rare congenital RHBDF2 deficiency predisposes to recurrent infections, including infectious colitis in one patient. Lifelong deficiency and pharmacological inhibition have different exposures. TNF and ADAM17 are already at ranks 3 and 86. [Trial](https://clinicaltrials.gov/study/NCT07433335) · [Human deficiency study](https://pubmed.ncbi.nlm.nih.gov/34937930/) · [CPEB4 intestinal inflammation study](https://pubmed.ncbi.nlm.nih.gov/35243213/) | Keep CPEB4. RHBDF2 has a testable mechanism, with limited evidence for extra functional coverage. |
| 99 · RNASET2 → C5AR1 | RNASET2 risk variants associate with complicated Crohn’s, and recombinant RNASET2 reduced inflammatory IFN-γ secretion in human cells. The atlas also shows lower RNASET2 in inflamed CD163-hi macrophages. C5AR1 rises in both cohorts and has mouse colitis evidence. Avacopan demonstrates that the receptor can be antagonised. The EU revoked its authorisation on 4 August 2026 after reassessing the efficacy evidence. [Human Crohn’s study](https://pubmed.ncbi.nlm.nih.gov/28400196/) · [Human cell study](https://pmc.ncbi.nlm.nih.gov/articles/PMC9709281/) · [C5a receptor study](https://pubmed.ncbi.nlm.nih.gov/22924972/) · [EMA decision](https://www.ema.europa.eu/en/medicines/human/referrals/tavneos) | Keep RNASET2. The evidence favours investigating restoration. C5AR1 remains an exploratory complement candidate. |
| 100 · EPSTI1 → CDH11 | CDH11 rises in fibroblasts in both cohorts in the two exploratory fits (`released20` and `strict10`). Independent work identified CDH11 in human Crohn’s strictures and found that knockout and antibody blockade reduced experimental intestinal fibrosis. EPSTI1 also has replicated expression, with the lowest evidence score in the submitted tail (0.334). [Crohn’s stricture study](https://pubmed.ncbi.nlm.nih.gov/37507073/) · [Independent intestinal fibrosis study](https://pubmed.ncbi.nlm.nih.gov/31504344/) | This is the swap I would make. It has a disease-specific rationale even if fibrosis earns no new category. |

With only EPSTI1 → CDH11, eight of the nine overlap proxies equal submission 1. H7 (consensus differential expression plus an Open Targets association of at least 0.05) falls from 26 to 25. The committed D+1 replaces FOXP1 at 96 with MMP12. The subsequent local revision replaces SKAP2 at 97 instead. Both lose one H2 gene relative to D and tie on the other eight proxies. Neither comparison estimates a leaderboard score.

**Tractability of the remaining candidates.** The [three additional target records](tractability_tail_review.tsv) complete coverage of D and D+1 when joined by gene to the [original scan](tractability_scan.tsv). We used the same release and criteria as §7, with the existing backfill expression coverage export for these genes. None met the healthy-epithelium flag. Germline constraint and expression inform follow-up on systemic exposure.

| Target | Modality and named reagent | Pharos | gnomAD v4.1.1 LOEUF | GTEx v8 peak |
|---|---|---|---:|---|
| C5AR1 | Small-molecule antagonist. Open Targets lists avacopan as a high-quality probe. The catalogue also carries an approval flag. The EU decision above qualifies its interpretation. | Tclin | 3.775 (only 2.42 expected pLoF variants) | Whole blood |
| CDH11 | Cell-surface antibody target. RG6125 reached a rheumatoid arthritis trial. Open Targets lists zero high-quality chemical probes. | Tbio | 0.268 (constrained) | Ovary |
| MMP12 | Small-molecule inhibitor BAY-7598. Open Targets records a ligand-bound structure and high-quality pocket. | Tchem | 1.424 | Terminal ileum |

**Model evidence.** Of the three additions in D, only CDH11 was in the Helical knockout panel. Across all 49 tested genes, zero passed both models’ null and identity checks in a cell type that met the disease-visibility threshold. Geneformer’s disease AUROCs exceeded PCA by 0.003–0.018, with both macrophage results below 0.60. These data support omitting knockout scores from the ranking. [Model summary](helical_isp/isp_summary.tsv) · [Tested genes](helical_isp/isp_manifest.tsv)

## 12. Forensic scFM audit: isolating Geneformer's non-DE control signal (`isp_forensic_audit.py`, post hoc)

A read-only audit of the cached Helical MCP and NEMO embeddings (0 credits; script `backfill/isp_forensic_audit.py`, tables in `backfill/isp_diagnostics/forensic_*.tsv`) tested whether the earlier "no signal in any scFM" reading was partly masked by scoring or model-specific artifacts:

- **Helical MCP (`forensic_helical_linear_probe.tsv`, `forensic_helical_geneformer_genes.tsv`).**
  - `score_isp.py` evaluated disease visibility by 1-class radial cosine distance to the healthy centroid (`0.58–0.598` in macrophages), and averaged KO shifts over all 100 control cells including unexpressed no-ops (`NO-OP ||ΔU|| = 0`). With a donor-grouped 5-fold CV linear probe on the same `geneformer.npy`, Helical Geneformer cleanly separates healthy from inflamed donors (`ITGA4+` cell/donor AUROC `0.769 / 0.762`; `CD163-hi` `0.794 / 0.802`; `Fibroblasts` `0.717 / 0.724`). Restricted to cells whose embeddings actually changed, `JAK1` lands in the top 5 healthy-ward KOs in both `CD163-hi` (Stage 05 DE `−0.5`) and `Fibroblasts` (`+0.1`), while loss-of-function `NFKB1` shifts inflamed-ward in all three cell types alongside `NFKBIA`, `SH2B3` and `LACC1`.
  - In `helical_scgpt.npy`, unexpressed no-ops have `||ΔU|| = 0` (deterministic), yet zeroing any expressed gene jumps `||ΔU|| = 0.12–0.15` (100× larger than NEMO scGPT's `0.0014`) and shifts all `ITGA4+` KOs inflamed-ward and all `Fibroblasts` KOs healthy-ward, indicating per-cell re-normalisation/re-binning rather than gene-specific biology.
- **NEMO coverage and direct Positive vs Negative controls (`forensic_nemo_coverage.tsv`, `forensic_nemo_pos_vs_neg.tsv`, `forensic_nemo_geneformer_vs_logcount.tsv`).**
  - The 4-model ensemble diluted Geneformer with three compromised models: `STATE SE` failed determinism (`||ΔU|| = 0.125` on no-ops), `TranscriptFormer`'s 2,047-gene window left `40–97%` of expressed control KO cells unchanged (`TYK2` `3.1%`, `IL17RA` `5.9%`, `SMAD7` `5.9%`, `LILRB2` `10.2%`), and NEMO `scGPT` had `100%` coverage but no specificity (gene-level Pos vs Neg AUROC `0.313`).
  - Testing the 6 cell-intrinsic positive controls (`JAK1`, `JAK2`, `TYK2`, `MAP3K8`, `TNF`, `TNFSF15`) directly against the 8 negative controls (`HIF1A`, `IL17RA`, `LILRB2`, `NCF2`, `OSMR`, `RIPK1`, `SMAD7`, `SQSTM1`), plain DE (`0.313`), plain `log2FC` (`0.479`) and a plain log-count L2 logistic probe (`0.438`) fail because negative controls are upregulated in inflamed macrophages. **NEMO Geneformer** rejects 8/8 negative controls and separates Pos vs Neg at **gene-level AUROC `0.854` ($p = 0.015$) raw/DE-residualized and `0.875` ($p = 0.010$) after residualizing out the plain log-count probe** (block-level `0.728` → `0.738` DE-res, $p = 0.003$; `chip-g`-only gene-level `0.875`, $p = 0.010$; Discovery→Replication block-level `0.646`, $p = 0.049$, gene-level `0.729`), including flat-DE `JAK1` (`mean_z_gf = −1.43`, `mean_z_logcount = +0.03`).
- **Implication for Submission 2 and the rationale.** This does **not** change `submission2/submission2_top100.csv`: $n = 6\text{ vs }8$ controls is small, and inside the IFN-γ macrophage module frozen Geneformer attention still promotes downstream ISG effectors (`GBP1`, `LAP3`, `IFITM3`) and negative-feedback brakes (`PDCD1LG2`, `CR1`) while pushing `TNF` and `MMP12` inflamed-ward. It upgrades the **rationale** (`Model use` and `Example target`): Geneformer provides replicated non-DE pathway validation for `JAK1` on both NEMO and the Helical platform, while justifying why unconstrained scFM scores remain gated out of list selection.

## 13. Post-hoc surgical 7-swap hedge (`surgical_focus_swap.py`, review candidate `E_surgical7`)

This tests whether the organisers' note (*Open Targets priors can miss real targets*) can be addressed without Leif's 55-gene rewrite (`backfill/leif_tier2_gf/candidate_lists_comparison.tsv`). [surgical_focus_swap.py](surgical_focus_swap.py) builds [submission2_candidates/E_surgical7_top100.csv](submission2_candidates/E_surgical7_top100.csv). It is post hoc and exploratory; `submission2/submission2_top100.csv` is unchanged.

Ranks 1–61 and the §11-defended tail genes (`INAVA`, `HNF4A`, `CARMIL2`, `CPEB4`, `RNASET2`) stay where they are. Seven tail genes are replaced. Each is outside the curated set (H3) and poorly characterised (Pharos `Tbio`), or barely expressed in the focus cells. Each incoming gene takes the outgoing gene's slot, so ranks 74–100 no longer follow submission 1's P order. Checks:

- No incoming gene is DepMap 24Q4 or Open Targets essential, or excluded in submission 1.
- No incoming gene carries the pre-registered healthy-epithelium bystander flag, but four outgoing genes do (CCL20, RASGRP1, OTUD3, CDKAL1). The flag uses the `safety.py` rule on [surgical_swap_coverage.tsv.gz](surgical_swap_coverage.tsv.gz), which `pipeline/build_expression_coverage.py` rebuilt from the 300k atlas. It matches `safety.tsv` for the genes they share.
- `EGLN1` (GB004 failed SHIFT-UC) and `IL6` (median focus CPM 0; `IL6R` already at rank 67) were considered and left out.

DE is Stage 05 inflamed vs healthy, as log2FC with family q, primary fit unless stated. Focus CPM is the donor median in the best focus label.

| Rank | Out → in | Focus CPM, out → in | Evidence for the incoming gene (Open Targets score) |
|---:|---|---:|---|
| 100 | EPSTI1 → **CDH11** | 786 → 379 | Atlas DE in exploratory fits: up in inflamed fibroblasts in both cohorts (released20 +0.62, q 0.005; +0.72, q 0.006). Crohn's stricture and murine fibrosis-blockade support (§11). Already the submission 2 swap (0.038). |
| 94 | CCL20 → **RIPK2** | 1 → 567 | Atlas DE in both cohorts: CD163-hi +0.58 (q 0.018) and +0.56 (q 0.002). OD-001 positive phase 2a in UC (UEG 2026); AC-101 phase 1b/2a in UC; BI 706321 with ustekinumab in Crohn's terminated by company decision, with no results (0.382). |
| 92 | RASGRP1 → **IL18** | 15 → 236 | Atlas DE in Replication only: CD163-hi +0.47 (q 0.012; Discovery +0.05). Aletekitug (GSK1070806): the CDAID phase 2 in Crohn's completed after downsizing, with no efficacy conclusion published; the PEGASUS phase 1b in UC started in October 2026 (0.145). |
| 87 | OTUD3 → **TNFSF14** | 11 → 36 | Clinical evidence only, no DE call: quisovalimab (CERC-002) in an open-label phase 1b in anti-TNF-refractory Crohn's lowered free LIGHT and reported endoscopic improvement (0.113). |
| 85 | GALC → **NLRP3** | 347 → 70 | Clinical evidence only, no DE call: usnoflast (ZYIL1) completed a phase 2 in UC; no results found. Mixed genetic direction: Crohn's risk alleles associate with lower NLRP3 expression and IL-1β production (Villani 2009) (0.144). |
| 84 | IRGM → **CARD8** | 0 → 270 | Atlas DE in Discovery only: ITGA4+ −0.26 (q 0.041; Replication −0.14, q 0.44). Rare-variant IBD gene; a restore target, not an inhibit target (0.513). |
| 74 | CDKAL1 → **CCR1** | 245 → 452 | Atlas DE in Discovery only: CD163-hi +0.45 (q 0.022; Replication +0.36, q 0.17). Antagonist probes BAY-3153 and BI 639667 (§7) (0.375). |

**Changes after review.** The first version (commit `0d5a48d`, `E_surgical8`) also swapped SKAP2 → STAT1 at rank 97. That swap was dropped because:

- it loses an H2 gene and gains no other proxy (both genes are in H7 and H8);
- IFNG is excluded as an IBD efficacy failure, and STAT1 is its main signal transducer; JAK1 (rank 12) already carries the JAK–STAT example;
- the Geneformer score cited for STAT1 (#5 of 119, z −7.53) is the interferon echo that §12 rules out for selection.

SKAP2 stays even though it has the bystander flag (tuft cells), because the flag is report-only. The first version also misnamed the IL-18 antibody (camoteskimab is a different antibody, CERC-007/MEDI2338) and had no committed bystander check for IL18, TNFSF14 and NLRP3. The rebuilt check reproduces the CPM values and flags that version reported.

**Proxy counts** (`swap_probe_E_surgical7.tsv`, against submission 1): H1 65→61 (−4), H2 82→79 (−3), H3/H3b 79→83 (+4), H4 66→71 (+5), H5 41→44 (+3), H6 28→31 (+3), H7 26→28 (+2), H8 26→29 (+3); 93/100 overlap.

- The H7 and H8 gains carry no weight, because the DE baseline scored 2 hits.
- The H3 gain is partly by construction: the incoming genes were chosen for the trial, rare-variant and animal evidence that defines H3.
- Scaled by submission 1's 36 observed hits against each prediction, the net change is about −1 to −2 hits if the hidden list is Open Targets-like and +2 to +3 if it is curated-like. That is roughly ±1–1.5 leaderboard points.
- A lower-risk core of four swaps (CDH11, CCR1, RIPK2, CARD8) gives H1 63, H2 82, H3 80, H4 68, H5 43, H6 29.

Open: the team's choice between submission 2, `E_surgical7` and the core four.
