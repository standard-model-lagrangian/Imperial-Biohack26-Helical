# Tiling tree: target discovery approaches, what we covered, and the gaps

Written 2026-11-29 at about 03:00, read-only. It maps every way of finding or prioritising a Crohn's target in this challenge and marks each branch done, failed or not done. The goal is to spot gaps that could earn rationale and "brownie" points with the organisers (Helical) in the time left.

## Scope and success criteria

- **One candidate** is one evidence route that adds genes or reorders the top 100, or adds a defensible claim to the half-page rationale.
- **Success:** more points at the lowest cost.
  - The rationale is the biggest lever. It scored 7/25: model use 0, example target 0 (even with TL1A), ranking logic 1.
  - The functional measure is next (5/7).
  - Overlap hits come last; the tail barely moves them.
- **Constraints:** a few hours left; laptop and NEMO only; no new training. The atlas has no disease-behaviour or treatment-response metadata (`obs` holds condition, `ti_ses_inflamed`, cohort, lots, sex and age only).

## Tree (each root-to-leaf path is one approach)

```text
Where does the evidence for a gene come from?
├─ A. Outside this dataset (prior knowledge)
│   ├─ A1 Human genetics (GWAS L2G, rare/monogenic)            DONE  submission 1 tiers 3/effector genes
│   ├─ A2 Clinical precedent (approved / late-stage / failed)   DONE  tiers 1–2; failures excluded
│   ├─ A3 Integrated score (Open Targets overall)               DONE  noisy-OR blend
│   └─ A4 Repurposing: approved drug for another disease hits a gene that our atlas supports
│                                                                PARTIAL  in tractability_scan.tsv, not framed or used
└─ B. From this dataset (IBDverse)
    ├─ B1 Does the gene's own level change?
    │   ├─ B1a inflamed CD vs healthy, donor-level, 2 cohorts   DONE  333 replicated pairs; matches the paper
    │   ├─ B1b inflamed vs uninflamed WITHIN CD                  NOT USED  fitted in Stage 05 primary.tsv.gz, never ranked
    │   └─ B1c uninflamed CD vs healthy (baseline/predisposition) NOT USED  also fitted, never ranked
    ├─ B2 Does a cell population change in size?
    │   └─ abundance of focus labels by condition per donor     NOT DONE  (focus cells kept in full, so valid)
    ├─ B3 Does a programme change? (sets of genes)
    │   ├─ B3a GO/Reactome enrichment                            DONE  Szonja + Frederick, ρ 0.88–0.94
    │   └─ B3b perturbation footprints (PROGENy/CollecTRI/CytoSig) FAILED gate (IL-10 ≈ IL-6)
    ├─ B4 Do cells talk to each other differently? (ligand–receptor)
    │   └─ LIANA / known axes (OSM→OSMR, TNF→TNFR1, IL1B→IL1R1)  NOT DONE  (judged not to rank; possible story)
    ├─ B5 Does a model predict the effect of perturbing the gene?
    │   ├─ B5a frozen scFM in-silico KO (4 models, own installs)  FAILED  no signal beyond DE
    │   ├─ B5b Helical platform ISP (Geneformer + scGPT, final list)  DONE 07:55  no signal; see helical_isp/README.md
    │   └─ B5c fine-tuned classifier + gene attribution          NOT DONE  (no time; low expected value)
    ├─ B6 Are genetic risk genes concentrated in a cell type? (genetics × atlas)
    │   └─ GWAS-gene specificity per label (scDRS-like)           NOT DONE
    └─ B7 Does the target vary between patients? (stratification)
        └─ per-donor programme score in inflamed CD (for example JAK–STAT/IFN high vs low)  NOT DONE

Filters applied after discovery (each gene passes or fails)
├─ F1 Tractability (Pharos, OT modalities, probes)               DONE  tractability_scan.tsv
├─ F2 Safety (essential, LOEUF, epithelial bystander, GTEx)      DONE
├─ F3 Direction of intervention (block vs restore; LoF genes)    PARTIAL  manual review, footprint map
└─ F4 Functional coverage (programme or bucket balance)          PARTIAL  set D adds complement and fibroblast
```

The first split (outside vs inside the dataset) puts every approach on one side. The validation layer (cohort split, pre-registration, controls, paper concordance, leaderboard probe) is shared by every branch, so it sits in the axis table rather than in the tree.

## Axis table (crossed with the B branches)

| Axis | Values | Applies when |
|---|---|---|
| Contrast | inflamed vs healthy / inflamed vs uninflamed / uninflamed vs healthy | B1, B2, B4, B7 |
| Unit | donor (pseudobulk) / cell | all B. Cell-level is ruled out: it inflates n and the paper uses donors. |
| Validation | 2-cohort replication / single cohort / none | all B |
| Cell scope | macrophage only / fibroblast / both (crosstalk) | B1–B7 |
| Output use | reorder or add genes / rationale claim only | all |

**Constraint log:**
- Fibroblasts × inflamed vs healthy × 2-cohort is **infeasible**: Discovery has no eligible inflamed fibroblast fit. Fibroblast claims are Replication-only.
- B3b and B5a × "reorder genes" are **ruled out by our own controls**. They stay usable as rationale claims (honest negative results).
- B5b × "reorder genes" is **unknown**. It would most likely behave like B5a, so plan it as a rationale claim.
- B2 needs the focus labels, whose cells were kept in full. Non-focus labels are capped and donor-balanced, so their proportions are **not valid**.

## Gaps worth doing, ranked by points per minute

| # | Gap | Upside | Main failure mode | Cheapest test (pass/fail) | Time |
|---|---|---|---|---|---|
| 1 | **Rationale rebuilt around an example target with the full evidence chain from our own pipeline.** Last time TL1A scored 0 on example target, probably because its atlas support was weak and the chain did not run through our analysis. | Biggest. The example target and ranking logic were near 0. | The judges want something we cannot see | Pick the gene with the most complete chain: genetics + replicated 2-cohort DE + programme + model readout + tractability. Pass if every link has a number. Candidates: JAK1 (via STAT1/JAK–STAT), CD40, FCGR2A. | 30 min |
| 2 | **B5b: use the Helical platform once** (embedding or ISP on the final list via the Helical MCP). It is the organisers' own tool, and we have never touched it. | Model-use points and organiser goodwill, whatever the result | AgentCore approval or credits block it; the job is slow | `whoami` + `listModels`. Pass if a job can be triggered within 10 min; otherwise state in the rationale that we ran the same models ourselves on NEMO. | 10 min to test |
| 3 | **B1b: within-patient inflammation** (inflamed vs uninflamed CD) for the final 100. The data already exists. | A sharper atlas claim ("tracks active inflammation within the same disease, both cohorts"); can reorder the tail | Few genes significant (uninflamed CD is already shifted) | Count final-list genes with the same sign in both cohorts. Pass if ≥ 10 replicate. | 10 min |
| 4 | **B2: composition shift** of focus macrophage and monocyte labels per donor. | A one-line story: inflammatory monocyte-derived macrophages expand, linking to trafficking drugs already on the list (α4β7/vedolizumab, CCR1, CCL2) | Small shifts, or donor-level noise | Wilcoxon on per-donor label fractions within the myeloid focus cells, both cohorts. Pass if the same direction and p < 0.05 in both. | 15 min |
| 5 | **B6: genetics × cell type.** Are CD GWAS genes more specific to the focus labels than matched random genes? | An organiser-friendly "genetics points to these cells" claim | Needs per-label means for all genes from the 2 GB atlas | Mean specificity of the 900 GWAS genes against 1,000 expression-matched sets. Pass if the empirical p < 0.05 for at least one focus label. | 30 min |
| 6 | **A4: repurposing framing** (Tclin genes approved for non-IBD diseases, from the tractability scan: C5AR1/avacopan, CCR1, RHBDF2's antibody …) | Cheap rationale colour | None | Filter `tractability_scan.tsv` for Tclin genes not IBD-approved | 5 min |

**Not worth it now:** B4 LIANA as a ranker (DE again, Replication-only for fibroblasts); B5c fine-tuning; B7 stratification (a nice idea, but it adds a claim no one asked for in half a page).

## Recommendation

Do #1 now; it doesn't depend on anything else. Test #2 in parallel, because a single successful Helical call changes the model-use paragraph. Add #3 and #4 only if each passes its test, as one sentence each in the rationale. Leave the gene list as submission 1 or set D. None of these gaps justifies new swaps unless #3 shows a tail gene with no within-CD support.
