# Plan: evidence-tiered target ranking with a foundation-model layer (draft v2)

Status: draft, revised after a critical review (2026-11-28). Not yet started. Challenge rules: [CLAUDE.md](CLAUDE.md). Data: [DATA.md](DATA.md).

## Approach in one line

Rank genes by **layered evidence**: prior evidence (genetics, clinical) + what our atlas shows in fibroblasts and macrophages (replicated pseudobulk DE, specificity, abundance) + a **foundation-model perturbation layer** that must beat an expression-matched null. Filter unsuitable genes, put the most confident targets first, and check the choices offline before spending either submission.

## Review: flaws in v1 and the fixes

| # | Flaw in v1 | Why it matters | Fix in v2 |
|---|---|---|---|
| 1 | The model perturbation screen was the centrepiece | Benchmarks show foundation-model perturbation does not yet beat simple baselines (see Research). Hit recovery (50 pts) rewards known-target recall, which perturbation alone will not deliver | The model is one weighted layer; ranking is tiered on prior + data evidence (step 7) |
| 2 | No way to compare variants before submitting | Only 2 submissions; v1 would submit blind | Offline evaluation harness against held-out known targets (step 8) |
| 3 | Perturbation scored against "the Healthy centroid" | Pooled centroids mix cell types; any edit moves embeddings a little; edits can push cells off their identity | Score within cell type, report margin over an **expression-matched null**, run an identity check (Helical's own workflow, step 4) |
| 4 | "Delete or overexpress" was vague; knockdown not ruled out | Geneformer reads gene *rank*: partial knockdown may not change its input. Deleting an unexpressed gene does nothing | Knock out genes up in disease; overexpress genes down in disease; only perturb genes detected in enough target cells |
| 5 | Cell-autonomous edits cannot see paracrine effects | Many real IBD targets are secreted ligands or receptors (`TNF`, `IL23A`, `OSM`, `TNFSF15`). Deleting a ligand in the producing cell measures only autocrine effects | Score ligands through the receiver: ligand-receptor analysis (NicheNet or LIANA+) plus perturbing the **receptor** in the receiving cell type |
| 6 | Defaulted to `gf-12L-40M-i2048` | 2048-token input truncates lower-ranked genes, so many candidates never enter the model | Default to `gf-12L-104M-i4096` (V2, 4096 tokens); still about 1 credit for the focus cells |
| 7 | Zero-shot embeddings assumed to separate disease from health | If the space does not separate `CD_inflamed` from `Healthy` within a cell type, every shift score is noise | Go/no-go check after embedding. If separation is weak, fine-tune on `condition` with **donor-held-out** validation (Geneformer's original disease work used fine-tuned models; knowledge, not verified here) |
| 8 | DE planned as "per focus cell type", pooled | Inflammatory monocytes and `ITGA4+` macrophages expand in CD, so pooled DE mostly reports composition | DE within each fine label; differential abundance as a separate signal (valid only for focus types, which were kept in full) |
| 9 | Rare inflamed subsets compared against healthy | `CXCL9/10+` macrophages and `SOD2+` monocytes are scarce in healthy biopsies; the paper could not replicate their DE | Minimum donors and cells per pseudobulk; fall back to lineage-level reference centroids for those subsets |
| 10 | Filters were generic | "Avoiding certain genes" is explicitly judged | Concrete exclusion list (step 6), recorded with reasons for the rationale |
| 11 | No explicit coverage check | Functional score (25) rewards breadth of IBD biology | Pathway coverage check before submitting (step 9) |
| 12 | No timeline or fallback | 24 hours; platform runs need approval and may queue | Time-boxed MVP first; the model layer is added on top and can be dropped |
| 13 | Gene identifiers | Data uses Ensembl 93 symbols; 24 have a `-1` suffix; Open Targets uses current Ensembl | Map by Ensembl ID where possible; strip suffixes and de-duplicate before writing the CSV |

## What the hidden list probably looks like (inference)

The brief says the hidden list draws on "genetic, clinical and experimental evidence". Open Targets' association scores are split into exactly these kinds of datatypes (`genetic_association`, `clinical`, `animal_model`, `literature`). A live query (2026-11-28) returned 8,732 targets for IBD (`MONDO_0005265`) and 6,355 for Crohn's (`MONDO_0005011`). The top IBD targets are `NOD2`, `IL10RA`, `IL10RB`, `ADAM17`, `IL10`, `IL12B`, `JAK2`, `ITGA4`, `TYK2`, `IL23R`, `JAK3`, `EGFR`, `INAVA`, `TNF`, `IL23A`, `PTGS2`, `PPARG`, `ITGB7`, `NR3C1`, `BACH2`, `IRF5`, `JAK1`, `TNFSF15`, `S1PR1`, `CD40`, `SMAD3`, `ATG16L1` and others.

Implications:
- Many top targets are produced or expressed by macrophages (`TNF`, `IL12B`, `IL23A`, `IL10RA`/`IL10RB`, `JAK2`, `TYK2`, `NOD2`, `TNFSF15`, `CD40`, `IRF5`). The focus cell types make sense, and our data can support these targets.
- Some are T-cell or epithelial genes (`IL23R`, `ITGB7`, `BACH2`, `INAVA`) that the focus-cell data cannot rank. They only enter through prior evidence.
- Whether using Open Targets as an input is acceptable is the **most important open question**. Ask a Helical scientist first.

## Models

| Model | Role | Approx. cost |
|---|---|---|
| Geneformer `gf-12L-104M-i4096` (default) | Main perturbation model | ~1 credit for 69k focus cells; see step 4 for the screen |
| Geneformer `gf-12L-40M-i2048` | Cheaper fallback | ~0.5 credits for 69k cells |
| scGPT (`scgpt`) | Second model; a gene needs support from at least two models | ~0.55 credits for 69k cells |
| TranscriptFormer (`tf_sapiens`) | Optional third opinion on a small subsample | ~13 credits for 69k cells, so subsample only |

Budget: 33 Helical credits at last check. Each run also has a fixed per-job charge. Every run needs the user's explicit yes against the platform's quote.

Dropped: `perturbgen` (LPS-only vocabulary), `nicheformer` (spatial), `bulkformer-*` (bulk), `mouse-geneformer*` (mouse), `c2s_2b` (costly).

## Pipeline (time-boxed; H0 = start of work)

**MVP: first submission candidate by about H10.**

1. **Data prep (H0 to H2).** Load the h5ad backed; subset the 7 focus labels; keep raw counts and Ensembl IDs. Check batch lots against `condition` for confounding.
2. **Replicated DE baseline (H1 to H4).**
   - Pseudobulk per donor × fine label, for labels with enough cells per donor (for example at least 10 cells and at least 5 donors per group).
   - DESeq2 or edgeR (via pydeseq2 or `decoupler`) with `sex`, `age_binned_10` and batch covariates. Contrasts: `CD_inflamed` vs `Healthy`, and `CD_uninflamed` vs `Healthy`.
   - Run separately on Discovery and Replication; keep genes with the same direction in both.
   - Also compute differential abundance of focus labels per donor, and cell-type specificity (CELLEX-style).
   - The plain DE ranking is our **local copy of the leaderboard baseline**.
3. **Prior evidence (H2 to H4, in parallel).** Open Targets GraphQL (paginate `index`/`size`) for IBD and Crohn's: overall score plus `genetic_association`, `clinical` and `animal_model` datatype scores, and tractability. Add the IBDverse 45 effector genes (paper Fig. 4).
4. **Foundation-model perturbation (H4 to H14; optional for the MVP).** Full technical spec, including the flaw corrections, metacells, drug-like and ligand-block edits, and the local GPU path: [PIPELINE.md](PIPELINE.md). Summary of the original design, which PIPELINE.md supersedes in detail:
   - Candidates: about 100 to 200 genes from the union of replicated DE genes, prior-evidence genes and receptors from step 5, **detected in enough target cells** (report detection rate per gene).
   - Edit: knockout (set to 0) for genes up in CD; overexpression (raise to the 99th percentile) for genes down in CD. State the choice in the rationale.
   - One combined `.h5ad` with an `obs['perturbation']` column: `reference` (healthy cells), `control` (inflamed cells), one block per gene, and 3 to 5 `null_<gene>` blocks with random genes **matched on detection rate**. A few hundred control cells per cell type, donor-balanced.
   - Size: about 2,000 control cells × (1 + 150 genes + 5 nulls) is roughly 300k cells. That is about 4.5 credits on `gf-12L-104M-i4096` and 2.5 on scGPT. Expect a large upload; keep `.var` unchanged as the workflow requires.
   - Go/no-go first: embed the unperturbed focus cells and check that `CD_inflamed` and `Healthy` separate within cell types. If not, fine-tune on `condition` with donor-held-out validation, then embed with the fine-tuned model.
   - Score within cell type: `shift = (d(control, H) − d(perturbed, H)) / d(control, H)` with cosine distance and `H` the reference centroid for that type. Report the margin over the null genes. Fail genes whose perturbed cells stop looking like their own cell type.
   - A gene counts as model-supported if it beats the null in at least two models.
5. **Signalling (H6 to H10).** LIANA+ or NicheNet between fibroblasts and macrophages/monocytes, comparing `CD_inflamed` and `Healthy`. This gives ligand and receptor targets that cell-autonomous perturbation cannot score (for example `OSM`→`OSMR`, `TNFSF15`→`TNFRSF25`).
6. **Filters (H8).** Remove, and record why:
   - mitochondrial (`MT-`), ribosomal (`RPL`/`RPS`), haemoglobin (`HB*`) genes
   - immunoglobulin genes (`IGH`/`IGK`/`IGL`, likely ambient from plasma cells)
   - dissociation and stress genes (`FOS`, `FOSB`, `JUN`, `JUNB`, `EGR1`, `HSPA1A`/`HSPA1B`, `DUSP1`, `ZFP36`, `IER2` and similar; O'Flanagan et al. 2019 core set)
   - sex-linked genes confounded with donor sex (`XIST`, `RPS4Y1`, `DDX3Y` and similar)
   - housekeeping genes, unannotated lncRNAs and antisense transcripts
   - genes with no tractable modality or with safety flags (Open Targets tractability; Amass GeneCore)
   - Keep a separate note on population markers (`S100A8`/`S100A9`, `CXCL9`/`CXCL10`). DE ranks them high because those populations expand; they are poor targets themselves.
7. **Rank (H10).** Tiers, ordered within each tier by a combined z-score:
   - **Tier A:** prior evidence (genetic or clinical) and support in our data (expressed in focus cells plus replicated DE, specificity or signalling) or the model.
   - **Tier B:** prior evidence and expressed in focus cells, without data or model support.
   - **Tier C:** novel candidates with strong data and model support and a tractable modality. This is the "new targets" story pharma wants; place below the confident hits.
8. **Offline evaluation (H10 to H11).** Hold out Open Targets targets with `clinical` evidence (drug targets). Score rankings built **without** the clinical datatype on recall@100 and average precision. Compare four variants: DE baseline, data only, data plus model, and full. This shows whether we beat DE and whether the model layer adds anything, before using a submission. Because the hold-out is drawn from the same database, treat it as a sanity check, not a true score.
9. **Coverage check (H11).** Run pathway enrichment on the top 100. Check that it covers the main IBD programmes: TNF and IL-12/IL-23 cytokines, JAK-STAT, IL-6/OSM, IL-10, TL1A, integrin trafficking, innate sensing and autophagy (`NOD2`, `ATG16L1`), fibroblast activation and fibrosis (TGF-β, `IL13RA2`). Fill gaps from lower in the ranking where the evidence allows.
10. **Submission 1 (about H12).** MVP ranking plus a draft rationale.
11. **Submission 2 (before Sunday 12:00).** Add the model layer if it passed the null and helped offline; otherwise improve the data and prior layers. Submit with time to spare.

## Rationale material to collect along the way

- Data use: replicated pseudobulk DE, abundance, specificity, signalling.
- Model use: perturbation design, null margin, agreement across models, the identity check.
- Ranking logic: the tiers, and the offline evaluation numbers against the DE baseline.
- Genes avoided: the exclusion categories and counts.
- Worked example, candidate **`TNFSF15` (TL1A)**:
  - It is a Crohn's GWAS gene, produced by antigen-presenting myeloid cells.
  - Its receptor DR3 (`TNFRSF25`) on intestinal fibroblasts drives fibrosis directly; fibroblast-specific DR3 loss reduced fibrosis in mice (Jacob et al. 2020).
  - Three anti-TL1A antibodies are in phase 3 for IBD (2026 review).
  - It links both focus cell types. Alternative: `OSM`→`OSMR`. Confirm with our own data before choosing.

## Evidence sources

**Genetics and clinical**
- Open Targets GraphQL: `https://api.platform.opentargets.org/api/v4/graphql`, tested live. Paginate; datatype scores are available per target.
- IBDverse paper (doi:10.1038/s41588-026-02634-7): 45 effector genes; `ITGA4+` macrophages with JAK-STAT signalling (`JAK2`, `STAT1`); `OSM` from `SOD2+`/`S100A8/9+` monocytes and `CXCL9/10+` macrophages, with `OSMR` in fibroblasts; `NOD2`, `PTAFR`, `LRRK2` in CD-heritability-enriched myeloid cells; fewer than 50% of DE genes replicated.
- Firecrawl's library also wraps Open Targets, GWAS Catalog, ClinVar, gnomAD and ChEMBL, but reads are billed. Prefer direct APIs.
- AlphaGenome: optional variant-effect side track; non-commercial API. Low priority.

**Known targets to sanity-check against (do not hard-code):** `TNF`, `IL12B`, `IL23A`, `ITGA4`, `ITGB7`, `JAK1`/`JAK2`/`TYK2`, `S1PR1`, `TNFSF15`, `OSM`/`OSMR` (West et al. 2017), `IL13RA2` (Verstockt et al. 2019), the anti-TNF-resistance cellular module (Martin et al. 2019), and `FAP+` fibroblast–myeloid crosstalk with `CCL2`.

**Model caveats:**
- Deep-learning perturbation prediction does not yet beat linear baselines: Ahlmann-Eltze et al. 2025; Csendes et al. 2025; VCBench 2026, which covers Geneformer, scGPT and TranscriptFormer.
- scFME recommends zero and random-perturbation baselines.
- Geneformer target-discovery protocol: Nature Protocols 2026, doi:10.1038/s41596-026-01364-8. The full text was not retrievable via the paper index.

**Single-cell tools:** LIANA+, NicheNet, CellChat (signalling); `decoupler` (pseudobulk, transcription-factor activity); CELLEX (specificity); scDRS (GWAS per cell; optional).

## Open questions (ask Helical scientists first)

1. May we use Open Targets or other curated target databases as score inputs, or is that leaking the answer? This decides how much weight the prior-evidence tiers can carry.
2. What does "avoiding certain genes" in the rationale criteria refer to?
3. Is the native Geneformer perturber available on their side, and is there a recommended model for IBD?
4. Local GPU: available? If not, everything model-related goes through the MCP.
