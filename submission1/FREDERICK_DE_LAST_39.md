# Select the last 39 with Frederick’s donor-level DE

Use this runbook for Leif’s alternative top 100. The first 61 ranks come from Leif’s clinical and genetic-effector tiers at `2033d2c`. Frederick’s Stage 05 limma-voom analysis supplies all expression evidence for eligibility, DE scoring and pathway coverage. The [historical submission 1 workflow](README.md) uses a separate DE consensus and produces `submission1_top100.csv`.

## Run and use the outputs

From the repository root on `frederick`, with the pinned Leif commit present locally:

```bash
git cat-file -e '2033d2c871e54c73379efedf7f18898a4678cff1^{commit}'
uv run --no-project --with pandas python -I submission1/reselect_leif39.py
```

If the first command fails, run `git fetch origin leif`. In a shallow clone, deepen history until the commit is available. The selector uses committed tables, so a rerun requires neither the raw atlas nor an R fit.

| File | Use |
| --- | --- |
| [Candidate pool](leif39_candidate_pool.tsv) | Start here for further trimming. There are 383 eligible genes. Join on `ensembl_id` and keep the supporting cell labels. |
| [39 picks](leif39_reselected.tsv) | Reproducible baseline from Open Targets, Frederick’s DE and pathway coverage. `route` records how each gene was chosen. |
| [Programme coverage](leif39_programme_coverage.tsv) | Compare which programmes the original and revised tails cover. |
| [Alternative top 100](alt_leif_top100_reselected39.csv) | Leif’s fixed ranks 1–61 followed by the revised ranks 62–100. The script checks rank preservation and symbol uniqueness. |

In `label_cohorts`, `cd163_hi=Replication` means that Replication clears FDR and the Discovery effect has the same sign in CD163-hi macrophages. `=both` means both cohorts clear FDR in that cell type. Multiple labels are separated by semicolons. `de_direction` is the inflamed-versus-healthy RNA effect. Use the actual cell label for any follow-on perturbation analysis and record the proposed intervention direction separately. Report one-cohort hits as exploratory and reserve replicated DE for the both-cohort calls.

## Eligibility and ranking

1. **Use Frederick’s same-cell-type cohort agreement.** Read `q_family_Discovery`, `q_family_Replication` and the signed log2 fold changes from the [Stage 05 gene–label export](../results/de_pool/gene_label_evidence.tsv.gz). For inflamed CD versus healthy, require strictly **FDR < 0.05 in either cohort** and two estimated, nonzero effects of the same sign in the same label. The primary labels are CD163-hi, CD163-lo and ITGA4+ macrophages. A single label qualifies. Drop genes with opposite directions among qualifying labels. Use this rule directly. The historical `discovery_supported` flag, A/B consensus and PyDESeq2 cell-type counts serve other workflows.
2. **Handle fibroblasts as exploratory.** Require concordance in both `released20` and `strict10`, with the same direction and at least one common cohort clearing FDR across both specifications. Primary Discovery has seven eligible inflamed fibroblast donors against the floor of eight. The same-cohort check keeps evidence comparable across the two exploratory fits.
3. **Apply the target filters.** Require positive Open Targets Crohn’s association and existing focus-cell expression support. Keep Leif’s clinical and effector tiers outside the candidate pool. Reuse the curated target exclusions in `gene_scores.tsv.gz` and the selector’s named review drops. These cover noncoding and structural genes, failed IBD mechanisms, supportive drug targets, housekeeping and reference genes, selected stress genes and core-essential genes without clinical evidence. The selector also removes generic hubs and specified interferon-effector families to reduce picks driven by broad response programmes. Join the target metadata with the DE table by Ensembl ID.
4. **Prioritize 25 genes by pathway coverage.** Set gene quality to 60% Open Targets score divided by the eligible-pool maximum and 40% DE strength. DE strength is 1.0 if any qualifying label clears FDR in both cohorts, or 0.6 for same-sign evidence with FDR in one. A candidate can earn credit from up to its three highest-weight programmes. Halve a programme’s contribution for each pick that already covers it. This keeps the existing coverage approach while giving higher DE weight to two significant cohorts.
5. **Fill 14 slots by Open Targets score.** Choose the highest remaining evidence scores among genes that passed the same DE screen. The current baseline contains 24 picks with both-cohort FDR in at least one label and nine with significance solely in Replication across their qualifying labels.

## Corrections and thresholds upstream

| Step | Applied rule and reason |
| --- | --- |
| Input and unit of analysis | Verify the released and strict H5AD hashes, integer UMI counts, cell IDs, donor IDs and released labels. Sum unnormalized counts by Ensembl gene, donor and cell label. Each donor contributes one biopsy and one condition. Separate labels control for composition shifts and using donor profiles avoids treating cells as independent patients. |
| Focus-cell QC | Keep cells with at least 200 detected genes, mitochondrial fraction at most 20%, haemoglobin fraction at most 5% and no secondary Scrublet doublet call. Scrublet runs per donor with expected rate 0.06 and auto thresholds, with a configured 0.25 fallback. The strict focus H5AD retains genes detected in at least three cells. These gates address low complexity, mitochondrial and erythroid signal, and doublets while retaining low-complexity myeloid populations. The atlas-wide 500-UMI cell gate applies to a separate QC mask. |
| Donor and batch correction | Require at least 20 cells and 10,000 summed UMIs per donor–label profile and at least eight donors per condition in each cohort. Fit Discovery and Replication separately within `chip-g`, adjusting for sex and binned age in decades. Chemistry restriction addresses imbalance between cases and controls while limiting the number of batch parameters. The Stage 02 read-triage metrics included UMI proxies and placeholders. Stage 05 bases eligibility on measured count and donor–label coverage. |
| DE and multiple testing | Use edgeR `filterByExpr` by condition, TMM normalization, limma-voom precision weights and robust empirical Bayes. Keep signed log2 fold changes and 95% moderated intervals. Use Benjamini–Hochberg `q_family` across all tested gene–label pairs within each cohort and contrast. The fit also exports per-label FDR. The last-39 screen uses the inflamed-versus-healthy family. |
| Robustness and sparse labels | Inspect fixed-weight donor deletion, 10/30-cell floors, released and pre-secondary-doublet masks, removal of cells expressing at least two markers from an off-lineage panel, all-donor and known-chemistry fits, and the shared GEM-lot and separate shared chip-lot fits. These check individual leverage, QC sensitivity and residual batch effects. The three sparse myeloid labels lack paired primary coverage. The 333 strict macrophage pairs kept their sign after omitting each donor in turn. Apply that result to the strict pairs. The broader candidate pool includes exploratory calls, and batch checks can be unknown when overlap is insufficient. |

See the [full DE audit and replay commands](../results/DE_REVIEW.md) and [scenario definitions](../results/stage_05_donor_de/scenarios.tsv).

## Pathway evidence and provenance

The [Frederick-only enrichment snapshot](frederick_ora_terms.csv) contains 369 significant hypergeometric over-representation analysis rows from the archived Stage 05 run. It comes from the Frederick columns `padj_B` and `genes_B` of `269edb5:go_comparison/term_comparison.csv`, selecting every row with `padj_B < 0.05`, including Frederick-only hits. The original comparison retained the union of significant rows, so this extraction needs only Frederick’s FDR and overlapping genes. The runtime reads the local snapshot.

That archived enrichment uses the three primary macrophage labels and separate up and down lists. Strict input requires FDR < 0.05 in both cohorts and concordant direction. Relaxed input uses Discovery FDR < 0.05 and a matching Replication sign. This historical threshold applies to the pathway snapshot. Eligibility for the 39 uses the either-cohort threshold above.

The archived run removes Ig, ribosomal, mitochondrial, selected ambient and immediate-early genes from the queries and background. It tests gene sets with 10–500 tested-background members and applies BH within each query list and library, counting eligible zero-overlap terms as tests. Libraries are GO BP/MF/CC, Reactome, KEGG and Hallmark. The selector removes generic disease, developmental and cell-cycle terms and strips selected machinery genes before programme clustering. It requires at least three remaining driver genes per term, merges terms at Jaccard overlap ≥0.40 against the programme seed, and weights each programme by the seed term’s strongest `−log10(FDR)`, capped at 10.

Pathway coverage measures reuse and diversity of the same RNA evidence. Treat the resulting 39 as the DE and external-evidence baseline for any subsequent foundation-model or ligand–receptor scoring.
