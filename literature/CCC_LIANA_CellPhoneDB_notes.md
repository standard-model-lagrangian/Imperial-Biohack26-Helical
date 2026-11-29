# Cell–cell communication (LIANA+ / CellPhoneDB) for IBD target ranking — literature notes

Written 2026-11-28 from a web and literature search. These notes are about how CCC fits the Helical brief: rank the top 100 targets, using fibroblasts and macrophages as the focus. The scoring is hit recovery 50, IBD biology coverage 25 and rationale 25. The submission also has to beat a DE baseline.

## Bottom line

- Use CCC as an evidence layer for **re-ranking and filtering**, not as a target generator on its own. Ligand–receptor (LR) pairs are enriched for druggable classes: secreted ligands and membrane receptors, which antibodies can reach. Many approved and late-stage IBD drugs block LR axes, including TNF, IL12B/IL23A, ITGA4/ITGB7–MAdCAM1, TL1A (TNFSF15)–DR3 (TNFRSF25), OSM–OSMR and IL6. So an LR-membership/druggability bonus should lift true hits above the DE baseline.
- **Run LIANA+, not raw CellPhoneDB.** LIANA+ wraps CellPhoneDB's statistic along with CellChat, NATMI, Connectome, logFC, SingleCellSignalR and geometric mean. It aggregates them with a consensus rank (RRA) over a consensus resource built on OmniPath, which includes the CellPhoneDB database. The Dimitrov 2022 benchmark found that both the resource and the method strongly change predictions, so a consensus is the defensible choice.
- **Use the donor-level DE we already have.** `li.multi.df_to_lr` joins pseudobulk DE stats onto LR pairs: ligand DE in the sender plus receptor DE in the receiver. That fits our Stage 05 limma-voom results (donor as unit, Discovery and Replication fit separately) much better than the default pooled-cell permutation, which treats cells as replicates. MultiNicheNet (R, muscat/edgeR pseudobulk) is the same idea, plus NicheNet ligand-activity scoring.
- Foundation models (Geneformer and similar via Helical) are weak on their own as perturbation predictors. Several 2024–25 benchmarks find they do not beat additive or mean baselines. They are useful as a model-use component judged in the rationale, and as one of several rank signals. CCC and FM are complementary: CCC answers "which secreted or receptor nodes connect the disease cell states", and FM in-silico perturbation answers "does knocking this gene shift inflamed cells toward healthy".

## Tools at a glance

| Tool | What it adds | Fit for us |
|---|---|---|
| **LIANA+** (Dimitrov et al., Nat Cell Biol 2024) | Eight methods plus consensus rank. Multi-sample via Tensor-cell2cell and MOFA-style factorisation. DE-to-LR join. Spatial and multi-omics support. Python, scanpy-native. | **Primary.** Already in our Python/scanpy stack. |
| **CellPhoneDB v5** (Troulé et al., arXiv 2311.04567) | Curated, heteromer-aware database (multi-subunit receptors such as integrins and IL-receptor complexes). Method 3 is DEG-based: an interaction is flagged when one partner is DE and the other is expressed in more than k% of cells. CellSign uses receptor→TF activity (211 pairs). | Use its **database** (inside the LIANA consensus) and optionally method 3 with our donor DE genes. The permutation p-values are cell-level, so treat them as exploratory. |
| **NicheNet / MultiNicheNet** (Browaeys et al., Nat Methods 2020; bioRxiv 2023) | Ligand activity: does the ligand's downstream target signature explain the receiver's DE genes? Sample-level pseudobulk across conditions. Needs at least 4 samples per group, which we exceed. | Good for **prioritising ligands by downstream effect**, e.g. which macrophage ligands explain the inflamed-fibroblast program. R only. |
| **Tensor-cell2cell** (via LIANA) | Decomposes donor × LR × sender × receiver into factors and finds communication programs that track condition. | Nice for the rationale and figures. Optional within the time budget. |

## How CCC compares to the other signals

| Signal | Strength for this scoring | Weakness |
|---|---|---|
| Donor-level DE (done, Stage 05) | The baseline we must beat. Strong for disease-cell specificity, and Dann et al. 2024 report that this predicts clinical progression. | Ranks expressed markers and inflammation byproducts (e.g. S100A8/9, MT genes, Ig contamination) that are not intervention points. |
| **CCC / LR** | Selects druggable, causal-ish nodes. Covers the IBD biology of macrophage→fibroblast signalling (OSM–OSMR, IL1B–IL1R1, TNF, TL1A, CXCL chemokines). Gives a concrete example target for the rationale. | Expression-only inference has many false positives. Results depend on the resource. It only covers about 3k LR genes, so intracellular targets (JAK1, TYK2, RIPK2, PDE4) are missed. |
| GO / pathway enrichment (decoupler, PROGENy, GO) | Mainly helps the **functional score (25)**. Use it to check that the top 100 spans cytokine signalling, leukocyte migration, ECM/fibrosis and barrier. TF and pathway activity (decoupler) also feeds CellSign and NicheNet. | Describes biology rather than ranking genes. Hub genes dominate. |
| Genetics (IBD GWAS/fine-mapping, Open Targets) | The hidden list draws on genetic evidence. Minikel et al. (Nature 2024) found genetically supported mechanisms are 2.6× more likely to succeed. Probably the largest hit-recovery gain per hour. | Not "from the atlas". Use it as a prior or bonus, and say so honestly. |
| Helical foundation models | Required for model use in the rationale. Embeddings separate inflamed from healthy cell states. In-silico perturbation (delete or overexpress a gene, measure the shift toward healthy) gives a mechanism-flavoured score for each candidate. | Benchmarks (Ahlmann-Eltze 2024; PertEval-scFM, ICML 2025) find no gain over simple baselines for predicting perturbation effects. Costs credits, so run it only on a shortlist of about 200–300 genes. |

## Suggested use in our pipeline (about 3–4 h)

1. **Pseudobulk DE → LR.** Run `li.multi.df_to_lr` on the Stage 05 limma stats (Discovery and Replication separately) for these sender→receiver pairs: macrophage subsets ↔ fibroblasts, monocytes → fibroblasts, and fibroblasts → macrophages. Optionally add epithelium/T cells as senders to the focus cells. Keep pairs where the ligand or receptor is DE (FDR < 0.1) in both cohorts and the partner is detected in at least 10% of the donor's cells.
2. **Consensus specificity.** Run `li.mt.rank_aggregate` per condition on the strict H5AD (`groupby=label`, `resource_name="consensus"`), and use `sample_key=individual_id` via `li.mt.rank_aggregate.by_sample`. Then compute, per donor, the change in LR magnitude between inflamed and healthy, so the donor stays the unit.
3. **Gene-level CCC score.** For each gene, take the maximum over its LR pairs of the combined DE × specificity rank. Flag secreted ligands and plasma-membrane receptors (OmniPath intercell annotations).
4. **Combine.** Final rank = weighted RRA of donor DE, CCC score, genetic prior, Helical ISP shift and tractability. Down-weight genes the brief hints to avoid: housekeeping, MT/ribosomal, Ig, HLA, contamination clusters, and probably broad stress/S100 markers.
5. **Rationale example.** OSM (from inflammatory monocytes/macrophages) → OSMR (on inflammatory fibroblasts): high in inflamed tissue, linked to anti-TNF non-response (West et al., Nat Med 2017; Martin et al., Cell 2019 GIMATS module), and a druggable antibody axis. Check that it holds in our donor DE (OSM and OSMR are already among the coverage sentinels). TL1A (TNFSF15)–TNFRSF25 is another, now in phase 3 with tulisokibart and duvakitug.

## Caveats

- Default CellPhoneDB/LIANA permutations pool cells across donors, which inflates significance. Always aggregate per donor or use DE-based scoring.
- Ambient contamination (Ig, epithelial transcripts) creates fake LR edges. Use the strict H5AD and exclude contaminant clusters.
- The non-focus cells in the 300k atlas are capped and balanced, so sender abundances for non-focus types are not representative.

## Sources

- [LIANA+ — Dimitrov et al., Nat Cell Biol 2024](https://pubmed.ncbi.nlm.nih.gov/39223377/) · [PMC full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11392821/) · [liana-py GitHub](https://github.com/saezlab/liana)
- [LIANA DE→CCC tutorial (df_to_lr, pydeseq2)](https://liana-py.readthedocs.io/en/stable/notebooks/targeted.html) · [df_to_lr API](https://liana-py.readthedocs.io/en/stable/generated/liana.multi.df_to_lr.html) · [changelog (namespace changes)](https://liana-py.readthedocs.io/en/latest/changelog.html)
- [LIANA + Tensor-cell2cell protocol, Cell Rep Methods 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11046036)
- [Dimitrov et al. 2022, CCC methods/resources comparison, Nat Commun](https://pubmed.ncbi.nlm.nih.gov/35680885/)
- [CellPhoneDB v5 preprint](https://arxiv.org/abs/2311.04567v2) · [CellPhoneDB GitHub](https://github.com/ventolab/CellphoneDB/) · [results docs](https://cellphonedb.readthedocs.io/en/latest/RESULTS-DOCUMENTATION.html)
- [MultiNicheNet preprint](https://www.biorxiv.org/content/10.1101/2023.06.13.544751.full.pdf) · [multinichenetr GitHub](https://www.github.com/saeyslab/multinichenetr/blob/main/README.Rmd)
- [NicheNet, Nat Methods 2020](https://pubmed.ncbi.nlm.nih.gov/31819264/) · [CCC review incl. NicheNet v2 (arXiv 2404.16358)](https://arxiv.org/abs/2404.16358v1)
- [Minikel et al., Nature 2024 — genetic evidence and clinical success](https://pmc.ncbi.nlm.nih.gov/articles/11096124/)
- [Dann et al. 2024 medRxiv — scRNA-seq evidence and drug target success](https://medrxiv.org/content/10.1101/2024.04.04.24305313v2)
- [Ahlmann-Eltze et al. — deep-learning perturbation models vs linear baselines](https://www.biorxiv.org/content/10.1101/2024.09.16.613342.full.pdf) · [PertEval-scFM](https://www.biorxiv.org/content/10.1101/2024.10.02.616248.full.pdf) · [Evaluating FMs for in-silico perturbation](https://www.biorxiv.org/content/10.1101/2025.05.11.653338.full.pdf) · [scFME 2025](https://www.biorxiv.org/content/10.1101/2025.09.22.677811.full.pdf)
- [OSM/monocyte–fibroblast circuit and anti-TNF resistance](https://pmc.ncbi.nlm.nih.gov/articles/PMC9957882) · [West et al., Nat Med 2017](https://link.springer.com/10.1038/nm.4307) · [Stricturing CD scRNA-seq, CDH11](https://pubmed.ncbi.nlm.nih.gov/37507073/) · [CD150+ monocyte-derived cells → fibroblasts, JCI Insight](https://jci.org/articles/view/173835)
- [Tulisokibart phase 3](https://pharmaphorum.com/news/msds-tl1a-drug-tulisokibart-delivers-pivotal-ibd-trial) · [Duvakitug in CD](https://www.hcplive.com/view/tl1a-antibody-duvakitug-boosts-clinical-remission-in-uc-response-in-cd)
