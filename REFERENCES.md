# References

Papers behind the methods in the foundation-model target-ranking pipeline (`pipeline/s00`–`s43`). Visual overview of the pipeline: https://claude.ai/artifact/H8Dqe8DaEx2nGXT2No7z96

**Verification (2026-11-28):** every entry was checked against PubMed records through the Amass BiomedCore API (title, first author, journal, date, PMID, DOI). For the papers we quote a specific finding from, the "Supports" column paraphrases the paper's own abstract. Entries marked **(F)** were first found with Firecrawl while designing the pipeline.

## Choosing and weighting evidence

| Used for | Reference | Supports |
|---|---|---|
| Genetics leads the ranking (`rank.weights.prior` = 0.30) | Nelson MR et al. The support of human genetic evidence for approved drug indications. *Nat Genet* 2015. [PMID 26121088](https://pubmed.ncbi.nlm.nih.gov/26121088/) · doi:10.1038/ng.3314 | Selecting genetically supported targets could double the clinical success rate. |
| Same | Minikel EV et al. Refining the impact of genetic evidence on clinical success. *Nature* 2024. [PMID 38632401](https://pubmed.ncbi.nlm.nih.gov/38632401/) · doi:10.1038/s41586-024-07316-0 | Genetically supported mechanisms are 2.6× more likely to succeed. |
| Prior scores, tractability, essentiality (`s02`) | Ochoa D et al. The next-generation Open Targets Platform: reimagined, redesigned, rebuilt. *Nucleic Acids Res* 2023. [PMID 36399499](https://pubmed.ncbi.nlm.nih.gov/36399499/) · doi:10.1093/nar/gkac1046 | Source of association and tractability data. |

## Differential expression (`s01`)

| Used for | Reference | Supports |
|---|---|---|
| Donor pseudobulk instead of per-cell tests | Squair JW et al. Confronting false discoveries in single-cell differential expression. *Nat Commun* 2021. [PMID 34584091](https://pubmed.ncbi.nlm.nih.gov/34584091/) · doi:10.1038/s41467-021-25960-2 | Methods that ignore variation between biological replicates produce hundreds of false discoveries. |
| DESeq2 model | Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biol* 2014. [PMID 25516281](https://pubmed.ncbi.nlm.nih.gov/25516281/) · doi:10.1186/s13059-014-0550-8 | |
| Python implementation | Muzellec B et al. PyDESeq2: a python package for bulk RNA-seq differential expression analysis. *Bioinformatics* 2023. [PMID 37669147](https://pubmed.ncbi.nlm.nih.gov/37669147/) · doi:10.1093/bioinformatics/btad547 | |

## Foundation models and in-silico perturbation (`s10`–`s30`)

| Used for | Reference | Supports |
|---|---|---|
| Geneformer and in-silico perturbation | Theodoris CV et al. Transfer learning enables predictions in network biology. *Nature* 2023. [PMID 37258680](https://pubmed.ncbi.nlm.nih.gov/37258680/) · doi:10.1038/s41586-023-06139-9 | |
| scGPT | Cui H et al. scGPT: toward building a foundation model for single-cell multi-omics using generative AI. *Nat Methods* 2024. [PMID 38409223](https://pubmed.ncbi.nlm.nih.gov/38409223/) · doi:10.1038/s41592-024-02201-0 | |
| Null controls, linear baseline and biology gate for the model | Ahlmann-Eltze C, Huber W, Anders S. Deep-learning-based gene perturbation effect prediction does not yet outperform simple linear baselines. *Nat Methods* 2025. [PMID 40759747](https://pubmed.ncbi.nlm.nih.gov/40759747/) · doi:10.1038/s41592-025-02772-6 | |

## Biology layers

| Used for | Reference | Supports |
|---|---|---|
| `s06` PROGENy pathway footprints | **(F)** Schubert M et al. Perturbation-response genes reveal signaling footprints in cancer gene expression. *Nat Commun* 2018. [PMID 29295995](https://pubmed.ncbi.nlm.nih.gov/29295995/) · doi:10.1038/s41467-017-02391-6 | |
| `s06` CollecTRI TF regulons | Müller-Dott S et al. Expanding the coverage of regulons from high-confidence prior knowledge for accurate estimation of transcription factor activities. *Nucleic Acids Res* 2023. [PMID 37843125](https://pubmed.ncbi.nlm.nih.gov/37843125/) · doi:10.1093/nar/gkad841 | |
| `s06` decoupler (ULM activity scores) | Badia-i-Mompel P et al. decoupleR: ensemble of computational methods to infer biological activities from omics data. *Bioinform Adv* 2022. [PMID 36699385](https://pubmed.ncbi.nlm.nih.gov/36699385/) · doi:10.1093/bioadv/vbac016 | |
| Footprint methods on single-cell data | **(F)** Holland CH et al. Robustness and applicability of transcription factor and pathway analysis tools on single-cell RNA-seq data. *Genome Biol* 2020. [PMID 32051003](https://pubmed.ncbi.nlm.nih.gov/32051003/) · doi:10.1186/s13059-020-1949-z | Benchmarks PROGENy, DoRothEA and GO enrichment on simulated and real scRNA-seq data. |
| Footprints over membership gene sets | **(F)** Szalai B, Saez-Rodriguez J. Why do pathway methods work better than they should? *FEBS Lett* 2020. [PMID 33270910](https://pubmed.ncbi.nlm.nih.gov/33270910/) · doi:10.1002/1873-3468.14011 | Membership pathway methods mostly reflect TF activity, because pathway gene sets overlap TF-regulated genes. |
| Same | **(F)** Dugourd A, Saez-Rodriguez J. Footprint-based functional analysis of multiomic data. *Curr Opin Syst Biol* 2019. [PMID 32685770](https://pubmed.ncbi.nlm.nih.gov/32685770/) · doi:10.1016/j.coisb.2019.04.002 | |
| `s07` ligand-receptor resource | Dimitrov D et al. LIANA+ provides an all-in-one framework for cell-cell communication inference. *Nat Cell Biol* 2024. [PMID 39223377](https://pubmed.ncbi.nlm.nih.gov/39223377/) · doi:10.1038/s41556-024-01469-w | |
| `s08` interaction network | Türei D et al. Integrated intra- and intercellular signaling knowledge for multicellular omics analysis. *Mol Syst Biol* 2021. [PMID 33749993](https://pubmed.ncbi.nlm.nih.gov/33749993/) · doi:10.15252/msb.20209923 | |
| `s08` propagation from genetic loci | **(F)** Barrio-Hernandez I et al. Network expansion of genetic associations defines a pleiotropy map of human cell biology. *Nat Genet* 2023. [PMID 36823319](https://pubmed.ncbi.nlm.nih.gov/36823319/) · doi:10.1038/s41588-023-01327-9 | Network expansion of GWAS genes recovers known disease genes and drug targets; applied to IBD GWAS loci. |
| `s08` degree correction | **(F)** Sadler MC et al. Multi-layered genetic approaches to identify approved drug targets. *Cell Genomics* 2023. [PMID 37492104](https://pubmed.ncbi.nlm.nih.gov/37492104/) · doi:10.1016/j.xgen.2023.100341 | Network diffusion improves drug-target recovery, but node degree alone was the best predictor (OR 8.7), a strong bias in literature-curated networks. |
| `s09` / `s42` limits of GO alone | **(F)** Tomczak A et al. Interpretation of biological experiments changes with evolution of the Gene Ontology and its annotations. *Sci Rep* 2018. [PMID 29572502](https://pubmed.ncbi.nlm.nih.gov/29572502/) · doi:10.1038/s41598-018-23395-2 | GO results change between versions; 58% of GO annotations cover 16% of human genes. |
| Same | Haynes WA et al. Gene annotation bias impedes biomedical research. *Sci Rep* 2018. [PMID 29358745](https://pubmed.ncbi.nlm.nih.gov/29358745/) · doi:10.1038/s41598-018-19333-x | Annotation inequality steers research towards richly annotated genes; argues for data-driven hypotheses. |
| `s09` / `s42` redundancy filter | **(F)** Ozisik O et al. orsum: a Python package for filtering and comparing enrichment analyses using a simple principle. *BMC Bioinformatics* 2022. [PMID 35870894](https://pubmed.ncbi.nlm.nih.gov/35870894/) · doi:10.1186/s12859-022-04828-2 | A term is discarded if a more significant term annotates at least the same genes (the rule `s09` uses). |
| `s09` Hallmark gene sets | Liberzon A et al. The Molecular Signatures Database (MSigDB) hallmark gene set collection. *Cell Syst* 2015. [PMID 26771021](https://pubmed.ncbi.nlm.nih.gov/26771021/) · doi:10.1016/j.cels.2015.12.004 | |

## Gene filters (`common.py`, `s03`, `s40`)

| Used for | Reference | Supports |
|---|---|---|
| Dissociation / stress genes excluded | van den Brink S et al. Single-cell sequencing reveals dissociation-induced gene expression in tissue subpopulations. *Nat Methods* 2017. [PMID 28960196](https://pubmed.ncbi.nlm.nih.gov/28960196/) · doi:10.1038/nmeth.4437 | |
| Housekeeping genes excluded | Eisenberg E, Levanon EY. Human housekeeping genes, revisited. *Trends Genet* 2013. [PMID 23810203](https://pubmed.ncbi.nlm.nih.gov/23810203/) · doi:10.1016/j.tig.2013.05.010 | |
| Essential genes excluded (DepMap) | Tsherniak A et al. Defining a cancer dependency map. *Cell* 2017. [PMID 28753430](https://pubmed.ncbi.nlm.nih.gov/28753430/) · doi:10.1016/j.cell.2017.06.010 | |
| Same | Behan FM et al. Prioritization of cancer therapeutic targets using CRISPR-Cas9 screens. *Nature* 2019. [PMID 30971826](https://pubmed.ncbi.nlm.nih.gov/30971826/) · doi:10.1038/s41586-019-1103-9 | |

## IBD biology (worked-example candidates)

| Used for | Reference | Supports |
|---|---|---|
| OSM→OSMR axis, anti-TNF resistance | West NR et al. Oncostatin M drives intestinal inflammation and predicts response to tumor necrosis factor-neutralizing therapy in patients with inflammatory bowel disease. *Nat Med* 2017. [PMID 28368383](https://pubmed.ncbi.nlm.nih.gov/28368383/) · doi:10.1038/nm.4307 | |
| Inflammatory macrophage–stromal module in ileal Crohn's | Martin JC et al. Single-cell analysis of Crohn's disease lesions identifies a pathogenic cellular module associated with resistance to anti-TNF therapy. *Cell* 2019. [PMID 31474370](https://pubmed.ncbi.nlm.nih.gov/31474370/) · doi:10.1016/j.cell.2019.08.008 | GIMATS module (IgG plasma cells, inflammatory mononuclear phagocytes, activated T cells, stromal cells) linked to anti-TNF failure. |
| Inflammatory fibroblasts in IBD | Kinchen J et al. Structural remodeling of the human colonic mesenchyme in inflammatory bowel disease. *Cell* 2018. [PMID 30270042](https://pubmed.ncbi.nlm.nih.gov/30270042/) · doi:10.1016/j.cell.2018.08.067 | |
| TNFSF15 (TL1A) as a Crohn's risk gene | Yamazaki K et al. Single nucleotide polymorphisms in TNFSF15 confer susceptibility to Crohn's disease. *Hum Mol Genet* 2005. [PMID 16221758](https://pubmed.ncbi.nlm.nih.gov/16221758/) · doi:10.1093/hmg/ddi379 | |
| Anti-TL1A clinical precedent | Sands BE et al. Phase 2 trial of anti-TL1A monoclonal antibody tulisokibart for ulcerative colitis. *N Engl J Med* 2024. [PMID 39321363](https://pubmed.ncbi.nlm.nih.gov/39321363/) · doi:10.1056/NEJMoa2314076 | Ulcerative colitis trial; precedent for the target class, not Crohn's efficacy. |

## Data

- IBDverse terminal ileum atlas (300k cells), as provided by Helical: [dataset README](https://helicalpackage.s3.eu-west-2.amazonaws.com/cookbooks/hackathon/README.md). See [DATA.md](DATA.md).
