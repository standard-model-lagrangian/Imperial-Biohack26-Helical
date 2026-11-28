# References

Papers behind the methods in the foundation-model target-ranking pipeline (`pipeline/s00`–`s43`). Visual overview of the pipeline: https://claude.ai/artifact/H8Dqe8DaEx2nGXT2No7z96

> **Status: not yet verified.** Entries marked **(F)** were found and read with Firecrawl while designing the pipeline. The others are standard references for the tools and IBD biology used. Authors, years and journals have **not** been checked against PubMed yet. Use the PubMed link on each entry to confirm before citing.

## Choosing and weighting evidence

| Used for | Reference | Check |
|---|---|---|
| Genetic evidence leads the ranking (`rank.weights.prior`) | Nelson MR et al. The support of human genetic evidence for approved drug indications. *Nat Genet* 2015. | [PubMed](https://pubmed.ncbi.nlm.nih.gov/?term=support+of+human+genetic+evidence+for+approved+drug+indications) |
| Same | Minikel EV et al. Refining the impact of genetic evidence on clinical success. *Nature* 2024. | [PubMed](https://pubmed.ncbi.nlm.nih.gov/?term=Refining+the+impact+of+genetic+evidence+on+clinical+success) |
| Prior scores, tractability, essentiality (`s02`) | Ochoa D et al. The next-generation Open Targets Platform: reimagined, redesigned, rebuilt. *Nucleic Acids Res* 2023. | [PubMed](https://pubmed.ncbi.nlm.nih.gov/?term=next-generation+Open+Targets+Platform+reimagined+redesigned+rebuilt) |

## Differential expression (`s01`)

| Used for | Reference | Check |
|---|---|---|
| Donor pseudobulk instead of per-cell tests | Squair JW et al. Confronting false discoveries in single-cell differential expression. *Nat Commun* 2021. | [PubMed](https://pubmed.ncbi.nlm.nih.gov/?term=Confronting+false+discoveries+in+single-cell+differential+expression) |
| DESeq2 model | Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biol* 2014. | [PubMed](https://pubmed.ncbi.nlm.nih.gov/?term=Moderated+estimation+of+fold+change+and+dispersion+for+RNA-seq+data+with+DESeq2) |
| Python implementation | Muzellec B et al. PyDESeq2: a python package for bulk RNA-seq differential expression analysis. *Bioinformatics* 2023. | [PubMed](https://pubmed.ncbi.nlm.nih.gov/?term=PyDESeq2+python+package+bulk+RNA-seq) |

## Foundation models and in-silico perturbation (`s10`–`s30`)

| Used for | Reference | Check |
|---|---|---|
| Geneformer, in-silico knockout towards the healthy state | Theodoris CV et al. Transfer learning enables predictions in network biology. *Nature* 2023. | [PubMed](https://pubmed.ncbi.nlm.nih.gov/?term=Transfer+learning+enables+predictions+in+network+biology) |
| scGPT | Cui H et al. scGPT: toward building a foundation model for single-cell multi-omics using generative AI. *Nat Methods* 2024. | [PubMed](https://pubmed.ncbi.nlm.nih.gov/?term=scGPT+foundation+model+single-cell+multi-omics+generative+AI) |
| Why the model needs null controls, a linear baseline and a biology gate | Ahlmann-Eltze C, Huber W, Anders S. Deep-learning-based gene perturbation effect prediction does not yet outperform simple linear baselines. *Nat Methods* 2025. | [PubMed](https://pubmed.ncbi.nlm.nih.gov/?term=gene+perturbation+effect+prediction+does+not+yet+outperform+simple+linear+baselines) |

## Biology layers

| Used for | Reference | Check |
|---|---|---|
| `s06` PROGENy pathway footprints | **(F)** Schubert M et al. Perturbation-response genes reveal signaling footprints in cancer gene expression. *Nat Commun* 2018. | [PubMed](https://pubmed.ncbi.nlm.nih.gov/?term=Perturbation-response+genes+reveal+signaling+footprints+in+cancer+gene+expression) |
| `s06` CollecTRI TF regulons | Müller-Dott S et al. Expanding the coverage of regulons from high-confidence prior knowledge for accurate estimation of transcription factor activities. *Nucleic Acids Res* 2023. | [PubMed](https://pubmed.ncbi.nlm.nih.gov/?term=Expanding+the+coverage+of+regulons+high-confidence+prior+knowledge+transcription+factor+activities) |
| `s06` decoupler (ULM activity scores) | Badia-i-Mompel P et al. decoupleR: ensemble of computational methods to infer biological activities from omics data. *Bioinform Adv* 2022. | [PubMed](https://pubmed.ncbi.nlm.nih.gov/?term=decoupleR+ensemble+of+computational+methods+to+infer+biological+activities) |
| Footprint methods work on single-cell data | **(F)** Holland CH et al. Robustness and applicability of transcription factor and pathway analysis tools on single-cell RNA-seq data. *Genome Biol* 2020. | [PubMed](https://pubmed.ncbi.nlm.nih.gov/?term=Robustness+and+applicability+of+transcription+factor+and+pathway+analysis+tools+on+single-cell+RNA-seq) |
| Footprint vs membership gene sets (GO, KEGG) | **(F)** Szalai B, Saez-Rodriguez J. Why do pathway methods work better than they do? *FEBS Lett* 2020. | [PubMed](https://pubmed.ncbi.nlm.nih.gov/?term=Szalai+Saez-Rodriguez+pathway+methods+work+better) |
| Same | **(F)** Dugourd A, Saez-Rodriguez J. Footprint-based functional analysis of multiomic data. *Curr Opin Syst Biol* 2019. | [PubMed](https://pubmed.ncbi.nlm.nih.gov/?term=Footprint-based+functional+analysis+of+multiomic+data) |
| `s07` ligand-receptor resource | Dimitrov D et al. LIANA+ provides an all-in-one framework for cell–cell communication inference. *Nat Cell Biol* 2024. | [PubMed](https://pubmed.ncbi.nlm.nih.gov/?term=LIANA%2B+all-in-one+framework+cell-cell+communication) |
| `s08` interaction network | Türei D et al. Integrated intra- and intercellular signaling knowledge for multicellular omics analysis. *Mol Syst Biol* 2021. | [PubMed](https://pubmed.ncbi.nlm.nih.gov/?term=Integrated+intra-+and+intercellular+signaling+knowledge+for+multicellular+omics+analysis) |
| `s08` propagation from IBD genetic loci | **(F)** Barrio-Hernandez I et al. Network expansion of genetic associations defines a pleiotropy map of human cell biology. *Nat Genet* 2023. | [PubMed](https://pubmed.ncbi.nlm.nih.gov/?term=Network+expansion+of+genetic+associations+defines+a+pleiotropy+map+of+human+cell+biology) |
| `s08` degree correction (hubs look like drug targets) | **(F)** Sadler et al. 2023, node degree as a confounder in network-based target prediction. *Title and journal to confirm.* | [PubMed](https://pubmed.ncbi.nlm.nih.gov/?term=Sadler+2023+node+degree+drug+target+network) |
| `s09` / `s42` why GO alone is not enough (annotation bias) | **(F)** Tomczak A et al. Interpretation of biological experiments changes with evolving gene annotations. *Sci Rep* 2018. | [PubMed](https://pubmed.ncbi.nlm.nih.gov/?term=Tomczak+2018+evolving+gene+annotations) |
| `s09` / `s42` redundancy filter | **(F)** Ozisik O et al. orsum: a Python package for filtering and comparing enrichment analyses using a simple principle. *BMC Bioinformatics* 2022. | [PubMed](https://pubmed.ncbi.nlm.nih.gov/?term=orsum+filtering+and+comparing+enrichment+analyses) |
| `s09` Hallmark gene sets | Liberzon A et al. The Molecular Signatures Database (MSigDB) hallmark gene set collection. *Cell Syst* 2015. | [PubMed](https://pubmed.ncbi.nlm.nih.gov/?term=Molecular+Signatures+Database+hallmark+gene+set+collection) |

## Gene filters (`common.py`, `s40`)

| Used for | Reference | Check |
|---|---|---|
| Dissociation / stress genes excluded | van den Brink SC et al. Single-cell sequencing reveals dissociation-induced gene expression in tissue subpopulations. *Nat Methods* 2017. | [PubMed](https://pubmed.ncbi.nlm.nih.gov/?term=dissociation-induced+gene+expression+in+tissue+subpopulations) |
| Housekeeping genes excluded | Eisenberg E, Levanon EY. Human housekeeping genes, revisited. *Trends Genet* 2013. | [PubMed](https://pubmed.ncbi.nlm.nih.gov/?term=Human+housekeeping+genes+revisited) |
| Essential genes excluded (DepMap) | Tsherniak A et al. Defining a cancer dependency map. *Cell* 2017. | [PubMed](https://pubmed.ncbi.nlm.nih.gov/?term=Defining+a+cancer+dependency+map) |
| Same | Behan FM et al. Prioritization of cancer therapeutic targets using CRISPR–Cas9 screens. *Nature* 2019. | [PubMed](https://pubmed.ncbi.nlm.nih.gov/?term=Prioritization+of+cancer+therapeutic+targets+using+CRISPR-Cas9+screens) |

## IBD biology (worked-example candidates)

| Used for | Reference | Check |
|---|---|---|
| OSM→OSMR stromal-immune axis, anti-TNF resistance | West NR et al. Oncostatin M drives intestinal inflammation and predicts response to tumor necrosis factor-neutralizing therapy in patients with inflammatory bowel disease. *Nat Med* 2017. | [PubMed](https://pubmed.ncbi.nlm.nih.gov/?term=Oncostatin+M+drives+intestinal+inflammation+anti-TNF) |
| Inflammatory macrophage and fibroblast module in Crohn's ileum | Martin JC et al. Single-cell analysis of Crohn's disease lesions identifies a pathogenic cellular module associated with resistance to anti-TNF therapy. *Cell* 2019. | [PubMed](https://pubmed.ncbi.nlm.nih.gov/?term=Single-cell+analysis+of+Crohn%27s+disease+lesions+pathogenic+cellular+module) |
| Inflammatory fibroblasts in IBD | Kinchen J et al. Structural remodeling of the human colonic mesenchyme in inflammatory bowel disease. *Cell* 2018. | [PubMed](https://pubmed.ncbi.nlm.nih.gov/?term=Structural+remodeling+of+the+human+colonic+mesenchyme+in+inflammatory+bowel+disease) |
| TNFSF15 (TL1A) as a Crohn's risk gene | Yamazaki K et al. Single nucleotide polymorphisms in TNFSF15 confer susceptibility to Crohn's disease. *Hum Mol Genet* 2005. | [PubMed](https://pubmed.ncbi.nlm.nih.gov/?term=TNFSF15+confer+susceptibility+to+Crohn%27s+disease) |
| Anti-TL1A clinical precedent | Sands BE et al. Phase 2 trial of anti-TL1A monoclonal antibody tulisokibart for ulcerative colitis. *N Engl J Med* 2024. | [PubMed](https://pubmed.ncbi.nlm.nih.gov/?term=tulisokibart+anti-TL1A+ulcerative+colitis) |

## Data

- IBDverse terminal ileum atlas (300k cells), as provided by Helical: [dataset README](https://helicalpackage.s3.eu-west-2.amazonaws.com/cookbooks/hackathon/README.md). See [DATA.md](DATA.md).
