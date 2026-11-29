# Curated pathways and target sense-check

Source: `pathways_curated.csv`, made by `curate_pathways.py`. The run is Frederick's DE at `9896a2a`, with |log2FC| ≥ 1. Druggability and IBD evidence come from `evidence/ibd_evidence_v1.csv` (Open Targets, ChEMBL and GWAS Catalog).

## Pathways

Of 71 significant terms, 34 are kept and 37 dropped. Three kinds of term were dropped:

- Unrelated infections or other diseases: malaria, leishmaniasis, COVID, TB, lupus, allograft rejection, pathways in cancer.
- Generic or oncogenic signatures: KRAS up/down, xenobiotic metabolism, apoptosis, mTORC1, EMT.
- Cellular compartments and generic molecular functions, plus near-duplicate terms.

The 34 kept terms fall into 9 programmes:

| Programme | Kept terms |
|---|---|
| IFN-γ / JAK-STAT | 8 |
| Cytokine signalling (incl. KEGG IBD, Th17) | 8 |
| T-cell costimulation / checkpoint | 7 |
| Microbial sensing (LPS/TLR) | 3 |
| Innate inflammation | 3 |
| Complement / coagulation | 2 |
| TNF / NF-κB | 1 |
| Leukocyte recruitment | 1 |
| Hypoxia | 1 |

These kept terms are driven by 52 up-regulated genes.

## Down-regulated genes

Drop the two down pathways. They are generic molecular-function terms (ion-channel regulator, GPCR activity).

Don't use the 70 down genes as inhibition targets. Most are markers of resident, tissue-homeostatic macrophages: CX3CR1, GPR34, CLEC4F, FCER1A, CXCL12, LTC4S, FCER2. Their loss reflects resident macrophages being replaced by inflammatory monocyte-derived cells, so it describes a change in cell composition rather than a druggable mechanism.

Keep only these as annotations:

- **ABCB1** (MDR1) is an IBD GWAS gene, and Mdr1a-knockout mice develop colitis. It is a lost protective factor but hard to drug.
- **PDE4D** is already covered by PDE4 inhibitors through PDE4B.
- **ALOX5AP** has a GWAS signal, but it goes down here, so inhibiting it would push in the wrong direction.

## Target sense-check (genes in kept pathways)

**Strong.** These are up in disease, inhibiting them is the right direction, they are druggable, and they have IBD precedent:

- **JAK3 / STAT1 / STAT4.** JAK inhibitors are approved in CD (upadacitinib). STAT4 is an IBD GWAS locus, and STAT1 is up in all 3 macrophage types in both cohorts. JAK3 and STAT1/4 sit upstream of the IFN-γ signal.
- **IL1B.** Inflammasome output, and the most connected gene here (19 kept terms). Anti-IL-1β is in phase 2 for IBD (lutikizumab).
- **CD40.** Strong IBD genetics (Open Targets genetic score 0.90) and an antibody-tractable costimulatory receptor.
- **PDE4B.** PDE4 inhibitors have reached phase 2/3 in IBD (tetomilast), and PDE4B is the subtype linked to inflammation.
- **CXCL10 / CXCL9.** The CXCR3 axis. Anti-CXCL10 (eldelumab) reached phase 2 in CD, with modest efficacy.

**Plausible but novel:**

- **C5AR1.** Complement receptor with an approved antagonist (avacopan, for vasculitis), but no IBD trials yet.
- **IL21R.** IBD GWAS locus and antibody-tractable.
- **PLAU / PLAUR.** PLAU is an IBD GWAS locus; the pair drives fibrinolysis and macrophage migration.
- **NAMPT.** Inhibitors exist and IBD evidence is preclinical.
- **PIM1.** Kinase with small-molecule inhibitors and a JAK-STAT target gene.

**Up-regulated but not targets to block:**

- **CD274 / PDCD1LG2 (PD-L1/PD-L2).** Blocking them causes checkpoint colitis, so they are a brake, not a driver.
- **CD80.** Abatacept failed in CD.
- **IL2RA.** Strong genetics, but the therapeutic direction is low-dose IL-2 agonism for Tregs.
- **IL4I1.** Immunoregulatory.
- **CR1.** A complement inhibitor.
- **F13A1.** Factor XIII has been tried as replacement therapy.
- **Downstream interferon-stimulated effectors:** IFITM2/3, IFI27, GBP1/5, IFIT2, MT2A, LAP3. These are responders, not drivers.
- **TAP1 / NLRC5.** MHC-I machinery.
- **CDKN1A.** Cell-cycle regulator.
