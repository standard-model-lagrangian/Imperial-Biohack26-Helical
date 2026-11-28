# GO / pathway enrichment: CD_inflamed_vs_Healthy (combined, 4 primary groups)

- Background: 11321 genes tested in at least one primary-group model.
- DE significance: padj < 0.05; enrichment FDR < 0.05 (one-sided hypergeometric, BH per library and gene list); set size 10-500 after intersecting with background.
- Artefact filter: ON (Ig, ribosomal, MT-, REG1A/REG ambient, IL7R, immediate-early FOS/JUN/IER2/EGR1...)
- Removed from gene lists: ATF3, DUSP1, EGR1, FOS, IER2, IER3, IGHA1, IGHM, IGKC, IGLC3, IL7R, JCHAIN, JUNB, JUND, REG1A, RPL11, RPL13, RPL13A, RPL14, RPL15, RPL21, RPL22, RPL23A, RPL27, RPL27A, RPL29, RPL3, RPL30, RPL31, RPL34, RPL35, RPL35A, RPL36, RPL37, RPL37A, RPL38, RPL5, RPL7, RPL9, RPLP2, RPS15, RPS19, RPS20, RPS21, RPS23, RPS27, RPS29, RPS6, ZFP36

## Gene lists

| list | n |
|---|---|
| strict_up | 51 |
| strict_down | 5 |
| strict_all | 56 |
| relaxed_up | 737 |
| relaxed_down | 461 |
| relaxed_all | 1198 |

## ORA: strict_up (51 genes)

**GO_BP**

| term | overlap/size | fold | FDR | genes |
|---|---|---|---|---|
| Response to Interferon-Beta [GO:0035456] | 5/21 | 52.9 | 7.6e-05 | IFI16, IFITM3, IRF1, PLSCR1, STAT1 |
| Interferon-Mediated Signaling Pathway [GO:0140888] | 5/29 | 38.3 | 2.2e-04 | IFITM3, IRF1, JAK2, STAT1, STAT2 |
| Cellular Response to Type II Interferon [GO:0071346] | 5/35 | 31.7 | 3.9e-04 | GBP1, GBP4, IRF1, JAK2, STAT1 |
| Defense Response to Bacterium [GO:0042742] | 6/88 | 15.1 | 1.7e-03 | B2M, CASP4, CEBPB, GBP1, GBP4, RNF213 |
| Regulation of Innate Immune Response [GO:0045088] | 5/71 | 15.6 | 8.3e-03 | IFI16, IRF1, PARP9, PLSCR1, PTPN1 |
| Cellular Response to Cytokine Stimulus [GO:0071345] | 7/195 | 8.0 | 1.1e-02 | GBP1, GBP4, HIF1A, IFI16, IRF1, JAK2, STAT1 |
| Defense Response to Virus [GO:0051607] | 6/140 | 9.5 | 1.2e-02 | IFI16, IFITM3, IRF1, PLSCR1, STAT1, STAT2 |
| Cellular Response to Interferon-Beta [GO:0035458] | 3/15 | 44.4 | 1.2e-02 | IFI16, IRF1, STAT1 |

**GO_MF**

| term | overlap/size | fold | FDR | genes |
|---|---|---|---|---|
| Ubiquitin-Like Protein Ligase Binding [GO:0044389] | 8/227 | 7.8 | 3.2e-03 | CALR, DNAJA1, DTX3L, HIF1A, HSPA5, PARP9, STAT1, STAT2 |

**Reactome**

| term | overlap/size | fold | FDR | genes |
|---|---|---|---|---|
| Interferon Signaling | 12/209 | 12.7 | 1.3e-07 | B2M, DNAJC3, GBP1, GBP4, HLA-B, IFITM3, IRF1, JAK2, PTPN1, STAT1, STAT2, UBE2L6 |
| Interferon Gamma Signaling | 8/76 | 23.4 | 9.7e-07 | B2M, GBP1, GBP4, HLA-B, IRF1, JAK2, PTPN1, STAT1 |
| Class I MHC Mediated Antigen Processing & Presentation | 11/305 | 8.0 | 2.9e-05 | B2M, CALR, DTX3L, HLA-B, HSPA5, PSMA2, PSMB3, RNF213, TAP1, UBA6, UBE2L6 |
| Proteasome Assembly | 6/50 | 26.6 | 2.9e-05 | POMP, PSMA2, PSMB3, PSMB9, PSME1, PSME2 |
| Antigen Presentation Folding, Assembly and Peptide Loading of Class I MHC | 5/28 | 39.6 | 3.7e-05 | B2M, CALR, HLA-B, HSPA5, TAP1 |
| Interferon Alpha Beta Signaling | 6/57 | 23.4 | 4.2e-05 | HLA-B, IFITM3, IRF1, PTPN1, STAT1, STAT2 |
| ER-Phagosome Pathway | 6/71 | 18.8 | 1.4e-04 | B2M, CALR, HLA-B, PSMA2, PSMB3, TAP1 |
| Antigen processing-Cross Presentation | 6/85 | 15.7 | 3.5e-04 | B2M, CALR, HLA-B, PSMA2, PSMB3, TAP1 |

**KEGG**

| term | overlap/size | fold | FDR | genes |
|---|---|---|---|---|
| Antigen processing and presentation | 7/51 | 30.5 | 7.2e-07 | B2M, CALR, HLA-B, HSPA5, PSME1, PSME2, TAP1 |
| Proteasome | 6/43 | 31.0 | 4.9e-06 | POMP, PSMA2, PSMB3, PSMB9, PSME1, PSME2 |
| NOD-like receptor signaling pathway | 7/133 | 11.7 | 2.0e-04 | CASP4, GBP1, GBP4, IFI16, NAMPT, STAT1, STAT2 |
| Epstein-Barr virus infection | 6/163 | 8.2 | 6.3e-03 | B2M, CALR, HLA-B, STAT1, STAT2, TAP1 |
| Herpes simplex virus 1 infection | 7/307 | 5.1 | 2.3e-02 | B2M, CALR, HLA-B, JAK2, STAT1, STAT2, TAP1 |
| Kaposi sarcoma-associated herpesvirus infection | 5/145 | 7.7 | 2.3e-02 | HIF1A, HLA-B, JAK2, STAT1, STAT2 |
| Necroptosis | 4/93 | 9.5 | 3.4e-02 | FTH1, JAK2, STAT1, STAT2 |
| Prolactin signaling pathway | 3/47 | 14.2 | 4.5e-02 | IRF1, JAK2, STAT1 |

**Hallmark**

| term | overlap/size | fold | FDR | genes |
|---|---|---|---|---|
| Interferon Gamma Response | 24/181 | 29.4 | 1.3e-28 | APOL6, B2M, CASP4, GBP4, HIF1A, HLA-B, IFITM3, IRF1, JAK2, LAP3, NAMPT, PDE4B (+12) |
| Interferon Alpha Response | 13/92 | 31.4 | 2.6e-15 | B2M, GBP4, IFITM3, IRF1, LAP3, PARP9, PLSCR1, PSMB9, PSME1, PSME2, STAT2, TAP1 (+1) |
| Complement | 10/151 | 14.7 | 1.8e-08 | C2, CASP4, CEBPB, HSPA5, IRF1, JAK2, LAP3, PLSCR1, PSMB9, TIMP1 |
| Apoptosis | 7/132 | 11.8 | 2.4e-05 | CASP4, DNAJA1, DNAJC3, IFITM3, IRF1, TAP1, TIMP1 |
| Allograft Rejection | 7/138 | 11.3 | 2.5e-05 | B2M, C2, HIF1A, JAK2, STAT1, TAP1, TIMP1 |
| TNF-alpha Signaling via NF-kB | 6/156 | 8.5 | 5.6e-04 | CEBPB, IRF1, LITAF, NAMPT, PDE4B, TAP1 |
| IL-6/JAK/STAT3 Signaling | 4/70 | 12.7 | 1.9e-03 | IRF1, PTPN1, STAT1, STAT2 |
| Inflammatory Response | 5/151 | 7.4 | 3.5e-03 | HIF1A, IRF1, NAMPT, PDE4B, TIMP1 |


## ORA: strict_down (5 genes)

No terms at FDR < cutoff.

## ORA: relaxed_up (737 genes)

**GO_BP**

| term | overlap/size | fold | FDR | genes |
|---|---|---|---|---|
| Cellular Response to Lipopolysaccharide [GO:0071222] | 27/83 | 5.0 | 2.4e-09 | ADAM9, B2M, CARD16, CASP1, CCL2, CD274, CD68, CD80, CD86, CHMP5, CXCL9, GBP2 (+15) |
| Cellular Response to Molecule of Bacterial Origin [GO:0071219] | 25/78 | 4.9 | 1.2e-08 | ADAM9, B2M, CARD16, CASP1, CCL2, CD274, CD68, CD80, CD86, CHMP5, CXCL9, GBP2 (+13) |
| Cellular Response to Cytokine Stimulus [GO:0071345] | 40/195 | 3.2 | 4.7e-08 | ASAH1, CASP1, CCL2, CCL3, CCR1, CD47, CSF2RB, CXCR4, GAS6, GBP1, GBP2, GBP4 (+28) |
| Response to Lipopolysaccharide [GO:0032496] | 26/104 | 3.8 | 7.3e-07 | ADAM9, B2M, CARD16, CASP1, CCL2, CD274, CD68, CD80, CD86, CHMP5, CXCL9, GBP2 (+14) |
| Response to Type II Interferon [GO:0034341] | 17/46 | 5.7 | 7.3e-07 | BST2, CALCOCO2, CASP1, CCL2, CCL3, CD47, GBP1, GBP2, GBP4, GBP5, GCH1, IFITM2 (+5) |
| Response to Cytokine [GO:0034097] | 25/97 | 4.0 | 7.3e-07 | ADAM9, BST2, CALCOCO2, CD274, CXCR4, GCH1, IFITM2, IFITM3, IFNAR2, IL1B, IL6ST, JAK2 (+13) |
| Regulation of T Cell Proliferation [GO:0042129] | 18/54 | 5.1 | 1.4e-06 | CD274, CD80, CD86, CEBPB, CR1, HLA-DMB, IDO1, IL1B, IL4I1, IL6ST, JAK2, LILRB1 (+6) |
| Cellular Response to Lipid [GO:0071396] | 29/136 | 3.3 | 3.2e-06 | ADAM9, B2M, CARD16, CASP1, CCL2, CD274, CD68, CD80, CD86, CHMP5, CXCL9, ESR1 (+17) |

**GO_MF**

| term | overlap/size | fold | FDR | genes |
|---|---|---|---|---|
| Receptor Ligand Activity [GO:0048018] | 23/125 | 2.8 | 2.3e-03 | CCL2, CCL3, CCL4, CD274, CD48, CD80, CD86, CXCL1, CXCL9, GAS6, HBEGF, HSPA8 (+11) |
| Protease Binding [GO:0002020] | 17/81 | 3.2 | 3.3e-03 | ADAMTSL4, ADRM1, ANXA2, CARD16, CSTA, DERL1, FAM20C, LDLR, PARK7, RAD23A, RIPK2, SELENOS (+5) |
| Transition Metal Ion Binding [GO:0046914] | 40/314 | 2.0 | 5.0e-03 | ACER3, APOBEC3G, ATOX1, ATP13A2, B4GALT1, CALR, CLIP1, COX17, ENPP2, FAM20C, FBXL5, FTH1 (+28) |
| Endopeptidase Inhibitor Activity [GO:0004866] | 12/49 | 3.8 | 6.0e-03 | ANXA2, BST2, CARD16, CSTA, GBP2, GBP5, SERPINA1, SERPINB1, SERPINB9, SERPING1, THBS1, TIMP1 |
| Ubiquitin-Like Protein Ligase Binding [GO:0044389] | 31/227 | 2.1 | 6.1e-03 | CALR, CD40, CUL1, CXCR4, DERL1, DNAJA1, DTX3L, EGR2, ELOB, GABARAP, HIF1A, HSP90AA1 (+19) |
| GTP Binding [GO:0005525] | 23/148 | 2.4 | 6.1e-03 | ARF1, ARL4C, ARL8B, CDC42, GBP1, GBP2, GBP4, GBP5, GCH1, LRRK2, NME1, RAB31 (+11) |
| Guanyl Ribonucleotide Binding [GO:0032561] | 24/159 | 2.3 | 6.1e-03 | ARF1, ARL4C, ARL8B, CDC42, GBP1, GBP2, GBP4, GBP5, GCH1, LRRK2, NME1, RAB31 (+12) |
| Calcium Ion Binding [GO:0005509] | 24/165 | 2.2 | 9.4e-03 | ATP2A2, CALR, CALU, CEMIP2, DYSF, EFHD2, ENPP2, GCA, HSP90B1, HSPA5, MMP12, MYOF (+12) |

**GO_CC**

| term | overlap/size | fold | FDR | genes |
|---|---|---|---|---|
| Secretory Granule Lumen [GO:0034774] | 44/229 | 3.0 | 1.5e-08 | ANXA2, ARPC5, B2M, COTL1, CREG1, CTSA, CTSC, CTSZ, CXCL1, DNAJC3, DYNLT1, F13A1 (+32) |
| Ficolin-1-Rich Granule [GO:0101002] | 34/160 | 3.3 | 6.8e-08 | ARPC5, ASAH1, ATP6AP2, COTL1, CR1, CTSB, CTSS, CTSZ, DYNLT1, FCER1G, FTH1, GNS (+22) |
| Lysosome [GO:0005764] | 61/410 | 2.3 | 6.8e-08 | ACP2, ANXA2, ARL8B, ASAH1, ATP13A2, ATP6AP2, ATP6V0B, ATP6V0D1, ATP6V1A, ATP6V1B2, ATP6V1F, ATP6V1G1 (+49) |
| Ficolin-1-Rich Granule Lumen [GO:1904813] | 25/112 | 3.4 | 2.6e-06 | ARPC5, ASAH1, COTL1, CTSB, CTSS, CTSZ, DYNLT1, FTH1, GNS, GSDMD, HSP90AA1, HSP90AB1 (+13) |
| Endosome Membrane [GO:0010008] | 47/314 | 2.3 | 3.2e-06 | ANXA2, ARL8B, ATP13A2, ATP13A3, ATP6AP2, ATP6V0B, ATP6V0D1, ATP6V1A, ATP6V1F, B2M, CD274, CD63 (+35) |
| Secretory Granule Membrane [GO:0030667] | 36/210 | 2.6 | 3.2e-06 | ADGRE5, ALDH3B1, ATP6AP2, B4GALT1, BST2, CD47, CD53, CD63, CD68, CMTM6, CR1, CYBB (+24) |
| Tertiary Granule [GO:0070820] | 25/124 | 3.1 | 1.2e-05 | ASAH1, ATP6AP2, B2M, CD47, CD53, CR1, CTSS, CXCL1, CYBB, CYSTM1, FCER1G, FTH1 (+13) |
| Vacuolar Lumen [GO:0005775] | 23/112 | 3.2 | 2.2e-05 | ANXA2, ASAH1, ATP13A2, CREG1, CTSA, CTSC, CTSL, CTSS, DNAJC3, FTL, FUCA1, GCA (+11) |

**Reactome**

| term | overlap/size | fold | FDR | genes |
|---|---|---|---|---|
| Signaling by Interleukins | 83/335 | 3.8 | 2.1e-24 | ADRM1, ALPK1, ANXA2, ARF1, CASP1, CCL2, CCL3, CCL4, CCR1, CD80, CD86, CDC42 (+71) |
| Antigen processing-Cross Presentation | 36/85 | 6.5 | 3.4e-18 | ADRM1, B2M, CALR, CD14, CTSL, CTSS, CYBB, FCGR1A, HLA-B, HLA-C, HLA-F, LY96 (+24) |
| Neutrophil Degranulation | 78/385 | 3.1 | 2.1e-17 | ADGRE5, ALDH3B1, ANXA2, ARPC5, ASAH1, ATP6AP2, B2M, B4GALT1, BRI3, BST2, CD14, CD47 (+66) |
| ER-Phagosome Pathway | 30/71 | 6.5 | 3.7e-15 | ADRM1, B2M, CALR, CD14, HLA-B, HLA-C, HLA-F, LY96, PDIA3, PSMA2, PSMA3, PSMA4 (+18) |
| Cellular Response to Chemical Stress | 45/162 | 4.3 | 5.6e-15 | ADRM1, ATOX1, BACH1, BLVRA, BLVRB, CCL2, CDKN1A, COX6A1, COX6C, COX7A2, COX7B, COX8A (+33) |
| Proteasome Assembly | 24/50 | 7.4 | 1.3e-13 | ADRM1, POMP, PSMA2, PSMA3, PSMA4, PSMA5, PSMA7, PSMB1, PSMB10, PSMB2, PSMB3, PSMB4 (+12) |
| Nuclear Events Mediated by NFE2L2 | 29/76 | 5.9 | 2.0e-13 | ADRM1, BACH1, CCL2, CUL1, G6PD, IDH1, NFE2L2, PGD, PRDX1, PSMA2, PSMA3, PSMA4 (+17) |
| Oxygen-dependent Proline Hydroxylation of Hypoxia-inducible Factor Alpha | 23/48 | 7.4 | 4.1e-13 | ADRM1, ELOB, ELOC, HIF1A, PSMA2, PSMA3, PSMA4, PSMA5, PSMA7, PSMB1, PSMB2, PSMB3 (+11) |

**KEGG**

| term | overlap/size | fold | FDR | genes |
|---|---|---|---|---|
| Proteasome | 24/43 | 8.6 | 1.7e-15 | ADRM1, POMP, PSMA2, PSMA3, PSMA4, PSMA5, PSMA7, PSMB1, PSMB10, PSMB2, PSMB3, PSMB4 (+12) |
| Parkinson disease | 46/187 | 3.8 | 2.2e-13 | ADRM1, ATP5MC3, ATP5PB, BAX, COX6A1, COX6C, COX7A2, COX7B, COX8A, CYCS, HSPA5, LRRK2 (+34) |
| Amyotrophic lateral sclerosis | 55/269 | 3.1 | 1.3e-12 | ACTB, ADRM1, ANXA11, ATP5MC3, ATP5PB, BAX, C9ORF72, CASP1, COX6A1, COX6C, COX7A2, COX7B (+43) |
| Prion disease | 46/205 | 3.4 | 4.4e-12 | ADRM1, ATP5MC3, ATP5PB, BAX, C1QB, COX6A1, COX6C, COX7A2, COX7B, COX8A, CYBB, CYCS (+34) |
| Phagosome | 32/115 | 4.3 | 5.3e-11 | ACTB, ATP6V0B, ATP6V0D1, ATP6V1A, ATP6V1B2, ATP6V1F, ATP6V1G1, CALR, CD14, CTSL, CTSS, CYBB (+20) |
| Antigen processing and presentation | 21/51 | 6.3 | 8.1e-11 | B2M, CALR, CTSB, CTSL, CTSS, HLA-B, HLA-C, HLA-DMB, HLA-F, HSP90AA1, HSP90AB1, HSPA5 (+9) |
| Pathways of neurodegeneration | 56/327 | 2.6 | 6.9e-10 | ADRM1, ATP2A2, ATP5MC3, ATP5PB, BAX, C9ORF72, COX6A1, COX6C, COX7A2, COX7B, COX8A, CYBB (+44) |
| Lipid and atherosclerosis | 34/156 | 3.3 | 1.0e-08 | BAX, CASP1, CCL2, CCL3, CD14, CD40, CDC42, CXCL1, CYBB, CYCS, ERO1A, HSP90AA1 (+22) |

**Hallmark**

| term | overlap/size | fold | FDR | genes |
|---|---|---|---|---|
| Interferon Gamma Response | 82/181 | 7.0 | 7.3e-48 | APOL6, ARID5B, B2M, BST2, C1S, CASP1, CASP4, CCL2, CD274, CD38, CD40, CD86 (+70) |
| TNF-alpha Signaling via NF-kB | 47/156 | 4.6 | 2.5e-18 | B4GALT1, B4GALT5, BCL3, BIRC3, BTG2, CCL2, CCL4, CD80, CDKN1A, CEBPB, CEBPD, CXCL1 (+35) |
| Interferon Alpha Response | 35/92 | 5.8 | 2.0e-17 | B2M, BST2, C1S, CASP1, CD47, EPSTI1, GBP2, GBP4, HLA-C, IFI30, IFI35, IFIH1 (+23) |
| Allograft Rejection | 40/138 | 4.5 | 3.2e-15 | B2M, BCL3, C2, CCL2, CCL4, CCR1, CD40, CD47, CD80, CD86, CD96, CTSS (+28) |
| Complement | 40/151 | 4.1 | 7.6e-14 | ADAM9, APOBEC3G, ATOX1, C1S, C2, CASP1, CASP4, CASP5, CEBPB, CR1, CTSB, CTSC (+28) |
| Inflammatory Response | 38/151 | 3.9 | 1.8e-12 | ADRM1, ATP2A2, BST2, BTG2, CCL2, CD14, CD40, CD48, CDKN1A, CHST2, CXCL9, CYBB (+26) |
| mTORC1 Signaling | 39/171 | 3.5 | 2.1e-11 | ACTR3, ATP2A2, BTG2, CACYBP, CALR, CDKN1A, CTSC, CXCR4, EDEM1, ERO1A, ETF1, G6PD (+27) |
| Apoptosis | 30/132 | 3.5 | 6.8e-09 | BAX, BCAP31, BIRC3, BTG2, CASP1, CASP4, CD14, CD38, CDKN1A, DNAJA1, DNAJC3, DPYD (+18) |


## ORA: relaxed_down (461 genes)

**GO_MF**

| term | overlap/size | fold | FDR | genes |
|---|---|---|---|---|
| GTPase Regulator Activity [GO:0030695] | 32/324 | 2.4 | 1.4e-03 | ARHGAP15, ARHGAP22, ARHGAP24, ARHGEF12, ARHGEF9, CCDC88A, CYTH3, DENND4A, DENND4C, DEPTOR, DOCK5, EEF1B2 (+20) |
| Guanyl-Nucleotide Exchange Factor Activity [GO:0005085] | 17/156 | 2.7 | 4.7e-02 | ARHGEF12, ARHGEF9, CCDC88A, CYTH3, DENND4A, DENND4C, DEPTOR, DOCK5, EEF1B2, ELMO1, HERC2, PREX1 (+5) |

**KEGG**

| term | overlap/size | fold | FDR | genes |
|---|---|---|---|---|
| Fc epsilon RI signaling pathway | 9/49 | 4.5 | 4.1e-02 | ALOX5, ALOX5AP, FCER1A, INPP5D, MAP2K6, PIK3R1, PLCG2, SOS2, SYK |


## Preranked GSEA (Stouffer z, genes tested in >= 2 groups)

**GO_BP, up in CD inflamed**

| term | NES | FDR | leading edge (first 10) |
|---|---|---|---|
| Negative Regulation of Viral Process [GO:0048525] | 2.39 | 0.0e+00 | STAT1, IFITM3, PLSCR1, ISG20, ZC3HAV1, IFITM2, APOBEC3G, IFI16, BST2, IFIH1 |
| Response to Type II Interferon [GO:0034341] | 2.37 | 0.0e+00 | STAT1, IFITM3, GBP1, GBP5, GBP2, CASP1, IFITM2, GBP4, GCH1, MEFV |
| Response to Cytokine [GO:0034097] | 2.33 | 0.0e+00 | STAT1, IFITM3, TIMP1, PLSCR1, JAK3, JAK2, IFITM2, MMP12, RHOA, GCH1 |
| Cellular Response to Lipopolysaccharide [GO:0071222] | 2.32 | 0.0e+00 | PDE4B, B2M, GBP2, JAK2, PDCD1LG2, CASP1, NR1H3, RHOA, CD274, LYN |
| Response to Interferon-Beta [GO:0035456] | 2.31 | 0.0e+00 | STAT1, IFITM3, PLSCR1, IRF1, IFITM2, MNDA, IFNAR2, IFI16, BST2, XAF1 |
| Proton Transmembrane Transport [GO:1902600] | 2.29 | 0.0e+00 | ATP6V0B, ATP6V1G1, ATP6V1F, TCIRG1, ATP6V1B2, ATP6AP2, ATP6V1A, ATP6V0E1, UCP2, ATP6V0D1 |
| Defense Response to Virus [GO:0051607] | 2.28 | 1.7e-04 | STAT1, IFITM3, STAT2, GBP5, PLSCR1, IRF1, NLRC5, ISG20, GBP2, CASP1 |
| Cellular Response to Cytokine Stimulus [GO:0071345] | 2.25 | 1.5e-04 | STAT1, SOCS3, HIF1A, GBP1, GBP5, IRF1, JAK3, GBP2, STAT3, JAK2 |

**Reactome, up in CD inflamed**

| term | NES | FDR | leading edge (first 10) |
|---|---|---|---|
| Interferon Alpha Beta Signaling | 2.82 | 0.0e+00 | STAT1, SOCS3, IFITM3, PTPN1, STAT2, IRF1, HLA-B, PSMB8, ISG20, GBP2 |
| Interleukin-12 Family Signaling | 2.67 | 0.0e+00 | STAT1, PSME2, SOD2, STAT3, JAK2, CDC42, LMNB1, HNRNPF, GSTO1, CFL1 |
| Neutrophil Degranulation | 2.67 | 0.0e+00 | CTSC, FCGR2A, CTSB, B2M, FTH1, SLC2A3, HLA-B, PLAU, FCER1G, LAMP1 |
| Antigen processing-Cross Presentation | 2.66 | 0.0e+00 | TAP1, FCGR1A, B2M, CTSL, HLA-B, CALR, PSMB3, PSMA2, PSMB2, CYBB |
| Proteasome Assembly | 2.62 | 0.0e+00 | PSME2, PSMB9, PSMB8, POMP, PSMB3, PSMA2, PSMB2, PSMA5, PSMA4, PSMA3 |
| ER-Phagosome Pathway | 2.60 | 0.0e+00 | TAP1, B2M, HLA-B, CALR, PSMB3, PSMA2, PSMB2, PDIA3, PSMA5, PSMA4 |
| Interleukin-12 Signaling | 2.56 | 0.0e+00 | PSME2, SOD2, JAK2, CDC42, LMNB1, HNRNPF, GSTO1, CFL1, LCP1, ANXA2 |
| Signaling by Interleukins | 2.52 | 0.0e+00 | STAT1, SOCS3, PSME2, HIF1A, STAT2, TIMP1, SOD2, IL2RA, JAK3, NLRC5 |

**Hallmark, up in CD inflamed**

| term | NES | FDR | leading edge (first 10) |
|---|---|---|---|
| Interferon Gamma Response | 3.25 | 0.0e+00 | STAT1, LAP3, SOCS3, NAMPT, VAMP5, PSME2, IFITM3, TAP1, UBE2L6, APOL6 |
| Interferon Alpha Response | 2.98 | 0.0e+00 | LAP3, PSME2, IFITM3, TAP1, UBE2L6, PSMB9, IFI30, PARP9, STAT2, PLSCR1 |
| TNF-alpha Signaling via NF-kB | 2.83 | 0.0e+00 | SOCS3, NAMPT, TAP1, PDE4B, CEBPB, SOD2, IRF1, SLC2A3, LITAF, HBEGF |
| Complement | 2.69 | 0.0e+00 | LAP3, PSMB9, CTSC, CTSB, CEBPB, TIMP1, PLSCR1, IRF1, CTSL, C2 |
| mTORC1 Signaling | 2.60 | 0.0e+00 | NAMPT, CTSC, IFI30, SLC2A3, CALR, TFRC, PPA1, PRDX1, HSPA5, PSMA4 |
| Allograft Rejection | 2.53 | 0.0e+00 | STAT1, TAP1, HIF1A, SRGN, TIMP1, IL2RA, B2M, C2, GBP2, JAK2 |
| IL-6/JAK/STAT3 Signaling | 2.45 | 0.0e+00 | STAT1, SOCS3, PTPN1, STAT2, IL2RA, IRF1, PIM1, STAT3, CXCL1, GRB2 |
| Inflammatory Response | 2.43 | 0.0e+00 | NAMPT, HIF1A, PDE4B, TIMP1, IRF1, HBEGF, CYBB, SLC31A2, PLAUR, TNFSF10 |

**KEGG, up in CD inflamed**

| term | NES | FDR | leading edge (first 10) |
|---|---|---|---|
| Proteasome | 2.62 | 0.0e+00 | PSME2, PSMB9, PSMB8, POMP, PSMB3, PSMA2, PSMB2, PSMA5, PSMA4, PSMA3 |
| Phagosome | 2.46 | 0.0e+00 | FCGR3A, TAP1, FCGR2A, FCGR1A, CTSL, HLA-B, LAMP1, CALR, ATP6V0B, TFRC |
| Parkinson disease | 2.43 | 0.0e+00 | UBE2L6, PSMB3, PSMA2, PSMB2, PSMA5, HSPA5, PSMA4, PSMA3, TXN, PSMA7 |
| Oxidative phosphorylation | 2.40 | 0.0e+00 | ATP6V0B, PPA1, ATP6V1G1, ATP6V1F, TCIRG1, ATP6V1B2, NDUFC2, NDUFV2, ATP6V1A, ATP6V0E1 |
| Antigen processing and presentation | 2.40 | 0.0e+00 | PSME2, TAP1, CTSB, IFI30, B2M, CTSL, HLA-B, CALR, PDIA3, HSPA5 |
| Prion disease | 2.35 | 0.0e+00 | PSMB3, PSMA2, PSMB2, CYBB, PSMA5, HSPA5, PSMA4, PSMA3, PSMA7, NCF2 |
| Amyotrophic lateral sclerosis | 2.32 | 0.0e+00 | PSMB3, PSMA2, PSMB2, CASP1, PSMA5, NRG1, HSPA5, PSMA4, PSMA3, PSMA7 |
| Protein processing in endoplasmic reticulum | 2.31 | 0.0e+00 | CALR, DNAJC3, PDIA3, CUL1, HSPA5, DNAJB11, DNAJA1, PDIA4, PDIA6, SEC61B |
