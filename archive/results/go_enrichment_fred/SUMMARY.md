# GO / pathway enrichment: Frederick Stage 05 limma-voom, inflamed_vs_healthy, labels Macrophages ITGA4+, Macrophages CD163-hi, Macrophages CD163-lo; Discovery and Replication fitted separately

- Gene lists: strict = replicated.tsv (FDR < 0.05 in both cohorts, same direction); relaxed = Discovery FDR < 0.05 and same sign in Replication; genes discordant between labels dropped.
- Background: 9412 genes tested in at least one of these models.
- DE significance: padj < 0.05; enrichment FDR < 0.05 (one-sided hypergeometric, BH per library and gene list); set size 10-500 after intersecting with background.
- Artefact filter: ON (Ig, ribosomal, MT-, REG1A/REG ambient, IL7R, immediate-early FOS/JUN/IER2/EGR1...)
- Removed from gene lists: EGR1, IGHA1, IGKC, IGLC2, MT-CYB, MT-ND1, RPL10, RPL10A, RPL11, RPL13, RPL13A, RPL14, RPL15, RPL18, RPL18A, RPL19, RPL21, RPL22, RPL23A, RPL24, RPL26, RPL27, RPL27A, RPL28, RPL29, RPL3, RPL30, RPL31, RPL32, RPL34, RPL35, RPL35A, RPL36, RPL36AL, RPL37, RPL37A, RPL41, RPL5, RPL6, RPL7, RPL7A, RPL8, RPL9, RPLP1, RPS12, RPS14, RPS15, RPS15A, RPS16, RPS18, RPS19, RPS2, RPS23, RPS24, RPS25, RPS27, RPS27A, RPS3, RPS3A, RPS4X, RPS5, RPS6, RPS7, RPS8, RPS9, RPSA

## Gene lists

| list | n |
|---|---|
| strict_up | 172 |
| strict_down | 126 |
| strict_all | 298 |
| relaxed_up | 423 |
| relaxed_down | 360 |
| relaxed_all | 783 |

## ORA: strict_up (172 genes)

**GO_BP**

| term | overlap/size | fold | FDR | genes |
|---|---|---|---|---|
| Response to Type II Interferon [GO:0034341] | 8/41 | 10.7 | 1.2e-03 | GBP1, GBP2, GBP4, GBP5, GCH1, IFITM3, MEFV, STAT1 |
| Response to Interferon-Beta [GO:0035456] | 6/20 | 16.4 | 1.2e-03 | AIM2, IFITM3, IRF1, MNDA, PLSCR1, STAT1 |
| Negative Regulation of Lymphocyte Proliferation [GO:0050672] | 6/27 | 12.2 | 5.6e-03 | CD274, CD80, CEBPB, CR1, MNDA, PDCD1LG2 |
| Negative Regulation of T Cell Activation [GO:0050868] | 6/31 | 10.6 | 9.1e-03 | CD274, CD80, CEBPB, CR1, JAK3, PDCD1LG2 |
| Defense Response to Virus [GO:0051607] | 11/130 | 4.6 | 9.1e-03 | AIM2, GBP2, GBP5, IFIH1, IFIT5, IFITM3, IRF1, NLRC5, PLSCR1, STAT1, STAT2 |
| Cellular Response to Type II Interferon [GO:0071346] | 6/33 | 9.9 | 9.1e-03 | GBP1, GBP2, GBP4, GBP5, IRF1, STAT1 |
| Response to Cytokine [GO:0034097] | 9/87 | 5.7 | 9.1e-03 | CD274, GCH1, IFITM3, JAK3, MEFV, MMP12, PLSCR1, RHOA, STAT1 |
| Regulation of Protein Processing [GO:0070613] | 4/11 | 19.9 | 9.2e-03 | LRRK2, PLAU, PLAUR, RUNX1 |

**GO_CC**

| term | overlap/size | fold | FDR | genes |
|---|---|---|---|---|
| Lysosome [GO:0005764] | 19/371 | 2.8 | 1.1e-02 | ATP13A2, ATP6V1A, ATP6V1G1, CTSA, CTSB, CTSC, CTSZ, DRAM1, IFI30, IFITM3, LAMP1, LAMP5 (+7) |
| Cytoplasmic Vesicle Membrane [GO:0030659] | 15/288 | 2.9 | 2.3e-02 | ATP6V1A, C5AR1, CR1, DYSF, FCGR2A, IGF2R, LAMP1, LAMP5, LYN, MMP12, RAB1A, RHOA (+3) |
| Collagen-Containing Extracellular Matrix [GO:0062023] | 8/93 | 4.7 | 2.3e-02 | CTSB, CTSC, CTSZ, F13A1, ICAM1, PLSCR1, SDC3, SERPING1 |
| Early Endosome [GO:0005769] | 12/213 | 3.1 | 3.0e-02 | CD274, DYSF, FCGR1A, IFITM3, IGF2R, LAMP5, MMP12, OSBPL6, PTPN1, RAB20, VAC14, WDFY1 |
| Early Endosome Membrane [GO:0031901] | 7/80 | 4.8 | 3.0e-02 | CD274, FCGR1A, IFITM3, LAMP5, LITAF, OSBPL6, VAC14 |
| Lytic Vacuole [GO:0000323] | 10/166 | 3.3 | 3.2e-02 | ATP13A2, CTSA, CTSB, CTSC, CTSZ, DRAM1, IFI30, LAMP1, LRRK2, MFSD1 |
| Exocytic Vesicle Membrane [GO:0099501] | 4/25 | 8.8 | 3.2e-02 | ATP6V1G1, DTNBP1, DYSF, MYOF |
| Lysosomal Lumen [GO:0043202] | 5/44 | 6.2 | 3.2e-02 | ATP13A2, CTSA, CTSB, IFI30, SDC3 |

**Reactome**

| term | overlap/size | fold | FDR | genes |
|---|---|---|---|---|
| Interferon Gamma Signaling | 10/72 | 7.6 | 8.1e-04 | FCGR1A, GBP1, GBP2, GBP4, GBP5, ICAM1, IFI30, IRF1, PTPN1, STAT1 |
| Interferon Signaling | 15/198 | 4.1 | 2.0e-03 | FCGR1A, GBP1, GBP2, GBP4, GBP5, ICAM1, IFI30, IFIT5, IFITM3, IRF1, PSMB8, PTPN1 (+3) |
| Interferon Alpha Beta Signaling | 8/56 | 7.8 | 3.0e-03 | GBP2, IFIT5, IFITM3, IRF1, PSMB8, PTPN1, STAT1, STAT2 |
| Signaling by Interleukins | 18/308 | 3.2 | 4.0e-03 | ALPK1, CD80, F13A1, ICAM1, IL2RA, IL4R, JAK3, LMNB1, LYN, NLRC5, PIM1, PSMA2 (+6) |
| FCGR Activation | 4/10 | 21.9 | 5.2e-03 | FCGR1A, FCGR2A, FCGR3A, LYN |

**KEGG**

| term | overlap/size | fold | FDR | genes |
|---|---|---|---|---|
| NOD-like receptor signaling pathway | 12/126 | 5.2 | 8.7e-04 | AIM2, CTSB, GBP1, GBP2, GBP4, GBP5, MEFV, NAMPT, RHOA, RIPK2, STAT1, STAT2 |
| Complement and coagulation cascades | 6/31 | 10.6 | 2.5e-03 | C5AR1, CR1, F13A1, PLAU, PLAUR, SERPING1 |
| Proteasome | 6/43 | 7.6 | 1.0e-02 | POMP, PSMA2, PSMA4, PSMB8, PSMB9, PSME2 |
| Phagosome | 9/107 | 4.6 | 1.0e-02 | ATP6V1A, ATP6V1G1, FCGR1A, FCGR2A, FCGR3A, LAMP1, TAP1, TAP2, TFRC |
| Primary immunodeficiency | 4/18 | 12.2 | 1.5e-02 | CD40, JAK3, TAP1, TAP2 |
| Systemic lupus erythematosus | 5/34 | 8.0 | 1.7e-02 | CD40, CD80, FCGR1A, FCGR2A, FCGR3A |
| Staphylococcus aureus infection | 5/38 | 7.2 | 2.3e-02 | C5AR1, FCGR1A, FCGR2A, FCGR3A, ICAM1 |
| Tuberculosis | 9/131 | 3.8 | 2.3e-02 | CEBPB, CR1, FCGR1A, FCGR2A, FCGR3A, LAMP1, RHOA, RIPK2, STAT1 |

**Hallmark**

| term | overlap/size | fold | FDR | genes |
|---|---|---|---|---|
| Interferon Gamma Response | 32/171 | 10.2 | 3.7e-22 | APOL6, CD274, CD40, FCGR1A, GBP4, GCH1, ICAM1, IFI30, IFIH1, IFITM3, IL4R, IRF1 (+20) |
| Interferon Alpha Response | 17/85 | 10.9 | 3.5e-12 | GBP2, GBP4, IFI30, IFIH1, IFITM3, IL4R, IRF1, LAP3, PARP9, PLSCR1, PSMB8, PSMB9 (+5) |
| TNF-alpha Signaling via NF-kB | 17/131 | 7.1 | 3.3e-09 | BHLHE40, CD80, CEBPB, DRAM1, GCH1, ICAM1, IFIH1, IRF1, LITAF, NAMPT, NFKBIE, PDE4B (+5) |
| Complement | 17/136 | 6.8 | 4.5e-09 | ATOX1, CEBPB, CR1, CTSB, CTSC, GPD2, IRF1, LAP3, LYN, ME1, MMP12, PIM1 (+5) |
| Inflammatory Response | 14/123 | 6.2 | 4.7e-07 | C5AR1, CD40, GCH1, ICAM1, IL4R, IRF1, LYN, MEFV, NAMPT, PDE4B, PLAUR, RIPK2 (+2) |
| Allograft Rejection | 12/124 | 5.3 | 2.1e-05 | CD40, CD80, GBP2, ICAM1, IL2RA, IL4R, LYN, RIPK2, SRGN, STAT1, TAP1, TAP2 |
| mTORC1 Signaling | 12/155 | 4.2 | 1.8e-04 | BHLHE40, CTSC, IFI30, ME1, NAMPT, PPA1, PRDX1, PSMA4, RAB1A, SKAP2, STARD4, TFRC |
| IL-2/STAT5 Signaling | 10/133 | 4.1 | 9.7e-04 | BHLHE40, CTSZ, GBP4, IFITM3, IGF2R, IL2RA, IL4R, NFKBIZ, PIM1, PLSCR1 |


## ORA: strict_down (126 genes)

No terms at FDR < cutoff.

## ORA: relaxed_up (423 genes)

**GO_BP**

| term | overlap/size | fold | FDR | genes |
|---|---|---|---|---|
| Response to Interferon-Beta [GO:0035456] | 8/20 | 8.9 | 2.1e-03 | AIM2, IFITM2, IFITM3, IFNAR2, IRF1, MNDA, PLSCR1, STAT1 |
| Cellular Response to Cytokine Stimulus [GO:0071345] | 23/169 | 3.0 | 2.1e-03 | AIM2, CASP1, CCR1, DAPK1, GAS6, GBP1, GBP2, GBP5, HAX1, HIF1A, IFITM2, IFNAR2 (+11) |
| Response to Type II Interferon [GO:0034341] | 10/41 | 5.4 | 6.7e-03 | CASP1, DAPK1, GBP1, GBP2, GBP5, GCH1, IFITM2, IFITM3, MEFV, STAT1 |
| Positive Regulation of Inflammatory Response [GO:0050729] | 13/71 | 4.1 | 6.7e-03 | AIM2, CASP1, GBP1, GBP2, GBP5, IFI35, IL1B, LGALS3, LILRA5, MEFV, MGST2, NFKBIZ (+1) |
| Positive Regulation of Defense Response [GO:0031349] | 14/82 | 3.8 | 6.7e-03 | AIM2, AKIRIN2, CASP1, EMILIN2, GBP5, IFI35, IL1B, LGALS3, LILRA5, MEFV, MGST2, NFKBIZ (+2) |
| Defense Response to Virus [GO:0051607] | 18/130 | 3.1 | 7.3e-03 | AIM2, CASP1, CGAS, CXCL10, GBP2, GBP5, IFIH1, IFIT5, IFITM2, IFITM3, IFNAR2, IRF1 (+6) |
| Cellular Response to Lipopolysaccharide [GO:0071222] | 13/75 | 3.9 | 7.5e-03 | CASP1, CD274, CD80, CXCL10, CXCL9, GBP2, IL1B, LYN, PDCD1LG2, PDE4B, PTPN22, RHOA (+1) |
| Cellular Response to Interferon-Beta [GO:0035458] | 6/15 | 8.9 | 7.5e-03 | AIM2, IFITM2, IFNAR2, IRF1, MNDA, STAT1 |

**GO_MF**

| term | overlap/size | fold | FDR | genes |
|---|---|---|---|---|
| Receptor Ligand Activity [GO:0048018] | 13/80 | 3.6 | 2.0e-02 | CD274, CD80, CXCL10, CXCL9, GAS6, HSPA8, IL1B, LGALS3, METRNL, NECTIN2, NRG1, RIPK2 (+1) |
| Cholesterol Binding [GO:0015485] | 7/30 | 5.2 | 4.7e-02 | OSBPL6, SCARB2, SOAT1, STARD3NL, STARD4, TSPO, VDAC1 |
| Protein Homodimerization Activity [GO:0042803] | 32/377 | 1.9 | 4.7e-02 | BHLHE40, CEBPB, CGAS, CST7, GALM, GBP1, GBP2, GBP5, GCA, GCH1, GSTM4, GYG1 (+20) |
| Transition Metal Ion Binding [GO:0046914] | 25/270 | 2.1 | 4.7e-02 | ACE, ATOX1, ATP13A2, CALR, ENPP2, FBXL5, GCH1, GYG1, IFIH1, KPNB1, LITAF, MEFV (+13) |
| Ubiquitin-Like Protein Ligase Binding [GO:0044389] | 21/213 | 2.2 | 4.7e-02 | BAG5, CALR, CD40, CUL1, HIF1A, HSP90AA1, HSP90AB1, HSPA5, HSPA8, HSPD1, PARP9, PML (+9) |

**GO_CC**

| term | overlap/size | fold | FDR | genes |
|---|---|---|---|---|
| Secretory Granule Lumen [GO:0034774] | 33/211 | 3.5 | 6.3e-08 | CNN2, CSNK2B, CTSA, CTSC, CTSZ, DNAJC3, DYNLT1, F13A1, FERMT3, FUCA1, FUCA2, GAS6 (+21) |
| Vacuolar Lumen [GO:0005775] | 18/97 | 4.1 | 3.0e-05 | ATP13A2, CTSA, CTSC, DNAJC3, FUCA1, FUCA2, GCA, GYG1, HEXB, HSP90AA1, HSPA8, IFI30 (+6) |
| Ficolin-1-Rich Granule [GO:0101002] | 23/157 | 3.3 | 3.9e-05 | CR1, CSNK2B, CTSB, CTSZ, DYNLT1, GYG1, HSP90AA1, HSP90AB1, HSPA8, IDH1, ITGAX, KPNB1 (+11) |
| Collagen-Containing Extracellular Matrix [GO:0062023] | 17/93 | 4.1 | 4.0e-05 | COL23A1, CTSB, CTSC, CTSZ, EMILIN2, F13A1, HNRNPM, HSP90B1, ICAM1, LGALS3, LGALS3BP, PKM (+5) |
| Lysosomal Lumen [GO:0043202] | 11/44 | 5.6 | 1.3e-04 | ATP13A2, CTSA, CTSB, FUCA1, GYG1, HEXB, HSP90AA1, HSPA8, IFI30, SCARB2, SDC3 |
| Ficolin-1-Rich Granule Lumen [GO:1904813] | 17/111 | 3.4 | 3.3e-04 | CSNK2B, CTSB, CTSZ, DYNLT1, GYG1, HSP90AA1, HSP90AB1, HSPA8, IDH1, KPNB1, MNDA, PKM (+5) |
| Lysosome [GO:0005764] | 36/371 | 2.2 | 3.3e-04 | ACE, ARL8B, ATP13A2, ATP6V0B, ATP6V1A, ATP6V1B2, ATP6V1G1, CST7, CTSA, CTSB, CTSC, CTSZ (+24) |
| Early Endosome Membrane [GO:0031901] | 14/80 | 3.9 | 3.3e-04 | ARL8B, ATP13A3, CD274, CMTM6, DNAJC13, FCGR1A, IFITM3, LAMP5, LITAF, OSBPL6, RAB31, SNX8 (+2) |

**Reactome**

| term | overlap/size | fold | FDR | genes |
|---|---|---|---|---|
| Signaling by Interleukins | 45/308 | 3.3 | 1.8e-09 | ALPK1, CAPZA1, CASP1, CCR1, CD80, CFL1, CNN2, CUL1, CXCL10, F13A1, GRB2, HIF1A (+33) |
| Neutrophil Degranulation | 48/370 | 2.9 | 1.2e-08 | C5AR1, CMTM6, CNN2, CR1, CSNK2B, CTSA, CTSB, CTSC, CTSZ, CYBB, DGAT1, DNAJC13 (+36) |
| Proteasome Assembly | 16/50 | 7.1 | 1.0e-07 | POMP, PSMA2, PSMA3, PSMA4, PSMA5, PSMB10, PSMB2, PSMB3, PSMB8, PSMB9, PSMC2, PSMC3 (+4) |
| Cellular Responses to Stress | 54/483 | 2.5 | 1.0e-07 | ATF5, ATOX1, ATP6V0B, ATP6V1A, ATP6V1B2, ATP6V1G1, BACH1, BAG5, CALR, CAPZA1, CARM1, CDC26 (+42) |
| The Role of GTSE1 in G2 M Progression After G2 Checkpoint | 15/45 | 7.4 | 1.2e-07 | HSP90AA1, HSP90AB1, PSMA2, PSMA3, PSMA4, PSMA5, PSMB2, PSMB3, PSMC2, PSMC3, PSMD1, PSMD14 (+3) |
| Antigen processing-Cross Presentation | 19/85 | 5.0 | 9.6e-07 | CALR, CYBB, FCGR1A, NCF2, PDIA3, PSMA2, PSMA3, PSMA4, PSMA5, PSMB2, PSMB3, PSMC2 (+7) |
| Nuclear Events Mediated by NFE2L2 | 16/70 | 5.1 | 9.9e-06 | BACH1, CUL1, IDH1, ME1, PGD, PRDX1, PSMA2, PSMA3, PSMA4, PSMA5, PSMB2, PSMB3 (+4) |
| ER-Phagosome Pathway | 16/71 | 5.0 | 1.1e-05 | CALR, PDIA3, PSMA2, PSMA3, PSMA4, PSMA5, PSMB2, PSMB3, PSMC2, PSMC3, PSMD1, PSMD14 (+4) |

**KEGG**

| term | overlap/size | fold | FDR | genes |
|---|---|---|---|---|
| Proteasome | 16/43 | 8.3 | 5.2e-09 | POMP, PSMA2, PSMA3, PSMA4, PSMA5, PSMB10, PSMB2, PSMB3, PSMB8, PSMB9, PSMC2, PSMC3 (+4) |
| Phagosome | 22/107 | 4.6 | 2.1e-07 | ACTB, ATP6V0B, ATP6V1A, ATP6V1B2, ATP6V1G1, CALR, CYBB, FCGR1A, FCGR2A, FCGR3A, LAMP1, M6PR (+10) |
| NOD-like receptor signaling pathway | 20/126 | 3.5 | 7.2e-05 | AIM2, CASP1, CTSB, CYBB, GBP1, GBP2, GBP5, HSP90AA1, HSP90AB1, IFNAR2, IL1B, MCU (+8) |
| Prion disease | 25/188 | 3.0 | 7.2e-05 | CSNK2B, CYBB, CYCS, HSPA5, HSPA8, IL1B, MCU, NCF2, NDUFA3, PPIF, PSMA2, PSMA3 (+13) |
| Antigen processing and presentation | 12/51 | 5.2 | 1.1e-04 | CALR, CTSB, HSP90AA1, HSP90AB1, HSPA5, HSPA8, IFI30, PDIA3, PSME2, PSME3, TAP1, TAP2 |
| Epstein-Barr virus infection | 21/159 | 2.9 | 4.0e-04 | BCL2L11, CALR, CD40, CXCL10, CYCS, DDB2, ICAM1, IFNAR2, JAK3, LYN, NFKBIE, PDIA3 (+9) |
| Parkinson disease | 22/177 | 2.8 | 5.4e-04 | CYCS, HSPA5, LRRK2, MCU, NDUFA3, PPIF, PSMA2, PSMA3, PSMA4, PSMA5, PSMB2, PSMB3 (+10) |
| Spinocerebellar ataxia | 16/105 | 3.4 | 5.4e-04 | ATP2A2, CYCS, MCU, PPIF, PSMA2, PSMA3, PSMA4, PSMA5, PSMB2, PSMB3, PSMC2, PSMC3 (+4) |

**Hallmark**

| term | overlap/size | fold | FDR | genes |
|---|---|---|---|---|
| Interferon Gamma Response | 47/171 | 6.1 | 4.0e-23 | APOL6, CASP1, CD274, CD40, CXCL10, CXCL9, FCGR1A, GCH1, HIF1A, ICAM1, IFI30, IFI35 (+35) |
| mTORC1 Signaling | 33/155 | 4.7 | 9.1e-13 | ACTR3, ATP2A2, BHLHE40, CALR, CTSC, DAPP1, EDEM1, ELOVL5, ETF1, HSP90B1, HSPA5, HSPD1 (+21) |
| Interferon Alpha Response | 24/85 | 6.3 | 2.9e-12 | CASP1, CXCL10, GBP2, IFI30, IFI35, IFIH1, IFITM2, IFITM3, IL4R, IRF1, LAP3, LGALS3BP (+12) |
| Complement | 25/136 | 4.1 | 1.7e-08 | ATOX1, CASP1, CEBPB, CR1, CTSB, CTSC, GCA, GPD2, GRB2, HSPA5, IRF1, LAP3 (+13) |
| Allograft Rejection | 23/124 | 4.1 | 5.2e-08 | BCL3, CCR1, CD40, CD80, CXCL9, EIF4G3, GBP2, GPR65, HIF1A, ICAM1, IFNAR2, IL1B (+11) |
| TNF-alpha Signaling via NF-kB | 23/131 | 3.9 | 1.3e-07 | B4GALT5, BCL3, BHLHE40, CD80, CEBPB, CXCL10, DRAM1, GCH1, ICAM1, IFIH1, IL1B, IRF1 (+11) |
| Inflammatory Response | 22/123 | 4.0 | 1.6e-07 | ATP2A2, C5AR1, CD40, CXCL10, CXCL9, CYBB, GCH1, HIF1A, ICAM1, IL1B, IL4R, IRF1 (+10) |
| IL-6/JAK/STAT3 Signaling | 14/66 | 4.7 | 6.3e-06 | CCR1, CXCL10, CXCL9, GRB2, HAX1, IL1B, IL2RA, IL2RG, IL4R, IRF1, PIM1, PTPN1 (+2) |


## ORA: relaxed_down (360 genes)

**Reactome**

| term | overlap/size | fold | FDR | genes |
|---|---|---|---|---|
| L13a-mediated Translational Silencing of Ceruloplasmin Expression | 7/25 | 7.3 | 2.5e-02 | EIF3D, EIF3E, EIF3G, EIF4A2, EIF4B, FAU, UBA52 |
| GTP Hydrolysis and Joining of the 60S Ribosomal Subunit | 7/26 | 7.0 | 2.5e-02 | EIF3D, EIF3E, EIF3G, EIF4A2, EIF4B, FAU, UBA52 |
| Formation of a Pool of Free 40S Subunits | 5/15 | 8.7 | 4.0e-02 | EIF3D, EIF3E, EIF3G, FAU, UBA52 |
| Cap-dependent Translation Initiation | 7/33 | 5.5 | 4.0e-02 | EIF3D, EIF3E, EIF3G, EIF4A2, EIF4B, FAU, UBA52 |
| Eukaryotic Translation Initiation | 7/33 | 5.5 | 4.0e-02 | EIF3D, EIF3E, EIF3G, EIF4A2, EIF4B, FAU, UBA52 |
| Ribosomal Scanning and Start Codon Recognition | 6/24 | 6.5 | 4.0e-02 | EIF3D, EIF3E, EIF3G, EIF4A2, EIF4B, FAU |
| Translation Initiation Complex Formation | 6/24 | 6.5 | 4.0e-02 | EIF3D, EIF3E, EIF3G, EIF4A2, EIF4B, FAU |
| mRNA Activation Upon Binding of the Cap-Binding Complex and eIFs, and Subsequent Binding to 43S | 6/25 | 6.3 | 4.5e-02 | EIF3D, EIF3E, EIF3G, EIF4A2, EIF4B, FAU |


## Preranked GSEA (Stouffer z across fits, genes tested in >= 2 fits)

**GO_BP, up in CD inflamed**

| term | NES | FDR | leading edge (first 10) |
|---|---|---|---|
| Negative Regulation of Viral Process [GO:0048525] | 2.39 | 0.0e+00 | STAT1, IFITM3, PLSCR1, IFITM2, IFIH1, APOBEC3G, ZC3HAV1, IFIT5, FAM111A, IFI16 |
| Negative Regulation of Viral Genome Replication [GO:0045071] | 2.31 | 0.0e+00 | IFITM3, PLSCR1, IFITM2, IFIH1, APOBEC3G, ZC3HAV1, IFIT5, FAM111A, IFI16, APOBEC3C |
| Negative Regulation of Innate Immune Response [GO:0045824] | 2.28 | 3.7e-04 | NLRC5, STAT2, SERPING1, NMI, TRAFD1, CR1, SAMHD1, PTPN6, USP15, PTPN2 |
| Response to Interferon-Beta [GO:0035456] | 2.28 | 5.6e-04 | STAT1, IFITM3, IRF1, PLSCR1, MNDA, IFITM2, IFNAR2, NDUFA13, AIM2, IFI16 |
| Response to Cytokine [GO:0034097] | 2.26 | 6.7e-04 | STAT1, IFITM3, PLSCR1, JAK3, CD274, GCH1, MMP12, IFITM2, MEFV, JAK2 |
| Proton Transmembrane Transport [GO:1902600] | 2.26 | 5.6e-04 | ATP6V1A, ATP6V0B, ATP6V1G1, ATP6V1B2, TCIRG1, ATP6AP2, ATP1B1, ATP6V1F, UCP2, ATP6V0E1 |
| Cell Surface Receptor Signaling Pathway via JAK-STAT [GO:0007259] | 2.26 | 4.8e-04 | STAT1, JAK3, STAT2, STAT3, CD40, JAK2, NMI, CSF2RB, IFNAR2, STAT4 |
| Response to Type II Interferon [GO:0034341] | 2.25 | 4.2e-04 | STAT1, GBP1, IFITM3, GBP2, GBP5, GBP4, GCH1, IFITM2, MEFV, CASP1 |

**Reactome, up in CD inflamed**

| term | NES | FDR | leading edge (first 10) |
|---|---|---|---|
| Proteasome Assembly | 2.74 | 0.0e+00 | PSME2, PSMB9, PSMB8, PSMA4, POMP, PSMA2, PSMB2, PSMA3, PSMB10, PSMC2 |
| Antigen processing-Cross Presentation | 2.65 | 0.0e+00 | TAP1, FCGR1A, PSMA4, B2M, CALR, PSMA2, HLA-B, TAP2, PSMB2, CYBB |
| Interferon Alpha Beta Signaling | 2.62 | 0.0e+00 | STAT1, IFITM3, IRF1, PTPN1, PSMB8, GBP2, STAT2, IFITM2, HLA-B, IFI35 |
| Cross-presentation of Soluble Exogenous Antigens (Endosomes) | 2.59 | 0.0e+00 | FCGR1A, PSMA4, PSMA2, PSMB2, MRC1, PSMA3, PSMC2, PSMB3, PSMD12, PSMA7 |
| ER-Phagosome Pathway | 2.57 | 0.0e+00 | TAP1, PSMA4, B2M, CALR, PSMA2, HLA-B, TAP2, PSMB2, PDIA3, PSMA3 |
| Regulation of Ornithine Decarboxylase (ODC) | 2.50 | 0.0e+00 | PSMA4, PSMA2, PSMB2, PSMA3, PSMC2, PSMB3, PSMD12, PSMA7, PSMA5, PSMC3 |
| Vif-mediated Degradation of APOBEC3G | 2.48 | 0.0e+00 | PSMA4, PSMA2, PSMB2, APOBEC3G, PSMA3, PSMC2, PSMB3, PSMD12, PSMA7, PSMA5 |
| Neutrophil Degranulation | 2.45 | 0.0e+00 | CTSC, CTSB, LAMP1, FCGR2A, CMTM6, B2M, MNDA, PLAU, PLAC8, PSMA2 |

**Reactome, down in CD inflamed**

| term | NES | FDR | leading edge (first 10) |
|---|---|---|---|
| L13a-mediated Translational Silencing of Ceruloplasmin Expression | -2.09 | 1.9e-02 | EIF4A2, EIF3E, EIF3L, EIF4B, EIF3D, EIF3G, EIF3H, UBA52, PABPC1, EIF3F |
| Formation of a Pool of Free 40S Subunits | -2.05 | 1.5e-02 | EIF3E, EIF3L, EIF3D, EIF3G, EIF3H, UBA52, EIF3F, FAU |
| Translation Initiation Complex Formation | -2.02 | 1.7e-02 | EIF4A2, EIF3E, EIF3L, EIF4B, EIF3D, EIF3G, EIF3H, PABPC1, EIF3F, FAU |
| GTP Hydrolysis and Joining of the 60S Ribosomal Subunit | -2.01 | 1.4e-02 | EIF4A2, EIF3E, EIF3L, EIF4B, EIF3D, EIF3G, EIF3H, UBA52, EIF3F, FAU |
| Cap-dependent Translation Initiation | -1.93 | 3.0e-02 | EIF4A2, EIF3E, EIF3L, EIF4B, EIF3D, EIF3G, EIF3H, UBA52, PABPC1, EIF3F |
| Eukaryotic Translation Initiation | -1.93 | 3.0e-02 | EIF4A2, EIF3E, EIF3L, EIF4B, EIF3D, EIF3G, EIF3H, UBA52, PABPC1, EIF3F |
| Ribosomal Scanning and Start Codon Recognition | -1.92 | 2.7e-02 | EIF4A2, EIF3E, EIF3L, EIF4B, EIF3D, EIF3G, EIF3H, EIF3F, FAU |
| mRNA Activation Upon Binding of the Cap-Binding Complex and eIFs, and Subsequent Binding to 43S | -1.89 | 3.5e-02 | EIF4A2, EIF3E, EIF3L, EIF4B, EIF3D, EIF3G, EIF3H, PABPC1, EIF3F, FAU |

**Hallmark, up in CD inflamed**

| term | NES | FDR | leading edge (first 10) |
|---|---|---|---|
| Interferon Gamma Response | 3.43 | 0.0e+00 | STAT1, LAP3, UBE2L6, VAMP5, IFITM3, APOL6, PSME2, IRF1, PTPN1, PSMB9 |
| Interferon Alpha Response | 3.16 | 0.0e+00 | LAP3, UBE2L6, IFITM3, PSME2, IRF1, PSMB9, TAP1, PARP9, PSMB8, GBP2 |
| Complement | 2.70 | 0.0e+00 | LAP3, CTSC, CTSB, IRF1, PSMB9, PLSCR1, CEBPB, PLA2G7, C2, MMP12 |
| mTORC1 Signaling | 2.67 | 0.0e+00 | CTSC, NAMPT, PSMA4, IFI30, CALR, TFRC, MTHFD2, BHLHE40, SLC2A3, PRDX1 |
| Allograft Rejection | 2.53 | 0.0e+00 | STAT1, IL2RA, TAP1, HIF1A, GBP2, CD80, SRGN, B2M, C2, LYN |
| TNF-alpha Signaling via NF-kB | 2.40 | 0.0e+00 | IRF1, TAP1, NAMPT, LITAF, PDE4B, CD80, CEBPB, GCH1, PLAU, RIPK2 |
| Inflammatory Response | 2.27 | 0.0e+00 | IRF1, NAMPT, HIF1A, PDE4B, SLC31A2, GCH1, LYN, MEFV, RIPK2, CD40 |
| Oxidative Phosphorylation | 2.20 | 0.0e+00 | ATP6V0B, ATP6V1G1, ECHS1, TCIRG1, COX8A, ATP1B1, ATP6V1F, TIMM8B, IDH1, NDUFV2 |

**KEGG, up in CD inflamed**

| term | NES | FDR | leading edge (first 10) |
|---|---|---|---|
| Proteasome | 2.79 | 0.0e+00 | PSME2, PSMB9, PSMB8, PSMA4, POMP, PSMA2, PSMB2, PSMA3, PSMB10, PSMC2 |
| Phagosome | 2.47 | 0.0e+00 | FCGR3A, LAMP1, FCGR2A, TAP1, FCGR1A, CALR, ATP6V1A, TFRC, HLA-B, TAP2 |
| Antigen processing and presentation | 2.39 | 0.0e+00 | PSME2, CTSB, TAP1, IFI30, B2M, CALR, HLA-B, TAP2, PDIA3, CTSL |
| Lysosome | 2.36 | 0.0e+00 | CTSC, CTSB, LAMP1, LITAF, GNPTAB, ACP5, CTSA, IGF2R, ATP6V0B, SCARB2 |
| Parkinson disease | 2.28 | 0.0e+00 | UBE2L6, PSMA4, PSMA2, PSMB2, PSMA3, HSPA5, PSMC2, LRRK2, PSMB3, TUBA1B |
| Oxidative phosphorylation | 2.26 | 0.0e+00 | ATP6V1A, ATP6V0B, ATP6V1G1, ATP6V1B2, PPA1, TCIRG1, COX8A, ATP6V1F, NDUFV2, NDUFA13 |
| Prion disease | 2.22 | 0.0e+00 | PSMA4, PSMA2, PSMB2, CYBB, NCF2, PSMA3, HSPA5, PSMC2, PSMB3, TUBA1B |
| Rheumatoid arthritis | 2.15 | 3.2e-04 | CD80, TNFSF13B, ACP5, ATP6V1A, ATP6V0B, CTSL, CD86, ATP6V1G1, ATP6V1B2, ICAM1 |
