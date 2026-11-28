# GO comparison: Szonja (ClawBio DESeq2) vs Frederick (limma-voom)

A = `results/go_enrichment` (ClawBio PyDESeq2, combined Discovery+Replication model, 4 groups incl. fibroblasts; strict = FDR<0.05 in all 4 groups, relaxed = in >=2).
B = `results/go_enrichment_fred` (limma-voom, cohorts fitted separately, 3 macrophage labels; strict = replicated in both cohorts in any label, relaxed = Discovery FDR plus same sign in Replication).
Both use the same gene sets, artefact filter and tested-gene background. Gene overlaps are computed on the 9532 genes tested in both.

## Gene lists

| A list | B list | n A | n B | overlap | Jaccard | % of A in B |
|---|---|---|---|---|---|---|
| strict_up | strict_up | 51 | 172 | 29 | 0.15 | 57% |
| strict_up | relaxed_up | 51 | 423 | 33 | 0.07 | 65% |
| strict_down | strict_down | 5 | 126 | 2 | 0.02 | 40% |
| strict_down | relaxed_down | 5 | 360 | 3 | 0.01 | 60% |
| relaxed_up | strict_up | 731 | 172 | 138 | 0.18 | 19% |
| relaxed_up | relaxed_up | 731 | 423 | 267 | 0.30 | 37% |
| relaxed_down | strict_down | 457 | 126 | 65 | 0.13 | 14% |
| relaxed_down | relaxed_down | 457 | 360 | 151 | 0.23 | 33% |

Genes going opposite ways (relaxed lists): 0

Strict-up genes in both: APOL6, BACH1, CEBPB, CPEB4, GBP1, GBP4, IFITM3, IRF1, LAP3, LITAF, NAMPT, PARP9, PDE4B, PLSCR1, POMP, PSMA2, PSMB9, PSME2, PTPN1, RARRES3, STAT1, STAT2, TAP1, TPM3, TYMP, UBE2L6, VAMP5, VMP1, WARS

## Significant ORA terms (FDR < 0.05)

| gene list | library | shared | A only | B only |
|---|---|---|---|---|
| relaxed_down | KEGG | 0 | 1 | 0 |
| relaxed_down | Reactome | 0 | 0 | 8 |
| relaxed_up | GO_BP | 29 | 123 | 8 |
| relaxed_up | Hallmark | 14 | 11 | 0 |
| relaxed_up | KEGG | 37 | 46 | 3 |
| relaxed_up | Reactome | 180 | 61 | 18 |
| strict_up | GO_BP | 9 | 8 | 28 |
| strict_up | Hallmark | 8 | 1 | 7 |
| strict_up | KEGG | 4 | 4 | 11 |
| strict_up | Reactome | 4 | 20 | 1 |

### strict_up: top shared terms

| library | term | FDR A | FDR B |
|---|---|---|---|
| Hallmark | Interferon Gamma Response | 1.3e-28 | 3.7e-22 |
| Hallmark | Interferon Alpha Response | 2.6e-15 | 3.5e-12 |
| Hallmark | Complement | 1.8e-08 | 4.5e-09 |
| Hallmark | TNF-alpha Signaling via NF-kB | 5.6e-04 | 3.3e-09 |
| Reactome | Interferon Signaling | 1.3e-07 | 2.0e-03 |
| Hallmark | Allograft Rejection | 2.5e-05 | 2.1e-05 |
| Reactome | Interferon Gamma Signaling | 9.7e-07 | 8.1e-04 |
| Hallmark | Inflammatory Response | 3.5e-03 | 4.7e-07 |
| KEGG | Antigen processing and presentation | 7.2e-07 | 5.0e-02 |
| KEGG | Proteasome | 4.9e-06 | 1.0e-02 |
| GO_BP | Response to Interferon-Beta [GO:0035456] | 7.6e-05 | 1.2e-03 |
| Reactome | Interferon Alpha Beta Signaling | 4.2e-05 | 3.0e-03 |
| KEGG | NOD-like receptor signaling pathway | 2.0e-04 | 8.7e-04 |
| Hallmark | Apoptosis | 2.4e-05 | 1.5e-02 |
| Hallmark | IL-6/JAK/STAT3 Signaling | 1.9e-03 | 1.1e-03 |

**strict_up, only in Szonja (ClawBio DESeq2):** Class I MHC Mediated Antigen Processing & Presentation (Reactome, 3e-05); Proteasome Assembly (Reactome, 3e-05); Antigen Presentation Folding, Assembly and Peptide Loading of Class I MHC (Reactome, 4e-05); ER-Phagosome Pathway (Reactome, 1e-04); Interferon-Mediated Signaling Pathway [GO:0140888] (GO_BP, 2e-04); Antigen processing-Cross Presentation (Reactome, 3e-04); Regulation of IFNA IFNB Signaling (Reactome, 2e-03); Signaling by ALK Fusions and Activated Point Mutants (Reactome, 2e-03)

**strict_up, only in Frederick (limma-voom):** mTORC1 Signaling (Hallmark, 2e-04); IL-2/STAT5 Signaling (Hallmark, 1e-03); UV Response Up (Hallmark, 2e-03); Complement and coagulation cascades (KEGG, 2e-03); FCGR Activation (Reactome, 5e-03); Negative Regulation of Lymphocyte Proliferation [GO:0050672] (GO_BP, 6e-03); Cholesterol Homeostasis (Hallmark, 7e-03); Negative Regulation of T Cell Activation [GO:0050868] (GO_BP, 9e-03)

### relaxed_up: top shared terms

| library | term | FDR A | FDR B |
|---|---|---|---|
| Hallmark | Interferon Gamma Response | 7.3e-48 | 4.0e-23 |
| Reactome | Signaling by Interleukins | 2.1e-24 | 1.8e-09 |
| Hallmark | Interferon Alpha Response | 2.0e-17 | 2.9e-12 |
| Reactome | Neutrophil Degranulation | 2.1e-17 | 1.2e-08 |
| Hallmark | TNF-alpha Signaling via NF-kB | 2.5e-18 | 1.3e-07 |
| Reactome | Antigen processing-Cross Presentation | 3.4e-18 | 9.6e-07 |
| KEGG | Proteasome | 1.7e-15 | 5.2e-09 |
| Hallmark | mTORC1 Signaling | 2.1e-11 | 9.1e-13 |
| Hallmark | Allograft Rejection | 3.2e-15 | 5.2e-08 |
| Hallmark | Complement | 7.6e-14 | 1.7e-08 |
| Reactome | Proteasome Assembly | 1.3e-13 | 1.0e-07 |
| Reactome | ER-Phagosome Pathway | 3.7e-15 | 1.1e-05 |
| Reactome | Cellular Response to Chemical Stress | 5.6e-15 | 2.4e-05 |
| Hallmark | Inflammatory Response | 1.8e-12 | 1.6e-07 |
| Reactome | The Role of GTSE1 in G2 M Progression After G2 Checkpoint | 6.1e-12 | 1.2e-07 |

**relaxed_up, only in Szonja (ClawBio DESeq2):** Oxidative phosphorylation (KEGG, 3e-08); Interleukin-10 Signaling (Reactome, 2e-07); Regulation of T Cell Proliferation [GO:0042129] (GO_BP, 1e-06); Oxidative Phosphorylation (Hallmark, 2e-06); Antigen Processing Ubiquitination & Proteasome Degradation (Reactome, 3e-06); Cellular Response to Lipid [GO:0071396] (GO_BP, 3e-06); Signaling by CSF3 (G-CSF) (Reactome, 7e-06); Inactivation of CSF3 (G-CSF) Signaling (Reactome, 8e-06)

**relaxed_up, only in Frederick (limma-voom):** Cellular Responses to Stress (Reactome, 1e-07); Respiratory Syncytial Virus (RSV) Genome Replication, Transcription and Translation (Reactome, 8e-04); M Phase (Reactome, 3e-03); Neutrophil extracellular trap formation (KEGG, 1e-02); Signaling by ALK (Reactome, 1e-02); Cooperation of Prefoldin and TriC CCT in Actin and Tubulin Folding (Reactome, 1e-02); Regulation of Apoptotic Process [GO:0042981] (GO_BP, 2e-02); Vesicle-mediated Transport (Reactome, 2e-02)

## Preranked GSEA agreement (all sets tested in both)

| library | sets | Spearman NES | same sign | both FDR<0.05 same sign |
|---|---|---|---|---|
| GO_BP | 1478 | 0.88 | 83% | 76 |
| Reactome | 954 | 0.91 | 85% | 216 |
| Hallmark | 47 | 0.92 | 100% | 23 |
| KEGG | 269 | 0.94 | 91% | 60 |
