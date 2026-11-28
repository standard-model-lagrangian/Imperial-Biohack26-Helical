#!/usr/bin/env python
"""Manual keep/drop curation of output/pathways_significant.csv for Crohn's/IBD.
Writes output/pathways_curated.csv (all up/down terms, keep flag, programme, reason)."""
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent

# term (as in the GMT) -> (keep, programme, reason). Anything missing = review.
C = {
    # ---- GO BP
    "Negative Regulation of T Cell Activation (GO:0050868)": (1, "T-cell costimulation / checkpoint", "PD-L1/PD-L2/CD80 on macrophages: T-cell control at the inflamed mucosa"),
    "Response to Cytokine (GO:0034097)": (1, "Cytokine signalling", "core inflamed-macrophage cytokine response (STAT1/4, IL1B, JAK3)"),
    "Response to Type II Interferon (GO:0034341)": (1, "IFN-gamma / JAK-STAT", "IFN-gamma is a central Th1 cytokine in Crohn's"),
    "Positive Regulation of Inflammatory Response (GO:0050729)": (1, "Innate inflammation", "inflammasome/IL-1 axis (MEFV, IL1B, GBPs)"),
    "Regulation of T Cell Proliferation (GO:0042129)": (1, "T-cell costimulation / checkpoint", "antigen-presenting macrophage control of T cells"),
    "Inflammatory Response (GO:0006954)": (1, "Innate inflammation", "broad but disease-defining; C5AR1, CXCL9/10, IL1B"),
    "Cellular Response to Cytokine Stimulus (GO:0071345)": (1, "Cytokine signalling", "same genes as Response to Cytokine; kept as core term"),
    "Cellular Response to Molecule of Bacterial Origin (GO:0071219)": (1, "Microbial sensing (LPS/TLR)", "response to gut bacteria is central to Crohn's"),
    "Response to Lipopolysaccharide (GO:0032496)": (1, "Microbial sensing (LPS/TLR)", "bacterial product sensing by lamina propria macrophages"),
    "Negative Regulation of T Cell Proliferation (GO:0042130)": (0, "T-cell costimulation / checkpoint", "redundant: subset of Regulation of T Cell Proliferation"),
    "Positive Regulation of Response to External Stimulus (GO:0032103)": (0, "-", "generic umbrella term"),
    "Negative Regulation of Lymphocyte Proliferation (GO:0050672)": (0, "T-cell costimulation / checkpoint", "redundant: same 5 genes as T-cell proliferation terms"),
    "Cellular Response to Lipopolysaccharide (GO:0071222)": (0, "Microbial sensing (LPS/TLR)", "redundant with Response to LPS"),
    "Positive Regulation of Defense Response (GO:0031349)": (0, "-", "generic; same genes as Positive Reg. of Inflammatory Response"),
    "Regulation of Interleukin-2 Production (GO:0032663)": (1, "T-cell costimulation / checkpoint", "IL-2 / Treg balance is relevant in IBD"),
    "Cytokine-Mediated Signaling Pathway (GO:0019221)": (1, "Cytokine signalling", "IL-2R/IL-21R/JAK3/STAT signalling"),
    "Neutrophil Chemotaxis (GO:0030593)": (1, "Leukocyte recruitment", "CXCL9/10-driven recruitment into inflamed mucosa"),
    "Defense Response to Virus (GO:0051607)": (0, "IFN-gamma / JAK-STAT", "virus-specific label for interferon-stimulated genes; covered by IFN terms"),
    "Type I Interferon-Mediated Signaling Pathway (GO:0060337)": (1, "IFN-gamma / JAK-STAT", "type I IFN signature in inflamed CD macrophages"),
    "Cellular Response to Type I Interferon (GO:0071357)": (0, "IFN-gamma / JAK-STAT", "redundant: same 4 genes as Type I IFN signalling"),
    "Neutrophil Migration (GO:1990266)": (0, "Leukocyte recruitment", "redundant with Neutrophil Chemotaxis"),
    "Granulocyte Chemotaxis (GO:0071621)": (0, "Leukocyte recruitment", "redundant with Neutrophil Chemotaxis"),
    "Negative Regulation of T Cell Mediated Immunity (GO:0002710)": (0, "T-cell costimulation / checkpoint", "redundant, 3 genes"),
    "Regulation of Interleukin-10 Production (GO:0032653)": (1, "T-cell costimulation / checkpoint", "IL-10 axis: loss-of-function causes very early onset IBD"),
    "Cellular Response to Lipid (GO:0071396)": (0, "-", "driven by LPS genes, not lipid biology"),
    "Positive Regulation of Lymphocyte Proliferation (GO:0050671)": (0, "T-cell costimulation / checkpoint", "redundant with T-cell proliferation terms"),
    "Interferon-Mediated Signaling Pathway (GO:0140888)": (0, "IFN-gamma / JAK-STAT", "redundant: same 4 genes as Type I IFN signalling"),
    "Cell Surface Receptor Signaling Pathway via JAK-STAT (GO:0007259)": (1, "IFN-gamma / JAK-STAT", "JAK-STAT: clinically validated in CD (upadacitinib)"),
    "Regulation of Type II Interferon Production (GO:0032649)": (1, "IFN-gamma / JAK-STAT", "control of IFN-gamma production by APCs"),
    "Cell Surface Receptor Signaling Pathway via STAT (GO:0097696)": (0, "IFN-gamma / JAK-STAT", "redundant: same genes as via JAK-STAT"),
    # ---- GO CC / MF
    "Secretory Granule Membrane (GO:0030667)": (0, "-", "cellular compartment, not a pathway"),
    "Ficolin-1-Rich Granule Membrane (GO:0101003)": (0, "-", "cellular compartment, not a pathway"),
    "Lysosomal Lumen (GO:0043202)": (0, "-", "cellular compartment, not a pathway"),
    "Receptor Ligand Activity (GO:0048018)": (0, "-", "generic molecular function"),
    "Ion Channel Regulator Activity (GO:0099106)": (0, "-", "generic molecular function (down list)"),
    "G Protein-Coupled Receptor Activity (GO:0004930)": (0, "-", "generic molecular function (down list); genes are resident-macrophage markers"),
    # ---- KEGG
    "Complement and coagulation cascades": (1, "Complement / coagulation", "C5AR1, uPA/uPAR, F13A1: complement and fibrinolysis in mucosal inflammation"),
    "Tuberculosis": (0, "-", "infection-named; genes (FcgR, IL1B, STAT1) covered by kept immune terms"),
    "JAK-STAT signaling pathway": (1, "IFN-gamma / JAK-STAT", "JAK inhibitors approved for CD"),
    "Leishmaniasis": (0, "-", "unrelated infection"),
    "Malaria": (0, "-", "unrelated infection"),
    "Toll-like receptor signaling pathway": (1, "Microbial sensing (LPS/TLR)", "TLR sensing of gut microbiota"),
    "Hematopoietic cell lineage": (0, "-", "cell-identity markers, not a mechanism"),
    "Cytokine-cytokine receptor interaction": (1, "Cytokine signalling", "core KEGG cytokine map (IL1B, IL2RA, IL21R, CXCL9/10, CD40)"),
    "Systemic lupus erythematosus": (0, "-", "other disease; FcgR/CD40 covered elsewhere"),
    "Coronavirus disease": (0, "-", "unrelated infection"),
    "Cell adhesion molecules": (1, "T-cell costimulation / checkpoint", "CD40, CD80, PD-L1/2 immune synapse molecules"),
    "Inflammatory bowel disease": (1, "Cytokine signalling", "KEGG IBD map itself (IL1B, IL21R, STAT1, STAT4)"),
    "Primary immunodeficiency": (0, "-", "monogenic immunodeficiency label, 3 genes"),
    "Th17 cell differentiation": (1, "Cytokine signalling", "Th17 axis: IL-23/IL-17 biology in CD"),
    "Pathways in cancer": (0, "-", "cancer umbrella map"),
    # ---- Hallmark
    "Interferon Gamma Response": (1, "IFN-gamma / JAK-STAT", "strongest signal (22 genes, FDR 4e-15)"),
    "TNF-alpha Signaling via NF-kB": (1, "TNF / NF-kB", "TNF is the main validated CD target (infliximab, adalimumab)"),
    "Inflammatory Response": (1, "Innate inflammation", "Hallmark inflammatory programme"),
    "KRAS Signaling Up": (0, "-", "oncogenic signature; hits are inflammatory genes"),
    "Interferon Alpha Response": (1, "IFN-gamma / JAK-STAT", "type I IFN programme"),
    "Hypoxia": (1, "Hypoxia / metabolism", "inflamed mucosa is hypoxic; HIF biology studied in IBD"),
    "Allograft Rejection": (0, "-", "transplant-named; T-cell/APC genes covered by kept terms"),
    "IL-6/JAK/STAT3 Signaling": (1, "IFN-gamma / JAK-STAT", "IL-6/STAT3 is a CD pathway"),
    "Apoptosis": (0, "-", "generic"),
    "IL-2/STAT5 Signaling": (1, "T-cell costimulation / checkpoint", "IL-2/Treg axis"),
    "Complement": (1, "Complement / coagulation", "Hallmark complement"),
    "Xenobiotic Metabolism": (0, "-", "drug metabolism, not disease biology"),
    "Epithelial Mesenchymal Transition": (0, "-", "4 non-fibrotic genes in macrophages"),
    "KRAS Signaling Dn": (0, "-", "oncogenic signature, 3 genes"),
    "mTORC1 Signaling": (0, "-", "generic metabolic signature, borderline FDR 0.05"),
    # ---- Reactome
    "Cytokine Signaling in Immune System": (1, "Cytokine signalling", "Reactome cytokine umbrella (24 genes)"),
    "Interleukin-4 and Interleukin-13 Signaling": (1, "Cytokine signalling", "IL-4/13 macrophage polarisation"),
    "Signaling by Interleukins": (0, "Cytokine signalling", "redundant with Cytokine Signaling in Immune System"),
    "Interleukin-2 Family Signaling": (1, "T-cell costimulation / checkpoint", "IL-2/IL-21 receptors with JAK3"),
    "Interferon Signaling": (0, "IFN-gamma / JAK-STAT", "redundant with Hallmark IFN terms"),
}


def main():
    s = pd.read_csv(HERE / "output" / "pathways_significant.csv")
    s = s[s.gene_list != "all"].copy()
    s["term_key"] = s.term.str.replace(r"\s*R-HSA-\d+$", "", regex=True)
    s["keep"] = s.term_key.map(lambda t: C.get(t, (None,))[0])
    s["programme"] = s.term_key.map(lambda t: C.get(t, (None, "REVIEW"))[1])
    s["reason"] = s.term_key.map(lambda t: C.get(t, (None, None, "not curated"))[2])
    s["keep"] = s.keep.map({1: "keep", 0: "drop"}).fillna("review")
    cols = ["keep", "programme", "gene_list", "library", "term_key", "overlap", "set_size",
            "padj", "genes", "reason"]
    s = s[cols].rename(columns={"term_key": "term"}).sort_values(
        ["keep", "programme", "padj"], ascending=[False, True, True])
    s.to_csv(HERE / "output" / "pathways_curated.csv", index=False)
    print(s.keep.value_counts().to_dict())
    k = s[s.keep == "keep"]
    print(k.groupby("programme").size().to_dict())
    print("genes in kept terms:", len(set(";".join(k.genes).split(";"))))


if __name__ == "__main__":
    main()
