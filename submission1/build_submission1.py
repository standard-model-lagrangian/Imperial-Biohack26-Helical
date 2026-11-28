"""Submission 1: external-evidence-first top 100, filtered and ordered with the consensus DE, plus a
pre-registered probe of how much the hidden list rewards atlas-, foundation-model- or ligand-receptor-visible genes.

Run from the repo root:
    uv run --no-project --with pandas python -I submission1/build_submission1.py

Inputs are read from pinned commits, so nothing is copied:
    origin/leif   2033d2c  results/master_candidates.tsv.gz, results/top100.csv, results/top100_evidence.tsv
    origin/szonja 63f69e5  evidence/ibd_evidence_v1.csv, results_clawbio_deseq2/gene_summary_*.csv, DE_candidates_top100_*.csv
    this branch            results/de_pool/ (Stage 05 limma-voom)
Outputs (submission1/): submission1_top100.csv, submission1_evidence.tsv, gene_scores.tsv.gz,
    leif39_x_consensus.tsv, probe_lists.tsv, probe_predictions.tsv
"""
import io
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from consensus_de import build as build_consensus  # noqa: E402

LEIF, SZONJA = "2033d2c871e54c73379efedf7f18898a4678cff1", "63f69e565926d2b1c437910f260455014bc96d6f"
OUT = Path("submission1")
N = 100


def git_csv(commit, path, **kw):
    raw = subprocess.run(["git", "show", f"{commit}:{path}"], check=True, capture_output=True).stdout
    return pd.read_csv(io.BytesIO(raw), compression="gzip" if path.endswith(".gz") else None, **kw)


# ---------------------------------------------------------------- curated judgement calls (each one is listed in the README)
# Clinical evidence that comes from symptomatic, supportive, nutritional or off-mechanism drugs tested in IBD populations.
SUPPORTIVE = {"SLC6A2", "SLC6A3", "SLC6A4", "OPRM1", "OPRD1", "OPRK1", "CNR1", "CNR2", "SCN4A", "SCN5A", "MC4R", "ADRB1", "ADRB2",
              "TPH1", "TPH2", "GLP1R", "GLP2R", "SLC5A2", "REN", "CYP17A1", "SRD5A1", "SRD5A2", "SRD5A3", "AR", "ESR1", "ESR2",
              "MTNR1A", "MTNR1B", "EPCAM", "XDH", "CA2", "ATP4A", "ATP4B", "PPARA", "FDPS", "HMGCR", "KCNH2",
              "HTR3A", "HTR4", "HRH1", "HRH2", "VKORC1", "F2", "F10", "ACE", "AGTR1"}
# Trial drugs in IBD populations that are not IBD-directed (B-cell depletion, lymphodepletion, checkpoint blockade): no clinical credit.
OFF_MECHANISM = {"MS4A1", "CD52", "PDCD1"}
# Novel small molecule whose molecular target assignment is uncertain (obefazimod, cap-binding complex): clinical credit capped.
UNCERTAIN_TARGET = {"NCBP1", "NCBP2"}
# Avoid: NSAID targets (COX inhibition can flare IBD).
AVOID = {"PTGS1", "PTGS2"}
# Broad conventional immunosuppressants and 5-ASA: real IBD drugs but not new targets; clinical credit capped.
CONVENTIONAL = {"DHFR", "IMPDH1", "IMPDH2", "PPP3CA", "PPP3CB", "PPP3R1", "FKBP1A", "ALOX5", "PPARG", "TYMS", "ATIC", "PPAT", "HPRT1", "TPMT"}
# Efficacy failures in IBD that the ClinicalTrials.gov verdicts miss (registry has no efficacy stop reason).
FAILED_EXTRA = {"IFNG": "fontolizumab, no efficacy in CD", "IL13": "anrukinzumab and tralokinumab, no efficacy in UC",
                "CXCL10": "eldelumab, primary endpoint missed in UC and CD", "IL21": "NNC0114-0006, no efficacy in CD",
                "GPR84": "GLPG1205, no efficacy in UC", "FFAR2": "GLPG0974, no efficacy in UC",
                "RIPK1": "GSK2982772, no efficacy in UC"}
# Manual biology review (2026-11-28): blocking goes the wrong way or there is no target rationale.
REVIEW_DROP = {"LILRB2", "SQSTM1", "SERPING1", "F13A1", "HIF1A", "STAT2", "TRIM22", "FMNL2", "RUNX1", "ENPP2", "NCF2", "CYBB", "ALOX5", "PTPRC", "ACTN1", "APOE", "WAS"}
# Mixed or negative trial history with an agonist (sargramostim, GM-CSF): clinical credit capped.
MIXED_CLINICAL = {"CSF2RB", "CSF2RA"}
# Approved in one IBD indication; failure in the other is not a reason to drop it.
IBD_APPROVED = {"approved in Crohn's", "approved in ulcerative colitis"}
# Approved IBD drug whose designed target Leif's trial table filtered out as a broad drug class.
APPROVED_EXTRA = {"NR3C1": "budesonide and systemic corticosteroids, approved in CD and UC"}

VERDICT = {"approved in Crohn's": 1.0, "approved in ulcerative colitis": 1.0, "approved drug, secondary target": 0.7,
           "in active phase 2-3 trials": 0.8, "mixed: an efficacy failure, but still in trials": 0.35,
           "phase 2-3 completed or stopped, outcome not recorded": 0.45, "phase 1 only": 0.25}
CONS_W = {"A": 1.0, "B": 0.8, "C": 0.6, "D": 0.5, "E": 0.25, "X": 0.1, "Z": 0.0}

REC = re.compile(r"^(IL\d+R[A-Z]?\d?|IL\d+R[AB]\d?|IL1R(L)?\d|IL1RAP(L\d)?|IL6ST|IL18RAP|CXCR\d|CCR\d+|CCRL2|XCR1|CX3CR1|ACKR\d|"
                 r"TNFRSF\d+[A-Z]?|LTBR|FAS|IFNAR[12]|IFNGR[12]|IFNLR1|CSF\dR\w*|OSMR|LIFR|TGFBR[123]|BMPR\w+|ACVRL?\d\w*|"
                 r"FZD\d+|LRP[1568]|PDGFR[AB]|FGFR[1-4]|EGFR|ERBB[234]|MET|KIT|FLT[134]|KDR|TEK|NOTCH[1-4]|ITG[AB]\w*|CD44|"
                 r"CD47|SIRPA|TLR\d+|S1PR[1-5]|PTGER[1-4]|PTGIR|PTGDR2?|LPAR\d|P2R[XY]\d+|ADORA\w+|FPR[123]|C3AR1|C5AR[12]|"
                 r"CD40|ICOS|CTLA4|PDCD1|CD28|TYRO3|AXL|MERTK|PLXN\w+|NRP[12]|EPH[AB]\d+|ROBO\d|IGF1R|INSR|SORT1|CD36|"
                 r"MRC1|CD163|TREM[12]|SELPLG|CD14|GPR\d+|FFAR\d|HCAR\d|SDC\d|DDR[12]|LILR[AB]\d|SIGLEC\d+|CD2|CD5|CD6|"
                 r"CD58|ALCAM|PTPRC|CD4|CD8[AB]|CD3[DEG])$")
LIG = re.compile(r"^(IL\d+[A-Z]?|IL1RN|IL36RN|TSLP|EBI3|CXCL\d+|CCL\d+(L\d+)?|XCL[12]|CX3CL1|TNF|LT[AB]|TNFSF\d+[A-Z]?|"
                 r"IFN[A-Z]\d*|CSF[123]|OSM|LIF|CNTF|CLCF1|CTF1|TGFB[123]|BMP\d+[A-Z]?|GDF\d+|INHB[A-E]|WNT\d+[AB]?|"
                 r"RSPO[1-4]|SPP1|VEGF[A-D]|PGF|PDGF[A-D]|FGF\d+|EGF|HBEGF|AREG|EREG|EPGN|BTC|TGFA|NRG[1-4]|ANGPTL?\d|"
                 r"SEMA\d[A-G]|EFN[AB]\d|JAG[12]|DLL[134]|HGF|MST1|IGF[12]|KITLG|FLT3LG|CD40LG|ICOSLG|CD274|PDCD1LG2|"
                 r"CD80|CD86|CD70|MADCAM1|VCAM1|ICAM[1-5]|SELE|SELP|COL\d+A\d|FN1|LAM[ABC]\d|THBS[1-4]|TNC|POSTN|"
                 r"CCN[1-6]|GAS6|PROS1|APO[AE]\d?|ANXA1|C3|C5|MIF|HMGB1|S100A(8|9|12)|SAA[12]|EDN[123]|ADM|NAMPT|GRN|"
                 r"PLAU|SERPINE1|TIMP[1-4]|AGT|NTS|RARRES2|LGALS\d|CHI3L1|SLIT[1-3]|NTN\d|SHH|IHH|DHH|GREM[12])$")


def lr_family(sym):
    if not isinstance(sym, str):
        return ""
    return "receptor" if REC.match(sym) else "ligand" if LIG.match(sym) else ""


def fm_visibility(cpm):
    if pd.isna(cpm):
        return "unknown"
    return "strong" if cpm >= 100 else "weak" if cpm >= 10 else "none"


def main():
    OUT.mkdir(exist_ok=True)
    m = git_csv(LEIF, "results/master_candidates.tsv.gz", sep="\t", low_memory=False).rename(columns={"Unnamed: 0": "ensembl_id"}).set_index("ensembl_id")
    leif_top = git_csv(LEIF, "results/top100_evidence.tsv", sep="\t")
    ev = git_csv(SZONJA, "evidence/ibd_evidence_v1.csv").drop_duplicates("ensembl_id").set_index("ensembl_id")
    sz_sum = git_csv(SZONJA, "results_clawbio_deseq2/gene_summary_CD_inflamed_vs_Healthy_combined.csv")
    sz_top = git_csv(SZONJA, "results_clawbio_deseq2/DE_candidates_top100_CD_inflamed_vs_Healthy.csv")
    gi = pd.read_csv("results/de_pool/gene_index.tsv.gz", sep="\t").set_index("gene_id")
    cons = build_consensus(sz_sum).set_index("gene_id")

    ids = m.index.union(ev.index).union(cons.index)
    U = pd.DataFrame(index=pd.Index(ids, name="ensembl_id"))
    U["symbol"] = m.symbol.reindex(ids).fillna(ev.symbol.reindex(ids)).fillna(gi.symbol.reindex(ids)).fillna(cons.symbol.reindex(ids))
    for c in ["neg_hard", "neg_soft", "in_focus_cells", "focus_best", "focus_cpm_max", "other_lineage_top", "clin_verdict", "clin_drugs",
              "uc_verdict", "uc_drugs", "ot_cd_overall", "ot_cd_rank", "gwas_cd_score", "list_rare_variant", "list_effector_genes", "list_paper_de"]:
        U[c] = m[c].reindex(ids)
    for c in ["evidence_rank", "evidence_score", "genetic", "clinical", "literature", "animal", "best_drug", "biotype", "ot_is_essential",
              "ot_IBD_overall", "ot_CD_overall", "ot_UC_overall", "druggability_flag", "tractability_modalities"]:
        U[c] = ev[c].reindex(ids)
    for c in ["consensus", "consensus_dir", "F_up_labels", "F_down_labels", "S_up_groups", "S_down_groups", "S_n_primary_tested", "F_max_abs_lfc", "S_max_abs_lfc_sig"]:
        U[c] = cons[c].reindex(ids)
    U["consensus"] = U.consensus.fillna("Z_none")
    for c in ["list_rare_variant", "list_effector_genes", "list_paper_de", "in_focus_cells", "ot_is_essential"]:
        U[c] = U[c].astype("boolean").fillna(False).astype(bool)
    U["in_atlas"] = U.index.isin(gi.index)
    sym = U.symbol.fillna("")

    # ------------------------------------------------------------ exclusions ("filter for the right targets")
    hard = U.neg_hard.fillna("")
    noncoding = hard.isin(["non_coding_rna", "pseudogene", "other_non_protein_coding"]) | (U.biotype.notna() & (U.biotype != "protein_coding")) \
        | sym.str.match(r"^(Y_RNA|LINC\d|MIR\d|SNOR|RNU\d)") | sym.str.contains(r"-AS\d")
    structural = hard.isin(["ribosomal_protein", "histone", "mito_encoded", "ig_tr_segment", "hemoglobin"])
    hla = sym.str.startswith("HLA-")
    failed_cd = U.clin_verdict.eq("failed on efficacy")
    failed_uc_only = U.uc_verdict.eq("failed on efficacy") & ~U.clin_verdict.isin(["approved in Crohn's", "in active phase 2-3 trials", "approved drug, secondary target"])
    rescued = U.uc_verdict.isin(IBD_APPROVED) | U.clin_verdict.isin(IBD_APPROVED)
    failed = ((failed_cd | failed_uc_only) & ~rescued) | sym.isin(FAILED_EXTRA)
    soft = U.neg_soft.fillna("")
    has_trial = U.clin_verdict.isin(list(VERDICT)) | U.uc_verdict.isin(list(VERDICT)) | (U.clinical.fillna(0) >= 0.45)
    essential = U.ot_is_essential & ~has_trial
    stress = soft.str.contains("dissociation_stress") & U.clin_verdict.isna() & U.uc_verdict.isna() & (U.gwas_cd_score.fillna(0) < 0.8) & ~U.list_effector_genes
    U["exclude"] = np.select(
        [noncoding, structural, hla, failed, sym.isin(SUPPORTIVE), sym.isin(AVOID), soft.str.contains("reference_gene"), stress, essential, sym.isin(REVIEW_DROP)],
        ["non-coding or pseudogene", "ribosomal/histone/mitochondrial/Ig", "HLA (genetic signal, not a drug target)",
         "efficacy failure in IBD", "supportive or off-mechanism drug target", "avoid: NSAID target can flare IBD", "reference gene",
         "dissociation-stress response gene", "core-essential (DepMap) without IBD clinical evidence",
         "manual biology review: wrong direction or no target rationale"], "")

    # ------------------------------------------------------------ evidence components, each 0..1
    cd = U.clin_verdict.map(VERDICT).fillna(0.0)
    uc = U.uc_verdict.map(VERDICT).fillna(0.0) * 0.9
    sz_clin = U.clinical.fillna(0.0) * 0.8
    C = pd.Series(np.maximum.reduce([cd, uc, sz_clin]), index=U.index)
    C = C.where(~sym.isin(CONVENTIONAL), np.minimum(C, 0.3))
    C = C.where(~sym.isin(APPROVED_EXTRA), 1.0)
    C = C.where(~sym.isin(SUPPORTIVE | AVOID | OFF_MECHANISM), 0.0)
    C = C.where(~sym.isin(UNCERTAIN_TARGET), np.minimum(C, 0.5))
    C = C.where(~sym.isin(MIXED_CLINICAL), np.minimum(C, 0.3))
    G = pd.Series(np.maximum.reduce([U.list_effector_genes * 1.0, U.list_rare_variant * 0.5, U.gwas_cd_score.fillna(0.0), U.genetic.fillna(0.0) * 0.75]), index=U.index)
    X = np.maximum(U.animal.fillna(0.0), 0.6 * U.literature.fillna(0.0))
    A = U.consensus.str[0].map(CONS_W).fillna(0.0)
    A = np.maximum(A, 0.6 * U.list_paper_de)
    A = pd.Series(A * np.where(U.in_focus_cells, 1.0, 0.6), index=U.index)
    U["C"], U["G"], U["X"], U["A"] = C, G, X, A
    U["S_ext"] = 1 - (1 - 0.95 * C) * (1 - 0.8 * G) * (1 - 0.5 * X)
    U["S"] = 1 - (1 - U.S_ext) * (1 - 0.25 * A)
    # Open Targets overall association (max of CD and IBD): the public integration of genetic, clinical, animal and literature evidence.
    U["ot_max"] = pd.concat([U.ot_IBD_overall, U.ot_CD_overall, U.ot_cd_overall], axis=1).max(axis=1)
    U["OT"] = (U.ot_max.fillna(0) / 0.5).clip(0, 1)
    # Final score: a gene keeps its curated score, and is lifted by an equal blend with the Open Targets association
    # when that is higher. Clinical-stage targets with little Open Targets weight (IL1B, TGFBR1) are not penalised.
    U["P"] = np.maximum(U["S"], 0.5 * U["S"] + 0.5 * U["OT"])
    # Housekeeping genes (Eisenberg 2013) without clinical or curated effector support are weaker targets: mild penalty.
    hk = U.neg_soft.fillna("").str.contains("housekeeping") & (U.C < 0.45) & ~U.list_effector_genes
    U.loc[hk, "P"] *= 0.95

    # ------------------------------------------------------------ tiers (first match), ordered by S inside each
    approved = U.clin_verdict.isin(["approved in Crohn's", "approved drug, secondary target"]) | U.uc_verdict.isin(["approved in ulcerative colitis", "approved drug, secondary target"]) | sym.isin(APPROVED_EXTRA)
    pipeline = U.clin_verdict.eq("in active phase 2-3 trials") | U.uc_verdict.eq("in active phase 2-3 trials")
    causal = U.list_effector_genes | (U.gwas_cd_score.fillna(0) >= 0.8)
    atlas_ext = (U.A >= 0.5) & U.in_focus_cells & (U.S_ext >= 0.35)
    U["tier"] = np.select([approved, pipeline, causal, atlas_ext], ["1 approved IBD mechanism", "2 late-stage IBD pipeline", "3 causal genetics", "4 external + atlas consensus"], "5 external evidence")
    U["lr_family_proxy"] = sym.map(lr_family)
    U["fm_visibility"] = U.focus_cpm_max.map(fm_visibility)
    U.loc[~U.in_focus_cells & U.fm_visibility.eq("strong"), "fm_visibility"] = "weak"   # dominated by another lineage
    U["atlas_visible"] = U.in_focus_cells

    # Integration rule: Leif's 39 "Open Targets + atlas" genes enter when both DE analyses confirm them (consensus A or B).
    l39_ids = set(leif_top.loc[leif_top.source == "Open Targets + atlas", "ensembl_id"])
    U["leif39"] = U.index.isin(l39_ids)
    U["integration_block"] = U.leif39 & U.consensus.str[0].isin(["A", "B"]) & ~sym.isin(CONVENTIONAL)

    pool = U[(U.exclude == "") & U.symbol.notna() & U.in_atlas].copy()
    pool = pool.sort_values(["P", "S"], ascending=False)
    forced = pool[pool.integration_block]
    top = pd.concat([forced, pool[~pool.integration_block].head(N - len(forced))]).sort_values(["P", "S"], ascending=False)
    top.insert(0, "rank", range(1, N + 1))

    # ------------------------------------------------------------ outputs
    top[["rank", "symbol"]].rename(columns={"symbol": "gene"}).to_csv(OUT / "submission1_top100.csv", index=False)
    keep = ["rank", "symbol", "tier", "P", "S", "OT", "S_ext", "C", "G", "X", "A", "ot_max", "clin_verdict", "uc_verdict", "best_drug", "list_effector_genes",
            "list_rare_variant", "gwas_cd_score", "ot_cd_rank", "consensus", "consensus_dir", "F_up_labels", "F_down_labels", "S_up_groups",
            "S_down_groups", "in_focus_cells", "focus_best", "focus_cpm_max", "fm_visibility", "lr_family_proxy", "leif39", "integration_block", "neg_soft"]
    top[keep].round(3).to_csv(OUT / "submission1_evidence.tsv", sep="\t")
    U.round(4).to_csv(OUT / "gene_scores.tsv.gz", sep="\t")

    l39 = leif_top[leif_top.source == "Open Targets + atlas"].set_index("ensembl_id")
    l39 = l39[["rank", "symbol", "OT", "ot_cd_rank", "atlas_direction"]].join(U[["consensus", "consensus_dir", "F_up_labels", "F_down_labels", "S_up_groups", "S_down_groups", "exclude", "S"]])
    l39["in_submission1"] = l39.index.isin(top.index)
    l39.to_csv(OUT / "leif39_x_consensus.tsv", sep="\t")

    # ------------------------------------------------------------ console summary
    print(f"pool {len(pool)}; excluded {int((U.exclude != '').sum())} ({U.exclude[U.exclude != ''].value_counts().to_dict()})")
    print("tiers in pool:", pool.tier.value_counts().sort_index().to_dict())
    print("tiers in top 100:", top.tier.value_counts().sort_index().to_dict())
    print("consensus in top 100:", top.consensus.str[0].value_counts().sort_index().to_dict())
    print("atlas visible:", int(top.atlas_visible.sum()), "| fm visibility:", top.fm_visibility.value_counts().to_dict(), "| lr proxy:", top.lr_family_proxy.replace("", "none").value_counts().to_dict())
    print("Leif 39 x consensus:", l39.consensus.str[0].value_counts().sort_index().to_dict(), "| kept in submission 1:", int(l39.in_submission1.sum()))
    for t, d in top.groupby("tier"):
        print(f"\n{t} ({len(d)}): " + ", ".join(f"{r.rank}.{r.symbol}" for r in d.itertuples()))
    print("integration block:", ", ".join(f"{r.rank}.{r.symbol}" for r in top[top.integration_block].itertuples()))
    nxt = pool[~pool.index.isin(top.index)].head(25)
    print("\nnext 25: " + ", ".join(f"{r.symbol}({r.tier[0]},{r.P:.2f})" for r in nxt.itertuples()))
    dropped = U[(U.exclude != "") & (U.S_ext >= 0.6)].sort_values("S_ext", ascending=False)
    print("\nexcluded despite strong external evidence: " + ", ".join(f"{r.symbol}[{r.exclude}]" for r in dropped.head(40).itertuples()))
    return U, top, pool, leif_top, sz_top


if __name__ == "__main__":
    main()
