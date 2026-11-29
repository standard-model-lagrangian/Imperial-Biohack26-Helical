#!/usr/bin/env python3
"""Frozen foundation-model ISP (Geneformer by default; --model transcriptformer|state_se|scgpt) scored with a donor-cross-fitted linear disease probe, plus two sanity checks.

1. ISP score. Per label, a logistic regression (healthy vs CD_inflamed) is fitted on frozen Geneformer-V2-104M
   embeddings of the unperturbed panel cells. Folds are split by donor and every perturbed cell is scored by the
   model that never saw its source donor. Score = mean change in logit(P inflamed) from the source cell to its
   edited copy (negative = toward healthy). KO blocks are scored on cells that expressed the gene before the
   edit (a KO of an unexpressed gene is a no-op). z = score against the 15 expression-stratified null_bg genes of
   the same label and edit type.
2. Does the model only repeat DE? Spearman of the ISP score with a plain DE score from donor pseudobulk on the
   full strict-QC focus H5AD: log2FC (inflamed vs healthy) x mean log2(CPM+1) in inflamed.
3. Do positive controls beat null_bg? AUROC of the healthy-ward score, controls vs null genes.

Run from the repo root (local, CPU, ~2 min):
    uv run --no-project --with anndata --with scikit-learn --with scipy --with pandas python -I \
        hpc/nemo_ibd_fm/isp_probe_check.py
"""
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import mannwhitneyu, spearmanr
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler

import argparse
ap = argparse.ArgumentParser()
ap.add_argument("--model", default="geneformer", help="prefix of artifacts/nemo_ibd_fm/outputs/<model>_emb.npz")
MODEL = ap.parse_args().model
EMB = Path(f"artifacts/nemo_ibd_fm/outputs/{MODEL}_emb.npz")
MANIFEST = Path("artifacts/nemo_ibd_fm/data/edit_manifest.tsv")
FOCUS = Path("artifacts/IBDverse_focus_69k_qc_clean.h5ad")
OUT = Path("results/isp_probe_check")
C = 0.05            # strong L2: 768 dims, ~500 cells per label
K = 5
MIN_CELLS_DONOR = 10

# Expected healthy-ward edit for each positive control. Steroids are GR agonists, so NR3C1 is an OE control.
# ITGA4/ITGB7 act on trafficking (vedolizumab), not on the cell's own transcriptome, so they are reported apart.
POS_KO_INTRINSIC = {"JAK1", "JAK2", "TYK2", "MAP3K8", "TNF", "TNFSF15"}
POS_KO_TRAFFICKING = {"ITGA4", "ITGB7"}
POS_OE = {"NR3C1"}

OUT.mkdir(parents=True, exist_ok=True)
z = np.load(EMB, allow_pickle=True)
obs = pd.DataFrame({k: z[k] for k in z.files if z[k].ndim == 1 and len(z[k]) == len(z["emb"])})
E = z["emb"].astype(np.float32)
for c in ["label", "role", "target_gene", "edit_type", "individual_id", "orig_cell_id", "cohort", "chip_version", "condition"]:
    obs[c] = obs[c].astype(str)

# ------------------------------------------------------------------ 1. probe + cross-fitted ISP scores
cell_rows, probe_rows = [], []
for lbl in sorted(obs.label.unique()):
    base = obs.index[(obs.label == lbl) & obs.role.isin(["healthy_ref", "inflamed_base"])].to_numpy()
    y = (obs.loc[base, "condition"] == "CD_inflamed").to_numpy().astype(int)
    groups = obs.loc[base, "individual_id"].to_numpy()
    scaler = StandardScaler().fit(E[base])
    Xb = scaler.transform(E[base])
    oof = np.zeros(len(base))
    fold_of_cell = {}
    models = []
    for f, (tr, te) in enumerate(GroupKFold(K).split(Xb, y, groups)):
        m = LogisticRegression(C=C, max_iter=5000).fit(Xb[tr], y[tr])
        models.append(m)
        oof[te] = m.decision_function(Xb[te])
        for i in te:
            fold_of_cell[obs.at[base[i], "orig_cell_id"]] = f
    auc = roc_auc_score(y, oof)
    # donor-level AUROC: mean out-of-fold logit per donor
    dl = pd.DataFrame({"d": groups, "y": y, "s": oof}).groupby("d").agg(y=("y", "first"), s=("s", "mean"))
    # batch leakage check: can the same embeddings predict cohort / chip among healthy donors only?
    batch = {}
    for col in ["cohort", "chip_version"]:
        hm = obs.loc[base, "condition"].to_numpy() == "Healthy"
        yb = obs.loc[base[hm], col].to_numpy()
        if len(set(yb)) < 2:
            batch[col] = np.nan
            continue
        yb = (yb == sorted(set(yb))[0]).astype(int)
        s = np.zeros(hm.sum())
        for tr, te in GroupKFold(K).split(Xb[hm], yb, groups[hm]):
            if len(set(yb[tr])) < 2:
                s[te] = 0
                continue
            s[te] = LogisticRegression(C=C, max_iter=5000).fit(Xb[hm][tr], yb[tr]).decision_function(Xb[hm][te])
        batch[col] = roc_auc_score(yb, s)
    gap = oof[y == 1].mean() - oof[y == 0].mean()
    probe_rows.append({"label": lbl, "n_cells": len(base), "n_donors": len(set(groups)), "cell_auroc": auc, "logit_gap": gap,
                       "donor_auroc": roc_auc_score(dl.y, dl.s), "healthy_cohort_auroc": batch["cohort"],
                       "healthy_chip_auroc": batch["chip_version"]})
    base_logit = dict(zip(obs.loc[base, "orig_cell_id"], oof))

    pert = obs.index[(obs.label == lbl) & obs.role.isin(["candidate", "null_bg", "pos_ctrl", "neg_ctrl"])].to_numpy()
    folds = obs.loc[pert, "orig_cell_id"].map(fold_of_cell)
    assert folds.notna().all(), "perturbed cell without a matching unperturbed source cell"
    Xp = scaler.transform(E[pert])
    lp = np.empty(len(pert))
    for f in range(K):
        sel = (folds == f).to_numpy()
        lp[sel] = models[f].decision_function(Xp[sel])
    d = obs.loc[pert, ["label", "role", "target_gene", "edit_type", "gene_expressed_before", "orig_cell_id"]].copy()
    d["dlogit"] = lp - d.orig_cell_id.map(base_logit).to_numpy()
    cell_rows.append(d)

probe = pd.DataFrame(probe_rows)
cells = pd.concat(cell_rows)

def block_stats(g):
    expr = g[g.gene_expressed_before]
    use = expr if g.name[3] == "KO" else g
    return pd.Series({"n_cells": len(g), "n_expressed": len(expr), "score": use.dlogit.mean() if len(use) else np.nan,
                      "score_all_cells": g.dlogit.mean()})

B = cells.groupby(["label", "role", "target_gene", "edit_type"], observed=True).apply(block_stats, include_groups=False).reset_index()
null = B[B.role == "null_bg"].groupby(["label", "edit_type"]).score.agg(["mean", "std"])
B = B.join(null, on=["label", "edit_type"])
B["z"] = (B.score - B["mean"]) / B["std"]
B["pct_of_gap"] = 100 * B.score / B.label.map(dict(zip(probe.label, probe.logit_gap)))
B = B.drop(columns=["mean", "std"])

# ------------------------------------------------------------------ 2. plain DE score from donor pseudobulk
genes = sorted(B.target_gene.unique())
A = ad.read_h5ad(FOCUS)
sym = pd.Index(A.var["gene_symbol"] if "gene_symbol" in A.var else A.var_names)
gidx = [sym.get_loc(g) if g in sym else -1 for g in genes]
X = A.X.tocsr() if sp.issparse(A.X) else sp.csr_matrix(A.X)
tot = np.asarray(X.sum(1)).ravel()
Xg = X[:, [i for i in gidx if i >= 0]]
keep_genes = [g for g, i in zip(genes, gidx) if i >= 0]
ao = A.obs[["label", "condition", "individual_id"]].astype(str).reset_index(drop=True)
de_rows = []
for lbl in B.label.unique():
    for cond in ["Healthy", "CD_inflamed"]:
        m = ((ao.label == lbl) & (ao.condition == cond)).to_numpy()
        dd = ao[m].groupby("individual_id").indices
        prof = []
        for donor, ix in dd.items():
            rows = np.where(m)[0][ix]
            if len(rows) < MIN_CELLS_DONOR:
                continue
            cpm = np.asarray(Xg[rows].sum(0)).ravel() / tot[rows].sum() * 1e6
            prof.append(np.log2(cpm + 1))
        prof = np.array(prof)
        de_rows.append(pd.DataFrame({"label": lbl, "condition": cond, "target_gene": keep_genes, "mean_log2cpm": prof.mean(0),
                                     "n_donors": len(prof)}))
D = pd.concat(de_rows).pivot_table(index=["label", "target_gene"], columns="condition", values="mean_log2cpm").reset_index()
D["log2FC"] = D["CD_inflamed"] - D["Healthy"]
D["log_expr_inflamed"] = D["CD_inflamed"]
D["de_score_signed"] = D.log2FC * D.log_expr_inflamed
D["de_score_abs"] = D.de_score_signed.abs()
B = B.merge(D[["label", "target_gene", "log2FC", "log_expr_inflamed", "de_score_signed", "de_score_abs"]], on=["label", "target_gene"], how="left")
man = pd.read_csv(MANIFEST, sep="\t", keep_default_na=False, na_values=[""])
B = B.merge(man[["label", "target_gene", "edit_type", "det_frac_before"]], on=["label", "target_gene", "edit_type"], how="left")
B.to_csv(OUT / f"{MODEL}_probe_isp_blocks.tsv", sep="\t", index=False)
probe.to_csv(OUT / f"{MODEL}_probe_auroc.tsv", sep="\t", index=False)

corr = []
for et in ["KO", "OE"]:
    for subset, mask in [("all blocks", B.edit_type == et), ("candidates", (B.edit_type == et) & (B.role == "candidate"))]:
        s = B[mask].dropna(subset=["score", "de_score_signed"])
        r1 = spearmanr(s.score, s.de_score_signed)[0]
        r2 = spearmanr(s.score.abs(), s.de_score_abs)[0]
        r3 = spearmanr(s.score, s.det_frac_before)[0]
        r4 = spearmanr(s.score, s.log2FC)[0]
        corr.append({"edit": et, "subset": subset, "n": len(s), "rho_score_vs_signed_DE": r1, "rho_abs_score_vs_abs_DE": r2,
                     "rho_score_vs_log2FC": r4, "rho_score_vs_detection": r3})
corr = pd.DataFrame(corr)
corr.to_csv(OUT / f"{MODEL}_isp_vs_de_spearman.tsv", sep="\t", index=False)

# ------------------------------------------------------------------ 3. controls vs null_bg
def ctrl_test(name, genes_, et, sign):
    """sign=-1: healthy-ward means a negative score."""
    c = B[(B.edit_type == et) & B.target_gene.isin(genes_) & B.role.isin(["pos_ctrl", "neg_ctrl"])].dropna(subset=["score"])
    n = B[(B.edit_type == et) & (B.role == "null_bg")].dropna(subset=["z"])
    if c.empty:
        return None
    hz_c, hz_n = sign * c.z, sign * n.z
    p = mannwhitneyu(hz_c, hz_n, alternative="greater").pvalue
    auc = roc_auc_score(np.r_[np.ones(len(hz_c)), np.zeros(len(hz_n))], np.r_[hz_c, hz_n])
    return {"control_set": name, "edit": et, "n_control_blocks": len(c), "n_null_blocks": len(n), "auroc_expected_dir": auc,
            "mw_p_greater": p, "median_expected_dir_z": float(np.median(hz_c)), "frac_z_beyond_2": float((hz_c > 2).mean())}

tests = [
    ctrl_test("pos KO cell-intrinsic (JAK1/2, TYK2, MAP3K8, TNF, TNFSF15)", POS_KO_INTRINSIC, "KO", -1),
    ctrl_test("pos KO trafficking (ITGA4, ITGB7)", POS_KO_TRAFFICKING, "KO", -1),
    ctrl_test("pos OE agonist target (NR3C1)", POS_OE, "OE", -1),
    ctrl_test("NR3C1 KO (should go inflamed-ward)", POS_OE, "KO", +1),
    ctrl_test("neg ctrl KO (failed/wrong-way targets)", set(man[man.role == "neg_ctrl"].target_gene), "KO", -1),
]
cand = B[(B.role == "candidate") & (B.edit_type == "KO")].dropna(subset=["z"])
nullk = B[(B.role == "null_bg") & (B.edit_type == "KO")].dropna(subset=["z"])
tests.append({"control_set": "Szonja candidates KO (up-regulated genes)", "edit": "KO", "n_control_blocks": len(cand), "n_null_blocks": len(nullk),
              "auroc_expected_dir": roc_auc_score(np.r_[np.ones(len(cand)), np.zeros(len(nullk))], np.r_[-cand.z, -nullk.z]),
              "mw_p_greater": mannwhitneyu(-cand.z, -nullk.z, alternative="greater").pvalue,
              "median_expected_dir_z": float(np.median(-cand.z)), "frac_z_beyond_2": float((-cand.z > 2).mean())})
# Same tests after removing what plain DE predicts: residual of z on signed DE score, fitted on all blocks per edit.
for et in ["KO", "OE"]:
    m = (B.edit_type == et) & B.z.notna() & B.de_score_signed.notna()
    b1, b0 = np.polyfit(B.loc[m, "de_score_signed"], B.loc[m, "z"], 1)
    B.loc[m, "z_resid_de"] = B.loc[m, "z"] - (b0 + b1 * B.loc[m, "de_score_signed"])
def resid_test(name, genes_, et, sign, roles=("pos_ctrl", "neg_ctrl")):
    c = B[(B.edit_type == et) & B.target_gene.isin(genes_) & B.role.isin(roles)].dropna(subset=["z_resid_de"])
    n = B[(B.edit_type == et) & (B.role == "null_bg")].dropna(subset=["z_resid_de"])
    hc, hn = sign * c.z_resid_de, sign * n.z_resid_de
    return {"control_set": name + " | DE regressed out", "edit": et, "n_control_blocks": len(c), "n_null_blocks": len(n),
            "auroc_expected_dir": roc_auc_score(np.r_[np.ones(len(hc)), np.zeros(len(hn))], np.r_[hc, hn]),
            "mw_p_greater": mannwhitneyu(hc, hn, alternative="greater").pvalue, "median_expected_dir_z": float(np.median(hc)),
            "frac_z_beyond_2": float((hc > 2).mean())}
tests += [resid_test("pos KO cell-intrinsic", POS_KO_INTRINSIC, "KO", -1), resid_test("NR3C1 KO", POS_OE, "KO", +1),
          resid_test("neg ctrl KO", set(man[man.role == "neg_ctrl"].target_gene), "KO", -1),
          resid_test("Szonja candidates KO", set(cand.target_gene), "KO", -1, roles=("candidate",))]
B.to_csv(OUT / f"{MODEL}_probe_isp_blocks.tsv", sep="\t", index=False)
T = pd.DataFrame([t for t in tests if t])
T.to_csv(OUT / f"{MODEL}_controls_vs_null.tsv", sep="\t", index=False)

pd.set_option("display.width", 250); pd.set_option("display.max_columns", 20); pd.set_option("display.precision", 3)
print("== probe (healthy vs CD_inflamed, donor-grouped CV)\n", probe.to_string(index=False))
print("\n== ISP score vs plain DE (Spearman)\n", corr.to_string(index=False))
print("\n== controls vs null_bg\n", T.to_string(index=False))
ctrl = B[B.role.isin(["pos_ctrl", "neg_ctrl"])].sort_values(["role", "target_gene", "edit_type", "label"])
print("\n== KO effect size, % of healthy-inflamed logit gap (negative = toward healthy)")
print(B[B.edit_type == "KO"].groupby("role").pct_of_gap.describe(percentiles=[.05, .5, .95]).to_string())
top = B[(B.role == "candidate") & (B.edit_type == "KO")].sort_values("z").head(15)
print("\n== top 15 candidate KO blocks\n", top[["target_gene", "label", "n_expressed", "pct_of_gap", "z", "z_resid_de", "log2FC"]].to_string(index=False))
