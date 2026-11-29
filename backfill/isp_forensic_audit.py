#!/usr/bin/env python3
"""Forensic post-hoc audit of Helical MCP and NEMO 4-FM in-silico knockout embeddings.

Tests four hypotheses for why the initial scFM screens reported zero signal:
  1. Helical MCP disease-visibility metric: 1-class radial distance to Healthy centroid
     (score_isp.py) vs donor-grouped 5-fold CV linear probe on the same .npy embeddings,
     plus unexpressed-cell dilution and Helical scGPT per-cell re-binning artifact.
  2. NEMO actual embedding-change rate (||dU|| > 1e-6) among expressed KO cells
     (exposing TranscriptFormer's 2,047-token truncation of low/mid-abundance controls).
  3. Direct Positive (6 cell-intrinsic) vs Negative (8 failed/wrong-way) clinical control
     separation in each NEMO model (full CV, chip-g-only CV, Discovery->Replication),
     both block-level and gene-level, compared against plain DE and a plain log-count
     L2 logistic regression baseline (no FM).
  4. Confounder checks and Geneformer DE-residualized ranking of Szonja's 52 candidates
     (showing why Geneformer captures real IFN-gamma/JAK-STAT pathway topology yet still
     should not drive unconstrained list selection).

Run from the repo root (local CPU, ~25 s, 0 Helical credits, does not modify any CSV):
    uv run --no-project --with anndata,numpy,pandas,scipy,scikit-learn python -I \
        backfill/isp_forensic_audit.py
"""
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import mannwhitneyu, norm, spearmanr
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler

OUT = Path("backfill/isp_diagnostics")
OUT.mkdir(parents=True, exist_ok=True)

POS_IN = {"JAK1", "JAK2", "TYK2", "MAP3K8", "TNF", "TNFSF15"}


def unit(M: np.ndarray) -> np.ndarray:
    return M / np.maximum(np.linalg.norm(M, axis=-1, keepdims=True), 1e-12)


def audit_helical():
    A = ad.read_h5ad("artifacts/helical_isp/ibd_final_list_ko.h5ad")
    X = A.X.tocsr() if sp.issparse(A.X) else sp.csr_matrix(A.X)
    obs = A.obs.copy()
    obs["label"] = obs["label"].astype(str)
    obs["perturbation"] = obs["perturbation"].astype(str)
    obs["individual_id"] = obs["individual_id"].astype(str)
    obs["base_id"] = A.obs_names.str.rsplit("__", n=1).str[0]
    man = pd.read_csv("backfill/helical_isp/isp_manifest.tsv", sep="\t", keep_default_na=False)
    man["tag"] = np.where(man.role.eq("null"), "null_" + man.gene, man.gene)

    de5 = pd.read_csv("results/stage_05_donor_de/full/primary.tsv.gz", sep="\t")
    de5 = de5[de5.contrast == "inflamed_vs_healthy"]
    de5["sz"] = np.sign(de5.log2FC) * norm.isf(de5.p.clip(lower=1e-300) / 2)
    de_map = de5.groupby(["label_code", "symbol"]).sz.mean().to_dict()
    code = {"Macrophages ITGA4+": "itga4", "Macrophages CD163-hi": "cd163_hi", "Fibroblasts": "fibro"}

    summ_rows, gf_gene_rows = [], []
    for mname, path in [
        ("helical_geneformer", "artifacts/helical_isp/geneformer.npy"),
        ("helical_scgpt", "artifacts/helical_isp/scgpt.npy"),
    ]:
        E = np.load(path, allow_pickle=False).astype(np.float64)
        U = unit(E)
        for lab in ["Macrophages ITGA4+", "Macrophages CD163-hi", "Fibroblasts"]:
            m_ref = (obs.label == lab) & (obs.perturbation == "reference")
            m_ctl = (obs.label == lab) & (obs.perturbation == "control")
            bidx = np.where(m_ref | m_ctl)[0]
            y = (obs.perturbation.iloc[bidx] == "control").to_numpy().astype(int)
            dons = obs.individual_id.iloc[bidx].to_numpy()
            sc = StandardScaler().fit(E[bidx])
            Xb = sc.transform(E[bidx])
            oof = np.zeros(len(bidx))
            mods, fof = [], {}
            for f, (tr, te) in enumerate(GroupKFold(5).split(Xb, y, dons)):
                clf = LogisticRegression(C=0.05, max_iter=5000).fit(Xb[tr], y[tr])
                mods.append(clf)
                oof[te] = clf.decision_function(Xb[te])
                for i in te:
                    fof[obs.base_id.iloc[bidx[i]]] = f
            cell_auc = roc_auc_score(y, oof)
            dl = pd.DataFrame({"d": dons, "y": y, "s": oof}).groupby("d").agg(y=("y", "first"), s=("s", "mean"))
            don_auc = roc_auc_score(dl.y, dl.s)

            cidx = np.where(m_ctl)[0]
            cids = obs.base_id.iloc[cidx].to_numpy()
            coof = np.array([oof[np.where(bidx == ci)[0][0]] for ci in cidx])
            cfolds = np.array([fof[cid] for cid in cids])

            noop_norms, expr_norms, expr_zero_fracs, g_rows = [], [], [], []
            for _, r in man[man.label == lab].iterrows():
                gidx = np.where((obs.label == lab) & (obs.perturbation == r.tag))[0]
                gcol = A.var_names.get_loc(r.gene)
                expr_mask = np.asarray(X[cidx, gcol].todense()).ravel() > 0
                dnorm = np.linalg.norm(U[gidx] - U[cidx], axis=1)
                changed = dnorm > 1e-6
                if (~expr_mask).any():
                    noop_norms.append(float(np.median(dnorm[~expr_mask])))
                if expr_mask.any():
                    expr_norms.append(float(np.median(dnorm[expr_mask])))
                    expr_zero_fracs.append(float((~changed[expr_mask]).mean()))
                Xg = sc.transform(E[gidx])
                lp = np.empty(len(gidx))
                for f in range(5):
                    sel = cfolds == f
                    if sel.any():
                        lp[sel] = mods[f].decision_function(Xg[sel])
                dlogit = lp - coof
                rec = {
                    "model": mname,
                    "label": lab,
                    "gene": r.gene,
                    "role": r.role,
                    "rank_in_list": r.rank_in_list,
                    "n_expr": int(expr_mask.sum()),
                    "n_changed": int(changed.sum()),
                    "dlogit_changed": float(dlogit[changed].mean()) if changed.any() else np.nan,
                    "dlogit_all": float(dlogit.mean()),
                    "med_dnorm_expr": float(np.median(dnorm[expr_mask])) if expr_mask.any() else np.nan,
                    "de_signed_z": de_map.get((code[lab], r.gene), np.nan),
                }
                g_rows.append(rec)
                if mname == "helical_geneformer":
                    gf_gene_rows.append(rec)

            gdf = pd.DataFrame(g_rows).dropna(subset=["dlogit_changed"])
            cand = gdf[gdf.role == "candidate"]
            nul = gdf[gdf.role == "null"]
            auc_cn = roc_auc_score(
                np.r_[np.ones(len(cand)), np.zeros(len(nul))],
                np.r_[-cand.dlogit_changed, -nul.dlogit_changed],
            )
            rho_de = float(spearmanr(cand.dlogit_changed, cand.de_signed_z, nan_policy="omit").statistic)
            summ_rows.append(
                {
                    "model": mname,
                    "label": lab,
                    "linear_probe_cell_auroc": cell_auc,
                    "linear_probe_donor_auroc": don_auc,
                    "noop_med_dnorm": float(np.median(noop_norms)),
                    "expr_med_dnorm": float(np.median(expr_norms)),
                    "expr_but_unchanged_frac": float(np.mean(expr_zero_fracs)),
                    "cand_vs_null_auroc_changed": auc_cn,
                    "rho_cand_dlogit_vs_de": rho_de,
                }
            )

    summ = pd.DataFrame(summ_rows)
    gf_genes = pd.DataFrame(gf_gene_rows).sort_values(["label", "dlogit_changed"])
    summ.to_csv(OUT / "forensic_helical_linear_probe.tsv", sep="\t", index=False, float_format="%.4g")
    gf_genes.to_csv(OUT / "forensic_helical_geneformer_genes.tsv", sep="\t", index=False, float_format="%.4g")
    return summ, gf_genes


def audit_nemo():
    gfb = pd.read_csv("results/isp_probe_check/geneformer_probe_isp_blocks.tsv", sep="\t")
    de_lu = gfb[gfb.edit_type == "KO"].set_index(["label", "target_gene"])["de_score_signed"].to_dict()

    # 1. Plain log-count L2 logistic baseline on unperturbed_panel.h5ad (no FM)
    A = ad.read_h5ad("artifacts/nemo_ibd_fm/data/unperturbed_panel.h5ad")
    X = A.X.tocsr().astype(np.float64)
    tot = np.maximum(np.asarray(X.sum(1)).ravel(), 1.0)
    Xlog = sp.diags(1e4 / tot) @ X
    Xlog.data = np.log1p(Xlog.data)
    ao = A.obs.copy()
    for c in ["label", "condition", "individual_id", "chip_version", "cohort"]:
        ao[c] = ao[c].astype(str)

    ko_ref = gfb[gfb.edit_type == "KO"].copy()
    test_genes = sorted(set(ko_ref[ko_ref.role.isin(["pos_ctrl", "neg_ctrl", "null_bg", "candidate"])].target_gene))
    lc_rows = []
    for lbl in sorted(ao.label.unique()):
        m = (ao.label == lbl).to_numpy()
        Xl = Xlog[m]
        y = (ao.condition.iloc[m] == "CD_inflamed").to_numpy().astype(int)
        g = ao.individual_id.iloc[m].to_numpy()
        keep = np.asarray((Xl > 0).sum(0)).ravel() >= 5
        Xld = Xl[:, keep].toarray()
        kept_map = {s: i for i, s in enumerate(A.var_names[keep])}
        sc = StandardScaler().fit(Xld)
        Xs = sc.transform(Xld)
        inf_local = np.where(y == 1)[0]
        inf_pos = {li: pi for pi, li in enumerate(inf_local)}
        W_cell = np.zeros((len(inf_local), Xld.shape[1]), dtype=np.float32)
        for tr, te in GroupKFold(5).split(Xs, y, g):
            clf = LogisticRegression(C=0.05, max_iter=2000).fit(Xs[tr], y[tr])
            w_raw = clf.coef_[0] / np.maximum(sc.scale_, 1e-12)
            for li in te:
                if li in inf_pos:
                    W_cell[inf_pos[li]] = -w_raw * Xld[li]
        for tg in test_genes:
            if tg not in kept_map:
                continue
            j = kept_map[tg]
            expr = Xld[inf_local, j] > 0
            if not expr.any():
                continue
            sub = ko_ref[(ko_ref.label == lbl) & (ko_ref.target_gene == tg)]
            if len(sub) == 0:
                continue
            lc_rows.append({"label": lbl, "role": sub.role.iloc[0], "target_gene": tg, "score_lc": float(W_cell[expr, j].mean())})

    LC = pd.DataFrame(lc_rows)
    nul_lc = LC[LC.role == "null_bg"].groupby("label").score_lc.agg(["mean", "std"])
    LC = LC.join(nul_lc, on="label")
    LC["z_lc"] = (LC.score_lc - LC["mean"]) / LC["std"]

    # Merge Geneformer blocks with plain log-count LR baseline
    M = ko_ref.merge(LC[["label", "target_gene", "score_lc", "z_lc"]], on=["label", "target_gene"], how="inner")
    m_ok = M.z.notna() & M.z_lc.notna()
    b1, b0 = np.polyfit(M.loc[m_ok, "z_lc"], M.loc[m_ok, "z"], 1)
    M.loc[m_ok, "z_gf_resid_lc"] = M.loc[m_ok, "z"] - (b0 + b1 * M.loc[m_ok, "z_lc"])

    gm = (
        M[M.role.isin(["pos_ctrl", "neg_ctrl"])]
        .groupby(["role", "target_gene"], as_index=False)
        .agg(
            n_labels=("z", "size"),
            mean_log2FC=("log2FC", "mean"),
            mean_de_score=("de_score_signed", "mean"),
            mean_z_gf=("z", "mean"),
            mean_z_gf_resid_de=("z_resid_de", "mean"),
            mean_z_logcount=("z_lc", "mean"),
            mean_z_gf_resid_lc=("z_gf_resid_lc", "mean"),
        )
        .sort_values(["role", "mean_z_gf"])
    )
    gm.to_csv(OUT / "forensic_nemo_geneformer_vs_logcount.tsv", sep="\t", index=False, float_format="%.4g")

    # 2. Coverage & Pos vs Neg control AUROCs across models and probe regimes (changed-only cells)
    cov_rows, res_rows = [], []

    # Add baselines first (plain DE, plain log2FC, plain log-count LR, and Geneformer resid-on-LC)
    def add_row(model, regime, level, metric, p_vals, n_vals, sign=-1):
        auc = roc_auc_score(np.r_[np.ones(len(p_vals)), np.zeros(len(n_vals))], np.r_[sign * p_vals, sign * n_vals])
        pval = mannwhitneyu(sign * p_vals, sign * n_vals, alternative="greater").pvalue
        res_rows.append(
            {
                "model": model,
                "regime": regime,
                "level": level,
                "metric": metric,
                "n_pos": len(p_vals),
                "n_neg": len(n_vals),
                "auroc_pos_vs_neg": auc,
                "mw_p": pval,
            }
        )

    gp = gm[(gm.role == "pos_ctrl") & gm.target_gene.isin(POS_IN)]
    gn = gm[gm.role == "neg_ctrl"]
    add_row("plain_de", "stage05_panel", "gene", "de_score_signed", gp.mean_de_score.to_numpy(), gn.mean_de_score.to_numpy(), sign=+1)
    add_row("plain_de", "stage05_panel", "gene", "log2FC", gp.mean_log2FC.to_numpy(), gn.mean_log2FC.to_numpy(), sign=+1)
    add_row("logcount_lr", "full_cv", "gene", "z_lc", gp.mean_z_logcount.to_numpy(), gn.mean_z_logcount.to_numpy(), sign=-1)
    add_row("geneformer", "full_cv_orig", "gene", "z", gp.mean_z_gf.to_numpy(), gn.mean_z_gf.to_numpy(), sign=-1)
    add_row("geneformer", "full_cv_orig", "gene", "z_resid_de", gp.mean_z_gf_resid_de.to_numpy(), gn.mean_z_gf_resid_de.to_numpy(), sign=-1)
    add_row("geneformer", "full_cv_orig", "gene", "z_resid_logcount", gp.mean_z_gf_resid_lc.to_numpy(), gn.mean_z_gf_resid_lc.to_numpy(), sign=-1)

    p_m = M[(M.role == "pos_ctrl") & M.target_gene.isin(POS_IN)]
    n_m = M[M.role == "neg_ctrl"]
    add_row("logcount_lr", "full_cv", "block", "z_lc", p_m.z_lc.to_numpy(), n_m.z_lc.to_numpy(), sign=-1)
    add_row("geneformer", "full_cv_orig", "block", "z_resid_logcount", p_m.z_gf_resid_lc.to_numpy(), n_m.z_gf_resid_lc.to_numpy(), sign=-1)

    for model in ["geneformer", "transcriptformer", "scgpt"]:
        z = np.load(f"artifacts/nemo_ibd_fm/outputs/{model}_emb.npz", allow_pickle=True)
        E = z["emb"].astype(np.float64)
        U = unit(E)
        obs = pd.DataFrame({k: z[k] for k in z.files if z[k].ndim == 1 and len(z[k]) == len(E)})
        for c in ["label", "role", "target_gene", "edit_type", "orig_cell_id", "condition", "individual_id", "cohort", "chip_version"]:
            obs[c] = obs[c].astype(str)
        chip_g_val = [v for v in obs.chip_version.unique() if "g" in v.lower()][0]

        base_m = obs.role.isin(["healthy_ref", "inflamed_base"]).to_numpy()
        base_map = {(l, cid): i for i, l, cid in zip(np.where(base_m)[0], obs.label[base_m], obs.orig_cell_id[base_m])}

        ko_m = (obs.edit_type == "KO") & obs.role.isin(["pos_ctrl", "neg_ctrl", "candidate", "null_bg"]) & obs.gene_expressed_before.astype(bool)
        ko_idx = np.where(ko_m)[0]
        src_idx = np.array([base_map[(obs.label.iat[i], obs.orig_cell_id.iat[i])] for i in ko_idx])
        dnorm = np.linalg.norm(U[ko_idx] - U[src_idx], axis=1)
        ko_df = obs.iloc[ko_idx][["role", "target_gene"]].copy()
        ko_df["changed"] = dnorm > 1e-6
        for (role, tg), grp in ko_df[ko_df.role.isin(["pos_ctrl", "neg_ctrl"])].groupby(["role", "target_gene"]):
            cov_rows.append(
                {
                    "model": model,
                    "role": role,
                    "target_gene": tg,
                    "n_expr_cells": int(len(grp)),
                    "n_changed_cells": int(grp.changed.sum()),
                    "frac_changed": float(grp.changed.mean()),
                }
            )

        for mode in ["full_cv_changed", "chip_g_cv_changed", "disc_to_repl_changed"]:
            cell_res = []
            for lbl in sorted(obs.label.unique()):
                b = obs.index[(obs.label == lbl) & obs.role.isin(["healthy_ref", "inflamed_base"])].to_numpy()
                if mode == "chip_g_cv_changed":
                    b_tr = b[obs.loc[b, "chip_version"] == chip_g_val]
                    if len(set(obs.loc[b_tr, "condition"])) < 2:
                        continue
                elif mode == "disc_to_repl_changed":
                    b_tr = b[obs.loc[b, "cohort"] == "Discovery"]
                    b_te = b[obs.loc[b, "cohort"] == "Replication"]
                    if len(set(obs.loc[b_tr, "condition"])) < 2 or len(set(obs.loc[b_te, "condition"])) < 2:
                        continue
                else:
                    b_tr = b

                if mode == "disc_to_repl_changed":
                    sc = StandardScaler().fit(E[b_tr])
                    clf = LogisticRegression(C=0.05, max_iter=5000).fit(
                        sc.transform(E[b_tr]), (obs.loc[b_tr, "condition"] == "CD_inflamed").astype(int)
                    )
                    p_idx = np.where(
                        (obs.label == lbl)
                        & (obs.edit_type == "KO")
                        & (obs.cohort == "Replication")
                        & obs.role.isin(["pos_ctrl", "neg_ctrl", "candidate", "null_bg"])
                        & obs.gene_expressed_before.astype(bool)
                    )[0]
                    if len(p_idx) == 0:
                        continue
                    s_idx = np.array([base_map[(lbl, obs.orig_cell_id.iat[i])] for i in p_idx])
                    keep = np.linalg.norm(U[p_idx] - U[s_idx], axis=1) > 1e-6
                    p_idx, s_idx = p_idx[keep], s_idx[keep]
                    if len(p_idx) == 0:
                        continue
                    dlogit = clf.decision_function(sc.transform(E[p_idx])) - clf.decision_function(sc.transform(E[s_idx]))
                else:
                    sc = StandardScaler().fit(E[b_tr])
                    Xb = sc.transform(E[b_tr])
                    yb = (obs.loc[b_tr, "condition"] == "CD_inflamed").to_numpy().astype(int)
                    gb = obs.loc[b_tr, "individual_id"].to_numpy()
                    n_splits = min(5, len(set(gb)))
                    f_dict, fold_of = {}, {}
                    for f, (tr, te) in enumerate(GroupKFold(n_splits).split(Xb, yb, gb)):
                        if len(set(yb[tr])) < 2:
                            continue
                        f_dict[f] = LogisticRegression(C=0.05, max_iter=5000).fit(Xb[tr], yb[tr])
                        for i in te:
                            fold_of[obs.at[b_tr[i], "orig_cell_id"]] = f
                    p_mask = (
                        (obs.label == lbl)
                        & (obs.edit_type == "KO")
                        & obs.role.isin(["pos_ctrl", "neg_ctrl", "candidate", "null_bg"])
                        & obs.gene_expressed_before.astype(bool)
                    )
                    if mode == "chip_g_cv_changed":
                        p_mask = p_mask & (obs.chip_version == chip_g_val)
                    p_idx = np.where(p_mask)[0]
                    if len(p_idx) == 0:
                        continue
                    s_idx = np.array([base_map[(lbl, obs.orig_cell_id.iat[i])] for i in p_idx])
                    keep = np.linalg.norm(U[p_idx] - U[s_idx], axis=1) > 1e-6
                    p_idx, s_idx = p_idx[keep], s_idx[keep]
                    if len(p_idx) == 0:
                        continue
                    folds = np.array([fold_of.get(obs.orig_cell_id.iat[i], -1) for i in p_idx])
                    ok = np.array([f in f_dict for f in folds])
                    p_idx, s_idx, folds = p_idx[ok], s_idx[ok], folds[ok]
                    Xp, Xs = sc.transform(E[p_idx]), sc.transform(E[s_idx])
                    dlogit = np.empty(len(p_idx))
                    for f, clf in f_dict.items():
                        sel = folds == f
                        if sel.any():
                            dlogit[sel] = clf.decision_function(Xp[sel]) - clf.decision_function(Xs[sel])
                df_c = obs.iloc[p_idx][["label", "role", "target_gene"]].copy()
                df_c["dlogit"] = dlogit
                cell_res.append(df_c)

            Cdf = pd.concat(cell_res, ignore_index=True)
            B = Cdf.groupby(["label", "role", "target_gene"], as_index=False).agg(n=("dlogit", "size"), score=("dlogit", "mean"))
            nul_st = B[B.role == "null_bg"].groupby("label").score.agg(["mean", "std"])
            B = B.join(nul_st, on="label")
            B["z"] = (B.score - B["mean"]) / B["std"]
            B["de"] = [de_lu.get((l, g), np.nan) for l, g in zip(B.label, B.target_gene)]
            m = B.z.notna() & B.de.notna()
            b1, b0 = np.polyfit(B.loc[m, "de"], B.loc[m, "z"], 1)
            B.loc[m, "z_resid_de"] = B.loc[m, "z"] - (b0 + b1 * B.loc[m, "de"])

            p_b = B[(B.role == "pos_ctrl") & B.target_gene.isin(POS_IN)].dropna(subset=["z", "z_resid_de"])
            n_b = B[B.role == "neg_ctrl"].dropna(subset=["z", "z_resid_de"])
            add_row(model, mode, "block", "z", p_b.z.to_numpy(), n_b.z.to_numpy(), sign=-1)
            add_row(model, mode, "block", "z_resid_de", p_b.z_resid_de.to_numpy(), n_b.z_resid_de.to_numpy(), sign=-1)

            g_b = B[B.role.isin(["pos_ctrl", "neg_ctrl"])].groupby(["role", "target_gene"], as_index=False)[["z", "z_resid_de"]].mean()
            gp_b = g_b[(g_b.role == "pos_ctrl") & g_b.target_gene.isin(POS_IN)].dropna(subset=["z_resid_de"])
            gn_b = g_b[g_b.role == "neg_ctrl"].dropna(subset=["z_resid_de"])
            add_row(model, mode, "gene", "z_resid_de", gp_b.z_resid_de.to_numpy(), gn_b.z_resid_de.to_numpy(), sign=-1)

    cov_df = pd.DataFrame(cov_rows)
    res_df = pd.DataFrame(res_rows)
    cov_df.to_csv(OUT / "forensic_nemo_coverage.tsv", sep="\t", index=False, float_format="%.4g")
    res_df.to_csv(OUT / "forensic_nemo_pos_vs_neg.tsv", sep="\t", index=False, float_format="%.4g")
    return cov_df, res_df, gm


def main():
    pd.set_option("display.width", 220)
    pd.set_option("display.max_columns", 20)
    hsumm, _ = audit_helical()
    cov, res, gm = audit_nemo()
    print("=== HELICAL LINEAR PROBE SUMMARY ===")
    print(hsumm.round(4).to_string(index=False))
    print("\n=== NEMO POS VS NEG CONTROLS ===")
    print(res.round(4).to_string(index=False))
    print("\n=== GENEFORMER VS LOG-COUNT PER-GENE ===")
    print(gm.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
