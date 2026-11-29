#!/usr/bin/env python3
"""Zero-credit post-hoc diagnostics on existing local scFM embeddings:
  1. KO vs OE directional asymmetry (NEMO 4-FM: Geneformer, TranscriptFormer, STATE SE, scGPT)
  2. k-NN manifold escape, orthogonal-vs-parallel excursion (R_perp / ||delta||), and
     cell-type identity preservation / centroid margin on BOTH:
       - Helical MCP embeddings (artifacts/helical_isp/{geneformer,scgpt}.npy)
       - NEMO 4-FM embeddings   (artifacts/nemo_ibd_fm/outputs/<model>_emb.npz)

Run from the repo root (local CPU, ~30 s, 0 Helical credits, does not modify any submission list):
    uv run --no-project --with anndata,numpy,pandas,scipy,scikit-learn python -I \
        backfill/isp_manifold_asymmetry.py
"""
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr
from sklearn.metrics import roc_auc_score
from sklearn.neighbors import NearestNeighbors

OUT = Path("backfill/isp_diagnostics")
OUT.mkdir(parents=True, exist_ok=True)

K_NN = 15
NEMO_MODELS = ["geneformer", "transcriptformer", "state_se", "scgpt"]
HELICAL_MODELS = {
    "helical_geneformer": Path("artifacts/helical_isp/geneformer.npy"),
    "helical_scgpt": Path("artifacts/helical_isp/scgpt.npy"),
}
POS_KO_INTRINSIC = {"JAK1", "JAK2", "TYK2", "MAP3K8", "TNF", "TNFSF15"}


def unit(M: np.ndarray) -> np.ndarray:
    n = np.linalg.norm(M, axis=-1, keepdims=True)
    return M / np.maximum(n, 1e-12)


# =====================================================================
# 1. KO vs OE directional asymmetry on NEMO 4-FM probe blocks
# =====================================================================
def run_ko_oe_asymmetry():
    rows_pair, rows_sum, rows_ctrl = [], [], []
    per_model_asym = {}

    for model in NEMO_MODELS:
        df = pd.read_csv(f"results/isp_probe_check/{model}_probe_isp_blocks.tsv", sep="\t")
        ko = df[df.edit_type == "KO"].set_index(["label", "role", "target_gene"])
        oe = df[df.edit_type == "OE"].set_index(["label", "role", "target_gene"])
        idx = ko.index.intersection(oe.index)
        P = pd.DataFrame(
            {
                "model": model,
                "label": idx.get_level_values(0),
                "role": idx.get_level_values(1),
                "target_gene": idx.get_level_values(2),
                "score_KO": ko.loc[idx, "score"].to_numpy(),
                "score_OE": oe.loc[idx, "score"].to_numpy(),
                "z_KO": ko.loc[idx, "z"].to_numpy(),
                "z_OE": oe.loc[idx, "z"].to_numpy(),
                "pct_KO": ko.loc[idx, "pct_of_gap"].to_numpy(),
                "pct_OE": oe.loc[idx, "pct_of_gap"].to_numpy(),
                "de_score_signed": ko.loc[idx, "de_score_signed"].to_numpy(),
                "log2FC": ko.loc[idx, "log2FC"].to_numpy(),
            }
        ).dropna(subset=["score_KO", "score_OE"])

        # F(d) = -score (positive = shift toward Healthy); delta_dir = F(KO) - F(OE) = score_OE - score_KO
        P["delta_dir_score"] = P.score_OE - P.score_KO
        P["delta_dir_z"] = P.z_OE - P.z_KO  # (-z_KO) - (-z_OE)
        P["opposite_sign"] = (P.score_KO * P.score_OE) < 0
        P["ko_healthy_oe_inflamed"] = (P.score_KO < 0) & (P.score_OE > 0)

        # DE-residualized delta_dir_z
        m = P.delta_dir_z.notna() & P.de_score_signed.notna()
        b1, b0 = np.polyfit(P.loc[m, "de_score_signed"], P.loc[m, "delta_dir_z"], 1)
        P.loc[m, "delta_dir_z_resid_de"] = P.loc[m, "delta_dir_z"] - (b0 + b1 * P.loc[m, "de_score_signed"])

        rows_pair.append(P)
        per_model_asym[model] = P

        for subset, sub in [("all_pairs", P), ("candidates", P[P.role == "candidate"]), ("null_bg", P[P.role == "null_bg"])]:
            rho, pval = spearmanr(sub.score_KO, sub.score_OE)
            rows_sum.append(
                {
                    "model": model,
                    "subset": subset,
                    "n_pairs": len(sub),
                    "spearman_KO_vs_OE": rho,
                    "spearman_p": pval,
                    "frac_opposite_sign": float(sub.opposite_sign.mean()),
                    "frac_KO_healthy_OE_inflamed": float(sub.ko_healthy_oe_inflamed.mean()),
                    "median_delta_dir_z": float(sub.delta_dir_z.median()),
                    "rho_delta_dir_vs_DE": float(spearmanr(sub.delta_dir_z, sub.de_score_signed, nan_policy="omit").statistic),
                }
            )

        # Control discrimination using delta_dir_z (raw and DE-residualized)
        nul = P[P.role == "null_bg"]
        for cname, csub, sign in [
            ("pos_KO_intrinsic", P[(P.role == "pos_ctrl") & P.target_gene.isin(POS_KO_INTRINSIC)], +1),
            ("NR3C1_agonist_OE", P[(P.role == "pos_ctrl") & (P.target_gene == "NR3C1")], -1),
            ("neg_ctrl", P[P.role == "neg_ctrl"], +1),
            ("candidates", P[P.role == "candidate"], +1),
        ]:
            if csub.empty:
                continue
            for col in ["delta_dir_z", "delta_dir_z_resid_de"]:
                hc = sign * csub[col].dropna().to_numpy()
                hn = sign * nul[col].dropna().to_numpy()
                auc = roc_auc_score(np.r_[np.ones(len(hc)), np.zeros(len(hn))], np.r_[hc, hn])
                mw_p = mannwhitneyu(hc, hn, alternative="greater").pvalue
                rows_ctrl.append(
                    {
                        "model": model,
                        "metric": col,
                        "group": cname,
                        "n_group": len(hc),
                        "n_null": len(hn),
                        "auroc_vs_null": auc,
                        "mw_p": mw_p,
                        "median_val": float(np.median(hc)),
                    }
                )

    all_pairs = pd.concat(rows_pair, ignore_index=True)

    # 4-model ensemble delta_dir_z (capped per model at +-5 before averaging, matching isp_probe_ensemble.py)
    ens_df = all_pairs.copy()
    ens_df["dz_cap"] = ens_df.delta_dir_z.clip(-5, 5)
    ens = (
        ens_df.groupby(["label", "role", "target_gene"], as_index=False)
        .agg(
            n_models=("model", "nunique"),
            ens_delta_dir_z=("dz_cap", "mean"),
            n_models_opposite=("opposite_sign", "sum"),
            n_models_ko_h_oe_i=("ko_healthy_oe_inflamed", "sum"),
            de_score_signed=("de_score_signed", "first"),
        )
    )
    m = ens.ens_delta_dir_z.notna() & ens.de_score_signed.notna()
    b1, b0 = np.polyfit(ens.loc[m, "de_score_signed"], ens.loc[m, "ens_delta_dir_z"], 1)
    ens.loc[m, "ens_delta_dir_z_resid_de"] = ens.loc[m, "ens_delta_dir_z"] - (b0 + b1 * ens.loc[m, "de_score_signed"])

    nul_e = ens[ens.role == "null_bg"]
    for cname, csub, sign in [
        ("pos_KO_intrinsic", ens[(ens.role == "pos_ctrl") & ens.target_gene.isin(POS_KO_INTRINSIC)], +1),
        ("NR3C1_agonist_OE", ens[(ens.role == "pos_ctrl") & (ens.target_gene == "NR3C1")], -1),
        ("neg_ctrl", ens[ens.role == "neg_ctrl"], +1),
        ("candidates", ens[ens.role == "candidate"], +1),
    ]:
        for col in ["ens_delta_dir_z", "ens_delta_dir_z_resid_de"]:
            hc = sign * csub[col].dropna().to_numpy()
            hn = sign * nul_e[col].dropna().to_numpy()
            auc = roc_auc_score(np.r_[np.ones(len(hc)), np.zeros(len(hn))], np.r_[hc, hn])
            mw_p = mannwhitneyu(hc, hn, alternative="greater").pvalue
            rows_ctrl.append(
                {
                    "model": "ensemble_4fm",
                    "metric": col,
                    "group": cname,
                    "n_group": len(hc),
                    "n_null": len(hn),
                    "auroc_vs_null": auc,
                    "mw_p": mw_p,
                    "median_val": float(np.median(hc)),
                }
            )

    all_pairs.to_csv(OUT / "nemo_ko_oe_asymmetry_pairs.tsv", sep="\t", index=False, float_format="%.5g")
    ens.to_csv(OUT / "nemo_ko_oe_asymmetry_ensemble.tsv", sep="\t", index=False, float_format="%.5g")
    sum_df = pd.DataFrame(rows_sum)
    ctrl_df = pd.DataFrame(rows_ctrl)
    sum_df.to_csv(OUT / "nemo_ko_oe_asymmetry_summary.tsv", sep="\t", index=False, float_format="%.4g")
    ctrl_df.to_csv(OUT / "nemo_ko_oe_asymmetry_controls.tsv", sep="\t", index=False, float_format="%.4g")
    return sum_df, ctrl_df, ens


# =====================================================================
# 2. Manifold / k-NN / Orthogonal Excursion / Identity Diagnostics
# =====================================================================
def compute_manifold_stats(
    U_base: np.ndarray,
    base_labels: np.ndarray,
    base_is_healthy: np.ndarray,
    base_ids: np.ndarray,
    U_pert: np.ndarray,
    pert_labels: np.ndarray,
    pert_src_ids: np.ndarray,
    pert_meta: pd.DataFrame,
    model_name: str,
    source_suite: str,
):
    """All geometry is computed on L2-normalized embeddings (cosine metric)."""
    labels = sorted(set(base_labels))
    lab_to_idx = {l: i for i, l in enumerate(labels)}
    # Cell-type centroids on unperturbed manifold
    cents = np.vstack([unit(U_base[base_labels == l].mean(0, keepdims=True)) for l in labels])

    # Precompute per-label healthy-inflamed unit axis, kNN index, and baseline kNN radius
    base_id_to_pos = {cid: i for i, cid in enumerate(base_ids)}
    per_label = {}
    for l in labels:
        m = base_labels == l
        Ul = U_base[m]
        hl = base_is_healthy[m]
        v = Ul[hl].mean(0) - Ul[~hl].mean(0)
        v_norm = float(np.linalg.norm(v))
        v_hat = v / max(v_norm, 1e-12)
        nn = NearestNeighbors(n_neighbors=min(K_NN + 1, len(Ul)), metric="cosine").fit(Ul)
        d_self, _ = nn.kneighbors(Ul)
        r_knn = float(d_self[:, 1:].mean())  # exclude self
        # Precompute mapping from global base index to label-local manifold index so we exclude
        # the cell's own unedited copy from its k-NN manifold neighborhood too.
        local_idx_map = {int(gidx): lidx for lidx, gidx in enumerate(np.where(m)[0])}
        per_label[l] = (v_hat, v_norm, nn, r_knn, local_idx_map)

    # Cell-type margins for all unperturbed cells
    sim_base = U_base @ cents.T
    base_top2 = np.partition(sim_base, -2, axis=1)[:, -2:]
    base_own_idx = np.array([lab_to_idx[l] for l in base_labels])
    base_own_sim = sim_base[np.arange(len(U_base)), base_own_idx]
    # Best other centroid similarity
    sim_base_other = sim_base.copy()
    sim_base_other[np.arange(len(U_base)), base_own_idx] = -np.inf
    base_margin = base_own_sim - sim_base_other.max(axis=1)
    base_pred = np.argmax(sim_base, axis=1) == base_own_idx

    # Perturbed cells matched to source unperturbed cell
    src_pos = np.array([base_id_to_pos[cid] for cid in pert_src_ids])
    U_src = U_base[src_pos]
    delta = U_pert - U_src
    delta_norm = np.linalg.norm(delta, axis=1)

    sim_pert = U_pert @ cents.T
    pert_own_idx = np.array([lab_to_idx[l] for l in pert_labels])
    pert_own_sim = sim_pert[np.arange(len(U_pert)), pert_own_idx]
    sim_pert_other = sim_pert.copy()
    sim_pert_other[np.arange(len(U_pert)), pert_own_idx] = -np.inf
    pert_margin = pert_own_sim - sim_pert_other.max(axis=1)
    pert_pred_own = np.argmax(sim_pert, axis=1) == pert_own_idx
    src_pred_own = base_pred[src_pos]
    delta_margin = pert_margin - base_margin[src_pos]

    d_par = np.zeros(len(U_pert), dtype=np.float64)
    r_perp = np.zeros(len(U_pert), dtype=np.float64)
    knn_ratio_pert = np.zeros(len(U_pert), dtype=np.float64)
    knn_ratio_src = np.zeros(len(U_pert), dtype=np.float64)
    axis_gap = np.zeros(len(U_pert), dtype=np.float64)

    for l in labels:
        m = pert_labels == l
        if not np.any(m):
            continue
        v_hat, v_norm, nn, r_knn, local_idx_map = per_label[l]
        dm = delta[m]
        dp = dm @ v_hat
        rp = np.linalg.norm(dm - np.outer(dp, v_hat), axis=1)
        d_par[m] = dp
        r_perp[m] = rp
        axis_gap[m] = v_norm
        # kNN distance of perturbed cell and its unedited source cell to the K_NN nearest *other*
        # cells on the unperturbed label manifold (excluding each cell's own unedited copy).
        dists_p, idxs_p = nn.kneighbors(U_pert[m], n_neighbors=K_NN + 1)
        dists_s, idxs_s = nn.kneighbors(U_src[m], n_neighbors=K_NN + 1)
        self_local = np.array([local_idx_map[int(sp)] for sp in src_pos[m]])
        def mean_excl_self(dists, idxs):
            is_self = idxs == self_local[:, None]
            has_self = is_self.any(axis=1)
            # drop self if among top K_NN+1, else drop the (K_NN+1)-th farthest neighbor
            drop_col = np.where(has_self, np.argmax(is_self, axis=1), K_NN)
            keep_mask = np.ones_like(dists, dtype=bool)
            keep_mask[np.arange(len(dists)), drop_col] = False
            return dists[keep_mask].reshape(len(dists), K_NN).mean(axis=1)
        knn_ratio_pert[m] = mean_excl_self(dists_p, idxs_p) / max(r_knn, 1e-12)
        knn_ratio_src[m] = mean_excl_self(dists_s, idxs_s) / max(r_knn, 1e-12)

    out = pert_meta.copy().reset_index(drop=True)
    out["suite"] = source_suite
    out["model"] = model_name
    out["delta_norm"] = delta_norm
    out["delta_par"] = d_par
    out["delta_par_pct_gap"] = 100.0 * d_par / np.maximum(axis_gap, 1e-12)
    out["R_perp"] = r_perp
    with np.errstate(divide="ignore", invalid="ignore"):
        out["dir_purity"] = np.where(delta_norm > 1e-9, np.abs(d_par) / delta_norm, np.nan)
    out["knn_ratio_pert"] = knn_ratio_pert
    out["knn_ratio_src"] = knn_ratio_src
    out["delta_knn_ratio"] = knn_ratio_pert - knn_ratio_src
    out["knn_escape_gt15"] = knn_ratio_pert > 1.5
    out["own_type_pert"] = pert_pred_own
    out["own_type_src"] = src_pred_own
    out["delta_id_margin"] = delta_margin
    return out


def run_helical_manifold():
    A = ad.read_h5ad("artifacts/helical_isp/ibd_final_list_ko.h5ad")
    obs = A.obs[["label", "perturbation"]].astype(str).copy()
    base_id = A.obs_names.str.rsplit("__", n=1).str[0].to_numpy()
    man = pd.read_csv("backfill/helical_isp/isp_manifest.tsv", sep="\t", keep_default_na=False)
    man["tag"] = np.where(man.role.eq("null"), "null_" + man.gene, man.gene)
    tag_to_role = dict(zip(zip(man.label, man.tag), man.role))
    tag_to_gene = dict(zip(zip(man.label, man.tag), man.gene))

    base_mask = obs.perturbation.isin(["reference", "control"]).to_numpy()
    pert_mask = ~base_mask
    # Base IDs are unique per (label, orig_cell_id); use full obs_name prefix
    base_keys = np.array([f"{l}||{cid}" for l, cid in zip(obs.label.to_numpy()[base_mask], base_id[base_mask])])
    pert_keys = np.array([f"{l}||{cid}" for l, cid in zip(obs.label.to_numpy()[pert_mask], base_id[pert_mask])])

    pmeta = pd.DataFrame(
        {
            "label": obs.label.to_numpy()[pert_mask],
            "tag": obs.perturbation.to_numpy()[pert_mask],
            "edit_type": "KO",
        }
    )
    pmeta["role"] = [tag_to_role[(l, t)] for l, t in zip(pmeta.label, pmeta.tag)]
    pmeta["target_gene"] = [tag_to_gene[(l, t)] for l, t in zip(pmeta.label, pmeta.tag)]

    all_cells = []
    for mname, path in HELICAL_MODELS.items():
        E = np.load(path, allow_pickle=False).astype(np.float64)
        U = unit(E)
        df = compute_manifold_stats(
            U_base=U[base_mask],
            base_labels=obs.label.to_numpy()[base_mask],
            base_is_healthy=(obs.perturbation.to_numpy()[base_mask] == "reference"),
            base_ids=base_keys,
            U_pert=U[pert_mask],
            pert_labels=obs.label.to_numpy()[pert_mask],
            pert_src_ids=pert_keys,
            pert_meta=pmeta,
            model_name=mname,
            source_suite="helical_mcp",
        )
        all_cells.append(df)
    return pd.concat(all_cells, ignore_index=True)


def run_nemo_manifold():
    all_cells = []
    for model in NEMO_MODELS:
        z = np.load(f"artifacts/nemo_ibd_fm/outputs/{model}_emb.npz", allow_pickle=True)
        E = z["emb"].astype(np.float64)
        U = unit(E)
        obs = pd.DataFrame({k: z[k] for k in z.files if z[k].ndim == 1 and len(z[k]) == len(E)})
        for c in ["label", "role", "target_gene", "edit_type", "orig_cell_id", "condition"]:
            obs[c] = obs[c].astype(str)

        base_mask = obs.role.isin(["healthy_ref", "inflamed_base"]).to_numpy()
        # For KO, evaluate on cells expressing the gene before edit (matching isp_probe_check.py); for OE, all cells.
        pert_mask = (
            obs.role.isin(["candidate", "null_bg", "pos_ctrl", "neg_ctrl"]).to_numpy()
            & ((obs.edit_type.to_numpy() == "OE") | obs.gene_expressed_before.to_numpy().astype(bool))
        )
        base_keys = np.array([f"{l}||{cid}" for l, cid in zip(obs.label.to_numpy()[base_mask], obs.orig_cell_id.to_numpy()[base_mask])])
        pert_keys = np.array([f"{l}||{cid}" for l, cid in zip(obs.label.to_numpy()[pert_mask], obs.orig_cell_id.to_numpy()[pert_mask])])

        pmeta = obs.loc[pert_mask, ["label", "role", "target_gene", "edit_type"]].copy()
        df = compute_manifold_stats(
            U_base=U[base_mask],
            base_labels=obs.label.to_numpy()[base_mask],
            base_is_healthy=(obs.condition.to_numpy()[base_mask] == "Healthy"),
            base_ids=base_keys,
            U_pert=U[pert_mask],
            pert_labels=obs.label.to_numpy()[pert_mask],
            pert_src_ids=pert_keys,
            pert_meta=pmeta,
            model_name=model,
            source_suite="nemo_4fm",
        )
        all_cells.append(df)
    return pd.concat(all_cells, ignore_index=True)


def summarize_manifold(df: pd.DataFrame):
    # Per-block summary first, then aggregate by suite/model/edit_type/role
    blk = (
        df.groupby(["suite", "model", "label", "role", "target_gene", "edit_type"], as_index=False)
        .agg(
            n_cells=("delta_norm", "size"),
            mean_delta_norm=("delta_norm", "mean"),
            mean_delta_par_pct=("delta_par_pct_gap", "mean"),
            mean_R_perp=("R_perp", "mean"),
            mean_dir_purity=("dir_purity", "mean"),
            mean_knn_ratio_pert=("knn_ratio_pert", "mean"),
            mean_delta_knn_ratio=("delta_knn_ratio", "mean"),
            frac_knn_escape_gt15=("knn_escape_gt15", "mean"),
            own_type_pert=("own_type_pert", "mean"),
            own_type_src=("own_type_src", "mean"),
            mean_delta_id_margin=("delta_id_margin", "mean"),
        )
    )
    blk["own_type_drop"] = blk.own_type_src - blk.own_type_pert

    summ = (
        blk.groupby(["suite", "model", "edit_type", "role"], as_index=False)
        .agg(
            n_blocks=("target_gene", "size"),
            med_delta_norm=("mean_delta_norm", "median"),
            med_R_perp=("mean_R_perp", "median"),
            med_dir_purity=("mean_dir_purity", "median"),
            med_knn_ratio=("mean_knn_ratio_pert", "median"),
            med_delta_knn_ratio=("mean_delta_knn_ratio", "median"),
            max_delta_knn_ratio=("mean_delta_knn_ratio", "max"),
            med_own_type_pert=("own_type_pert", "median"),
            max_own_type_drop=("own_type_drop", "max"),
            med_delta_id_margin=("mean_delta_id_margin", "median"),
        )
    )
    return blk, summ


def main():
    pd.set_option("display.width", 240)
    pd.set_option("display.max_columns", 20)
    pd.set_option("display.precision", 4)

    print("=== 1. NEMO 4-FM: KO vs OE DIRECTIONAL ASYMMETRY ===")
    asym_sum, asym_ctrl, asym_ens = run_ko_oe_asymmetry()
    print("\n-- KO vs OE correlation & opposite-sign rate --")
    print(asym_sum.to_string(index=False))
    print("\n-- Controls vs null_bg on delta_dir_z = (-z_KO) - (-z_OE) --")
    print(asym_ctrl.to_string(index=False))
    print("\n-- JAK1 / STAT1 / NR3C1 / TNF in 4-FM ensemble KO-OE asymmetry --")
    focus_g = ["JAK1", "JAK2", "TYK2", "STAT1", "TNF", "TNFSF15", "NR3C1", "C5AR1", "MMP12", "PLA2G7"]
    print(asym_ens[asym_ens.target_gene.isin(focus_g)].sort_values(["target_gene", "label"]).to_string(index=False))

    print("\n=== 2. HELICAL MCP & NEMO 4-FM: k-NN MANIFOLD, ORTHOGONAL EXCURSION & IDENTITY ===")
    hel_cells = run_helical_manifold()
    nemo_cells = run_nemo_manifold()
    both_cells = pd.concat([hel_cells, nemo_cells], ignore_index=True)
    blk, summ = summarize_manifold(both_cells)

    blk.to_csv(OUT / "manifold_identity_blocks.tsv", sep="\t", index=False, float_format="%.5g")
    summ.to_csv(OUT / "manifold_identity_summary.tsv", sep="\t", index=False, float_format="%.4g")

    print("\n-- Manifold / orthogonal excursion / identity summary (by suite, model, edit_type, role) --")
    print(summ.to_string(index=False))

    print("\n-- Helical MCP: top 5 largest kNN shifts & identity drops per model --")
    hblk = blk[blk.suite == "helical_mcp"]
    for m, g in hblk.groupby("model"):
        print(f"\n[{m}] max delta_knn_ratio={g.mean_delta_knn_ratio.max():.5f}, max own_type_drop={g.own_type_drop.max():.4f}, median dir_purity={g.mean_dir_purity.median():.4f}")
        print(g.sort_values("mean_delta_knn_ratio", ascending=False).head(5)[
            ["label", "role", "target_gene", "mean_delta_norm", "mean_dir_purity", "mean_knn_ratio_pert", "mean_delta_knn_ratio", "own_type_pert", "own_type_drop"]
        ].to_string(index=False))


if __name__ == "__main__":
    main()
