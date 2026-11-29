#!/usr/bin/env python3
"""Build a perturbed H5AD for Leif's unscored non-essential Tier 2 genes (83 genes, 89 gene-label blocks).

Reuses the exact 200 CD_inflamed base cells per label from unperturbed_panel.h5ad and the exact
99th-percentile per-total OE expression level from IBDverse_focus_69k_qc_clean.h5ad so that
Geneformer-V2-104M embeddings sit on the exact same scale as the original 87,600-cell run.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

LABEL_MAP = {
    "cd163_hi": "Macrophages CD163-hi",
    "cd163_lo": "Macrophages CD163-lo",
    "itga4": "Macrophages ITGA4+",
    "fibro": "Fibroblasts",
}


def resolve_gene_col(var: pd.DataFrame, symbol: str, ensembl_id: str | None = None) -> int | None:
    if ensembl_id and "gene_ids" in var.columns:
        hits = np.where(var["gene_ids"].astype(str).to_numpy() == ensembl_id)[0]
        if len(hits) > 0:
            return int(hits[0])
    hits = np.where(var.index.astype(str).to_numpy() == symbol)[0]
    if len(hits) > 0:
        return int(hits[0])
    return None


def apply_single_gene_edit_csr(
    X_csr: sp.csr_matrix,
    col_idx: int,
    edit_type: str,
    oe_per_total_q99: float,
    orig_totals: np.ndarray,
) -> tuple[sp.csr_matrix, np.ndarray]:
    col = X_csr[:, col_idx].toarray().ravel().astype(np.float32)
    expr_before = col > 0
    if edit_type == "KO":
        new_col = np.zeros_like(col)
    elif edit_type == "OE":
        target = np.rint(oe_per_total_q99 * orig_totals).astype(np.float32)
        target = np.maximum(target, 1.0)
        new_col = np.maximum(col, target)
    else:
        raise ValueError(f"Unsupported edit_type: {edit_type}")

    X_csc = X_csr.tocsc(copy=True)
    X_csc[:, col_idx] = sp.csc_matrix(new_col[:, None], dtype=np.float32)
    X_csc.eliminate_zeros()
    return X_csc.tocsr(), expr_before


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--focus-h5ad", type=Path, required=True)
    p.add_argument("--unperturbed-h5ad", type=Path, required=True)
    p.add_argument("--pool-tsv", type=Path, required=True)
    p.add_argument("--out-h5ad", type=Path, required=True)
    args = p.parse_args()

    pool = pd.read_csv(args.pool_tsv, sep="\t", keep_default_na=False)
    todo = pool[pool["needs_nemo_gf"].astype(str).str.lower() == "true"].copy()
    print(f"Loaded {len(todo)} unscored non-essential genes from {args.pool_tsv}")

    unp = ad.read_h5ad(args.unperturbed_h5ad)
    if "ensembl_id" not in unp.var.columns:
        unp.var["ensembl_id"] = unp.var["gene_ids"].astype(str)

    # Extract exact 200 CD_inflamed base cells per macrophage label from unperturbed_panel.h5ad
    needed_labels = sorted({LABEL_MAP[c] for xs in todo["labels"] for c in str(xs).split(";") if c in LABEL_MAP})
    base_by_label = {}
    for lbl in needed_labels:
        m = ((unp.obs["label"].astype(str) == lbl) & (unp.obs["role"].astype(str) == "inflamed_base")).to_numpy()
        X_sub = sp.csr_matrix(unp.X[m], dtype=np.float32)
        obs_sub = unp.obs.iloc[np.where(m)[0]].copy().reset_index(drop=True)
        tot_sub = obs_sub["orig_total"].to_numpy(dtype=np.float32)
        base_by_label[lbl] = (X_sub, obs_sub, tot_sub)
        print(f"  base {lbl}: {X_sub.shape[0]} inflamed cells")

    # Compute exact 99th-percentile per-total expression from focus_h5ad (Healthy + CD_inflamed)
    focus = ad.read_h5ad(args.focus_h5ad)
    f_obs = focus.obs
    oe_q99_by_label = {}
    for lbl in needed_labels:
        m = ((f_obs["label"].astype(str) == lbl) & (f_obs["condition"].astype(str).isin(["Healthy", "CD_inflamed"]))).to_numpy()
        X_lbl = sp.csr_matrix(focus.X[m], dtype=np.float32)
        tot_lbl = np.asarray(X_lbl.sum(axis=1)).ravel().astype(np.float32)
        # Only need quantiles for our target columns (fast & low RAM)
        oe_q99_by_label[lbl] = (X_lbl, np.maximum(tot_lbl, 1.0))

    blocks_X, blocks_obs = [], []
    missing = []
    for r in todo.itertuples():
        sym = str(r.symbol)
        ens = str(r.ensembl_id) if str(r.ensembl_id) else None
        cidx = resolve_gene_col(unp.var, sym, ens)
        if cidx is None:
            missing.append(sym)
            continue
        ens_resolved = str(unp.var["ensembl_id"].iloc[cidx])
        edit_type = "KO" if str(r.direction) == "up" else "OE"
        for code in str(r.labels).split(";"):
            code = code.strip()
            if code not in LABEL_MAP:
                continue
            lbl = LABEL_MAP[code]
            X_base, obs_base, tot_base = base_by_label[lbl]
            if edit_type == "OE":
                X_lbl, tot_lbl = oe_q99_by_label[lbl]
                col_norm = X_lbl[:, cidx].toarray().ravel() / tot_lbl
                q99_val = float(np.quantile(col_norm, 0.99))
            else:
                q99_val = 0.0
            X_ed, expr_before = apply_single_gene_edit_csr(X_base, cidx, edit_type, q99_val, tot_base)
            obs_ed = obs_base.copy()
            obs_ed["role"] = "tier2_extra"
            obs_ed["target_gene"] = sym
            obs_ed["target_ensembl"] = ens_resolved
            obs_ed["edit_type"] = edit_type
            obs_ed["qualifying_de"] = True
            obs_ed["edit_scope"] = "leif_tier2_extra"
            obs_ed["gene_expressed_before"] = expr_before
            blocks_X.append(X_ed)
            blocks_obs.append(obs_ed)

    if missing:
        print("WARNING: genes not found in var:", missing)

    X_all = sp.vstack(blocks_X, format="csr")
    obs_all = pd.concat(blocks_obs, ignore_index=True)
    obs_all.index = [f"t2_{i}" for i in range(len(obs_all))]
    for col in obs_all.columns:
        if pd.api.types.is_string_dtype(obs_all[col].dtype) or obs_all[col].dtype.name == "category":
            obs_all[col] = obs_all[col].astype(str).to_numpy(dtype=object)
    var_out = unp.var.copy()
    for col in var_out.columns:
        if pd.api.types.is_string_dtype(var_out[col].dtype) or var_out[col].dtype.name == "category":
            var_out[col] = var_out[col].astype(str).to_numpy(dtype=object)

    out_ad = ad.AnnData(X=X_all, obs=obs_all, var=var_out)
    args.out_h5ad.parent.mkdir(parents=True, exist_ok=True)
    out_ad.write_h5ad(args.out_h5ad)
    print(f"Wrote {args.out_h5ad}: shape={out_ad.shape}, blocks={len(blocks_X)}")


if __name__ == "__main__":
    main()
