#!/usr/bin/env python3
"""Build donor-balanced perturbed and unperturbed H5AD panels on NEMO.

Uses strict-QC IBDverse_focus_69k_qc_clean.h5ad restricted to the 4 primary labels:
  - Fibroblasts
  - Macrophages CD163-hi
  - Macrophages CD163-lo
  - Macrophages ITGA4+

Generates:
  - perturbed_panel.h5ad  (Healthy ref + CD_inflamed base + KO & OE edits for Szonja 52, controls, and 15 neutral nulls/label)
  - unperturbed_panel.h5ad (Healthy ref + CD_inflamed base only)
  - edit_manifest.tsv
"""
from __future__ import annotations

import argparse
from collections import defaultdict
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp


PRIMARY_LABELS = [
    "Fibroblasts",
    "Macrophages CD163-hi",
    "Macrophages CD163-lo",
    "Macrophages ITGA4+",
]

POS_CONTROLS = ["JAK1", "JAK2", "TYK2", "ITGA4", "ITGB7", "MAP3K8", "TNF", "TNFSF15", "NR3C1"]
NEG_CONTROLS = ["OSMR", "IL17RA", "RIPK1", "SMAD7", "LILRB2", "SQSTM1", "HIF1A", "NCF2"]


def donor_balanced_indices(
    obs: pd.DataFrame,
    label: str,
    condition: str,
    n_target: int,
    rng: np.random.Generator,
) -> np.ndarray:
    sub = obs[(obs["label"] == label) & (obs["condition"] == condition)]
    if len(sub) <= n_target:
        return sub.index.to_numpy()

    # Balance across Discovery and Replication cohorts first, then round-robin across donors.
    by_cohort = {}
    for cohort in ["Discovery", "Replication"]:
        csub = sub[sub["cohort"] == cohort]
        donor_buckets = []
        for _, grp in csub.groupby("individual_id", sort=True, observed=True):
            idx = grp.index.to_numpy().copy()
            rng.shuffle(idx)
            donor_buckets.append(list(idx))
        rng.shuffle(donor_buckets)
        by_cohort[cohort] = donor_buckets

    picked = []
    ptrs = {c: 0 for c in by_cohort}
    pos = {c: [0] * len(by_cohort[c]) for c in by_cohort}
    active = [c for c in ["Discovery", "Replication"] if by_cohort[c]]
    while len(picked) < n_target and active:
        next_active = []
        for c in active:
            buckets = by_cohort[c]
            added_in_round = False
            start_i = ptrs[c]
            for offset in range(len(buckets)):
                bi = (start_i + offset) % len(buckets)
                if pos[c][bi] < len(buckets[bi]):
                    picked.append(buckets[bi][pos[c][bi]])
                    pos[c][bi] += 1
                    ptrs[c] = (bi + 1) % len(buckets)
                    added_in_round = True
                    if len(picked) >= n_target:
                        break
            if added_in_round and any(pos[c][k] < len(buckets[k]) for k in range(len(buckets))):
                next_active.append(c)
            if len(picked) >= n_target:
                break
        active = next_active
    return np.array(picked, dtype=object)


def resolve_gene_col(var: pd.DataFrame, symbol: str, ensembl_id: str | None = None) -> int | None:
    if ensembl_id and "gene_ids" in var.columns:
        hits = np.where(var["gene_ids"].astype(str).to_numpy() == ensembl_id)[0]
        if len(hits) > 0:
            return int(hits[0])
    hits = np.where(var.index.astype(str).to_numpy() == symbol)[0]
    if len(hits) > 0:
        return int(hits[0])
    return None


def pick_neutral_nulls(
    X_inf_dense: np.ndarray,
    var: pd.DataFrame,
    exclude_symbols: set[str],
    n_nulls: int = 15,
    rng: np.random.Generator | None = None,
) -> list[tuple[str, str, int]]:
    """Select expression-stratified background genes not in target/control sets."""
    det = (X_inf_dense > 0).mean(axis=0)
    mean_expr = X_inf_dense.mean(axis=0)
    symbols = var.index.astype(str).to_numpy()
    ensembls = var["gene_ids"].astype(str).to_numpy() if "gene_ids" in var.columns else symbols

    # Exclude MT-, RP[SL], IG, HLA, duplicate '-1' suffixes, and target/control sets.
    valid = []
    for j, (sym, ens) in enumerate(zip(symbols, ensembls)):
        if sym in exclude_symbols or sym.endswith("-1"):
            continue
        if sym.startswith(("MT-", "RPL", "RPS", "IGK", "IGL", "IGH", "HLA-")):
            continue
        if det[j] >= 0.08:
            valid.append((j, sym, ens, float(mean_expr[j])))

    valid.sort(key=lambda t: t[3])
    if len(valid) < n_nulls:
        return [(sym, ens, j) for j, sym, ens, _ in valid]

    # Sample 3 genes from each of 5 expression quintiles.
    picked = []
    bins = np.array_split(np.arange(len(valid)), 5)
    for b in bins:
        take = min(3, len(b))
        chosen = rng.choice(b, size=take, replace=False) if rng else b[:take]
        for idx in chosen:
            j, sym, ens, _ = valid[int(idx)]
            picked.append((sym, ens, j))
    return picked[:n_nulls]


def apply_single_gene_edit_csr(
    X_csr: sp.csr_matrix,
    col_idx: int,
    edit_type: str,
    oe_per_total_q99: float,
    orig_totals: np.ndarray,
) -> tuple[sp.csr_matrix, np.ndarray]:
    """Edit one column of CSR count matrix without densifying all 28k columns."""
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

    # Replace column col_idx cleanly via CSC then convert back to CSR.
    X_csc = X_csr.tocsc(copy=True)
    X_csc[:, col_idx] = sp.csc_matrix(new_col[:, None], dtype=np.float32)
    X_csc.eliminate_zeros()
    return X_csc.tocsr(), expr_before


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--h5ad", type=Path, required=True)
    p.add_argument("--targets-tsv", type=Path, required=True)
    p.add_argument("--pairs-tsv", type=Path, required=True)
    p.add_argument("--out-dir", type=Path, required=True)
    p.add_argument("--n-healthy", type=int, default=300)
    p.add_argument("--n-inflamed", type=int, default=200)
    p.add_argument("--n-nulls", type=int, default=15)
    p.add_argument("--fibro-min-det", type=float, default=0.05)
    p.add_argument("--seed", type=int, default=42)
    args = p.parse_args()

    rng = np.random.default_rng(args.seed)
    adata = ad.read_h5ad(args.h5ad)
    if "ensembl_id" not in adata.var.columns:
        adata.var["ensembl_id"] = adata.var["gene_ids"].astype(str)
    adata.var["gene_symbol"] = adata.var_names.astype(str)

    targets_df = pd.read_csv(args.targets_tsv, sep="\t", keep_default_na=False, na_values=[""])
    pairs_df = pd.read_csv(args.pairs_tsv, sep="\t", keep_default_na=False, na_values=[""])
    szonja_syms = set(targets_df["symbol"].tolist())
    szonja_ens = dict(zip(targets_df["symbol"], targets_df["ensembl_id"]))

    obs_reset = adata.obs.copy()
    obs_reset["orig_cell_id"] = adata.obs_names.astype(str)
    obs_reset["orig_pos"] = np.arange(adata.n_obs)

    base_blocks_X = []
    base_blocks_obs = []
    base_inflamed_by_label = {}
    base_totals_by_label = {}
    oe_q99_by_label = {}

    # 1. Sample Healthy reference & CD_inflamed base cells per primary label.
    for lbl in PRIMARY_LABELS:
        h_idx = donor_balanced_indices(obs_reset, lbl, "Healthy", args.n_healthy, rng)
        i_idx = donor_balanced_indices(obs_reset, lbl, "CD_inflamed", args.n_inflamed, rng)

        for role, idx, cond in [("healthy_ref", h_idx, "Healthy"), ("inflamed_base", i_idx, "CD_inflamed")]:
            pos = obs_reset.loc[idx, "orig_pos"].to_numpy()
            X_sub = sp.csr_matrix(adata.X[pos], dtype=np.float32)
            tot = np.asarray(X_sub.sum(axis=1)).ravel().astype(np.float32)
            sub_obs = pd.DataFrame({
                "orig_cell_id": obs_reset.loc[idx, "orig_cell_id"].astype(str).to_numpy(),
                "individual_id": obs_reset.loc[idx, "individual_id"].astype(str).to_numpy(),
                "cohort": obs_reset.loc[idx, "cohort"].astype(str).to_numpy(),
                "chip_version": obs_reset.loc[idx, "chip_version"].astype(str).to_numpy() if "chip_version" in obs_reset.columns else "unknown",
                "label": lbl,
                "condition": cond,
                "role": role,
                "target_gene": "none",
                "target_ensembl": "none",
                "edit_type": "none",
                "qualifying_de": False,
                "edit_scope": "baseline",
                "orig_total": tot,
                "gene_expressed_before": False,
            })
            base_blocks_X.append(X_sub)
            base_blocks_obs.append(sub_obs)
            if role == "inflamed_base":
                base_inflamed_by_label[lbl] = (X_sub, sub_obs)
                base_totals_by_label[lbl] = tot

        # Compute 99th percentile per-total expression from all cells of this label (Healthy + CD_inflamed).
        lbl_mask = ((obs_reset["label"] == lbl) & (obs_reset["condition"].isin(["Healthy", "CD_inflamed"]))).to_numpy()
        X_lbl = sp.csr_matrix(adata.X[lbl_mask], dtype=np.float32)
        tot_lbl = np.asarray(X_lbl.sum(axis=1)).ravel().astype(np.float32)
        norm_lbl = X_lbl.multiply(1.0 / np.maximum(tot_lbl[:, None], 1.0)).toarray()
        oe_q99_by_label[lbl] = np.quantile(norm_lbl, 0.99, axis=0)

    # 2. Build edit plan: qualifying macrophage pairs + Fibroblast check + controls + neutral nulls.
    edit_specs = []  # (label, symbol, ensembl_id, col_idx, role, qualifying_de, edit_scope)
    seen_pairs = set()

    for _, row in pairs_df.iterrows():
        lbl = row["label"]
        sym = row["symbol"]
        ens = row["ensembl_id"]
        cidx = resolve_gene_col(adata.var, sym, ens)
        if cidx is None:
            continue
        edit_specs.append((lbl, sym, ens, cidx, "candidate", True, "macrophage_de"))
        seen_pairs.add((lbl, sym))

    # Fibroblast check for Szonja's 52 expressed in >=5% of CD_inflamed Fibroblasts.
    X_fib, _ = base_inflamed_by_label["Fibroblasts"]
    fib_det = np.asarray((X_fib > 0).mean(axis=0)).ravel()
    for sym in sorted(szonja_syms):
        ens = szonja_ens[sym]
        cidx = resolve_gene_col(adata.var, sym, ens)
        if cidx is not None and fib_det[cidx] >= args.fibro_min_det and ("Fibroblasts", sym) not in seen_pairs:
            edit_specs.append(("Fibroblasts", sym, ens, cidx, "candidate", False, "fibro_check"))
            seen_pairs.add(("Fibroblasts", sym))

    # Built-in positive & negative controls (only those not already in Szonja's 52 for that label).
    for lbl in PRIMARY_LABELS:
        X_inf, _ = base_inflamed_by_label[lbl]
        det_inf = np.asarray((X_inf > 0).mean(axis=0)).ravel()
        for role, ctrl_list in [("pos_ctrl", POS_CONTROLS), ("neg_ctrl", NEG_CONTROLS)]:
            for sym in ctrl_list:
                if (lbl, sym) in seen_pairs:
                    continue
                cidx = resolve_gene_col(adata.var, sym)
                if cidx is not None and det_inf[cidx] >= 0.05:
                    ens = str(adata.var["ensembl_id"].iloc[cidx])
                    edit_specs.append((lbl, sym, ens, cidx, role, False, "control"))
                    seen_pairs.add((lbl, sym))

        # Expression-matched neutral nulls per cell type.
        excl = szonja_syms | set(POS_CONTROLS) | set(NEG_CONTROLS)
        nulls = pick_neutral_nulls(X_inf.toarray(), adata.var, excl, n_nulls=args.n_nulls, rng=rng)
        for sym, ens, cidx in nulls:
            edit_specs.append((lbl, sym, ens, cidx, "null_bg", False, "neutral_null"))

    # 3. Apply KO and OE edits cleanly in sparse CSR format.
    pert_blocks_X = list(base_blocks_X)
    pert_blocks_obs = list(base_blocks_obs)
    manifest_rows = []

    for lbl, sym, ens, cidx, role, qde, scope in edit_specs:
        X_base, obs_base = base_inflamed_by_label[lbl]
        tot_base = base_totals_by_label[lbl]
        q99_val = float(oe_q99_by_label[lbl][cidx])
        for edit_type in ("KO", "OE"):
            X_ed, expr_before = apply_single_gene_edit_csr(X_base, cidx, edit_type, q99_val, tot_base)
            obs_ed = obs_base.copy()
            obs_ed["role"] = role
            obs_ed["target_gene"] = sym
            obs_ed["target_ensembl"] = ens
            obs_ed["edit_type"] = edit_type
            obs_ed["qualifying_de"] = bool(qde)
            obs_ed["edit_scope"] = scope
            obs_ed["gene_expressed_before"] = expr_before
            pert_blocks_X.append(X_ed)
            pert_blocks_obs.append(obs_ed)
            manifest_rows.append({
                "label": lbl,
                "target_gene": sym,
                "target_ensembl": ens,
                "role": role,
                "edit_type": edit_type,
                "qualifying_de": bool(qde),
                "edit_scope": scope,
                "n_cells": int(len(obs_ed)),
                "det_frac_before": float(expr_before.mean()),
                "oe_q99_per_total": q99_val,
            })

    args.out_dir.mkdir(parents=True, exist_ok=True)

    # Normalize string/index dtypes to plain numpy object so every anndata version reads cleanly.
    var_clean = adata.var.copy()
    var_clean.index = pd.Index(var_clean.index.astype(str).to_numpy(), dtype=object, name=var_clean.index.name)
    for col in var_clean.columns:
        if pd.api.types.is_string_dtype(var_clean[col].dtype) or var_clean[col].dtype.name == "category":
            var_clean[col] = var_clean[col].astype(str).to_numpy(dtype=object)

    def _clean_obs(df: pd.DataFrame, idx_prefix: str) -> pd.DataFrame:
        out = df.copy()
        for col in out.columns:
            if pd.api.types.is_string_dtype(out[col].dtype) or out[col].dtype.name == "category":
                out[col] = out[col].astype(str).to_numpy(dtype=object)
        out.index = pd.Index([f"{idx_prefix}_{i}" for i in range(len(out))], dtype=object)
        return out

    # Save unperturbed panel (for STATE ST-SE-Replogle & quick checks).
    X_unpert = sp.vstack(base_blocks_X, format="csr")
    obs_unpert = _clean_obs(pd.concat(base_blocks_obs, ignore_index=True), "unpert")
    ad_unpert = ad.AnnData(X=X_unpert, obs=obs_unpert, var=var_clean)
    ad_unpert.write_h5ad(args.out_dir / "unperturbed_panel.h5ad")

    # Save full perturbed panel.
    X_pert = sp.vstack(pert_blocks_X, format="csr")
    obs_pert = _clean_obs(pd.concat(pert_blocks_obs, ignore_index=True), "cell")
    ad_pert = ad.AnnData(X=X_pert, obs=obs_pert, var=var_clean)
    ad_pert.write_h5ad(args.out_dir / "perturbed_panel.h5ad")

    manifest_df = pd.DataFrame(manifest_rows)
    manifest_df.to_csv(args.out_dir / "edit_manifest.tsv", sep="\t", index=False)

    print(
        f"Built unperturbed_panel.h5ad ({ad_unpert.n_obs} cells) and "
        f"perturbed_panel.h5ad ({ad_pert.n_obs} cells x {ad_pert.n_vars} genes) | "
        f"{len(manifest_df)} edit blocks"
    )


if __name__ == "__main__":
    main()
