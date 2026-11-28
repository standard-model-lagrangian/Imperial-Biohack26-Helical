"""Stage 0.1-0.4: subset the focus cells, report batch confounding, compute cell-type
specificity across all 57 labels, and build donor-pure metacells.

Outputs (outputs/):
  focus_cells.h5ad        raw counts for the 7 focus labels
  metacells.h5ad          summed counts per metacell, with orig_total and state
  specificity.csv         per gene x label expression proportion across all 57 labels
  gene_table.csv          symbol, base symbol, Ensembl ID, exclusion reason
  prepare_report.json     cell/donor counts and batch-vs-condition crosstabs
"""
from __future__ import annotations

import argparse

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from sklearn.cluster import KMeans

from common import base_symbol, exclusion_table, get_logger, is_duplicate_copy, load_config, out_dir, write_json

log = get_logger("s00")
OBS_KEEP = ["individual_id", "condition", "cohort", "sex", "age_binned_10", "label",
            "bead_lot", "chip_lot", "enzyme_lot_BLP", "gem_lot"]


def gene_table(var: pd.DataFrame) -> pd.DataFrame:
    sym = pd.Series(var.index, index=var.index)
    base = base_symbol(var.index)
    t = pd.DataFrame({
        "symbol": var.index,
        "base_symbol": base.values,
        "ensembl_id": var["gene_ids"].values,
        "duplicate_copy": is_duplicate_copy(var.index),
        "exclusion": exclusion_table(base).values,
    })
    return t.set_index("symbol", drop=False)


def specificity(adata_backed, chunk: int = 20000) -> pd.DataFrame:
    """Mean CP10K-log1p expression per label, then each label's share of the summed means.

    A simple expression-proportion specificity (one of the four CELLEX metrics). Non-focus
    labels were subsampled, which does not bias per-cell means.
    """
    labels = adata_backed.obs["label"].astype(str).values
    cats = sorted(set(labels))
    idx = {c: i for i, c in enumerate(cats)}
    sums = np.zeros((len(cats), adata_backed.n_vars))
    counts = np.zeros(len(cats))
    for start in range(0, adata_backed.n_obs, chunk):
        X = adata_backed.X[start:start + chunk]
        X = sp.csr_matrix(X)
        tot = np.asarray(X.sum(1)).ravel()
        tot[tot == 0] = 1
        X = sp.diags(1e4 / tot) @ X
        X.data = np.log1p(X.data)
        lab = labels[start:start + chunk]
        codes = np.array([idx[l] for l in lab])
        G = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(len(cats), len(codes)))
        sums += np.asarray((G @ X).todense())
        counts += np.bincount(codes, minlength=len(cats))
        log.info("specificity: %d / %d cells", min(start + chunk, adata_backed.n_obs), adata_backed.n_obs)
    means = sums / counts[:, None]
    share = means / np.clip(means.sum(0, keepdims=True), 1e-12, None)
    df = pd.DataFrame(share.T, index=adata_backed.var_names, columns=cats)
    return df


def build_metacells(focus: ad.AnnData, cfg: dict) -> ad.AnnData:
    m = cfg["metacells"]
    rng_seed = m["seed"]
    work = focus.copy()
    sc.pp.normalize_total(work, target_sum=1e4)
    sc.pp.log1p(work)
    sc.pp.highly_variable_genes(work, n_top_genes=m["n_hvg"])
    work = work[:, work.var["highly_variable"]].copy()
    sc.pp.pca(work, n_comps=m["n_pcs"], random_state=rng_seed)
    pcs = work.obsm["X_pca"]

    X = sp.csr_matrix(focus.X)
    rows, meta = [], []
    grouped = focus.obs.groupby(["individual_id", "label"], observed=True).indices
    dropped = 0
    for (donor, label), ix in grouped.items():
        n = len(ix)
        if n < m["min_cells"]:
            dropped += n
            continue
        k = max(1, int(round(n / m["target_size"])))
        if k == 1:
            assign = np.zeros(n, dtype=int)
        else:
            assign = KMeans(n_clusters=k, n_init=3, random_state=rng_seed).fit_predict(pcs[ix])
        o = focus.obs.iloc[ix[0]]
        for c in range(k):
            members = ix[assign == c]
            if len(members) == 0:
                continue
            rows.append(sp.csr_matrix(X[members].sum(0)))
            meta.append({
                "metacell_id": f"{donor}|{label}|{c}",
                "individual_id": donor, "label": label,
                "condition": o["condition"], "cohort": o["cohort"], "sex": o["sex"],
                "age_binned_10": o["age_binned_10"], "n_cells": len(members),
            })
    M = sp.vstack(rows).tocsr().astype(np.float32)
    obs = pd.DataFrame(meta).set_index("metacell_id")
    st = cfg["states"]
    obs["state"] = obs["condition"].map({st["reference"]: "reference", st["control"]: "control",
                                         st["secondary"]: "secondary"}).astype(str)
    obs["orig_total"] = np.asarray(M.sum(1)).ravel()
    mc = ad.AnnData(M, obs=obs, var=focus.var[["gene_ids"]].copy())
    log.info("metacells: %d from %d cells (%d cells dropped in groups < %d)",
             mc.n_obs, focus.n_obs, dropped, m["min_cells"])
    return mc


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--config")
    p.add_argument("--skip-specificity", action="store_true")
    args = p.parse_args(argv)
    cfg = load_config(args.config)
    out = out_dir(cfg)
    from common import REPO
    h5 = REPO / cfg["paths"]["h5ad"]
    log.info("reading %s (backed)", h5)
    full = ad.read_h5ad(h5, backed="r")

    gt = gene_table(full.var)
    gt.to_csv(out / "gene_table.csv", index=False)
    log.info("gene table: %d genes, %d excluded", len(gt), gt["exclusion"].notna().sum())

    if not args.skip_specificity:
        spec = specificity(full)
        spec.to_csv(out / "specificity.csv")

    focus_mask = full.obs["label"].isin(cfg["focus_labels"]).values
    idx = np.where(focus_mask)[0]
    log.info("loading %d focus cells into memory", len(idx))
    focus = full[idx].to_memory()
    focus.obs = focus.obs[OBS_KEEP].copy()
    focus.var = focus.var[["gene_ids"]].copy()
    focus.X = sp.csr_matrix(focus.X)
    if not np.allclose(focus.X.data[:100000], np.round(focus.X.data[:100000])):
        raise ValueError("X does not look like raw integer counts")
    focus.write_h5ad(out / "focus_cells.h5ad", compression="gzip")

    report = {
        "n_focus_cells": int(focus.n_obs),
        "cells_by_label_condition": pd.crosstab(focus.obs["label"], focus.obs["condition"]).to_dict(),
        "donors_by_label_condition": focus.obs.groupby(["label", "condition"], observed=True)["individual_id"]
            .nunique().unstack().fillna(0).astype(int).to_dict(),
        "batch_vs_condition": {},
    }
    donors = focus.obs.drop_duplicates("individual_id")
    for col in ["bead_lot", "chip_lot", "enzyme_lot_BLP", "gem_lot"]:
        ct = pd.crosstab(donors[col], donors["condition"])
        report["batch_vs_condition"][col] = ct.to_dict()

    mc = build_metacells(focus, cfg)
    mc.write_h5ad(out / "metacells.h5ad", compression="gzip")
    report["n_metacells"] = int(mc.n_obs)
    report["metacells_by_label_state"] = pd.crosstab(mc.obs["label"], mc.obs["state"]).to_dict()
    write_json(report, out / "prepare_report.json")
    log.info("done")


if __name__ == "__main__":
    main()
