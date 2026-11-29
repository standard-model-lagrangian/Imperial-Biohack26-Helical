#!/usr/bin/env python3
"""Run CZI TranscriptFormer (TF-Sapiens) zero-shot embeddings on perturbed_panel.h5ad.

Calls the installed `transcriptformer inference` CLI on a node-staged H5AD, extracts
cell embeddings into transcriptformer_emb.npz, and computes exact 2047-gene context-window
coverage per edit block.
"""
from __future__ import annotations

import argparse
import os
import subprocess
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from common_io import save_embeddings_npz


def compute_tf_window_coverage(adata: ad.AnnData, vocab_ensembl: set[str] | None, max_genes: int = 2047) -> np.ndarray:
    """Estimate fraction of cells where target gene sits inside TF-Sapiens' 2,047-gene window.

    TranscriptFormer excludes zero-count genes and keeps the top 2,047 expressed genes
    (or randomly samples when >2,047; ranking by count gives the deterministic upper-bound
    detectability flag alongside gene expression presence).
    """
    var_ens = adata.var["ensembl_id"].astype(str).to_numpy()
    if vocab_ensembl is not None:
        keep = np.array([i for i, e in enumerate(var_ens) if e in vocab_ensembl], dtype=int)
    else:
        keep = np.arange(adata.n_vars, dtype=int)

    ens_sub = var_ens[keep]
    ens_to_col = {e: j for j, e in enumerate(ens_sub)}
    X_sub = sp.csr_matrix(adata.X)[:, keep]
    target_ens = adata.obs["target_ensembl"].astype(str).to_numpy()
    in_win = np.zeros(adata.n_obs, dtype=bool)
    for i in range(adata.n_obs):
        col_j = ens_to_col.get(target_ens[i], -1)
        if col_j == -1:
            continue
        row = X_sub.getrow(i)
        if row.nnz == 0:
            continue
        if col_j in row.indices:
            if row.nnz <= max_genes:
                in_win[i] = True
            else:
                top_idx = row.indices[np.argsort(-row.data, kind="stable")[:max_genes]]
                in_win[i] = col_j in top_idx
    return in_win


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--h5ad", type=Path, required=True)
    p.add_argument("--ckpt-dir", type=Path, required=True)
    p.add_argument("--out-npz", type=Path, required=True)
    p.add_argument("--out-cov", type=Path, required=True)
    p.add_argument("--work-dir", type=Path, required=True)
    p.add_argument("--batch-size", type=int, default=32)
    p.add_argument("--emb-type", default="cell")
    args = p.parse_args()

    args.work_dir.mkdir(parents=True, exist_ok=True)
    adata = ad.read_h5ad(args.h5ad)
    if "ensembl_id" not in adata.var.columns:
        adata.var["ensembl_id"] = adata.var["gene_ids"].astype(str).to_numpy(dtype=object)
    # tf_sapiens requires adata.obs['assay'] matching vocabs/assay_vocab.json ("10x 3' v3").
    adata.obs["assay"] = np.full(adata.n_obs, "10x 3' v3", dtype=object)

    tf_input = args.work_dir / "tf_input.h5ad"
    if not tf_input.exists():
        # Ensure clean raw integer float32 counts and plain object strings for TranscriptFormer's AnnDataset.
        for col in adata.obs.columns:
            if pd.api.types.is_string_dtype(adata.obs[col].dtype) or adata.obs[col].dtype.name == "category":
                adata.obs[col] = adata.obs[col].astype(str).to_numpy(dtype=object)
        for col in adata.var.columns:
            if pd.api.types.is_string_dtype(adata.var[col].dtype) or adata.var[col].dtype.name == "category":
                adata.var[col] = adata.var[col].astype(str).to_numpy(dtype=object)
        adata.write_h5ad(tf_input)

    out_h5ad = args.work_dir / "embeddings.h5ad"
    cmd = [
        "transcriptformer",
        "inference",
        "--checkpoint-path", str(args.ckpt_dir),
        "--data-file", str(tf_input),
        "--output-path", str(args.work_dir),
        "--gene-col-name", "ensembl_id",
        "--precision", "16-mixed",
        "--device", "cuda",
        "--emb-type", args.emb_type,
        "--batch-size", str(args.batch_size),
    ]
    print("Running:", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)

    # Locate output H5AD written by transcriptformer inference.
    if not out_h5ad.exists():
        candidates = sorted(args.work_dir.glob("*.h5ad"))
        candidates = [c for c in candidates if c.name != tf_input.name]
        if not candidates:
            raise FileNotFoundError(f"No output H5AD found in {args.work_dir}")
        out_h5ad = candidates[0]

    ad_out = ad.read_h5ad(out_h5ad)
    if "embeddings" in ad_out.obsm:
        emb = ad_out.obsm["embeddings"]
    else:
        key = next(iter(ad_out.obsm.keys()))
        emb = ad_out.obsm[key]

    in_win = compute_tf_window_coverage(adata, None, max_genes=2047)
    adata.obs["in_window"] = in_win
    save_embeddings_npz(args.out_npz, adata, emb, extra={"in_window": in_win})

    cov_df = (
        adata.obs[adata.obs["edit_type"] != "none"]
        .groupby(["label", "target_gene", "target_ensembl", "edit_type", "role"], as_index=False, observed=True)
        .agg(
            n_cells=("in_window", "size"),
            in_window_frac=("in_window", "mean"),
            expr_before_frac=("gene_expressed_before", "mean"),
        )
    )
    cov_df.to_csv(args.out_cov, sep="\t", index=False)
    print(f"TranscriptFormer finished: emb={emb.shape}, saved {args.out_npz}")


if __name__ == "__main__":
    main()
