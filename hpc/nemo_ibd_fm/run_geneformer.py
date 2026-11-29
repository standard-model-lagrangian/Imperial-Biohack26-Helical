#!/usr/bin/env python3
"""Run Geneformer-V2-104M zero-shot embedding on perturbed_panel.h5ad.

Reproduces origin/fung's verified Hook A/B tokenization (orig_total normalization,
4096-token V2 context with <cls>/<eos>, Ensembl IDs via var['gene_ids']) and
also records exact in-window coverage per (target_gene, label) edit block.
"""
from __future__ import annotations

import argparse
import os
import pickle
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
import torch
from transformers import BertModel

from common_io import save_embeddings_npz


def find_geneformer_assets(ckpt_root: Path, model_subdir: str = "Geneformer-V2-104M", dict_tag: str = "104M"):
    model_dir = ckpt_root / model_subdir
    pkls = sorted((ckpt_root / "geneformer").glob("*.pkl"))
    med = [p for p in pkls if "median" in p.name and dict_tag in p.name]
    tok = [p for p in pkls if "token" in p.name and dict_tag in p.name]
    if not model_dir.exists() or not med or not tok:
        raise FileNotFoundError(
            f"Missing Geneformer assets under {ckpt_root}. "
            f"model_dir={model_dir.exists()}, med={med}, tok={tok}"
        )
    return model_dir, med[0], tok[0]


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--h5ad", type=Path, required=True)
    p.add_argument("--ckpt-dir", type=Path, required=True)
    p.add_argument("--out-npz", type=Path, required=True)
    p.add_argument("--out-cov", type=Path, required=True)
    p.add_argument("--model-subdir", default="Geneformer-V2-104M")
    p.add_argument("--dict-tag", default="104M")
    p.add_argument("--input-size", type=int, default=4096)
    p.add_argument("--layer", type=int, default=-2)
    p.add_argument("--batch-size", type=int, default=64)
    args = p.parse_args()

    os.environ.setdefault("HF_HUB_OFFLINE", "1")
    os.environ.setdefault("TRANSFORMERS_OFFLINE", "1")

    device = "cuda" if torch.cuda.is_available() else "cpu"
    model_dir, med_p, tok_p = find_geneformer_assets(args.ckpt_dir, args.model_subdir, args.dict_tag)
    with open(med_p, "rb") as f:
        median = pickle.load(f)
    with open(tok_p, "rb") as f:
        token = pickle.load(f)

    pad_id = token.get("<pad>", 0)
    cls_id = token.get("<cls>")
    eos_id = token.get("<eos>")
    special = cls_id is not None and eos_id is not None

    try:
        model = BertModel.from_pretrained(str(model_dir), output_hidden_states=True, attn_implementation="sdpa")
    except (TypeError, ValueError, ImportError):
        model = BertModel.from_pretrained(str(model_dir), output_hidden_states=True)
    model = model.to(device).eval()
    if device.startswith("cuda"):
        model = model.half()

    adata = ad.read_h5ad(args.h5ad)
    var_ens = adata.var["ensembl_id"].astype(str).tolist() if "ensembl_id" in adata.var.columns else adata.var["gene_ids"].astype(str).tolist()
    keep = [i for i, e in enumerate(var_ens) if e in token and e in median]
    ens_to_tok = {e: token[e] for e in var_ens if e in token and e in median}

    gene_cols = np.array(keep, dtype=int)
    gene_tok_t = torch.tensor([token[var_ens[i]] for i in keep], dtype=torch.int64, device=device)
    gene_med_t = torch.tensor([median[var_ens[i]] for i in keep], dtype=torch.float64, device=device)

    X_csr = sp.csr_matrix(adata.X)
    tot_all = adata.obs["orig_total"].to_numpy(dtype=np.float64)
    target_ens_arr = adata.obs["target_ensembl"].astype(str).to_numpy()

    L = args.input_size - (2 if special else 0)
    n = adata.n_obs
    emb = None
    target_in_win = np.zeros(n, dtype=bool)

    for s in range(0, n, args.batch_size):
        e = min(s + args.batch_size, n)
        Xb = X_csr[s:e, gene_cols].toarray().astype(np.float64)
        totb = np.maximum(tot_all[s:e], 1.0)
        x_t = torch.from_numpy(Xb).to(device)
        tot_t = torch.from_numpy(totb).to(device)
        norm = x_t / tot_t[:, None] * 1e4 / gene_med_t[None, :]
        vals, order = torch.sort(norm, dim=1, descending=True, stable=True)
        vals, order = vals[:, :L], order[:, :L]
        valid = vals > 0
        n_genes = valid.sum(1)
        tok = torch.where(valid, gene_tok_t[order], torch.full_like(order, pad_id))

        B = tok.shape[0]
        if special:
            ids = torch.full((B, L + 2), pad_id, dtype=torch.long, device=device)
            ids[:, 0] = cls_id
            ids[:, 1: L + 1] = tok
            ids.scatter_(1, (n_genes + 1)[:, None], eos_id)
            length = n_genes + 2
            gene_pos = torch.zeros_like(ids, dtype=torch.bool)
            gene_pos[:, 1: L + 1] = valid
        else:
            ids, length, gene_pos = tok, n_genes, valid

        maxlen = int(length.max())
        ids, gene_pos = ids[:, :maxlen], gene_pos[:, :maxlen]
        attn = (torch.arange(maxlen, device=device)[None, :] < length[:, None]).long()

        # Check whether each cell's target gene is present in the truncated window.
        tok_cpu = tok.cpu().numpy()
        valid_cpu = valid.cpu().numpy()
        for j in range(B):
            te = target_ens_arr[s + j]
            tt = ens_to_tok.get(te, -1)
            if tt != -1:
                target_in_win[s + j] = bool(np.any((tok_cpu[j] == tt) & valid_cpu[j]))

        with torch.no_grad():
            out = model(input_ids=ids, attention_mask=attn)
            h = out.hidden_states[args.layer].float()
            gm = gene_pos.float()[:, :, None]
            pooled = ((h * gm).sum(1) / gm.sum(1).clamp(min=1)).cpu().numpy()
        if emb is None:
            emb = np.zeros((n, pooled.shape[1]), dtype=np.float16)
        emb[s:e] = pooled.astype(np.float16)

    adata.obs["in_window"] = target_in_win
    save_embeddings_npz(args.out_npz, adata, emb, extra={"in_window": target_in_win})

    cov_df = (
        adata.obs[adata.obs["edit_type"] != "none"]
        .groupby(["label", "target_gene", "target_ensembl", "edit_type", "role"], as_index=False, observed=True)
        .agg(
            n_cells=("in_window", "size"),
            in_window_frac=("in_window", "mean"),
            expr_before_frac=("gene_expressed_before", "mean"),
        )
    )
    cov_df["in_vocab"] = cov_df["target_ensembl"].isin(ens_to_tok)
    cov_df.to_csv(args.out_cov, sep="\t", index=False)
    print(f"Geneformer finished: emb={emb.shape}, saved {args.out_npz}")


if __name__ == "__main__":
    main()
