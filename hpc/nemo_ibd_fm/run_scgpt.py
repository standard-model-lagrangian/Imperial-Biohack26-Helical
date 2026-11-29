#!/usr/bin/env python3
"""Run scGPT whole-human zero-shot embedding on perturbed_panel.h5ad.

Matches origin/fung's verified Hook A/C/D tokenization:
  - Normalizes with unedited orig_total
  - Fixes per-cell gene set and bin edges from the unperturbed base cell
  - Extracts <cls> token from the configured transformer layer
  - Records exact in-vocab and in-window fractions per edit block
"""
from __future__ import annotations

import argparse
import contextlib
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
import torch
from scgpt.model import TransformerModel
from scgpt.tokenizer.gene_tokenizer import GeneVocab
from scgpt.utils import load_pretrained

from common_io import save_embeddings_npz


def base_symbol(names: pd.Index) -> pd.Index:
    return names.astype(str).str.replace(r"-\d+$", "", regex=True)


def is_duplicate_copy(names: pd.Index) -> np.ndarray:
    return np.asarray(names.astype(str).str.contains(r"-\d+$", regex=True), dtype=bool)


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--h5ad", type=Path, required=True)
    p.add_argument("--ckpt-dir", type=Path, required=True)
    p.add_argument("--out-npz", type=Path, required=True)
    p.add_argument("--out-cov", type=Path, required=True)
    p.add_argument("--max-length", type=int, default=1200)
    p.add_argument("--n-bins", type=int, default=51)
    p.add_argument("--layer", type=int, default=-2)
    p.add_argument("--batch-size", type=int, default=64)
    args = p.parse_args()

    device = "cuda" if torch.cuda.is_available() else "cpu"
    with open(args.ckpt_dir / "args.json", "r", encoding="utf-8") as f:
        margs = json.load(f)
    vocab = GeneVocab.from_file(args.ckpt_dir / "vocab.json")
    for s in ("<pad>", "<cls>", "<eoc>"):
        if s not in vocab:
            vocab.append_token(s)

    pad_token = margs.get("pad_token", "<pad>")
    pad_id = vocab[pad_token]
    pad_value = margs.get("pad_value", -2)
    cls_id = vocab["<cls>"]

    model = TransformerModel(
        ntoken=len(vocab),
        d_model=margs["embsize"],
        nhead=margs["nheads"],
        d_hid=margs["d_hid"],
        nlayers=margs["nlayers"],
        nlayers_cls=margs.get("n_layers_cls", 3),
        n_cls=1,
        vocab=vocab,
        dropout=margs.get("dropout", 0.2),
        pad_token=pad_token,
        pad_value=pad_value,
        do_mvc=True,
        do_dab=False,
        use_batch_labels=False,
        domain_spec_batchnorm=False,
        explicit_zero_prob=False,
        use_fast_transformer=False,
        pre_norm=False,
    )
    try:
        ckpt = torch.load(args.ckpt_dir / "best_model.pt", map_location="cpu", weights_only=False)
    except TypeError:
        ckpt = torch.load(args.ckpt_dir / "best_model.pt", map_location="cpu")
    load_pretrained(model, ckpt, verbose=False)
    model = model.to(device).eval()

    enc = model.transformer_encoder
    for attr in ("enable_nested_tensor", "use_nested_tensor"):
        if hasattr(enc, attr):
            setattr(enc, attr, False)

    layer_idx = args.layer % margs["nlayers"]
    captured = {}

    def hook_fn(_mod, _inp, out):
        captured["h"] = out[0] if isinstance(out, tuple) else out

    model.transformer_encoder.layers[layer_idx].register_forward_hook(hook_fn)

    adata = ad.read_h5ad(args.h5ad)
    names = pd.Index(adata.var_names)
    base = base_symbol(names).to_numpy()
    dup = is_duplicate_copy(names)

    cols, gids, sym_to_gid = [], [], {}
    for i, (b, is_dup) in enumerate(zip(base, dup)):
        if not is_dup and b in vocab:
            cols.append(i)
            gids.append(vocab[b])
            sym_to_gid[b] = vocab[b]
    gene_cols = np.array(cols, dtype=int)
    gene_ids = np.array(gids, dtype=np.int64)

    # Map each cell to its unperturbed base cell row for fixed bin edges and fixed gene set.
    base_mask = adata.obs["edit_type"].astype(str) == "none"
    base_rows = np.where(base_mask)[0]
    base_lookup = {
        (str(adata.obs["orig_cell_id"].iloc[r]), str(adata.obs["label"].iloc[r])): int(r)
        for r in base_rows
    }

    X_csr = sp.csr_matrix(adata.X)[:, gene_cols]
    tot_all = np.maximum(adata.obs["orig_total"].to_numpy(dtype=np.float64), 1.0)
    orig_cids = adata.obs["orig_cell_id"].astype(str).to_numpy()
    labels = adata.obs["label"].astype(str).to_numpy()
    target_genes = adata.obs["target_gene"].astype(str).to_numpy()

    L = args.max_length - 1
    nb = args.n_bins
    n = adata.n_obs
    emb = None
    target_in_win = np.zeros(n, dtype=bool)

    # Precompute base sorted indices and bin edges once per unique unperturbed cell.
    base_cache = {}
    for key, brow in base_lookup.items():
        bx = X_csr[brow].toarray().ravel().astype(np.float64)
        bv = np.log1p(bx / tot_all[brow] * 1e4)
        bnz = np.nonzero(bv > 0)[0]
        fixed = bnz[np.argsort(-bv[bnz], kind="stable")][:L]
        edges = np.quantile(bv[bnz], np.linspace(0, 1, nb - 1)) if len(bnz) else np.array([0.0])
        base_cache[key] = (fixed, edges)

    use_fp16 = device.startswith("cuda")
    for s in range(0, n, args.batch_size):
        e = min(s + args.batch_size, n)
        Xb = X_csr[s:e].toarray().astype(np.float64)
        Vb = np.log1p(Xb / tot_all[s:e, None] * 1e4)

        toks, vals = [], []
        for j in range(e - s):
            i = s + j
            v = Vb[j]
            fixed, edges = base_cache[(orig_cids[i], labels[i])]
            extra = np.setdiff1d(np.nonzero(v > 0)[0], fixed)
            sel = np.concatenate([fixed, extra])
            sel = sel[v[sel] > 0]
            binned = np.clip(np.digitize(v[sel], edges), 1, nb - 1).astype(np.float32)
            t_arr = np.concatenate([[cls_id], gene_ids[sel]])
            v_arr = np.concatenate([[0.0], binned])
            toks.append(t_arr)
            vals.append(v_arr)
            tg_id = sym_to_gid.get(target_genes[i], -1)
            if tg_id != -1:
                target_in_win[i] = bool(np.any(gene_ids[sel] == tg_id))

        m = max(len(t) for t in toks)
        T = np.full((e - s, m), pad_id, dtype=np.int64)
        Vv = np.full((e - s, m), pad_value, dtype=np.float32)
        for j, (t_arr, v_arr) in enumerate(zip(toks, vals)):
            T[j, : len(t_arr)] = t_arr
            Vv[j, : len(v_arr)] = v_arr

        src = torch.from_numpy(T).to(device)
        values = torch.from_numpy(Vv).to(device)
        mask = src.eq(pad_id)
        captured.clear()
        ctx = torch.autocast(device_type="cuda", enabled=True) if use_fp16 else contextlib.nullcontext()
        with torch.no_grad(), ctx:
            model._encode(src, values, src_key_padding_mask=mask)
        cls_emb = captured["h"].float()[:, 0].cpu().numpy()
        if emb is None:
            emb = np.zeros((n, cls_emb.shape[1]), dtype=np.float16)
        emb[s:e] = cls_emb.astype(np.float16)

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
    cov_df["in_vocab"] = cov_df["target_gene"].isin(sym_to_gid)
    cov_df.to_csv(args.out_cov, sep="\t", index=False)
    print(f"scGPT finished: emb={emb.shape}, saved {args.out_npz}")


if __name__ == "__main__":
    main()
