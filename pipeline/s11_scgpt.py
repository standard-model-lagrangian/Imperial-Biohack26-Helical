"""Stage 1, scGPT encoder with hooks A (fixed total), C (bin edges from the unedited cell),
D (gene mapping by base symbol, duplicates dropped, unmapped logged), a fixed gene set per
base cell (top expressed genes, so edits only change edited tokens), E (layer outputs via
forward hooks) and F (programme-gene readout).

Needs the scgpt package and the whole-human checkpoint folder (args.json, vocab.json,
best_model.pt) at scgpt.model_dir; see pipeline/README.md.
Usage:
  python s11_scgpt.py --check
  python s11_scgpt.py --smoke
  python s11_scgpt.py
"""
from __future__ import annotations

import argparse
import contextlib
import json
from pathlib import Path

import numpy as np

from common import REPO, base_symbol, get_logger, is_duplicate_copy, load_config
from runner import Encoder, run

log = get_logger("s11")


def model_files(cfg: dict) -> dict:
    d = Path(cfg["scgpt"]["model_dir"])
    d = d if d.is_absolute() else REPO / d
    files = {k: d / f for k, f in [("args", "args.json"), ("vocab", "vocab.json"), ("ckpt", "best_model.pt")]}
    missing = [str(p) for p in files.values() if not p.exists()]
    if missing:
        raise FileNotFoundError(f"scGPT files missing: {missing}. See pipeline/README.md for the download step.")
    return files


class ScGPTEncoder(Encoder):
    name = "scgpt"

    def __init__(self, cfg: dict, device: str):
        import torch
        from scgpt.model import TransformerModel
        from scgpt.tokenizer.gene_tokenizer import GeneVocab
        from scgpt.utils import load_pretrained

        self.cfg = cfg["scgpt"]
        self.device = device
        self.torch = torch
        f = model_files(cfg)
        args = json.load(open(f["args"]))
        vocab = GeneVocab.from_file(f["vocab"])
        for s in ["<pad>", "<cls>", "<eoc>"]:
            if s not in vocab:
                vocab.append_token(s)
        self.vocab = vocab
        self.pad_token = args.get("pad_token", "<pad>")
        self.pad_id = vocab[self.pad_token]
        self.pad_value = args.get("pad_value", -2)
        self.cls_id = vocab["<cls>"]
        model = TransformerModel(
            ntoken=len(vocab), d_model=args["embsize"], nhead=args["nheads"], d_hid=args["d_hid"],
            nlayers=args["nlayers"], nlayers_cls=args.get("n_layers_cls", 3), n_cls=1, vocab=vocab,
            dropout=args.get("dropout", 0.2), pad_token=self.pad_token, pad_value=self.pad_value,
            do_mvc=True, do_dab=False, use_batch_labels=False, domain_spec_batchnorm=False,
            explicit_zero_prob=False, use_fast_transformer=False, pre_norm=False,
        )
        try:
            ckpt = torch.load(f["ckpt"], map_location="cpu", weights_only=False)
        except TypeError:
            ckpt = torch.load(f["ckpt"], map_location="cpu")
        load_pretrained(model, ckpt, verbose=False)
        self.model = model.to(device).eval()
        # Keep layer outputs as plain tensors: PyTorch's eval fast path can turn padded
        # batches into nested tensors, which the layer hooks cannot read.
        enc = self.model.transformer_encoder
        for attr in ("enable_nested_tensor", "use_nested_tensor"):
            if hasattr(enc, attr):
                setattr(enc, attr, False)
        self.n_layers = args["nlayers"]
        self.fp16 = bool(self.cfg["fp16"]) and device.startswith("cuda")
        self._captured = {}
        for i, layer in enumerate(self.model.transformer_encoder.layers):
            layer.register_forward_hook(self._hook(i))

    def _hook(self, i):
        def fn(_mod, _inp, out):
            self._captured[i] = out[0] if isinstance(out, tuple) else out
        return fn

    def prepare(self, var_symbols, var_ensembl):
        """Hook D: map by base symbol; drop the '-1' duplicate copies; log what is missing."""
        import pandas as pd
        names = pd.Index(var_symbols)
        base = base_symbol(names).values
        dup = is_duplicate_copy(names)
        cols, ids = [], []
        for i, (b, is_dup) in enumerate(zip(base, dup)):
            if not is_dup and b in self.vocab:
                cols.append(i)
                ids.append(self.vocab[b])
        self.gene_cols = np.array(cols, dtype=int)
        self.gene_ids = np.array(ids, dtype=np.int64)
        self.col_pos = {c: j for j, c in enumerate(cols)}
        log.info("scGPT vocabulary covers %d / %d genes", len(cols), len(var_symbols))

    def _values(self, X, tot):
        """Hook A: normalise to 1e4 with the unedited total, then log1p."""
        return np.log1p(X[:, self.gene_cols] / tot[:, None] * 1e4)

    def encode(self, X, tot, layers, prog_idx=None, base_X=None):
        torch = self.torch
        V = self._values(X, tot)
        B = self._values(base_X if base_X is not None else X, tot)
        L = self.cfg["max_length"] - 1
        nb = self.cfg["n_bins"]
        prog_cols = {self.col_pos[c] for c in (prog_idx if prog_idx is not None else []) if c in self.col_pos}
        toks, vals, progpos = [], [], []
        for v, b in zip(V, B):
            bnz = np.nonzero(b > 0)[0]
            fixed = bnz[np.argsort(-b[bnz], kind="stable")][:L]          # gene set from the unedited cell
            extra = np.setdiff1d(np.nonzero(v > 0)[0], fixed)            # genes switched on by the edit
            sel = np.concatenate([fixed, extra])
            sel = sel[v[sel] > 0]                                        # knocked-out genes leave the input
            edges = np.quantile(b[bnz], np.linspace(0, 1, nb - 1)) if len(bnz) else np.array([0.0])
            binned = np.clip(np.digitize(v[sel], edges), 1, nb - 1).astype(np.float32)  # hook C
            toks.append(np.concatenate([[self.cls_id], self.gene_ids[sel]]))
            vals.append(np.concatenate([[0.0], binned]))
            progpos.append([k + 1 for k, c in enumerate(sel) if c in prog_cols])
        n, bs = len(toks), self.cfg["batch_size"]
        cell = prog = None
        layer_idx = [l % self.n_layers for l in layers]
        for s in range(0, n, bs):
            chunk = range(s, min(s + bs, n))
            m = max(len(toks[i]) for i in chunk)
            T = np.full((len(chunk), m), self.pad_id, dtype=np.int64)
            Vv = np.full((len(chunk), m), self.pad_value, dtype=np.float32)
            for j, i in enumerate(chunk):
                T[j, : len(toks[i])] = toks[i]
                Vv[j, : len(vals[i])] = vals[i]
            src = torch.from_numpy(T).to(self.device)
            values = torch.from_numpy(Vv).to(self.device)
            mask = src.eq(self.pad_id)
            self._captured.clear()
            ctx = torch.autocast(device_type="cuda", enabled=True) if self.fp16 else contextlib.nullcontext()
            with torch.no_grad(), ctx:
                self.model._encode(src, values, src_key_padding_mask=mask)
            # Pool on the GPU and copy back one vector per cell (not the full [B, T, d] outputs)
            pm = torch.zeros((len(chunk), m), dtype=torch.float32, device=self.device)
            for j, i in enumerate(chunk):
                if progpos[i]:
                    pm[j, progpos[i]] = 1.0
            cnt = pm.sum(1, keepdim=True)
            c_l, p_l = [], []
            for li in layer_idx:
                h = self._captured[li].float()
                c_l.append(h[:, 0])                                       # <cls> token
                pv = (h * pm[:, :, None]).sum(1) / cnt.clamp(min=1)       # hook F
                p_l.append(torch.where(cnt > 0, pv, torch.full_like(pv, float("nan"))))
            c_np = torch.stack(c_l, 1).cpu().numpy()
            p_np = torch.stack(p_l, 1).cpu().numpy()
            if cell is None:
                d = c_np.shape[-1]
                cell = np.zeros((n, len(layers), d), dtype=np.float32)
                prog = np.full((n, len(layers), d), np.nan, dtype=np.float32)
            cell[chunk.start: chunk.stop] = c_np
            prog[chunk.start: chunk.stop] = p_np
        return cell, (prog if prog_idx is not None else None)


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--config")
    p.add_argument("--check", action="store_true")
    p.add_argument("--smoke", action="store_true")
    p.add_argument("--labels", nargs="*")
    p.add_argument("--device", default=None)
    args = p.parse_args(argv)
    cfg = load_config(args.config)
    if args.check:
        print(model_files(cfg))
        import scgpt  # noqa: F401
        print("scgpt import ok")
        return
    import torch
    device = args.device or ("cuda" if torch.cuda.is_available() else "cpu")
    log.info("device: %s", device)
    enc = ScGPTEncoder(cfg, device)
    labels = args.labels or (cfg["focus_labels"][:1] if args.smoke else None)
    run(enc, cfg, cfg["scgpt"]["layers"], labels=labels, smoke=args.smoke)


if __name__ == "__main__":
    main()
