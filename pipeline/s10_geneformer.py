"""Stage 1, Geneformer encoder with hooks A (fixed total), B (edits re-rank with that total),
E (every layer saved, best chosen on held-out donors) and F (programme-gene readout).

Downloads the model and its gene dictionaries from Hugging Face (ctheodoris/Geneformer).
Usage:
  python s10_geneformer.py --check          # download + print what was found, no data needed
  python s10_geneformer.py --smoke          # 6 cells per state, one label, few edits
  python s10_geneformer.py                  # full run
"""
from __future__ import annotations

import argparse
import pickle
from pathlib import Path

import numpy as np

from common import cache_dir, get_logger, load_config
from runner import Encoder, run

log = get_logger("s10")


def find_assets(cfg: dict) -> tuple[Path, Path, Path]:
    from huggingface_hub import snapshot_download
    g = cfg["geneformer"]
    # local_dir (plain files) instead of the HF cache, which needs symlink rights on Windows
    root = Path(snapshot_download(repo_id=g["repo"], local_dir=str(cache_dir(cfg) / "geneformer"),
                                  allow_patterns=[f"{g['model_subdir']}/*", "geneformer/*.pkl"]))
    model_dir = root / g["model_subdir"]
    pkls = sorted(root.glob("geneformer/*.pkl"))
    tag = g["dict_tag"]
    med = [p for p in pkls if "median" in p.name and tag in p.name]
    tok = [p for p in pkls if "token" in p.name and tag in p.name]
    if not model_dir.exists() or not med or not tok:
        raise FileNotFoundError(
            f"Geneformer assets not found. model_dir={model_dir.exists()} | pkl files: {[p.name for p in pkls]}\n"
            f"Fix geneformer.model_subdir / dict_tag in config.yaml to match the repo layout.")
    return model_dir, med[0], tok[0]


class GeneformerEncoder(Encoder):
    name = "geneformer"

    def __init__(self, cfg: dict, device: str):
        import torch
        from transformers import BertModel
        self.cfg = cfg["geneformer"]
        self.device = device
        model_dir, med_p, tok_p = find_assets(cfg)
        log.info("model %s | medians %s | tokens %s", model_dir.name, med_p.name, tok_p.name)
        self.median = pickle.load(open(med_p, "rb"))
        self.token = pickle.load(open(tok_p, "rb"))
        self.pad = self.token.get("<pad>", 0)
        self.cls = self.token.get("<cls>")
        self.eos = self.token.get("<eos>")
        self.special = bool(self.cfg["special_tokens"]) and self.cls is not None and self.eos is not None
        self.model = BertModel.from_pretrained(str(model_dir), output_hidden_states=True).to(device).eval()
        self.fp16 = bool(self.cfg["fp16"]) and device.startswith("cuda")
        if self.fp16:
            self.model = self.model.half()
        self.torch = torch

    def prepare(self, var_symbols, var_ensembl):
        keep = [i for i, e in enumerate(var_ensembl) if e in self.token and e in self.median]
        self.gene_cols = np.array(keep, dtype=int)
        self.gene_tok = np.array([self.token[var_ensembl[i]] for i in keep], dtype=np.int64)
        self.gene_med = np.array([self.median[var_ensembl[i]] for i in keep], dtype=np.float64)
        self.col_pos = {c: j for j, c in enumerate(keep)}
        log.info("Geneformer vocabulary covers %d / %d genes", len(keep), len(var_ensembl))

    def _tokenize(self, X, tot):
        """Hook A: normalise with the unedited total; rank by median-scaled value."""
        L = self.cfg["input_size"] - (2 if self.special else 0)
        norm = X[:, self.gene_cols] / tot[:, None] * 1e4 / self.gene_med[None, :]
        seqs, orders = [], []
        for row in norm:
            nz = np.nonzero(row > 0)[0]
            order = nz[np.argsort(-row[nz], kind="stable")][:L]
            ids = self.gene_tok[order]
            if self.special:
                ids = np.concatenate([[self.cls], ids, [self.eos]])
            seqs.append(ids)
            orders.append(order)
        return seqs, orders

    def encode(self, X, tot, layers, prog_idx=None, base_X=None):
        torch = self.torch
        seqs, orders = self._tokenize(X, tot)
        off = 1 if self.special else 0
        prog_cols = {self.col_pos[c] for c in (prog_idx if prog_idx is not None else []) if c in self.col_pos}
        n, bs = len(seqs), self.cfg["batch_size"]
        cell = prog = None
        for s in range(0, n, bs):
            chunk = range(s, min(s + bs, n))
            maxlen = max(len(seqs[i]) for i in chunk)
            ids = np.full((len(chunk), maxlen), self.pad, dtype=np.int64)
            mask = np.zeros_like(ids)
            for j, i in enumerate(chunk):
                ids[j, : len(seqs[i])] = seqs[i]
                mask[j, : len(seqs[i])] = 1
            with torch.no_grad():
                out = self.model(input_ids=torch.from_numpy(ids).to(self.device),
                                 attention_mask=torch.from_numpy(mask).to(self.device))
            hs = [out.hidden_states[l].float().cpu().numpy() for l in layers]
            if cell is None:
                d = hs[0].shape[-1]
                cell = np.zeros((n, len(layers), d), dtype=np.float32)
                prog = np.full((n, len(layers), d), np.nan, dtype=np.float32)
            for j, i in enumerate(chunk):
                n_genes = len(orders[i])
                for li, h in enumerate(hs):
                    cell[i, li] = h[j, off: off + n_genes].mean(0)  # mean over gene tokens only
                    if prog_cols:
                        pos = [p + off for p, c in enumerate(orders[i]) if c in prog_cols]
                        if pos:
                            prog[i, li] = h[j, pos].mean(0)  # hook F
        return cell, (prog if prog_idx is not None else None)


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--config")
    p.add_argument("--check", action="store_true", help="download assets and report, then exit")
    p.add_argument("--smoke", action="store_true")
    p.add_argument("--labels", nargs="*")
    p.add_argument("--device", default=None)
    args = p.parse_args(argv)
    cfg = load_config(args.config)
    if args.check:
        print(find_assets(cfg))
        return
    import torch
    device = args.device or ("cuda" if torch.cuda.is_available() else "cpu")
    log.info("device: %s", device)
    enc = GeneformerEncoder(cfg, device)
    labels = args.labels or (cfg["focus_labels"][:1] if args.smoke else None)
    run(enc, cfg, cfg["geneformer"]["layers"], labels=labels, smoke=args.smoke)


if __name__ == "__main__":
    main()
