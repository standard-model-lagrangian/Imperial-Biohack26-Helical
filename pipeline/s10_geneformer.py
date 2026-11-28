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
        try:  # fused attention kernels (much faster at 4096 tokens); fall back if unsupported
            self.model = BertModel.from_pretrained(str(model_dir), output_hidden_states=True,
                                                   attn_implementation="sdpa")
        except (TypeError, ValueError, ImportError):
            self.model = BertModel.from_pretrained(str(model_dir), output_hidden_states=True)
        self.model = self.model.to(device).eval()
        log.info("attention: %s", getattr(self.model.config, "_attn_implementation", "eager"))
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
        t = self.torch
        self.gene_tok_t = t.from_numpy(self.gene_tok).to(self.device)
        self.gene_med_t = t.from_numpy(self.gene_med).to(self.device)
        self.gene_cols_t = t.from_numpy(self.gene_cols).to(self.device)
        log.info("Geneformer vocabulary covers %d / %d genes", len(keep), len(var_ensembl))

    def _batch_tokens(self, Xb, totb, prog_mask_cols):
        """Hooks A + B on the GPU for one batch. Normalise with the unedited total, divide by the
        gene medians and rank with a stable descending sort (same order as numpy's stable
        argsort of -value). Returns ids, attention mask, gene-token mask and programme mask."""
        torch = self.torch
        L = self.cfg["input_size"] - (2 if self.special else 0)
        x = torch.from_numpy(Xb).to(self.device, dtype=torch.float64)[:, self.gene_cols_t]
        tot = torch.from_numpy(totb).to(self.device, dtype=torch.float64)
        norm = x / tot[:, None] * 1e4 / self.gene_med_t[None, :]
        vals, order = torch.sort(norm, dim=1, descending=True, stable=True)
        vals, order = vals[:, :L], order[:, :L]
        valid = vals > 0
        n_genes = valid.sum(1)
        tok = torch.where(valid, self.gene_tok_t[order], torch.full_like(order, self.pad))
        B = tok.shape[0]
        if self.special:
            ids = torch.full((B, L + 2), self.pad, dtype=torch.long, device=self.device)
            ids[:, 0] = self.cls
            ids[:, 1: L + 1] = tok
            ids.scatter_(1, (n_genes + 1)[:, None], self.eos)
            length = n_genes + 2
            gene_pos = torch.zeros_like(ids, dtype=torch.bool)
            gene_pos[:, 1: L + 1] = valid
        else:
            ids, length, gene_pos = tok, n_genes, valid
        maxlen = int(length.max())
        ids, gene_pos = ids[:, :maxlen], gene_pos[:, :maxlen]
        attn = (torch.arange(maxlen, device=self.device)[None, :] < length[:, None]).long()
        prog_pos = None
        if prog_mask_cols is not None:
            pm = prog_mask_cols[order] & valid                       # [B, L], same slots as `valid`
            if self.special:
                full = torch.zeros((B, L + 2), dtype=torch.bool, device=self.device)
                full[:, 1: L + 1] = pm
                prog_pos = full[:, :maxlen]
            else:
                prog_pos = pm[:, :maxlen]
        return ids, attn, gene_pos, prog_pos

    def encode(self, X, tot, layers, prog_idx=None, base_X=None):
        torch = self.torch
        prog_mask_cols = None
        if prog_idx is not None:
            pc = [self.col_pos[c] for c in prog_idx if c in self.col_pos]
            prog_mask_cols = torch.zeros(len(self.gene_cols), dtype=torch.bool, device=self.device)
            if pc:
                prog_mask_cols[torch.tensor(pc, device=self.device)] = True
        n, bs = X.shape[0], self.cfg["batch_size"]
        cell = prog = None
        for s in range(0, n, bs):
            e = min(s + bs, n)
            ids, attn, gene_pos, prog_pos = self._batch_tokens(X[s:e], tot[s:e], prog_mask_cols)
            with torch.no_grad():
                out = self.model(input_ids=ids, attention_mask=attn)
                gm = gene_pos.float()[:, :, None]
                cells, progs = [], []
                for l in layers:
                    h = out.hidden_states[l].float()
                    cells.append((h * gm).sum(1) / gm.sum(1).clamp(min=1))      # mean over gene tokens
                    if prog_pos is not None:
                        pmf = prog_pos.float()[:, :, None]
                        cnt = pmf.sum(1)
                        pv = (h * pmf).sum(1) / cnt.clamp(min=1)                 # hook F
                        progs.append(torch.where(cnt > 0, pv, torch.full_like(pv, float("nan"))))
                c_np = torch.stack(cells, 1).cpu().numpy()
                p_np = torch.stack(progs, 1).cpu().numpy() if progs else None
            if cell is None:
                d = c_np.shape[-1]
                cell = np.zeros((n, len(layers), d), dtype=np.float32)
                prog = np.full((n, len(layers), d), np.nan, dtype=np.float32)
            cell[s:e] = c_np
            if p_np is not None:
                prog[s:e] = p_np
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
