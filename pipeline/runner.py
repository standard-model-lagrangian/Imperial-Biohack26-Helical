"""Two-phase model runner shared by Geneformer and scGPT.

Phase 1: embed unedited reference + control metacells of every label at every configured
         layer; pick the layer with the best held-out-donor AUROC (mean over labels).
Phase 2: at that layer, embed reference + control again with the programme-gene readout
         (hook F), then every edit. Cells an edit does not change are copied from control.

Outputs (outputs/emb/<model>/):
  base_<label>.npz   ids, state, donors, labels, emb[n, n_layers, d], layers
  pert_<label>.npz   best layer; ref/control emb + prog; per-edit emb, prog, changed mask
  layer_choice.json  AUROC per layer per label, chosen layer
"""
from __future__ import annotations

import json
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp

from common import get_logger, load_config, load_inputs, out_dir, slug, write_json
from edits import apply_edit, changed_rows, parse_genes
from scoring_lib import donor_cv_auroc

log = get_logger("runner")


class Encoder:
    """Interface. encode() returns (cell[n, len(layers), d], prog[n, len(layers), d] or None)."""
    name = "base"

    def prepare(self, var_symbols: list[str], var_ensembl: list[str]) -> None: ...

    def encode(self, X, tot, layers, prog_idx=None, base_X=None): ...


def _dense(a):
    return np.asarray(sp.csr_matrix(a).todense(), dtype=np.float32)


def run(encoder: Encoder, cfg: dict, layers: list[int], labels=None, smoke: bool = False):
    labels = labels or cfg["focus_labels"]
    edits_all = pd.read_csv(out_dir(cfg, "design") / "edits.csv", keep_default_na=False, na_values=[""])  # role "null" must stay a string
    programs = json.load(open(out_dir(cfg) / "program_genes.json"))
    od = out_dir(cfg, "emb", encoder.name)

    inputs, prepared = {}, False
    for label in labels:
        a = load_inputs(cfg, label)
        if smoke:  # tiny run for testing: a few cells per state
            keep = np.concatenate([np.where(a.obs["state"] == s)[0][:6] for s in ["reference", "control"]])
            a = a[keep].copy()
        inputs[label] = a
        if not prepared:
            encoder.prepare(list(a.var_names), list(a.var["gene_ids"]))
            prepared = True

    # ---- phase 1
    auc = {}
    for label, a in inputs.items():
        t = time.time()
        X, tot = _dense(a.X), a.obs["orig_total"].values.astype(np.float64)
        E, _ = encoder.encode(X, tot, layers)
        np.savez_compressed(od / f"base_{slug(label)}.npz", ids=a.obs_names.values, state=a.obs["state"].values,
                            donors=a.obs["individual_id"].astype(str).values, labels=a.obs["label"].astype(str).values,
                            emb=E.astype(np.float16), layers=np.array(layers))
        y = (a.obs["state"].values == "control").astype(int)
        donors = a.obs["individual_id"].astype(str).values
        auc[label] = {str(l): donor_cv_auroc(E[:, i], donors, y) for i, l in enumerate(layers)}
        log.info("[%s] phase 1 %s: %d cells in %.0fs, AUROC by layer %s", encoder.name, label, a.n_obs,
                 time.time() - t, {k: round(v, 3) for k, v in auc[label].items()})
    mean_auc = {str(l): float(np.nanmean([auc[lb][str(l)] for lb in auc])) for l in layers}
    best = int(max(mean_auc, key=lambda k: -1 if np.isnan(mean_auc[k]) else mean_auc[k]))
    write_json({"auroc": auc, "mean_auroc": mean_auc, "best_layer": best}, od / "layer_choice.json")
    log.info("[%s] chosen layer %d (mean AUROC %s)", encoder.name, best, mean_auc)

    # ---- phase 2
    d = cfg["design"]
    for label, a in inputs.items():
        t = time.time()
        X, tot = _dense(a.X), a.obs["orig_total"].values.astype(np.float64)
        var_index = {g: i for i, g in enumerate(a.var_names)}
        prog_idx = np.array([var_index[g] for g in programs.get(label, []) if g in var_index], dtype=int)
        E0, P0 = encoder.encode(X, tot, [best], prog_idx=prog_idx, base_X=X)
        E0, P0 = E0[:, 0], P0[:, 0]
        ci = np.where(a.obs["state"].values == "control")[0]
        Xc, totc = X[ci], tot[ci]
        ref = {"median": a.var["ref_median"].values, "high": a.var["ref_high"].values}

        ed = edits_all[edits_all["label"] == label].reset_index(drop=True)
        if smoke:
            ed = pd.concat([ed[ed["role"] != "null"].head(6), ed[ed["role"] == "null"].head(4)], ignore_index=True)
        n_e, n_c, dim = len(ed), len(ci), E0.shape[1]
        EMB = np.repeat(E0[ci][None], n_e, axis=0).astype(np.float16)
        PRG = np.repeat(P0[ci][None], n_e, axis=0).astype(np.float16)
        CHG = np.zeros((n_e, n_c), dtype=bool)
        n_pass = 0
        # Edited cells from many edits are pooled into one encode() call (large GPU batches)
        # instead of one call per edit; results are scattered back to (edit, control cell).
        flush_at = int(cfg.get("runner", {}).get("flush_cells", 2048))
        buf_X, buf_tot, buf_base, buf_where = [], [], [], []

        def flush():
            nonlocal n_pass
            if not buf_where:
                return
            e, pg = encoder.encode(np.concatenate(buf_X), np.concatenate(buf_tot), [best],
                                   prog_idx=prog_idx, base_X=np.concatenate(buf_base))
            pos = 0
            for k_, ch_idx in buf_where:
                m = len(ch_idx)
                EMB[k_, ch_idx] = e[pos: pos + m, 0].astype(np.float16)
                PRG[k_, ch_idx] = pg[pos: pos + m, 0].astype(np.float16)
                pos += m
            n_pass += pos
            buf_X.clear(); buf_tot.clear(); buf_base.clear(); buf_where.clear()

        n_buf = 0
        for k, row in ed.iterrows():
            gi = np.array([var_index[g] for g in parse_genes(row["genes"]) if g in var_index], dtype=int)
            if len(gi) == 0:
                continue
            Xe = apply_edit(Xc, totc, gi, row["edit_type"], ref, d["kd_factor"], d["pathway"]["alpha"])
            ch = changed_rows(Xc, Xe, gi)
            CHG[k] = ch
            if ch.any():
                buf_X.append(Xe[ch]); buf_tot.append(totc[ch]); buf_base.append(Xc[ch])
                buf_where.append((k, np.where(ch)[0]))
                n_buf += int(ch.sum())
                if n_buf >= flush_at:
                    flush()
                    n_buf = 0
            if (k + 1) % 100 == 0:
                log.info("[%s] %s: %d / %d edits, %d forward passes", encoder.name, label, k + 1, n_e, n_pass)
        flush()
        np.savez_compressed(od / f"pert_{slug(label)}.npz", layer=best, ids=a.obs_names.values,
                            state=a.obs["state"].values, donors=a.obs["individual_id"].astype(str).values,
                            labels=a.obs["label"].astype(str).values,
                            base_emb=E0.astype(np.float16), base_prog=P0.astype(np.float16),
                            control_idx=ci, edit_ids=ed["edit_id"].values, emb=EMB, prog=PRG, changed=CHG)
        log.info("[%s] phase 2 %s: %d edits, %d forward passes in %.0fs", encoder.name, label, n_e, n_pass,
                 time.time() - t)
