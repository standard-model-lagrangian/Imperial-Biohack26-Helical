"""Fallback when the local GPU route fails: run the forward passes on the Helical platform.

build:   write one combined .h5ad per label with obs['perturbation'] = reference / control /
         <edit_id>, edits applied to raw counts (hooks A-F inside the model are lost).
         Upload it and embed it with the Helical MCP (compute-embeddings skill).
import:  read the downloaded embedding matrix (rows in the same order as the combined file)
         and write pert_<label>.npz so s20_score.py works unchanged.

  python s12_mcp_fallback.py build  --label Fibroblasts --max-edits 120
  python s12_mcp_fallback.py import --label Fibroblasts --model gf-12L-104M-i4096 --emb path/to/embeddings.npy
"""
from __future__ import annotations

import argparse

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from common import get_logger, load_config, load_inputs, out_dir, slug
from edits import apply_edit, changed_rows, parse_genes

log = get_logger("s12")


def build(cfg, label, max_edits):
    a = load_inputs(cfg, label)
    X = np.asarray(sp.csr_matrix(a.X).todense(), dtype=np.float32)
    tot = a.obs["orig_total"].values.astype(np.float64)
    ci = np.where(a.obs["state"] == "control")[0]
    ed = pd.read_csv(out_dir(cfg, "design") / "edits.csv", keep_default_na=False, na_values=[""])
    ed = ed[ed["label"] == label]
    ed = pd.concat([ed[ed["role"].isin(["null", "set_null"])],
                    ed[~ed["role"].isin(["null", "set_null"])]]).head(max_edits)
    var_index = {g: i for i, g in enumerate(a.var_names)}
    ref = {"median": a.var["ref_median"].values, "high": a.var["ref_high"].values}
    d = cfg["design"]
    blocks, obs = [X], [a.obs.assign(perturbation=a.obs["state"].values, base_cell=a.obs_names)]
    for _, r in ed.iterrows():
        gi = np.array([var_index[g] for g in parse_genes(r["genes"]) if g in var_index], dtype=int)
        if len(gi) == 0:
            continue
        Xe = apply_edit(X[ci], tot[ci], gi, r["edit_type"], ref, d["kd_factor"], d["pathway"]["alpha"])
        ch = changed_rows(X[ci], Xe, gi)
        if not ch.any():
            continue
        blocks.append(Xe[ch])
        o = a.obs.iloc[ci[ch]].copy()
        o["perturbation"] = r["edit_id"]
        o["base_cell"] = a.obs_names[ci[ch]]
        obs.append(o)
    obs = pd.concat(obs)
    obs.index = [f"{b}__{p}" for b, p in zip(obs["base_cell"], obs["perturbation"])]
    comb = ad.AnnData(sp.csr_matrix(np.vstack(blocks)), obs=obs, var=a.var[["gene_ids"]].copy())
    comb.obs["n_counts"] = comb.obs["orig_total"].values
    path = out_dir(cfg, "mcp") / f"{slug(label)}_combined.h5ad"
    comb.write_h5ad(path, compression="gzip")
    log.info("wrote %s: %d cells (%d edits, skipped unchanged rows)", path, comb.n_obs, len(ed))


def import_emb(cfg, label, model, emb_path):
    comb = ad.read_h5ad(out_dir(cfg, "mcp") / f"{slug(label)}_combined.h5ad", backed="r")
    E = np.load(emb_path)
    if E.shape[0] != comb.n_obs:
        raise ValueError(f"embedding rows {E.shape[0]} != combined cells {comb.n_obs}; check the row order")
    log.warning("assuming embedding rows follow the combined file's row order")
    obs = comb.obs
    base_mask = obs["perturbation"].isin(["reference", "control"]).values
    E0 = E[base_mask]
    state = obs.loc[base_mask, "perturbation"].values
    ci = np.where(state == "control")[0]
    ctrl_pos = {bc: j for j, bc in enumerate(obs.loc[base_mask, "base_cell"].values[ci])}
    edit_ids = [p for p in pd.unique(obs["perturbation"]) if p not in ("reference", "control")]
    edit_pos = {eid: k for k, eid in enumerate(edit_ids)}
    EMB = np.repeat(E0[ci][None], len(edit_ids), axis=0)
    CHG = np.zeros((len(edit_ids), len(ci)), dtype=bool)
    pert_rows = np.where(~base_mask)[0]
    p_names = obs["perturbation"].values[pert_rows]
    b_names = obs["base_cell"].values[pert_rows]
    for row_i, eid, bc in zip(pert_rows, p_names, b_names):
        k, j = edit_pos[eid], ctrl_pos[bc]
        EMB[k, j] = E[row_i]
        CHG[k, j] = True
    nanp = np.full_like(E0, np.nan)
    np.savez_compressed(out_dir(cfg, "emb", model) / f"pert_{slug(label)}.npz", layer=-1,
                        ids=obs.index[base_mask].values, state=state,
                        donors=obs.loc[base_mask, "individual_id"].astype(str).values,
                        labels=obs.loc[base_mask, "label"].astype(str).values,
                        base_emb=E0.astype(np.float16), base_prog=nanp.astype(np.float16), control_idx=ci,
                        edit_ids=np.array(edit_ids), emb=EMB.astype(np.float16),
                        prog=np.full(EMB.shape, np.nan, dtype=np.float16), changed=CHG)
    log.info("imported %s for %s: %d edits", model, label, len(edit_ids))


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("mode", choices=["build", "import"])
    p.add_argument("--config")
    p.add_argument("--label", required=True)
    p.add_argument("--max-edits", type=int, default=120)
    p.add_argument("--model")
    p.add_argument("--emb")
    args = p.parse_args(argv)
    cfg = load_config(args.config)
    if args.mode == "build":
        build(cfg, args.label, args.max_edits)
    else:
        import_emb(cfg, args.label, args.model, args.emb)


if __name__ == "__main__":
    main()
