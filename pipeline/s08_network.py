"""Biology layer 4: network propagation of IBD genetic evidence over the OmniPath
protein interaction network (random walk with restart), degree-corrected.

Node degree alone predicts drug targets (Sadler et al. 2023), so raw propagation scores mostly
reward hub genes. Each gene's score is therefore compared with runs where the seed scores are
shuffled among genes of similar degree; the output is that z-score.

Output: outputs/network/propagation.csv
  gene, degree, is_seed, rwr, null_mean, null_sd, network_z
"""
from __future__ import annotations

import argparse

import numpy as np
import pandas as pd
import scipy.sparse as sp

from common import get_logger, load_config, out_dir, symbol_map

log = get_logger("s08")


def ppi_edges(cfg) -> pd.DataFrame:
    path = out_dir(cfg, "network") / "omnipath_edges.csv"
    if path.exists():
        return pd.read_csv(path)
    import omnipath as op
    df = op.interactions.OmniPath.get(genesymbols=True)
    e = df[["source_genesymbol", "target_genesymbol"]].dropna()
    e.columns = ["a", "b"]
    e = e[e["a"] != e["b"]].drop_duplicates()
    e.to_csv(path, index=False)
    return e


def rwr(W: sp.csr_matrix, P0: np.ndarray, r: float, iters: int = 60) -> np.ndarray:
    P = P0.copy()
    for _ in range(iters):
        P = (1 - r) * (W @ P) + r * P0
    return P


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--config")
    args = p.parse_args(argv)
    cfg = load_config(args.config)
    n = cfg["network"]
    rng = np.random.default_rng(0)

    e = ppi_edges(cfg)
    genes = pd.Index(sorted(set(e["a"]) | set(e["b"])))
    idx = {g: i for i, g in enumerate(genes)}
    ia, ib = e["a"].map(idx).values, e["b"].map(idx).values
    A = sp.coo_matrix((np.ones(len(ia) * 2), (np.r_[ia, ib], np.r_[ib, ia])), shape=(len(genes),) * 2).tocsr()
    A.data[:] = 1.0
    deg = np.asarray(A.sum(0)).ravel()
    W = (A @ sp.diags(1.0 / np.clip(deg, 1, None))).tocsr()  # column-normalised

    # Seeds: Open Targets genetic association (max over IBD / Crohn's)
    gt, ens2sym = symbol_map(cfg)
    assoc = pd.read_csv(out_dir(cfg, "opentargets") / "associations.csv")
    gen_cols = [c for c in assoc.columns if c.endswith("_genetic_association")]
    assoc["genetic"] = assoc[gen_cols].max(axis=1) if gen_cols else 0.0
    seeds = assoc.groupby("symbol")["genetic"].max()
    seeds = seeds[seeds >= n["seed_min"]]
    p0 = np.zeros(len(genes))
    for g, v in seeds.items():
        if g in idx:
            p0[idx[g]] = v
    if p0.sum() == 0:
        raise SystemExit("no seed genes found in the network")
    p0 /= p0.sum()

    # Degree-matched permutations of the seed vector
    bins = pd.qcut(np.log1p(deg), q=n["degree_bins"], labels=False, duplicates="drop")
    P0 = np.zeros((len(genes), n["n_perm"] + 1))
    P0[:, 0] = p0
    for k in range(1, n["n_perm"] + 1):
        q = np.zeros_like(p0)
        for b in np.unique(bins):
            ix = np.where(bins == b)[0]
            q[ix] = p0[rng.permutation(ix)]
        P0[:, k] = q
    P = rwr(W, P0, n["restart"])
    obs, null = P[:, 0], P[:, 1:]
    mu, sd = null.mean(1), null.std(1) + 1e-12
    out = pd.DataFrame({"gene": genes, "degree": deg, "is_seed": p0 > 0, "rwr": obs,
                        "null_mean": mu, "null_sd": sd, "network_z": (obs - mu) / sd})
    out = out.sort_values("network_z", ascending=False)
    out.to_csv(out_dir(cfg, "network") / "propagation.csv", index=False)
    rho_raw = pd.Series(obs).corr(pd.Series(deg), method="spearman")
    rho_z = out["network_z"].corr(out["degree"], method="spearman")
    log.info("%d genes, %d seeds. Spearman with degree: raw %.2f, corrected %.2f. Top non-seeds: %s",
             len(genes), int((p0 > 0).sum()), rho_raw, rho_z,
             ", ".join(out.loc[~out["is_seed"], "gene"].head(15)))


if __name__ == "__main__":
    main()
