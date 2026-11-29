"""Shared footprint loading and ulm scoring for reversal.py and bootstrap.py."""
from pathlib import Path

import numpy as np
import pandas as pd

B = Path("backfill")
R = B / "refs"
MAC = ["cd163_hi", "cd163_lo", "itga4"]

ANCHORS = {
    "TNFA": "TNF TNFRSF1A TNFRSF1B", "IL12": "IL12A IL12B IL12RB1 IL12RB2", "IL6": "IL6 IL6R IL6ST",
    "IL17A": "IL17A IL17RA IL17RC", "IL13": "IL13 IL13RA1 IL4R", "IL10": "IL10 IL10RA IL10RB",
    "IFNG": "IFNG IFNGR1 IFNGR2", "IL1B": "IL1B IL1A IL1R1 IL1RAP", "IL4": "IL4 IL4R IL2RG", "IL15": "IL15 IL15RA IL2RB",
    "IL21": "IL21 IL21R", "MCSF": "CSF1 CSF1R", "CXCL12": "CXCL12 CXCR4 ACKR3", "HGF": "HGF MET",
    "TRAIL": "TNFSF10 TNFRSF10A TNFRSF10B TNFRSF10C TNFRSF10D", "IFN1": "IFNA1 IFNB1 IFNAR1 IFNAR2", "TGFB1": "TGFB1 TGFBR1 TGFBR2",
}


def load_footprints():
    cyto = pd.read_csv(R / "cytosig_signature.centroid", sep="\t")
    prog = pd.read_csv(R / "progeny_top500.tsv", sep="\t")
    coll = pd.read_csv(R / "collectri.tsv", sep="\t")
    fmap = pd.read_csv(B / "footprint_map.tsv", sep="\t")
    ctrl = pd.read_csv(B / "controls.tsv", sep="\t")
    wanted = set(fmap.footprint) | set(ctrl.footprint) | {f"CYTO:{c}" for c in cyto.columns}
    FP = {}
    for f in sorted(wanted):
        kind, name = f.split(":", 1)
        if kind == "CYTO":
            w, anchors = cyto[name], set(ANCHORS.get(name, "").split())
        elif kind == "PROG":
            w, anchors = prog[prog.source == name].set_index("target").weight, set()
        else:
            w, anchors = coll[coll.source == name].groupby("target").weight.mean(), {name}
        # remove anchors and every pool or control gene mapped to this footprint, so a gene cannot score on its own DE
        anchors |= set(fmap.gene[fmap.footprint == f]) | {g for gs in ctrl.gene[ctrl.footprint == f] for g in gs.split(";")}
        FP[f] = (w[~w.index.isin(anchors)], anchors)
    return FP, list(cyto.columns), fmap, ctrl


def tstat(Y, x):
    """t of the slope of each row of Y on x (Y: k x n)."""
    n = Y.shape[-1]
    Yc = Y - Y.mean(axis=-1, keepdims=True)
    xc = x - x.mean()
    r = (Yc @ xc) / (np.sqrt((Yc ** 2).sum(-1)) * np.sqrt((xc ** 2).sum()))
    return r * np.sqrt((n - 2) / (1 - r ** 2))


def ulm_t(s, w, anchors):
    """Footprint activity t in signature s (pd.Series by symbol), anchors removed; NaN if <5 footprint genes."""
    s = s[~s.index.isin(anchors)]
    x = w.reindex(s.index).fillna(0.0).to_numpy()
    if (x != 0).sum() < 5:
        return np.nan
    return float(tstat(s.to_numpy()[None], x)[0])


def build_matrix(symbols, FP, fids):
    """Weights X and keep-mask M (genes x footprints) for a fixed gene order; NaN columns if <5 footprint genes."""
    idx = pd.Index(symbols)
    X = np.zeros((len(idx), len(fids)))
    M = np.ones_like(X)
    for j, f in enumerate(fids):
        w, anchors = FP[f]
        M[:, j] = ~idx.isin(anchors)
        X[:, j] = w.reindex(idx).fillna(0.0).to_numpy() * M[:, j]
    ok = (X != 0).sum(0) >= 5
    return X, M, ok


def ulm_t_matrix(y, X, M, ok):
    """Vectorised ulm t for all footprints: same as ulm_t applied per column."""
    n = M.sum(0)
    Sy, Syy = M.T @ y, M.T @ (y * y)
    Sx, Sxx, Sxy = X.sum(0), (X * X).sum(0), X.T @ y
    r = (Sxy - Sx * Sy / n) / np.sqrt((Sxx - Sx ** 2 / n) * (Syy - Sy ** 2 / n))
    t = r * np.sqrt((n - 2) / (1 - r ** 2))
    return np.where(ok, t, np.nan)
