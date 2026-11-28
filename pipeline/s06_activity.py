"""Biology layer 2: footprint activity of signalling pathways (PROGENy) and transcription
factors (CollecTRI) per donor x focus label, inflamed vs healthy, replicated across cohorts.

Footprints infer activity from the genes a pathway or TF switches on, which tracks real
activity better than pathway membership (Szalai & Saez-Rodriguez 2020; Holland et al. 2020).

Outputs (outputs/activity/):
  progeny_net.csv, collectri_net.csv   cached networks (reused by s03, s04)
  pathways.csv, tfs.csv                label x source: t, p, padj per cohort, replicated, direction
  mechanism_genes.csv                  label, gene, mechanism: druggable genes upstream of a
                                       replicated dysregulated programme (pathway core members,
                                       dysregulated TFs)
"""
from __future__ import annotations

import argparse

import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import ttest_ind

from common import get_logger, load_config, out_dir
from s01_de import pseudobulk

log = get_logger("s06")


def get_nets(cfg) -> tuple[pd.DataFrame, pd.DataFrame]:
    import decoupler as dc
    od = out_dir(cfg, "activity")
    p_prog, p_tf = od / "progeny_net.csv", od / "collectri_net.csv"
    if p_prog.exists() and p_tf.exists():
        return pd.read_csv(p_prog), pd.read_csv(p_tf)
    if hasattr(dc, "op") and hasattr(dc.op, "progeny"):
        prog = dc.op.progeny(organism="human", top=cfg["activity"]["progeny_top"])
        tf = dc.op.collectri(organism="human")
    else:
        prog = dc.get_progeny(organism="human", top=cfg["activity"]["progeny_top"])
        tf = dc.get_collectri(organism="human")
    prog.to_csv(p_prog, index=False)
    tf.to_csv(p_tf, index=False)
    return prog, tf


def ulm(data: pd.DataFrame, net: pd.DataFrame, tmin: int) -> pd.DataFrame:
    import decoupler as dc
    if hasattr(dc, "mt") and hasattr(dc.mt, "ulm"):
        res = dc.mt.ulm(data=data, net=net, tmin=tmin)
    else:
        res = dc.run_ulm(mat=data, net=net, min_n=tmin, use_raw=False)
    es = res[0] if isinstance(res, tuple) else res
    return es


def bh(p):
    p = np.asarray(p, dtype=float)
    out = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    n = ok.sum()
    if n == 0:
        return out
    order = np.argsort(p[ok])
    q = p[ok][order] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    tmp = np.empty(n)
    tmp[order] = np.clip(q, 0, 1)
    out[ok] = tmp
    return out


def compare(scores: pd.DataFrame, meta: pd.DataFrame, test: str, ref: str) -> pd.DataFrame:
    rows = []
    for cohort in ["All", "Discovery", "Replication"]:
        m = meta if cohort == "All" else meta[meta["cohort"] == cohort]
        a = scores.loc[m.index[m["condition"] == test]]
        b = scores.loc[m.index[m["condition"] == ref]]
        if len(a) < 3 or len(b) < 3:
            continue
        t, p = ttest_ind(a, b, axis=0, equal_var=False, nan_policy="omit")
        rows.append(pd.DataFrame({"source": scores.columns, f"t_{cohort}": t, f"p_{cohort}": p}).set_index("source"))
    if not rows:
        return pd.DataFrame()
    return pd.concat(rows, axis=1)


def replicate(df: pd.DataFrame, a: dict) -> pd.DataFrame:
    df = df.copy()
    df["padj_All"] = bh(df["p_All"])
    for c in ["t_Discovery", "t_Replication", "p_Discovery", "p_Replication"]:
        if c not in df:
            df[c] = np.nan
    has_rep = df["p_Discovery"].notna() & df["p_Replication"].notna()
    same = np.sign(df["t_Discovery"]) == np.sign(df["t_Replication"])
    nominal = (df["p_Discovery"] < a["rep_p"]) & (df["p_Replication"] < a["rep_p"])
    df["replicated"] = (df["padj_All"] < a["padj"]) & has_rep & same & nominal
    df["significant_unreplicated"] = (df["padj_All"] < a["padj"]) & ~has_rep
    df["direction"] = np.where(df["t_All"] > 0, "up_in_CD", "down_in_CD")
    return df


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--config")
    args = p.parse_args(argv)
    cfg = load_config(args.config)
    a = cfg["activity"]
    st = cfg["states"]
    od = out_dir(cfg, "activity")
    prog, tf = get_nets(cfg)

    focus = ad.read_h5ad(out_dir(cfg) / "focus_cells.h5ad")
    counts, meta = pseudobulk(focus)
    meta = meta[(meta["n_cells"] >= a["min_cells_per_donor"]) & meta["condition"].isin([st["control"], st["reference"]])]

    path_rows, tf_rows, mech = [], [], []
    members = a["pathway_members"]
    for label in cfg["focus_labels"]:
        m = meta[meta["label"] == label]
        if (m["condition"] == st["control"]).sum() < 3 or (m["condition"] == st["reference"]).sum() < 3:
            log.info("%s: too few donors, skipped", label)
            continue
        X = counts.loc[m.index].sparse.to_dense().astype(np.float32)
        X = X.loc[:, (X >= 10).sum(0) >= max(3, int(0.1 * len(X)))]
        logcpm = np.log1p(X.div(X.sum(1), axis=0) * 1e6)
        for kind, net, rows in [("pathway", prog, path_rows), ("tf", tf, tf_rows)]:
            es = ulm(logcpm, net, tmin=5 if kind == "pathway" else a["tf_min_targets"])
            res = compare(es, m, st["control"], st["reference"])
            if res.empty:
                continue
            res = replicate(res, a).reset_index().assign(label=label, kind=kind)
            rows.append(res)
            ok = res[res["replicated"] | res["significant_unreplicated"]]
            for _, r in ok.iterrows():
                status = "replicated" if r["replicated"] else "unreplicated"
                if kind == "pathway":
                    for g in members.get(r["source"], []):
                        mech.append({"label": label, "gene": g, "kind": "pathway_member", "source": r["source"],
                                     "direction": r["direction"], "status": status, "t_All": r["t_All"],
                                     "mechanism": f"{r['source']} pathway {r['direction']} in {label}"})
                else:
                    mech.append({"label": label, "gene": r["source"], "kind": "tf", "source": r["source"],
                                 "direction": r["direction"], "status": status, "t_All": r["t_All"],
                                 "mechanism": f"{r['source']} TF activity {r['direction']} in {label}"})
        n_p = int(path_rows[-1]["replicated"].sum()) if path_rows and path_rows[-1]["label"].iloc[0] == label else 0
        log.info("%s: %d donors, %d replicated pathways", label, len(m), n_p)

    (pd.concat(path_rows) if path_rows else pd.DataFrame()).to_csv(od / "pathways.csv", index=False)
    (pd.concat(tf_rows) if tf_rows else pd.DataFrame()).to_csv(od / "tfs.csv", index=False)
    mech_cols = ["label", "gene", "kind", "source", "direction", "status", "t_All", "mechanism"]
    pd.DataFrame(mech, columns=mech_cols).to_csv(od / "mechanism_genes.csv", index=False)
    log.info("done: %d mechanism gene rows", len(mech))


if __name__ == "__main__":
    main()
