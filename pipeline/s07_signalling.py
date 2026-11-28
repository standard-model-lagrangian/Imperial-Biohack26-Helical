"""Biology layer 3: ligand-receptor axes between the focus cell types that change with
inflammation (LIANA+ consensus resource joined with our replicated pseudobulk DE).

An axis sender -> receiver is kept when the ligand is up in inflamed CD in the sender
(log2FC >= min_ligand_lfc) and the receptor is detected in the receiver. It counts as
replicated when the ligand's increase replicates across cohorts (require_ligand_replicated).
Complexes (e.g. ITGA4_ITGB7) need every subunit detected; their log2FC is the minimum.

Output: outputs/signalling/lr_axes.csv
  sender, receiver, ligand, receptor, lig_lfc, lig_replicated, rec_detection, rec_lfc,
  rec_replicated, score, replicated, genes (all subunits, ;-separated)
"""
from __future__ import annotations

import argparse

import numpy as np
import pandas as pd

from common import detection_by_label, get_logger, load_config, out_dir

log = get_logger("s07")


def resource(name: str) -> pd.DataFrame:
    import liana as li
    lr = li.resource.select_resource(name)
    return lr[["ligand", "receptor"]].drop_duplicates()


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--config")
    args = p.parse_args(argv)
    cfg = load_config(args.config)
    s = cfg["signalling"]
    st = cfg["states"]
    main_c = f"{st['control']}_vs_{st['reference']}"

    try:
        lr = resource(s["resource"])
    except ImportError:
        raise SystemExit("liana not installed: pip install liana")
    de = pd.read_csv(out_dir(cfg, "de") / "de_results.csv")
    de = de[(de["contrast"] == main_c) & (de["cohort"] == "All")]
    lfc = de.pivot_table(index="gene", columns="label", values="log2FoldChange")
    rep = pd.read_csv(out_dir(cfg, "de") / "replicated.csv")
    rep_up = set(zip(rep.loc[rep["replicated"] & (rep["direction"] == "up"), "label"],
                     rep.loc[rep["replicated"] & (rep["direction"] == "up"), "gene"]))
    det = detection_by_label(cfg)

    def sub(x):
        return [g for g in str(x).split("_") if g]

    rows = []
    labels = cfg["focus_labels"]
    for S in labels:
        for R in labels:
            if S == R and not s["include_autocrine"]:
                continue
            for _, row in lr.iterrows():
                L, Rc = sub(row["ligand"]), sub(row["receptor"])
                if not all(g in det.index for g in L + Rc):
                    continue
                if min(det.loc[L, S]) < s["min_detection"] or min(det.loc[Rc, R]) < s["min_detection"]:
                    continue
                l_lfc = float(np.min([lfc.loc[g, S] if (g in lfc.index and S in lfc.columns) else np.nan for g in L]))
                if not (l_lfc >= s.get("min_ligand_lfc", 0.0)):
                    continue
                r_lfc = float(np.min([lfc.loc[g, R] if (g in lfc.index and R in lfc.columns) else np.nan for g in Rc]))
                l_rep = all((S, g) in rep_up for g in L)
                r_rep = all((R, g) in rep_up for g in Rc)
                r_det = float(np.mean(det.loc[Rc, R]))
                score = l_lfc * r_det + 0.5 * max(r_lfc if r_lfc == r_lfc else 0.0, 0.0)
                rows.append({"sender": S, "receiver": R, "ligand": row["ligand"], "receptor": row["receptor"],
                             "lig_lfc": l_lfc, "lig_replicated": l_rep, "rec_detection": r_det, "rec_lfc": r_lfc,
                             "rec_replicated": r_rep, "score": score,
                             # the disease signal is the ligand rising: it must replicate in the sender
                             "replicated": l_rep if s.get("require_ligand_replicated", True) else (l_rep or r_rep),
                             "genes": ";".join(L + Rc)})
    df = pd.DataFrame(rows).sort_values("score", ascending=False)
    path = out_dir(cfg, "signalling") / "lr_axes.csv"
    df.to_csv(path, index=False)
    log.info("%d axes with the ligand up in CD, %d replicated. Top: %s", len(df), int(df["replicated"].sum()),
             ", ".join(f"{a}->{b}" for a, b in df[df["replicated"]][["ligand", "receptor"]].head(10).values))


if __name__ == "__main__":
    main()
