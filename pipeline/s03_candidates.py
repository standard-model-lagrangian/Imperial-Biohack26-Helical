"""Stage 0.5: candidate genes per label.

Union of replicated DE genes, prior-evidence genes (Open Targets genetic or clinical) and
positive controls, then: exclusion lists, lenient druggability, not essential, detected in
enough control metacells. Also picks the inflammatory programme genes for hook F.

Outputs (outputs/):
  candidates.csv          label, gene, ensembl_id, direction, sources, detection, is_positive
  program_genes.json      label -> list of programme genes
  candidates_report.json  how many genes each filter removed, per label
"""
from __future__ import annotations

import argparse

import anndata as ad
import numpy as np
import pandas as pd

from common import get_logger, load_config, out_dir, write_json

log = get_logger("s03")


def prior_table(cfg: dict) -> pd.DataFrame:
    a = pd.read_csv(out_dir(cfg, "opentargets") / "associations.csv")
    cols = [c for c in a.columns if c.endswith(("_genetic_association", "_clinical"))]
    a["prior_score"] = a[cols].max(axis=1) if cols else 0.0
    a["ot_score"] = a[[c for c in a.columns if c.endswith("_score") and c != "prior_score"]].max(axis=1)
    return a


def footprint_programme(cfg, label, det, allowed, n) -> list[str]:
    """Hook F readout genes: footprint genes of the label's most dysregulated PROGENy pathway
    (largest |t|, replicated preferred). A model shift on these means the edit damped the
    output of a pathway that is actually active in these cells."""
    act = out_dir(cfg, "activity")
    if not (act / "pathways.csv").exists() or not (act / "progeny_net.csv").exists():
        return []
    pw = pd.read_csv(act / "pathways.csv")
    pw = pw[(pw["label"] == label) & (pw["replicated"] | pw["significant_unreplicated"])]
    if pw.empty:
        return []
    pw = pw.assign(abs_t=pw["t_All"].abs()).sort_values(["replicated", "abs_t"], ascending=[False, False])
    top = pw.iloc[0]["source"]
    net = pd.read_csv(act / "progeny_net.csv")
    net = net[net["source"] == top].assign(aw=lambda d: d["weight"].abs()).sort_values("aw", ascending=False)
    genes = [g for g in net["target"]
             if g in det.index and det[g] >= cfg["candidates"]["min_detection"] and allowed(g)]
    log.info("%s: programme genes from the %s footprint (%d genes)", label, top, min(n, len(genes)))
    return genes[:n]


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--config")
    args = p.parse_args(argv)
    cfg = load_config(args.config)
    c = cfg["candidates"]
    out = out_dir(cfg)

    mc = ad.read_h5ad(out / "metacells.h5ad")
    gt = pd.read_csv(out / "gene_table.csv").set_index("symbol")
    rep = pd.read_csv(out_dir(cfg, "de") / "replicated.csv")
    prior = prior_table(cfg)
    tg = pd.read_csv(out_dir(cfg, "opentargets") / "targets.csv").set_index("ensembl_id")

    ens2sym = {e: s for s, e in zip(gt.index, gt["ensembl_id"]) if not gt.loc[s, "duplicate_copy"]}
    prior["gene"] = prior["ensembl_id"].map(ens2sym)
    sym_fallback = prior["gene"].isna() & prior["symbol"].isin(gt.index)
    prior.loc[sym_fallback, "gene"] = prior.loc[sym_fallback, "symbol"]
    prior = prior.dropna(subset=["gene"])
    prior_genes = prior[prior["prior_score"] >= cfg["opentargets"]["min_prior_score"]] \
        .sort_values("ot_score", ascending=False).drop_duplicates("gene")

    rows, report, programs = [], {}, {}
    var = mc.var_names
    for label in cfg["focus_labels"]:
        ctrl = mc[(mc.obs["label"] == label) & (mc.obs["state"] == "control")]
        if ctrl.n_obs == 0:
            log.warning("%s: no control metacells", label)
            continue
        det = pd.Series(np.asarray((ctrl.X > 0).mean(0)).ravel(), index=var)

        r = rep[rep["label"] == label].copy()
        r_ok = r[(r["replicated"]) | (r["significant_unreplicated"])].sort_values("padj_All")
        de_dir = r.set_index("gene")["direction"].to_dict()

        pool = []
        for g in c["positive_controls"]:
            if g in var:
                pool.append((g, "positive_control"))
        for g in r_ok["gene"].head(c["max_de_per_label"]):
            pool.append((g, "replicated_de"))
        for g in prior_genes["gene"]:
            pool.append((g, "prior_evidence"))

        seen, removed = {}, {"excluded": 0, "duplicate_copy": 0, "low_detection": 0,
                              "not_tractable": 0, "essential": 0, "not_in_data": 0}
        for g, src in pool:
            if g in seen:
                seen[g]["sources"].add(src)
                continue
            if g not in gt.index:
                removed["not_in_data"] += 1
                continue
            info = gt.loc[g]
            if isinstance(info["exclusion"], str):
                removed["excluded"] += 1
                continue
            if info["duplicate_copy"]:
                removed["duplicate_copy"] += 1
                continue
            if det.get(g, 0) < c["min_detection"]:
                removed["low_detection"] += 1
                continue
            ens = info["ensembl_id"]
            if ens in tg.index:
                if bool(tg.loc[ens, "is_essential"]):
                    removed["essential"] += 1
                    continue
                if c["require_tractable"] and not bool(tg.loc[ens, "tractable_any"]):
                    removed["not_tractable"] += 1
                    continue
            seen[g] = {"sources": {src}, "ensembl_id": ens}

        genes = list(seen)
        # Cap: positives and DE genes first (pool order), then prior-evidence genes.
        genes = genes[: c["max_per_label"]]
        for g in genes:
            rows.append({
                "label": label, "gene": g, "ensembl_id": seen[g]["ensembl_id"],
                "direction": de_dir.get(g, "up"),  # no DE evidence: assume an inhibitor is wanted
                "direction_source": "de" if g in de_dir else "default_up",
                "sources": ";".join(sorted(seen[g]["sources"])),
                "detection": round(float(det[g]), 4),
                "is_positive": g in c["positive_controls"],
            })
        report[label] = {"n_candidates": len(genes), "removed": removed,
                         "n_control_metacells": int(ctrl.n_obs)}

        allowed = lambda g: g in gt.index and not isinstance(gt.loc[g, "exclusion"], str)  # noqa: E731
        fp = footprint_programme(cfg, label, det, allowed, c["n_program_genes"])
        if fp:
            programs[label] = fp
        else:  # no activity results: fall back to the top replicated up-in-CD genes
            up = r_ok[(r_ok["direction"] == "up")]
            programs[label] = up["gene"][up["gene"].map(allowed)].head(c["n_program_genes"]).tolist()
        log.info("%s: %d candidates, %d programme genes, removed %s", label, len(genes),
                 len(programs[label]), removed)

    pd.DataFrame(rows).to_csv(out / "candidates.csv", index=False)
    write_json(programs, out / "program_genes.json")
    write_json(report, out / "candidates_report.json")


if __name__ == "__main__":
    main()
