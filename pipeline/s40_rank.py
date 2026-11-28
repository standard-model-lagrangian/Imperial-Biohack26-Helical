"""PLAN steps 7, 9, 10: final ranking, coverage check, submission CSV.

Evidence per gene:
  prior        Open Targets genetic / clinical (and other) datatype scores, IBD or Crohn's
  de           replicated pseudobulk DE in any focus label (-log10 padj, replicated only)
  model        model_layer.csv (two-model perturbation support, druggability-adjusted)
  specificity  share of expression in focus labels across all 57 atlas labels
Strict filters: exclusion lists, duplicate symbols, essential genes, no tractable modality.
Tiers (config rank.tier_order / tier_caps), composite score within tier, optional coverage swaps.

Outputs (outputs/):
  ranking_full.csv          every scored gene with evidence, tier, filters
  submission/top100.csv     rank, gene  (the deliverable)
  submission/coverage.json  programmes covered, swaps made
"""
from __future__ import annotations

import argparse

import anndata as ad
import numpy as np
import pandas as pd

from common import get_logger, load_config, out_dir, write_json

log = get_logger("s40")


def detection_by_label(cfg) -> pd.DataFrame:
    path = out_dir(cfg) / "detection_by_label.csv"
    if path.exists():
        return pd.read_csv(path, index_col=0)
    mc = ad.read_h5ad(out_dir(cfg) / "metacells.h5ad")
    rows = {}
    for lb in cfg["focus_labels"]:
        sub = mc[mc.obs["label"] == lb]
        rows[lb] = np.asarray((sub.X > 0).mean(0)).ravel()
    df = pd.DataFrame(rows, index=mc.var_names)
    df.to_csv(path)
    return df


def evidence_table(cfg, prior_types=None, use_de=True, use_model=True) -> pd.DataFrame:
    """One row per gene (base symbol) with all evidence columns. prior_types limits which
    Open Targets datatypes count as prior evidence (None = all datatypes)."""
    out = out_dir(cfg)
    gt = pd.read_csv(out / "gene_table.csv")
    gt = gt[~gt["duplicate_copy"]].set_index("symbol")
    ens2sym = dict(zip(gt["ensembl_id"], gt.index))

    assoc = pd.read_csv(out_dir(cfg, "opentargets") / "associations.csv")
    assoc["gene"] = assoc["ensembl_id"].map(ens2sym)
    miss = assoc["gene"].isna() & assoc["symbol"].isin(gt.index)
    assoc.loc[miss, "gene"] = assoc.loc[miss, "symbol"]
    assoc = assoc.dropna(subset=["gene"])
    dt_cols = [c for c in assoc.columns if any(c.startswith(f"{d}_") for d in cfg["opentargets"]["diseases"])
               and not c.endswith("_score")]
    if prior_types is not None:
        dt_cols = [c for c in dt_cols if any(c.endswith(f"_{t}") for t in prior_types)]
    assoc["prior"] = assoc[dt_cols].max(axis=1) if dt_cols else 0.0
    assoc["genetic"] = assoc[[c for c in assoc.columns if c.endswith("_genetic_association")]].max(axis=1)
    assoc["clinical"] = assoc[[c for c in assoc.columns if c.endswith("_clinical")]].max(axis=1) \
        if any(c.endswith("_clinical") for c in assoc.columns) else 0.0
    prior = assoc.groupby("gene")[["prior", "genetic", "clinical"]].max()

    rep = pd.read_csv(out_dir(cfg, "de") / "replicated.csv")
    rep["de_strength"] = np.where(rep["replicated"], -np.log10(rep["padj_All"].clip(lower=1e-50)), 0.0)
    de = rep.sort_values("de_strength", ascending=False).drop_duplicates("gene").set_index("gene")
    de = de[["de_strength", "label", "direction", "replicated"]].rename(columns={"label": "de_label"})
    if not use_de:
        de["de_strength"] = 0.0
        de["replicated"] = False

    mpath = out / "model_layer.csv"
    if use_model and mpath.exists():
        ml = pd.read_csv(mpath).set_index("gene")[["model_score", "edit_type", "label", "direction", "flag"]] \
            .rename(columns={"label": "model_label", "direction": "model_direction", "edit_type": "model_edit"})
    else:
        ml = pd.DataFrame(columns=["model_score", "model_edit", "model_label", "model_direction", "flag"])

    spec = pd.read_csv(out / "specificity.csv", index_col=0)
    focus_spec = spec[[c for c in cfg["focus_labels"] if c in spec.columns]].max(axis=1).rename("specificity")
    det = detection_by_label(cfg).max(axis=1).rename("max_detection_focus")

    tg = pd.read_csv(out_dir(cfg, "opentargets") / "targets.csv")
    tg["gene"] = tg["ensembl_id"].map(ens2sym)
    tg = tg.dropna(subset=["gene"]).drop_duplicates("gene").set_index("gene")

    genes = sorted(set(prior.index) | set(de.index[de["replicated"]]) | set(ml.index))
    t = pd.DataFrame(index=pd.Index(genes, name="gene"))
    t = t.join(prior).join(de).join(ml).join(focus_spec).join(det)
    t = t.join(tg[["is_essential", "tractable_any", "tract_sm", "tract_ab", "clinical_any"]])
    t = t.join(gt[["ensembl_id", "exclusion"]])
    for c in ["prior", "genetic", "clinical", "de_strength", "model_score", "specificity", "max_detection_focus"]:
        t[c] = t[c].fillna(0.0)
    t["replicated"] = t["replicated"].fillna(False).astype(bool)
    return t


def rank(cfg, t: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    r = cfg["rank"]
    min_prior = cfg["opentargets"]["min_prior_score"]
    t = t.copy()
    # Strict filters
    t["filter"] = None
    t.loc[t["exclusion"].notna(), "filter"] = "excluded:" + t["exclusion"].astype(str)
    t.loc[t["filter"].isna() & t["ensembl_id"].isna(), "filter"] = "not_in_atlas"
    t.loc[t["filter"].isna() & (t["is_essential"] == True), "filter"] = "essential"  # noqa: E712
    t.loc[t["filter"].isna() & (t["tractable_any"] != True), "filter"] = "not_tractable_or_unknown"  # noqa: E712

    has_prior = t["prior"] >= min_prior
    expressed = t["max_detection_focus"] >= r["min_detection_focus"]
    model_sup = t["model_score"] >= r["model_support"]
    data_sup = t["replicated"] | model_sup
    tier = np.select(
        [has_prior & expressed & data_sup, has_prior & expressed,
         ~has_prior & t["replicated"] & model_sup, has_prior & ~expressed, data_sup],
        ["A", "B", "C", "D", "E"], default="Z")
    t["tier"] = tier
    w = r["weights"]
    pct = lambda s: s.rank(pct=True)  # noqa: E731
    t["composite"] = (w["prior"] * pct(t["prior"]) + w["de"] * pct(t["de_strength"])
                      + w["model"] * pct(t["model_score"]) + w["specificity"] * pct(t["specificity"]))

    ok = t[t["filter"].isna() & (t["tier"] != "Z")].sort_values("composite", ascending=False)
    chosen = []
    for tr in r["tier_order"]:  # first pass with caps
        chosen += list(ok[ok["tier"] == tr].index[: r["tier_caps"].get(tr, r["n_final"])])
    chosen = [g for tr in r["tier_order"] for g in chosen if t.loc[g, "tier"] == tr][: r["n_final"]]
    if len(chosen) < r["n_final"]:  # fill without caps
        for tr in r["tier_order"]:
            for g in ok[ok["tier"] == tr].index:
                if g not in chosen and len(chosen) < r["n_final"]:
                    chosen.append(g)

    # Coverage: make sure each IBD programme has at least one gene, if an eligible one exists
    progs = cfg["programmes"]
    swaps = []
    if r["ensure_coverage"]:
        for name, members in progs.items():
            if any(g in chosen for g in members):
                continue
            elig = ok[ok.index.isin(members) & ok["tier"].isin(r["coverage_tiers"])]
            if elig.empty:
                continue
            new = elig.index[0]
            protected = {g for m in progs.values() for g in m if sum(x in chosen for x in m) == 1 and g in chosen}
            for old in reversed(chosen):
                if old not in protected:
                    chosen[chosen.index(old)] = new
                    swaps.append({"programme": name, "added": new, "removed": old})
                    break
    # Final order: tier order, then composite
    order = {tr: i for i, tr in enumerate(r["tier_order"])}
    final = t.loc[chosen].assign(_o=lambda d: d["tier"].map(order)).sort_values(["_o", "composite"], ascending=[True, False])
    final = final.drop(columns="_o")
    final.insert(0, "rank", np.arange(1, len(final) + 1))
    covered = {n: [g for g in m if g in final.index] for n, m in progs.items()}
    report = {"tier_counts": final["tier"].value_counts().to_dict(), "swaps": swaps,
              "programmes_covered": sum(bool(v) for v in covered.values()), "programmes_total": len(progs),
              "coverage": covered,
              "filtered_out": t["filter"].dropna().str.split(":").str[0].value_counts().to_dict()}
    return t.join(final[["rank"]]), report, final


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--config")
    args = p.parse_args(argv)
    cfg = load_config(args.config)
    t = evidence_table(cfg)
    full, report, final = rank(cfg, t)
    full.sort_values(["rank", "composite"], ascending=[True, False]).to_csv(out_dir(cfg) / "ranking_full.csv")
    sub = out_dir(cfg, "submission")
    final.reset_index()[["rank", "gene"]].to_csv(sub / "top100.csv", index=False)
    write_json(report, sub / "coverage.json")
    log.info("top %d written. tiers %s; programmes covered %d/%d; swaps %d", len(final), report["tier_counts"],
             report["programmes_covered"], report["programmes_total"], len(report["swaps"]))
    log.info("top 20: %s", ", ".join(final.index[:20]))


if __name__ == "__main__":
    main()
