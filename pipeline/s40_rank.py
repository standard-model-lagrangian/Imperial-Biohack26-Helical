"""PLAN steps 7, 9, 10: final ranking, balance constraints, submission CSV.

Evidence per gene:
  prior        Open Targets datatype scores (genetic, clinical, ...), IBD or Crohn's
  de           replicated pseudobulk DE in any focus label (-log10 padj, replicated only)
  model        model_layer.csv (two-model perturbation support, druggability-adjusted)
  specificity  share of expression in focus labels across all 57 atlas labels
Strict filters: exclusion lists, duplicate symbols, essential genes, no tractable modality.

Selection:
  1 priority order = tier (A..E) then composite score
  2 greedy fill with tier caps, then without; never more than programme_cap genes per programme
  3 swaps to meet per-cell-type quotas (fibroblast, myeloid)
  4 swaps so every IBD programme with an eligible gene is covered
  Swaps remove the lowest-priority gene whose removal breaks no quota or coverage.

Outputs (outputs/):
  ranking_full.csv                 every scored gene with evidence, tier, groups, filters
  submission/top100.csv            rank, gene  (the deliverable)
  submission/balance.json          tiers, programme counts, cell-type counts, swaps
  submission/model_contribution.json   what the model layer changed in the top 100
"""
from __future__ import annotations

import argparse
from collections import Counter

import anndata as ad
import numpy as np
import pandas as pd

from common import get_logger, load_config, out_dir, write_json

log = get_logger("s40")


# --------------------------------------------------------------------------- evidence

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
    """One row per gene with all evidence. prior_types limits which Open Targets datatypes
    count as prior evidence (None = all)."""
    out = out_dir(cfg)
    r = cfg["rank"]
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
    gen = [c for c in assoc.columns if c.endswith("_genetic_association")]
    cli = [c for c in assoc.columns if c.endswith("_clinical")]
    assoc["genetic"] = assoc[gen].max(axis=1) if gen else 0.0
    assoc["clinical"] = assoc[cli].max(axis=1) if cli else 0.0
    prior = assoc.groupby("gene")[["prior", "genetic", "clinical"]].max()

    rep = pd.read_csv(out_dir(cfg, "de") / "replicated.csv")
    if not use_de:
        rep["replicated"] = False
    rep["de_strength"] = np.where(rep["replicated"], -np.log10(rep["padj_All"].clip(lower=1e-50)), 0.0)
    de = rep.sort_values("de_strength", ascending=False).drop_duplicates("gene").set_index("gene")
    de = de[["de_strength", "label", "direction", "replicated"]].rename(columns={"label": "de_label"})

    mpath, mlpath = out / "model_layer.csv", out / "model_by_label.csv"
    if use_model and mpath.exists():
        ml = pd.read_csv(mpath).set_index("gene")[["model_score", "edit_type", "label", "direction", "flag"]] \
            .rename(columns={"label": "model_label", "direction": "model_direction", "edit_type": "model_edit"})
        mbl = pd.read_csv(mlpath) if mlpath.exists() else pd.DataFrame(columns=["label", "gene", "model_score"])
    else:
        ml = pd.DataFrame(columns=["model_score", "model_edit", "model_label", "model_direction", "flag"])
        mbl = pd.DataFrame(columns=["label", "gene", "model_score"])

    spec = pd.read_csv(out / "specificity.csv", index_col=0)
    focus_cols = [c for c in cfg["focus_labels"] if c in spec.columns]
    focus_spec = spec[focus_cols].max(axis=1).rename("specificity")
    spec_label = spec[focus_cols].idxmax(axis=1).rename("spec_label")
    detl = detection_by_label(cfg)
    det = detl.max(axis=1).rename("max_detection_focus")

    tg = pd.read_csv(out_dir(cfg, "opentargets") / "targets.csv")
    tg["gene"] = tg["ensembl_id"].map(ens2sym)
    tg = tg.dropna(subset=["gene"]).drop_duplicates("gene").set_index("gene")

    genes = sorted(set(prior.index) | set(de.index[de["replicated"]]) | set(ml.index))
    t = pd.DataFrame(index=pd.Index(genes, name="gene"))
    t = t.join(prior).join(de).join(ml).join(focus_spec).join(spec_label).join(det)
    t = t.join(tg[["is_essential", "tractable_any", "tract_sm", "tract_ab", "clinical_any"]])
    t = t.join(gt[["ensembl_id", "exclusion"]])
    for c in ["prior", "genetic", "clinical", "de_strength", "model_score", "specificity", "max_detection_focus"]:
        t[c] = t[c].fillna(0.0)
    t["replicated"] = t["replicated"].fillna(False).astype(bool)

    # Cell-type group membership (for the quotas)
    has_prior = t["prior"] >= cfg["opentargets"]["min_prior_score"]
    rep_ok = rep[rep["replicated"]]
    for gname, g in r["cell_groups"].items():
        labels = g["labels"]
        de_g = set(rep_ok.loc[rep_ok["label"].isin(labels), "gene"])
        mo_g = set(mbl.loc[mbl["label"].isin(labels) & (mbl["model_score"] >= r["model_support"]), "gene"])
        cols = [lb for lb in labels if lb in detl.columns]
        expr_g = detl.reindex(t.index)[cols].max(axis=1).fillna(0) >= r["min_detection_focus"]
        spec_g = t["spec_label"].isin(labels)
        t[f"group_{gname}"] = t.index.isin(de_g | mo_g) | (has_prior & expr_g & spec_g)
    return t


# --------------------------------------------------------------------------- ranking

def score_and_filter(cfg, t: pd.DataFrame) -> pd.DataFrame:
    r = cfg["rank"]
    t = t.copy()
    t["filter"] = None
    t.loc[t["exclusion"].notna(), "filter"] = "excluded:" + t["exclusion"].astype(str)
    t.loc[t["filter"].isna() & t["ensembl_id"].isna(), "filter"] = "not_in_atlas"
    t.loc[t["filter"].isna() & (t["is_essential"] == True), "filter"] = "essential"  # noqa: E712
    t.loc[t["filter"].isna() & (t["tractable_any"] != True), "filter"] = "not_tractable_or_unknown"  # noqa: E712

    has_prior = t["prior"] >= cfg["opentargets"]["min_prior_score"]
    expressed = t["max_detection_focus"] >= r["min_detection_focus"]
    model_sup = t["model_score"] >= r["model_support"]
    data_sup = t["replicated"] | model_sup
    t["tier"] = np.select(
        [has_prior & expressed & data_sup, has_prior & expressed,
         ~has_prior & t["replicated"] & model_sup, has_prior & ~expressed, data_sup],
        ["A", "B", "C", "D", "E"], default="Z")
    w = r["weights"]
    pct = lambda s: s.rank(pct=True)  # noqa: E731
    t["composite"] = (w["prior"] * pct(t["prior"]) + w["de"] * pct(t["de_strength"])
                      + w["model"] * pct(t["model_score"]) + w["specificity"] * pct(t["specificity"]))
    return t


def select(cfg, t: pd.DataFrame) -> tuple[list[str], list[dict], dict]:
    r = cfg["rank"]
    n, cap = r["n_final"], r["programme_cap"]
    progs = cfg["programmes"]
    groups = r["cell_groups"]
    order = {tr: i for i, tr in enumerate(r["tier_order"])}
    ok = t[t["filter"].isna() & (t["tier"] != "Z")]
    priority = ok.assign(_o=ok["tier"].map(order)).sort_values(["_o", "composite"], ascending=[True, False]).index.tolist()
    prank = {g: i for i, g in enumerate(priority)}
    gprogs = {g: [p for p, m in progs.items() if g in m] for g in priority}

    chosen: list[str] = []

    def pcount():
        return Counter(p for g in chosen for p in gprogs[g])

    def fits_cap(g, removing=None):
        c = pcount()
        if removing:
            for p in gprogs[removing]:
                c[p] -= 1
        return all(c[p] < cap for p in gprogs[g])

    # 1-2: greedy fill, tier caps first, then without
    for use_tier_caps in (True, False):
        tc = Counter(t.loc[g, "tier"] for g in chosen)
        for g in priority:
            if len(chosen) >= n:
                break
            if g in chosen or not fits_cap(g):
                continue
            tr = t.loc[g, "tier"]
            if use_tier_caps and tc[tr] >= r["tier_caps"].get(tr, n):
                continue
            chosen.append(g)
            tc[tr] += 1

    def group_count(gname):
        return int(t.loc[chosen, f"group_{gname}"].sum())

    def removable(g):
        """A chosen gene can go if no quota or programme coverage depends on it."""
        for gname, gcfg in groups.items():
            if t.loc[g, f"group_{gname}"] and group_count(gname) <= gcfg["min_genes"]:
                return False
        c = pcount()
        if any(c[p] == 1 for p in gprogs[g]):
            return False
        return True

    def swap_in(new, reason):
        for old in sorted(chosen, key=lambda x: -prank[x]):  # lowest priority first
            if old != new and removable(old) and fits_cap(new, removing=old):
                chosen[chosen.index(old)] = new
                swaps.append({"reason": reason, "added": new, "removed": old})
                return True
        return False

    swaps: list[dict] = []
    shortfalls = {}
    # 3: per-cell-type quotas
    for gname, gcfg in groups.items():
        pool = [g for g in priority if g not in chosen and t.loc[g, f"group_{gname}"]]
        while group_count(gname) < gcfg["min_genes"] and pool:
            if not swap_in(pool.pop(0), f"quota:{gname}"):
                break
        if group_count(gname) < gcfg["min_genes"]:
            shortfalls[gname] = {"have": group_count(gname), "want": gcfg["min_genes"]}
    # 4: programme coverage
    if r["ensure_coverage"]:
        for name, members in progs.items():
            if any(g in chosen for g in members):
                continue
            elig = [g for g in priority if g in members and t.loc[g, "tier"] in r["coverage_tiers"]]
            if elig:
                swap_in(elig[0], f"coverage:{name}")
    chosen.sort(key=lambda g: prank[g])
    return chosen, swaps, shortfalls


def balance(cfg, t: pd.DataFrame, genes: list[str]) -> dict:
    progs = cfg["programmes"]
    pc = {p: [g for g in m if g in genes] for p, m in progs.items()}
    return {
        "tier_counts": t.loc[genes, "tier"].value_counts().to_dict() if "tier" in t else {},
        "programmes_covered": sum(bool(v) for v in pc.values()),
        "programmes_total": len(progs),
        "max_per_programme": max((len(v) for v in pc.values()), default=0),
        "programme_genes": pc,
        "genes_outside_programmes": sum(not any(g in m for m in progs.values()) for g in genes),
        "cell_groups": {gname: int(t.loc[genes, f"group_{gname}"].sum()) for gname in cfg["rank"]["cell_groups"]},
        "with_model_support": int((t.loc[genes, "model_score"] >= cfg["rank"]["model_support"]).sum()),
        "with_replicated_de": int(t.loc[genes, "replicated"].sum()),
        "with_prior": int((t.loc[genes, "prior"] >= cfg["opentargets"]["min_prior_score"]).sum()),
    }


def build_ranking(cfg, **evidence_kw):
    t = score_and_filter(cfg, evidence_table(cfg, **evidence_kw))
    genes, swaps, shortfalls = select(cfg, t)
    return t, genes, swaps, shortfalls


def model_contribution(cfg, t_full, genes_full) -> dict:
    """Rebuild the ranking without the model layer and compare."""
    t0, genes0, _, _ = build_ranking(cfg, use_model=False)
    pos0 = {g: i + 1 for i, g in enumerate(genes0)}
    pos1 = {g: i + 1 for i, g in enumerate(genes_full)}
    shared = [g for g in genes_full if g in pos0]
    moves = sorted(((g, pos0[g] - pos1[g]) for g in shared), key=lambda x: -abs(x[1]))
    rho = pd.Series([pos1[g] for g in shared]).corr(pd.Series([pos0[g] for g in shared]), method="spearman") \
        if len(shared) > 3 else float("nan")
    return {
        "added_by_model": [g for g in genes_full if g not in pos0],
        "removed_by_model": [g for g in genes0 if g not in pos1],
        "biggest_moves": [{"gene": g, "places_up": int(m)} for g, m in moves[:15]],
        "rank_spearman_with_vs_without": rho,
        "top100_with_model_support": int((t_full.loc[genes_full, "model_score"] >= cfg["rank"]["model_support"]).sum()),
    }


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--config")
    args = p.parse_args(argv)
    cfg = load_config(args.config)
    t, genes, swaps, shortfalls = build_ranking(cfg)
    t["rank"] = pd.Series({g: i + 1 for i, g in enumerate(genes)})
    t.sort_values(["rank", "composite"], ascending=[True, False]).to_csv(out_dir(cfg) / "ranking_full.csv")
    sub = out_dir(cfg, "submission")
    pd.DataFrame({"rank": range(1, len(genes) + 1), "gene": genes}).to_csv(sub / "top100.csv", index=False)

    bal = balance(cfg, t, genes)
    bal["swaps"] = swaps
    bal["quota_shortfalls"] = shortfalls
    bal["filtered_out"] = t["filter"].dropna().str.split(":").str[0].value_counts().to_dict()
    write_json(bal, sub / "balance.json")
    mc = model_contribution(cfg, t, genes) if (out_dir(cfg) / "model_layer.csv").exists() else {"note": "no model layer"}
    write_json(mc, sub / "model_contribution.json")

    log.info("top %d written. tiers %s; programmes %d/%d (max %d per programme); cell groups %s; "
             "model-supported %d; swaps %d; shortfalls %s", len(genes), bal["tier_counts"],
             bal["programmes_covered"], bal["programmes_total"], bal["max_per_programme"], bal["cell_groups"],
             bal["with_model_support"], len(swaps), shortfalls)
    if "added_by_model" in mc:
        log.info("model layer added %d genes, removed %d", len(mc["added_by_model"]), len(mc["removed_by_model"]))
    log.info("top 20: %s", ", ".join(genes[:20]))


if __name__ == "__main__":
    main()
