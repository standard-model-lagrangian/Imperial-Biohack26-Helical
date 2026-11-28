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

from common import detection_by_label, get_logger, load_config, load_csv_if, out_dir, write_json

log = get_logger("s40")


# --------------------------------------------------------------------------- evidence

def _biology_layers(cfg: dict, use_biology: bool):
    """Load optional biology layers (s06 activity, s07 LR axes, s08 network, s13 Amass).
    Also returns (label, gene) pairs from the activity and LR layers, for the cell-type groups."""
    act_df = pd.DataFrame(columns=["activity", "activity_mechanism", "activity_replicated"])
    lr_df = pd.DataFrame(columns=["lr", "lr_axis"])
    net_df = pd.DataFrame(columns=["network", "network_z"])
    amass_df = pd.DataFrame(columns=["depmap_essential", "n_safety_liabilities", "n_drugs", "ibd_trial_hits"])
    bio_pairs = pd.DataFrame(columns=["label", "gene"])
    if not use_biology:
        return act_df, lr_df, net_df, amass_df, bio_pairs
    pairs = []

    mech = load_csv_if(out_dir(cfg, "activity") / "mechanism_genes.csv")
    if mech is not None and not mech.empty:
        mech = mech.copy()
        mech["activity_replicated"] = mech["status"] == "replicated"
        mech["activity"] = mech["t_All"].abs() * np.where(mech["activity_replicated"], 1.0, 0.5)
        act_df = (mech.sort_values("activity", ascending=False)
                  .drop_duplicates("gene")
                  .set_index("gene")[["activity", "mechanism", "activity_replicated"]]
                  .rename(columns={"mechanism": "activity_mechanism"}))
        pairs.append(mech.loc[mech["activity_replicated"], ["label", "gene"]])

    lr = load_csv_if(out_dir(cfg, "signalling") / "lr_axes.csv")
    if lr is not None and not lr.empty:
        lr = lr[lr["replicated"].astype(bool)].copy()
        if not lr.empty:
            lr["lr_axis"] = lr["sender"] + ":" + lr["ligand"] + "->" + lr["receiver"] + ":" + lr["receptor"]
            lr["gene"] = lr["genes"].astype(str).str.split(";")
            lr = lr.explode("gene")
            lr = lr[lr["gene"].astype(bool)]
            # ligand genes belong to the sender cell type, receptor genes to the receiver
            is_lig = [str(g) in str(l) for g, l in zip(lr["gene"], lr["ligand"])]
            lr["cell_label"] = np.where(is_lig, lr["sender"], lr["receiver"])
            pairs.append(lr[["cell_label", "gene"]].rename(columns={"cell_label": "label"}))
            lr_df = (lr.sort_values("score", ascending=False)
                     .drop_duplicates("gene")
                     .set_index("gene")[["score", "lr_axis"]]
                     .rename(columns={"score": "lr"}))
    if pairs:
        bio_pairs = pd.concat(pairs, ignore_index=True).drop_duplicates()

    net = load_csv_if(out_dir(cfg, "network") / "propagation.csv")
    if net is not None and not net.empty:
        net = net.drop_duplicates("gene").set_index("gene")
        net["network"] = net["network_z"].clip(lower=0.0)
        net_df = net[["network", "network_z"]]

    amass = load_csv_if(out_dir(cfg, "amass") / "genecore.csv")
    if amass is not None and not amass.empty:
        keep = [c for c in ["depmap_essential", "n_safety_liabilities", "n_drugs", "ibd_trial_hits"]
                if c in amass.columns]
        if keep:
            amass_df = amass.drop_duplicates("gene").set_index("gene")[keep]
    return act_df, lr_df, net_df, amass_df, bio_pairs


def evidence_table(cfg, prior_types=None, use_de=True, use_model=True, use_biology=True) -> pd.DataFrame:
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

    act_df, lr_df, net_df, amass_df, bio_pairs = _biology_layers(cfg, use_biology)

    # Candidate universe: prior evidence, replicated DE, model hits, and genes in a replicated
    # dysregulated pathway/TF programme or ligand-receptor axis.
    bio_genes = set(act_df.index[act_df["activity_replicated"].astype(bool)]) | set(lr_df.index)
    genes = sorted(set(prior.index) | set(de.index[de["replicated"]]) | set(ml.index) | bio_genes)
    t = pd.DataFrame(index=pd.Index(genes, name="gene"))
    t = t.join(prior).join(de).join(ml).join(focus_spec).join(spec_label).join(det)
    t = t.join(act_df).join(lr_df).join(net_df).join(amass_df)
    t = t.join(tg[["is_essential", "tractable_any", "tract_sm", "tract_ab", "clinical_any"]])
    t = t.join(gt[["ensembl_id", "exclusion"]])
    for c in ["prior", "genetic", "clinical", "de_strength", "model_score", "specificity",
              "max_detection_focus", "activity", "lr", "network"]:
        t[c] = t[c].fillna(0.0)
    t["replicated"] = t["replicated"].fillna(False).astype(bool)
    t["activity_replicated"] = t["activity_replicated"].fillna(False).astype(bool)
    t["bio_support"] = t["activity_replicated"] | (t["lr"] > 0)

    # Cell-type group membership (for the quotas)
    has_prior = t["prior"] >= cfg["opentargets"]["min_prior_score"]
    rep_ok = rep[rep["replicated"]]
    for gname, g in r["cell_groups"].items():
        labels = g["labels"]
        de_g = set(rep_ok.loc[rep_ok["label"].isin(labels), "gene"])
        mo_g = set(mbl.loc[mbl["label"].isin(labels) & (mbl["model_score"] >= r["model_support"]), "gene"])
        de_g |= set(bio_pairs.loc[bio_pairs["label"].isin(labels), "gene"])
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
    if "depmap_essential" in t.columns:
        t.loc[t["filter"].isna() & (t["depmap_essential"] == True), "filter"] = "essential_depmap"  # noqa: E712
    t.loc[t["filter"].isna() & (t["tractable_any"] != True), "filter"] = "not_tractable_or_unknown"  # noqa: E712

    has_prior = t["prior"] >= cfg["opentargets"]["min_prior_score"]
    expressed = t["max_detection_focus"] >= r["min_detection_focus"]
    model_sup = t["model_score"] >= r["model_support"]
    data_sup = t["replicated"] | model_sup | t["bio_support"]
    # Tier C (no prior evidence) needs two independent data layers to agree
    novel = ~has_prior & ((t["replicated"].astype(int) + model_sup.astype(int) + t["bio_support"].astype(int)) >= 2)
    t["tier"] = np.select(
        [has_prior & expressed & data_sup, has_prior & expressed,
         novel, has_prior & ~expressed, data_sup],
        ["A", "B", "C", "D", "E"], default="Z")
    w = r["weights"]
    pct = lambda s: s.rank(pct=True) if len(s) and s.max() > 0 else 0.0  # noqa: E731
    t["composite"] = (
        w.get("prior", 0.0) * pct(t["prior"])
        + w.get("de", 0.0) * pct(t["de_strength"])
        + w.get("model", 0.0) * pct(t["model_score"])
        + w.get("specificity", 0.0) * pct(t["specificity"])
        + w.get("activity", 0.0) * pct(t["activity"])
        + w.get("lr", 0.0) * pct(t["lr"])
        + w.get("network", 0.0) * pct(t["network"])
    )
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
    in_chosen: set[str] = set()
    pc: Counter = Counter()           # programme counts over `chosen`, kept up to date
    tier_of = ok["tier"].to_dict()
    group_of = {gname: set(ok.index[ok[f"group_{gname}"].astype(bool)]) for gname in groups}

    def add(g):
        chosen.append(g)
        in_chosen.add(g)
        pc.update(gprogs[g])

    def replace(old, new):
        chosen[chosen.index(old)] = new
        in_chosen.discard(old)
        in_chosen.add(new)
        pc.subtract(gprogs[old])
        pc.update(gprogs[new])

    def fits_cap(g, removing=None):
        drop = set(gprogs[removing]) if removing else set()
        return all(pc[p] - (p in drop) < cap for p in gprogs[g])

    # 1-2: diversity-aware greedy fill over s09 IBD pathways (or priority order if unavailable)
    ref_pw = load_csv_if(out_dir(cfg, "reference") / "ibd_pathways.csv")
    lam = float(r.get("diversity_lambda", 0.0))
    tbonus = r.get("tier_bonus", {})
    use_div = ref_pw is not None and not ref_pw.empty and lam > 0
    if use_div:
        pw_w = ref_pw["weight"].to_numpy(dtype=float)
        pw_w = pw_w / max(float(pw_w.max()), 1.0)
        g_pw: dict[str, list[tuple[int, float]]] = {g: [] for g in priority}
        pset = set(priority)
        for pi, members in enumerate(ref_pw["members"].astype(str)):
            w_p = float(pw_w[pi])
            for g in members.split(";"):
                if g in pset:
                    g_pw[g].append((pi, w_p))
        pw_counts = np.zeros(len(ref_pw), dtype=int)
        base_score = {g: float(ok.loc[g, "composite"]) + float(tbonus.get(ok.loc[g, "tier"], 0.0)) for g in priority}

    tier_caps = r["tier_caps"]
    for use_tier_caps in (True, False):
        tc = Counter(tier_of[g] for g in chosen)
        while len(chosen) < n:
            elig = [
                g for g in priority
                if g not in in_chosen and fits_cap(g)
                and not (use_tier_caps and tc[tier_of[g]] >= tier_caps.get(tier_of[g], n))
            ]
            if not elig:
                break
            if use_div:
                best_g = max(
                    elig,
                    key=lambda g: (
                        base_score[g] + lam * sum(w_p * np.log1p(1.0 / (1.0 + pw_counts[pi])) for pi, w_p in g_pw[g]),
                        -prank[g],
                    ),
                )
                for pi, _ in g_pw[best_g]:
                    pw_counts[pi] += 1
            else:
                best_g = elig[0]
            add(best_g)
            tc[tier_of[best_g]] += 1

    def group_count(gname):
        return len(in_chosen & group_of[gname])

    def removable(g):
        """A chosen gene can go if no quota or programme coverage depends on it."""
        for gname, gcfg in groups.items():
            if g in group_of[gname] and group_count(gname) <= gcfg["min_genes"]:
                return False
        if any(pc[p] == 1 for p in gprogs[g]):
            return False
        return True

    def swap_in(new, reason):
        for old in sorted(chosen, key=lambda x: -prank[x]):  # lowest priority first
            if old != new and removable(old) and fits_cap(new, removing=old):
                replace(old, new)
                swaps.append({"reason": reason, "added": new, "removed": old})
                return True
        return False

    swaps: list[dict] = []
    shortfalls = {}
    # 3: per-cell-type quotas
    for gname, gcfg in groups.items():
        pool = [g for g in priority if g not in in_chosen and g in group_of[gname]]
        while group_count(gname) < gcfg["min_genes"] and pool:
            if not swap_in(pool.pop(0), f"quota:{gname}"):
                break
        if group_count(gname) < gcfg["min_genes"]:
            shortfalls[gname] = {"have": group_count(gname), "want": gcfg["min_genes"]}
    # 4: programme coverage
    if r["ensure_coverage"]:
        for name, members in progs.items():
            if any(g in in_chosen for g in members):
                continue
            elig = [g for g in priority if g in members and tier_of[g] in r["coverage_tiers"]]
            if elig:
                swap_in(elig[0], f"coverage:{name}")
    chosen.sort(key=lambda g: prank[g])
    return chosen, swaps, shortfalls


def balance(cfg, t: pd.DataFrame, genes: list[str]) -> dict:
    progs = cfg["programmes"]
    pc = {p: [g for g in m if g in genes] for p, m in progs.items()}
    out_b = {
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
    ref_pw = load_csv_if(out_dir(cfg, "reference") / "ibd_pathways.csv")
    if ref_pw is not None and not ref_pw.empty:
        gset = set(genes)
        hit = np.array([bool(gset & set(str(m).split(";"))) for m in ref_pw["members"]])
        w = ref_pw["weight"].to_numpy(dtype=float) if "weight" in ref_pw else np.ones(len(ref_pw))
        out_b["reference_pathways_covered"] = int(hit.sum())
        out_b["reference_pathways_total"] = int(len(ref_pw))
        # share of the (FDR-weighted) IBD pathway reference touched by the list
        out_b["functional_recall_weighted"] = float((w * hit).sum() / max(w.sum(), 1e-12))
    return out_b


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
