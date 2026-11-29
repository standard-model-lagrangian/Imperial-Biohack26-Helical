#!/usr/bin/env python3
"""Score all 119 non-essential genes in Leif's Tier 2 pool on the exact same NEMO Geneformer-V2-104M
5-fold donor-cross-fitted linear probe and null_bg calibration, then compare candidate top-100 lists
side-by-side against Submission 1 and Submission 2 (CDH11@100).

Run from the repo root after pulling geneformer_tier2_83_emb.npz from NEMO:
    uv run --no-project --with numpy,pandas,scipy,scikit-learn python -I \
        backfill/leif_tier2_gf/score_tier2_119_gf.py
"""
from __future__ import annotations

import ast
import io
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, "backfill")
from hyp import H, hits, member  # noqa: E402

OUT = Path("backfill/leif_tier2_gf")
OUT.mkdir(parents=True, exist_ok=True)

ORIG_NPZ = Path("artifacts/nemo_ibd_fm/outputs/geneformer_emb.npz")
EXTRA_NPZ = Path("artifacts/nemo_ibd_fm/outputs/geneformer_tier2_83_emb.npz")
POOL_TSV = OUT / "tier2_pool_checked.tsv"

LABEL_MAP = {
    "cd163_hi": "Macrophages CD163-hi",
    "cd163_lo": "Macrophages CD163-lo",
    "itga4": "Macrophages ITGA4+",
    "fibro": "Fibroblasts",
}
BRAKES_AND_FAILED_AXIS = {"CD274", "PDCD1LG2", "CR1", "IL4I1", "CXCL9", "IL21R"}
EFFECTOR_FAMILIES = re.compile(r"^(GBP\d|UBE2|IFIT\d|ISG\d|OAS\d|OASL|MX\d|PARP(9|14)|DTX3L|IFI\d+|BST2)")
src_reselect = Path("submission1/reselect_leif39.py").read_text()
REVIEW_DROP = set(ast.literal_eval(re.search(r"REVIEW_DROP = (\{.*?\n\s*\})", src_reselect, re.S).group(1)).keys())


def unit(M: np.ndarray) -> np.ndarray:
    return M / np.maximum(np.linalg.norm(M, axis=-1, keepdims=True), 1e-12)


def git_read_csv(ref: str, **kw) -> pd.DataFrame:
    raw = subprocess.run(["git", "show", ref], check=True, capture_output=True).stdout
    return pd.read_csv(io.BytesIO(raw), **kw)


def load_npz(path: Path):
    z = np.load(path, allow_pickle=True)
    E = z["emb"].astype(np.float32)
    obs = pd.DataFrame({k: z[k] for k in z.files if z[k].ndim == 1 and len(z[k]) == len(E)})
    for c in ["label", "role", "target_gene", "edit_type", "individual_id", "orig_cell_id", "condition"]:
        if c in obs.columns:
            obs[c] = obs[c].astype(str)
    return E, obs


def fit_probes_and_score():
    E0, obs0 = load_npz(ORIG_NPZ)
    E1, obs1 = load_npz(EXTRA_NPZ)
    U0, U1 = unit(E0.astype(np.float64)), unit(E1.astype(np.float64))

    probes = {}
    null_stats = {}
    cell_rows = []

    for lbl in sorted(obs0.label.unique()):
        base = obs0.index[(obs0.label == lbl) & obs0.role.isin(["healthy_ref", "inflamed_base"])].to_numpy()
        y = (obs0.loc[base, "condition"] == "CD_inflamed").to_numpy().astype(int)
        groups = obs0.loc[base, "individual_id"].to_numpy()
        scaler = StandardScaler().fit(E0[base])
        Xb = scaler.transform(E0[base])
        oof = np.zeros(len(base))
        fold_of_cell = {}
        models = []
        for f, (tr, te) in enumerate(GroupKFold(5).split(Xb, y, groups)):
            m = LogisticRegression(C=0.05, max_iter=5000).fit(Xb[tr], y[tr])
            models.append(m)
            oof[te] = m.decision_function(Xb[te])
            for i in te:
                fold_of_cell[obs0.at[base[i], "orig_cell_id"]] = f
        gap = float(oof[y == 1].mean() - oof[y == 0].mean())
        base_logit = dict(zip(obs0.loc[base, "orig_cell_id"], oof))
        base_u_map = {obs0.at[idx, "orig_cell_id"]: U0[idx] for idx in base}
        probes[lbl] = (scaler, models, fold_of_cell, base_logit, base_u_map, gap)

        # Score original perturbed cells (including null_bg and 36 already-scored candidates)
        pert0 = obs0.index[(obs0.label == lbl) & obs0.role.isin(["candidate", "null_bg", "pos_ctrl", "neg_ctrl"])].to_numpy()
        folds0 = obs0.loc[pert0, "orig_cell_id"].map(fold_of_cell).to_numpy()
        Xp0 = scaler.transform(E0[pert0])
        lp0 = np.empty(len(pert0))
        for f in range(5):
            sel = folds0 == f
            if sel.any():
                lp0[sel] = models[f].decision_function(Xp0[sel])
        d0 = obs0.loc[pert0, ["label", "role", "target_gene", "edit_type", "gene_expressed_before", "orig_cell_id"]].copy()
        d0["source_run"] = "orig_52"
        d0["dlogit"] = lp0 - d0.orig_cell_id.map(base_logit).to_numpy()
        src_u0 = np.vstack([base_u_map[cid] for cid in d0.orig_cell_id])
        d0["changed"] = np.linalg.norm(U0[pert0] - src_u0, axis=1) > 1e-6
        d0["logit_gap"] = gap
        cell_rows.append(d0)

        # Score extra 83-gene perturbed cells on the EXACT SAME fold models
        pert1 = obs1.index[obs1.label == lbl].to_numpy()
        if len(pert1):
            folds1 = obs1.loc[pert1, "orig_cell_id"].map(fold_of_cell)
            assert folds1.notna().all(), f"unmatched orig_cell_id in extra npz for {lbl}"
            folds1 = folds1.to_numpy().astype(int)
            Xp1 = scaler.transform(E1[pert1])
            lp1 = np.empty(len(pert1))
            for f in range(5):
                sel = folds1 == f
                if sel.any():
                    lp1[sel] = models[f].decision_function(Xp1[sel])
            d1 = obs1.loc[pert1, ["label", "role", "target_gene", "edit_type", "gene_expressed_before", "orig_cell_id"]].copy()
            d1["source_run"] = "extra_83"
            d1["dlogit"] = lp1 - d1.orig_cell_id.map(base_logit).to_numpy()
            src_u1 = np.vstack([base_u_map[cid] for cid in d1.orig_cell_id])
            d1["changed"] = np.linalg.norm(U1[pert1] - src_u1, axis=1) > 1e-6
            d1["logit_gap"] = gap
            cell_rows.append(d1)

    cells = pd.concat(cell_rows, ignore_index=True)

    def agg_block(g):
        et = g.name[3]
        expr = g[g.gene_expressed_before.astype(bool)]
        use = expr if et == "KO" else g
        chg = use[use.changed]
        return pd.Series(
            {
                "n_cells": len(g),
                "n_expressed": len(expr),
                "n_changed": len(chg),
                "score": float(use.dlogit.mean()) if len(use) else np.nan,
                "score_changed": float(chg.dlogit.mean()) if len(chg) else np.nan,
                "pct_of_gap": float(100.0 * use.dlogit.mean() / g.logit_gap.iloc[0]) if len(use) else np.nan,
            }
        )

    B = (
        cells.groupby(["source_run", "label", "role", "target_gene", "edit_type"], observed=True)
        .apply(agg_block, include_groups=False)
        .reset_index()
    )
    nul = B[(B.source_run == "orig_52") & (B.role == "null_bg")].groupby(["label", "edit_type"]).score.agg(["mean", "std"])
    B = B.join(nul, on=["label", "edit_type"])
    B["z_gf"] = (B.score - B["mean"]) / B["std"]
    B = B.drop(columns=["mean", "std"])
    return B


def order_leif_tier1(t1_genes: list[str]) -> pd.DataFrame:
    """Order Leif's 61 Tier 1 genes by largest absolute replicated donor-level DE log2FC (mean across cohorts)."""
    rep = pd.read_csv("results/stage_05_donor_de/replicated.tsv", sep="\t")
    # replicated.tsv has Discovery & Replication log2FC for all 333 two-cohort replicated macrophage pairs
    rep["mean_abs_lfc"] = 0.5 * (rep["log2FC_D"].abs() + rep["log2FC_R"].abs())
    best_de = rep.groupby("symbol")["mean_abs_lfc"].max().to_dict()
    rows = []
    for orig_idx, g in enumerate(t1_genes, 1):
        val = best_de.get(g, np.nan)
        rows.append({"orig_rank": orig_idx, "gene": g, "rep_mean_abs_lfc": val, "has_rep_de": pd.notna(val)})
    df = pd.DataFrame(rows)
    df = df.sort_values(["has_rep_de", "rep_mean_abs_lfc", "orig_rank"], ascending=[False, False, True]).reset_index(drop=True)
    df.insert(0, "tier1_rank", range(1, len(df) + 1))
    return df


def main():
    pd.set_option("display.width", 240)
    pd.set_option("display.max_columns", 20)

    B = fit_probes_and_score()
    pool = pd.read_csv(POOL_TSV, sep="\t")
    U = pd.read_csv("submission1/gene_scores.tsv.gz", sep="\t").drop_duplicates("symbol").set_index("symbol")

    # Map each of the 119 non-essential genes to its qualifying macrophage blocks in B
    elig = pool[~pool.any_essential].copy()
    gene_rows = []
    for r in elig.itertuples():
        sym = str(r.symbol)
        et = "KO" if str(r.direction) == "up" else "OE"
        qual_labels = [LABEL_MAP[c.strip()] for c in str(r.labels).split(";") if c.strip() in LABEL_MAP]
        sub = B[(B.target_gene == sym) & (B.edit_type == et) & (B.label.isin(qual_labels))].dropna(subset=["z_gf"])
        if len(sub) == 0:
            best_z, best_lbl, best_pct, n_chg, src = np.nan, "", np.nan, 0, "missing"
        else:
            best_row = sub.sort_values("z_gf").iloc[0]
            best_z = float(best_row.z_gf)
            best_lbl = str(best_row.label)
            best_pct = float(best_row.pct_of_gap)
            n_chg = int(best_row.n_changed)
            src = str(best_row.source_run)

        bio_flag = []
        if sym in BRAKES_AND_FAILED_AXIS:
            bio_flag.append("brake_or_failed_axis")
        if sym in REVIEW_DROP:
            bio_flag.append("review_drop")
        if EFFECTOR_FAMILIES.match(sym):
            bio_flag.append("isg_effector")

        gene_rows.append(
            {
                "symbol": sym,
                "direction": r.direction,
                "edit_type": et,
                "source_run": src,
                "best_label_gf": best_lbl,
                "best_z_gf": best_z,
                "best_pct_gap": best_pct,
                "n_changed_cells": n_chg,
                "orig_4fm_score": r.model_score,
                "log2fc_mean": r.log2fc_mean,
                "P_sub1": float(U.at[sym, "P"]) if sym in U.index else np.nan,
                "ot_max": float(U.at[sym, "ot_max"]) if sym in U.index else np.nan,
                "H": member(sym),
                "bio_flag": ";".join(bio_flag),
            }
        )

    G119 = pd.DataFrame(gene_rows).sort_values("best_z_gf", ascending=True, na_position="last").reset_index(drop=True)
    G119.insert(0, "gf_rank", range(1, len(G119) + 1))
    G119.to_csv(OUT / "tier2_119_geneformer_ranked.tsv", sep="\t", index=False, float_format="%.4g")

    # Build comparison lists
    sub1 = pd.read_csv("submission1/submission1_top100.csv").gene.tolist()
    sub2 = pd.read_csv("submission2/submission2_top100.csv").gene.tolist()
    t1_raw = git_read_csv("origin/leif:submission2/tier1_61_genes.csv").iloc[:, 0].tolist()
    # Handle if csv has rank,gene or single column
    if t1_raw[0] in ("1", 1) or len(git_read_csv("origin/leif:submission2/tier1_61_genes.csv").columns) > 1:
        t1_df_raw = git_read_csv("origin/leif:submission2/tier1_61_genes.csv")
        gcol = [c for c in t1_df_raw.columns if "gene" in c.lower() or "sym" in c.lower()][0]
        t1_raw = t1_df_raw[gcol].astype(str).tolist()
    t1_ord = order_leif_tier1(t1_raw)
    t1_ord.to_csv(OUT / "leif_tier1_ordered_by_de.tsv", sep="\t", index=False, float_format="%.4g")

    top39_raw = G119["symbol"].head(39).tolist()
    top39_clean = G119[G119["bio_flag"] == ""]["symbol"].head(39).tolist()

    leif_full = t1_ord["gene"].tolist() + [g for g in top39_raw if g not in set(t1_ord["gene"])][:39]
    leif_clean = t1_ord["gene"].tolist() + [g for g in top39_clean if g not in set(t1_ord["gene"])][:39]
    # Hybrid: Sub 1 ranks 1-61 + top 39 of 119 (excluding any already in Sub1[:61])
    s1_61 = sub1[:61]
    hyb_raw = s1_61 + [g for g in G119["symbol"].tolist() if g not in set(s1_61)][:39]
    hyb_clean = s1_61 + [g for g in G119[G119["bio_flag"] == ""]["symbol"].tolist() if g not in set(s1_61)][:39]

    assert all(len(set(L)) == 100 for L in [sub1, sub2, leif_full, leif_clean, hyb_raw, hyb_clean])

    comp = pd.DataFrame(
        {
            "Sub 1 (36 hits)": hits(sub1),
            "Sub 2 current (CDH11@100)": hits(sub2),
            "Leif 44f8e77 (T1 DE + T2 GF top39)": hits(leif_full),
            "Leif T1 DE + T2 GF clean39": hits(leif_clean),
            "Hybrid (Sub1[1..61] + T2 GF top39)": hits(hyb_raw),
            "Hybrid (Sub1[1..61] + T2 GF clean39)": hits(hyb_clean),
        }
    ).T
    comp["overlap_sub1"] = [len(set(L) & set(sub1)) for L in [sub1, sub2, leif_full, leif_clean, hyb_raw, hyb_clean]]
    comp.to_csv(OUT / "candidate_lists_comparison.tsv", sep="\t")

    # Save Leif full list CSV as side-by-side reference (does NOT touch submission2/submission2_top100.csv)
    pd.DataFrame({"rank": range(1, 101), "gene": leif_full}).to_csv(OUT / "leif_plan_gf_top100.csv", index=False)
    pd.DataFrame({"rank": range(1, 101), "gene": hyb_clean}).to_csv(OUT / "hybrid_sub1_61_gf_clean_top100.csv", index=False)

    print("=== SCORED 119-GENE POOL SUMMARY ===")
    print("Scored count:", int(G119.best_z_gf.notna().sum()), "/ 119 | by source_run:", G119.source_run.value_counts().to_dict())
    print("Top 39 source split (orig_52 vs extra_83):", G119.head(39).source_run.value_counts().to_dict())
    print("Top 39 edit_type split (KO vs OE):", G119.head(39).edit_type.value_counts().to_dict())
    print("Top 39 bio_flag count:", int((G119.head(39).bio_flag != "").sum()), "/ 39")
    print("\n=== TOP 40 OF 119 BY NEMO GENEFORMER best_z_gf ===")
    print(G119.head(40)[["gf_rank", "symbol", "edit_type", "source_run", "best_label_gf", "best_z_gf", "best_pct_gap", "P_sub1", "H", "bio_flag"]].round(3).to_string(index=False))
    print("\n=== TOP 15 NEW (extra_83) GENES BY GENEFORMER ===")
    print(G119[G119.source_run == "extra_83"].head(15)[["gf_rank", "symbol", "edit_type", "best_label_gf", "best_z_gf", "best_pct_gap", "P_sub1", "H", "bio_flag"]].round(3).to_string(index=False))
    print("\n=== WHERE KEY APPROVED TARGETS LAND IN LEIF TIER 1 (DE-ORDERED) ===")
    print(t1_ord[t1_ord.gene.isin(["TNF", "IL12B", "IL23A", "ITGA4", "ITGB7", "JAK1", "JAK2", "TYK2", "TNFSF15", "IL1B"])].to_string(index=False))
    print("\n=== H1-H8 COMPARISON ===")
    print(comp.rename(columns=lambda c: c.split()[0]).to_string())


if __name__ == "__main__":
    main()
