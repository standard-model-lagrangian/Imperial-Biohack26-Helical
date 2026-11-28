#!/usr/bin/env python3
"""Stage 01: Full-Atlas 300k Cell/Gene QC + Per-Donor Scrublet Doublet Detection.

Computes deterministic single-cell QC metrics (MT%, Ribosomal%, Hemoglobin% with
exact HB regex avoiding HBEGF/HBS1L, library complexity log10_genes_per_umi),
lineage-aware MT% & 5xMAD outlier flags, per-donor Scrublet doublet scoring,
and donor-level sex gene (XIST vs chrY) pseudobulk counts.

Exports:
- Tracked CSV summary tables & high-DPI diagnostic figures under <output_dir>/
- Multi-GB QC-annotated & QC-cleaned raw-count .h5ad files under <artifacts_dir>/
- Cryptographic stage_manifest.json chained to Stage 00.
"""

from __future__ import annotations

import argparse
import os
import re
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns

PIPELINE_DIR = Path(__file__).resolve().parent
if str(PIPELINE_DIR) not in sys.path:
    sys.path.insert(0, str(PIPELINE_DIR))

from provenance import (  # noqa: E402
    find_output_sha256,
    load_stage_manifest,
    verify_inputs,
    write_stage_bundle,
)

FOCUS_LABELS = [
    "Fibroblasts",
    "Macrophages CD163-lo",
    "Macrophages CD163-hi",
    "Macrophages ITGA4+",
    "Macrophages CCL3/4+ CXCL9/10+",
    "Monocytes S100A8/9+",
    "Monocytes SOD2+",
]
EPITHELIAL_CATEGORIES = {"Enterocyte", "Stem cell", "Secretory"}
HB_PATTERN = re.compile(r"^HB[ABDEGMQZ][0-9]*$")
CHRY_GENES = ["RPS4Y1", "DDX3Y", "UTY", "EIF1AY", "KDM5D"]


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Stage 01: 300k QC + per-donor Scrublet")
    p.add_argument("--input", required=True, type=Path, help="Input raw-count .h5ad")
    p.add_argument("--parent-manifest", required=True, type=Path, help="Stage 00 stage_manifest.json")
    p.add_argument("--output-dir", required=True, type=Path, help="Output directory for stage_01")
    p.add_argument("--artifacts-dir", required=True, type=Path, help="Directory for large .h5ad artifacts")
    p.add_argument("--clawbio-dir", required=True, type=Path, help="Path to pinned ClawBio clone")
    p.add_argument("--random-state", type=int, default=42, help="Deterministic random seed")
    p.add_argument("--repo-root", type=Path, default=None, help="Optional workspace repo root")
    return p.parse_args()


def _mad_sigma(values: np.ndarray) -> float:
    """Normal-consistent MAD (1.4826 * median(|x - median|)), floored safely."""
    med = float(np.median(values))
    raw_mad = float(np.median(np.abs(values - med)))
    return max(1.4826 * raw_mad, 1e-6)


def run_per_donor_scrublet(adata: sc.AnnData, random_state: int) -> pd.DataFrame:
    """Run deterministic Scrublet independently per biological donor biopsy."""
    donor_col = adata.obs["individual_id"].astype(str)
    donors = sorted(donor_col.unique().tolist())

    scores = np.zeros(adata.n_obs, dtype=np.float32)
    predicted = np.zeros(adata.n_obs, dtype=bool)
    donor_records: list[dict[str, Any]] = []

    for i, donor_id in enumerate(donors):
        mask = (donor_col == donor_id).to_numpy()
        idx = np.where(mask)[0]
        sub = adata[idx, :].copy()
        sc.pp.filter_genes(sub, min_cells=1)

        n_pcs = min(30, sub.n_obs - 1, sub.n_vars - 1)
        threshold_val: float = 0.25
        mode = "auto"

        if n_pcs < 2:
            mode = "skipped_too_small"
            sub_scores = np.zeros(sub.n_obs, dtype=np.float32)
            sub_pred = np.zeros(sub.n_obs, dtype=bool)
        else:
            try:
                sc.pp.scrublet(
                    sub,
                    expected_doublet_rate=0.06,
                    n_prin_comps=n_pcs,
                    random_state=random_state,
                    verbose=False,
                )
                sub_scores = sub.obs["doublet_score"].to_numpy(dtype=np.float32)
                raw_pred = sub.obs["predicted_doublet"]
                auto_thresh = sub.uns.get("scrublet", {}).get("threshold", None)
                if auto_thresh is None or (isinstance(auto_thresh, float) and np.isnan(auto_thresh)) or raw_pred.isna().any():
                    mode = "fallback_0.25"
                    threshold_val = 0.25
                    sub_pred = sub_scores > threshold_val
                else:
                    threshold_val = float(auto_thresh)
                    sub_pred = raw_pred.to_numpy(dtype=bool)
            except Exception as exc:
                mode = f"error_fallback:{type(exc).__name__}"
                sub_scores = np.zeros(sub.n_obs, dtype=np.float32)
                sub_pred = np.zeros(sub.n_obs, dtype=bool)

        scores[idx] = sub_scores
        predicted[idx] = sub_pred
        donor_records.append(
            {
                "individual_id": donor_id,
                "n_cells_scrublet": int(len(idx)),
                "n_doublets_predicted": int(sub_pred.sum()),
                "doublet_rate_pct": round(100.0 * float(sub_pred.mean()), 4),
                "doublet_score_median": round(float(np.median(sub_scores)), 4),
                "scrublet_threshold": round(float(threshold_val), 4),
                "scrublet_threshold_mode": mode,
            }
        )
        if (i + 1) % 50 == 0 or (i + 1) == len(donors):
            print(f"[stage_01] Scrublet progress: {i + 1}/{len(donors)} donors", flush=True)

    adata.obs["doublet_score"] = scores
    adata.obs["predicted_doublet"] = predicted
    return pd.DataFrame(donor_records)


def compute_donor_sex_gene_table(adata: sc.AnnData) -> pd.DataFrame:
    """Compute per-donor pseudobulk UMI and CPM expression for XIST and chrY panel."""
    donor_ids = adata.obs["individual_id"].astype(str).to_numpy()
    unique_donors = sorted(np.unique(donor_ids).tolist())
    donor_to_idx = {d: i for i, d in enumerate(unique_donors)}
    row_donor_idx = np.array([donor_to_idx[d] for d in donor_ids], dtype=np.int64)

    total_donor_umi = np.bincount(
        row_donor_idx,
        weights=adata.obs["total_counts"].to_numpy(dtype=np.float64),
        minlength=len(unique_donors),
    )

    var_names = adata.var_names.astype(str)
    def _gene_donor_sum(gene_name: str) -> np.ndarray:
        if gene_name not in var_names:
            return np.zeros(len(unique_donors), dtype=np.float64)
        col = adata[:, gene_name].X
        vals = col.toarray().ravel() if hasattr(col, "toarray") else np.asarray(col).ravel()
        return np.bincount(row_donor_idx, weights=vals.astype(np.float64), minlength=len(unique_donors))

    xist_umi = _gene_donor_sum("XIST")
    chry_umi = np.zeros(len(unique_donors), dtype=np.float64)
    per_y: dict[str, np.ndarray] = {}
    for g in CHRY_GENES:
        arr = _gene_donor_sum(g)
        per_y[g] = arr
        chry_umi += arr

    denom = np.maximum(total_donor_umi, 1.0)
    df = pd.DataFrame(
        {
            "individual_id": unique_donors,
            "total_umi_counts": total_donor_umi.astype(np.int64),
            "XIST_umi": xist_umi.astype(np.int64),
            "XIST_cpm": np.round(1e6 * xist_umi / denom, 4),
            "chrY_umi": chry_umi.astype(np.int64),
            "chrY_cpm": np.round(1e6 * chry_umi / denom, 4),
        }
    )
    for g in CHRY_GENES:
        df[f"{g}_umi"] = per_y[g].astype(np.int64)
    return df


def summarize_group(df: pd.DataFrame, group_cols: list[str]) -> pd.DataFrame:
    """Aggregate cell-level QC metrics deterministically."""
    grouped = df.groupby(group_cols, observed=True)
    rows = []
    for key, sub in grouped:
        if not isinstance(key, tuple):
            key = (key,)
        row = {col: val for col, val in zip(group_cols, key)}
        row.update(
            {
                "n_cells": int(len(sub)),
                "n_donors": int(sub["individual_id"].nunique()),
                "median_umi": round(float(sub["total_counts"].median()), 1),
                "median_genes": round(float(sub["n_genes_by_counts"].median()), 1),
                "median_pct_mt": round(float(sub["pct_counts_mt"].median()), 2),
                "p95_pct_mt": round(float(sub["pct_counts_mt"].quantile(0.95)), 2),
                "median_pct_ribo": round(float(sub["pct_counts_ribo"].median()), 2),
                "median_pct_hb": round(float(sub["pct_counts_hb"].median()), 4),
                "median_complexity": round(float(sub["log10_genes_per_umi"].median()), 4),
                "pct_genes_lt_200": round(100.0 * float(sub["flag_low_genes_200"].mean()), 2),
                "pct_counts_lt_500": round(100.0 * float(sub["flag_low_counts_500"].mean()), 2),
                "pct_mt_gt_20": round(100.0 * float(sub["flag_high_mt_20"].mean()), 2),
                "pct_mt_gt_50": round(100.0 * float((sub["pct_counts_mt"] > 50.0).mean()), 2),
                "pct_hb_gt_5": round(100.0 * float(sub["flag_high_hb_5pct"].mean()), 3),
                "pct_predicted_doublet": round(100.0 * float(sub["predicted_doublet"].mean()), 2),
                "pct_pass_lineage_aware": round(100.0 * float(sub["qc_pass_lineage_aware"].mean()), 2),
                "n_pass_lineage_aware": int(sub["qc_pass_lineage_aware"].sum()),
                "n_pass_focus_strict": int(sub["qc_pass_focus_strict"].sum()),
            }
        )
        rows.append(row)
    return pd.DataFrame(rows)


def generate_figures(obs_df: pd.DataFrame, donor_df: pd.DataFrame, figures_dir: Path) -> list[Path]:
    """Generate publication-quality QC diagnostic figures."""
    figures_dir.mkdir(parents=True, exist_ok=True)
    sns.set_theme(style="whitegrid", context="paper")
    paths: list[Path] = []

    # 1. Category distributions
    fig, axes = plt.subplots(1, 3, figsize=(16, 5))
    cat_order = (
        obs_df.groupby("category", observed=True)["pct_counts_mt"]
        .median()
        .sort_values(ascending=False)
        .index.tolist()
    )
    sns.boxplot(data=obs_df, x="pct_counts_mt", y="category", order=cat_order, showfliers=False, ax=axes[0], color="#4c72b0")
    axes[0].axvline(20.0, color="crimson", linestyle="--", linewidth=1, label="20% MT")
    axes[0].axvline(50.0, color="darkorange", linestyle=":", linewidth=1.2, label="50% MT (epithelial)")
    axes[0].set_title("Mitochondrial % by Lineage")
    axes[0].set_xlabel("% MT UMIs")
    axes[0].legend(fontsize=8)

    sns.boxplot(data=obs_df, x="n_genes_by_counts", y="category", order=cat_order, showfliers=False, ax=axes[1], color="#55a868")
    axes[1].axvline(200, color="crimson", linestyle="--", linewidth=1, label="200 genes")
    axes[1].set_title("Detected Genes by Lineage")
    axes[1].set_xlabel("Genes detected")
    axes[1].set_ylabel("")
    axes[1].legend(fontsize=8)

    sns.boxplot(data=obs_df, x="log10_genes_per_umi", y="category", order=cat_order, showfliers=False, ax=axes[2], color="#8172b3")
    axes[2].set_title("Library Complexity (log10 genes / UMI)")
    axes[2].set_xlabel("log10(genes) / log10(UMIs)")
    axes[2].set_ylabel("")
    plt.tight_layout()
    p1 = figures_dir / "qc_distributions_by_category.png"
    fig.savefig(p1, dpi=180, bbox_inches="tight")
    plt.close(fig)
    paths.append(p1)

    # 2. Focus cell types
    focus_df = obs_df[obs_df["is_focus_celltype"]].copy()
    fig, axes = plt.subplots(1, 3, figsize=(16, 5))
    sns.violinplot(data=focus_df, x="n_genes_by_counts", y="label", order=FOCUS_LABELS, cut=0, inner="quartile", ax=axes[0], color="#4c72b0")
    axes[0].axvline(200, color="crimson", linestyle="--", linewidth=1, label="min_genes=200")
    axes[0].axvline(500, color="gray", linestyle=":", linewidth=1, label="500 (too strict for monocytes)")
    axes[0].set_title("Focus Cell Types: Genes Detected")
    axes[0].legend(fontsize=7)

    sns.violinplot(data=focus_df, x="pct_counts_mt", y="label", order=FOCUS_LABELS, cut=0, inner="quartile", ax=axes[1], color="#dd8452")
    axes[1].axvline(20.0, color="crimson", linestyle="--", linewidth=1, label="max_mt=20%")
    axes[1].set_title("Focus Cell Types: % MT")
    axes[1].set_ylabel("")
    axes[1].legend(fontsize=8)

    sns.violinplot(data=focus_df, x="doublet_score", y="label", order=FOCUS_LABELS, cut=0, inner="quartile", ax=axes[2], color="#c44e52")
    axes[2].set_title("Focus Cell Types: Scrublet Doublet Score")
    axes[2].set_ylabel("")
    plt.tight_layout()
    p2 = figures_dir / "qc_distributions_focus_celltypes.png"
    fig.savefig(p2, dpi=180, bbox_inches="tight")
    plt.close(fig)
    paths.append(p2)

    # 3. Donor metrics by condition & cohort
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5))
    cond_order = ["Healthy", "CD_uninflamed", "CD_inflamed"]
    sns.boxplot(data=donor_df, x="condition", y="median_pct_mt", hue="cohort", order=cond_order, ax=axes[0])
    axes[0].set_title("Donor Median % MT by Condition & Cohort")
    axes[0].set_ylabel("Median % MT")

    sns.boxplot(data=donor_df, x="condition", y="median_genes", hue="cohort", order=cond_order, ax=axes[1])
    axes[1].set_title("Donor Median Genes by Condition & Cohort")
    axes[1].set_ylabel("Median genes / cell")

    sns.boxplot(data=donor_df, x="condition", y="doublet_rate_pct", hue="cohort", order=cond_order, ax=axes[2])
    axes[2].set_title("Donor Scrublet Doublet Rate (%)")
    axes[2].set_ylabel("Predicted doublets (%)")
    plt.tight_layout()
    p3 = figures_dir / "qc_donor_metrics_and_batch.png"
    fig.savefig(p3, dpi=180, bbox_inches="tight")
    plt.close(fig)
    paths.append(p3)

    # 4. Counts vs Genes colored by MT% (stratified subsample of 40k cells for crisp plotting)
    rng = np.random.default_rng(42)
    sample_idx = rng.choice(len(obs_df), size=min(40000, len(obs_df)), replace=False)
    sub = obs_df.iloc[sample_idx]
    fig, ax = plt.subplots(figsize=(7.5, 5.5))
    sc_plot = ax.scatter(
        sub["total_counts"],
        sub["n_genes_by_counts"],
        c=sub["pct_counts_mt"],
        cmap="viridis",
        s=4,
        alpha=0.45,
        vmin=0,
        vmax=50,
    )
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.axhline(200, color="crimson", linestyle="--", linewidth=1, label="n_genes=200")
    ax.axvline(500, color="darkorange", linestyle=":", linewidth=1, label="total_counts=500")
    ax.set_xlabel("Total UMI counts (log)")
    ax.set_ylabel("Genes detected (log)")
    ax.set_title("Cell Complexity & % MT (40k stratified subsample)")
    fig.colorbar(sc_plot, ax=ax, label="% MT UMIs (capped at 50%)")
    ax.legend(loc="lower right", fontsize=8)
    plt.tight_layout()
    p4 = figures_dir / "qc_counts_vs_genes_mt_scatter.png"
    fig.savefig(p4, dpi=180, bbox_inches="tight")
    plt.close(fig)
    paths.append(p4)

    return paths


def main() -> int:
    started_at = datetime.now(timezone.utc)
    args = parse_args()

    parent_manifest = load_stage_manifest(args.parent_manifest)
    expected_input_sha = find_output_sha256(parent_manifest, Path(args.input).name)
    verified_inputs = verify_inputs(
        [{"name": "raw_atlas_h5ad", "path": args.input, "expected_sha256": expected_input_sha}]
    )

    print("[stage_01] Loading 300k H5AD...", flush=True)
    adata = sc.read_h5ad(args.input)
    adata.var_names_make_unique()

    var_names = adata.var_names.astype(str)
    adata.var["mt"] = var_names.str.startswith("MT-")
    adata.var["ribo"] = var_names.str.match(r"^RP[SL]")
    adata.var["hb"] = [bool(HB_PATTERN.match(g)) for g in var_names]

    print("[stage_01] Calculating scanpy QC metrics...", flush=True)
    sc.pp.calculate_qc_metrics(
        adata,
        qc_vars=["mt", "ribo", "hb"],
        percent_top=[20, 50],
        log1p=True,
        inplace=True,
    )

    tot = adata.obs["total_counts"].to_numpy(dtype=np.float64)
    ng = adata.obs["n_genes_by_counts"].to_numpy(dtype=np.float64)
    adata.obs["log10_genes_per_umi"] = np.where(
        tot > 1.0,
        np.log10(np.maximum(ng, 1.0)) / np.log10(np.maximum(tot, 2.0)),
        0.0,
    ).astype(np.float32)

    # Deterministic QC flags
    adata.obs["flag_low_genes_200"] = adata.obs["n_genes_by_counts"] < 200
    adata.obs["flag_low_counts_500"] = adata.obs["total_counts"] < 500
    adata.obs["flag_high_hb_5pct"] = adata.obs["pct_counts_hb"] > 5.0
    adata.obs["flag_high_mt_20"] = adata.obs["pct_counts_mt"] > 20.0

    is_epi = adata.obs["category"].astype(str).isin(EPITHELIAL_CATEGORIES).to_numpy()
    pct_mt = adata.obs["pct_counts_mt"].to_numpy(dtype=np.float64)
    adata.obs["flag_high_mt_lineage"] = np.where(is_epi, pct_mt > 50.0, pct_mt > 20.0)

    # Lineage-level 5xMAD outlier detection
    mad_outlier = np.zeros(adata.n_obs, dtype=bool)
    cat_series = adata.obs["category"].astype(str)
    for cat_name in sorted(cat_series.unique()):
        m = (cat_series == cat_name).to_numpy()
        for col in ("log1p_total_counts", "log1p_n_genes_by_counts"):
            vals = adata.obs.loc[m, col].to_numpy(dtype=np.float64)
            med = float(np.median(vals))
            sig = _mad_sigma(vals)
            mad_outlier[m] |= np.abs(vals - med) > (5.0 * sig)
        mt_vals = adata.obs.loc[m, "pct_counts_mt"].to_numpy(dtype=np.float64)
        mt_med = float(np.median(mt_vals))
        mt_sig = _mad_sigma(mt_vals)
        mad_outlier[m] |= (mt_vals > mt_med + 5.0 * mt_sig) & (mt_vals > 10.0)
    adata.obs["flag_mad_outlier_lineage"] = mad_outlier

    print("[stage_01] Running per-donor Scrublet doublet detection (343 donors)...", flush=True)
    scrublet_donor_df = run_per_donor_scrublet(adata, random_state=args.random_state)

    adata.obs["is_focus_celltype"] = adata.obs["label"].astype(str).isin(FOCUS_LABELS)
    adata.obs["qc_pass_lineage_aware"] = (
        (~adata.obs["flag_low_genes_200"])
        & (~adata.obs["flag_low_counts_500"])
        & (~adata.obs["flag_high_mt_lineage"])
        & (~adata.obs["flag_high_hb_5pct"])
        & (~adata.obs["predicted_doublet"])
    )
    adata.obs["qc_pass_focus_strict"] = (
        adata.obs["is_focus_celltype"]
        & (~adata.obs["flag_low_genes_200"])
        & (~adata.obs["flag_high_mt_20"])
        & (~adata.obs["flag_high_hb_5pct"])
        & (~adata.obs["predicted_doublet"])
    )

    output_dir = args.output_dir.resolve()
    tables_dir = output_dir / "tables"
    figures_dir = output_dir / "figures"
    artifacts_dir = args.artifacts_dir.resolve()
    tables_dir.mkdir(parents=True, exist_ok=True)
    figures_dir.mkdir(parents=True, exist_ok=True)
    artifacts_dir.mkdir(parents=True, exist_ok=True)

    obs_df = adata.obs.copy()
    overall_df = pd.DataFrame(
        [
            {
                "n_cells_total": int(adata.n_obs),
                "n_genes_total": int(adata.n_vars),
                "n_donors": int(obs_df["individual_id"].nunique()),
                "median_umi": round(float(obs_df["total_counts"].median()), 1),
                "median_genes": round(float(obs_df["n_genes_by_counts"].median()), 1),
                "median_pct_mt": round(float(obs_df["pct_counts_mt"].median()), 2),
                "median_pct_ribo": round(float(obs_df["pct_counts_ribo"].median()), 2),
                "n_low_genes_lt_200": int(obs_df["flag_low_genes_200"].sum()),
                "n_low_counts_lt_500": int(obs_df["flag_low_counts_500"].sum()),
                "n_high_hb_gt_5pct": int(obs_df["flag_high_hb_5pct"].sum()),
                "n_high_mt_gt_20": int(obs_df["flag_high_mt_20"].sum()),
                "n_high_mt_lineage": int(obs_df["flag_high_mt_lineage"].sum()),
                "n_predicted_doublets": int(obs_df["predicted_doublet"].sum()),
                "pct_predicted_doublets": round(100.0 * float(obs_df["predicted_doublet"].mean()), 2),
                "n_pass_lineage_aware": int(obs_df["qc_pass_lineage_aware"].sum()),
                "pct_pass_lineage_aware": round(100.0 * float(obs_df["qc_pass_lineage_aware"].mean()), 2),
                "n_focus_total": int(obs_df["is_focus_celltype"].sum()),
                "n_focus_pass_strict": int(obs_df["qc_pass_focus_strict"].sum()),
                "pct_focus_pass_strict": round(
                    100.0 * float(obs_df["qc_pass_focus_strict"].sum()) / max(1, int(obs_df["is_focus_celltype"].sum())),
                    2,
                ),
            }
        ]
    )

    by_cat_df = summarize_group(obs_df, ["category"])
    by_lbl_df = summarize_group(obs_df, ["category", "label"])
    by_cond_cohort_df = summarize_group(obs_df, ["condition", "cohort"])

    # Donor-level summary + metadata + sex gene counts
    meta_cols = [
        "individual_id",
        "sanger_sample_id",
        "disease_status",
        "ti_ses_inflamed",
        "condition",
        "sex",
        "age_binned_10",
        "cohort",
        "atlas",
        "bead_version",
        "bead_lot",
        "chip_version",
        "chip_lot",
        "enzyme_lot_BLP",
        "gem_lot",
        "f2_f1_ratio",
    ]
    donor_meta = obs_df[meta_cols].drop_duplicates(subset=["individual_id"]).copy()
    donor_qc = summarize_group(obs_df, ["individual_id"]).drop(columns=["n_donors"])
    donor_focus_counts = (
        obs_df.groupby("individual_id", observed=True)["is_focus_celltype"]
        .sum()
        .rename("n_focus_cells_raw")
        .reset_index()
    )
    donor_sex_genes = compute_donor_sex_gene_table(adata)
    donor_df = (
        donor_meta.merge(donor_qc, on="individual_id", how="left")
        .merge(donor_focus_counts, on="individual_id", how="left")
        .merge(scrublet_donor_df, on="individual_id", how="left")
        .merge(donor_sex_genes, on="individual_id", how="left")
        .sort_values("individual_id")
        .reset_index(drop=True)
    )

    # Attrition table for both full 300k and 69k focus subset
    def _attrition_rows(scope: str, sub: pd.DataFrame, mt_col: str) -> list[dict[str, Any]]:
        m0 = np.ones(len(sub), dtype=bool)
        m1 = m0 & (~sub["flag_low_genes_200"].to_numpy())
        m2 = m1 & (~sub[mt_col].to_numpy())
        m3 = m2 & (~sub["flag_high_hb_5pct"].to_numpy())
        m4 = m3 & (~sub["predicted_doublet"].to_numpy())
        steps = [
            ("0_raw_input", m0),
            ("1_after_min_genes_200", m1),
            (f"2_after_{mt_col}", m2),
            ("3_after_hb_le_5pct", m3),
            ("4_after_per_donor_scrublet", m4),
        ]
        if scope == "full_300k_atlas":
            m5 = m4 & (~sub["flag_low_counts_500"].to_numpy())
            steps.append(("5_after_min_counts_500", m5))
        rows = []
        n_start = max(1, len(sub))
        for step_name, mask in steps:
            s = sub.loc[mask]
            rows.append(
                {
                    "scope": scope,
                    "step": step_name,
                    "n_cells": int(len(s)),
                    "pct_of_initial": round(100.0 * len(s) / n_start, 2),
                    "n_donors": int(s["individual_id"].nunique()),
                }
            )
        return rows

    attrition_df = pd.DataFrame(
        _attrition_rows("full_300k_atlas", obs_df, "flag_high_mt_lineage")
        + _attrition_rows("focus_69k_subset", obs_df[obs_df["is_focus_celltype"]], "flag_high_mt_20")
    )

    # Gene QC summary
    gene_df = pd.DataFrame(
        {
            "gene_symbol": adata.var_names.astype(str),
            "gene_ids": adata.var["gene_ids"].astype(str) if "gene_ids" in adata.var else "",
            "mt": adata.var["mt"].to_numpy(dtype=bool),
            "ribo": adata.var["ribo"].to_numpy(dtype=bool),
            "hb": adata.var["hb"].to_numpy(dtype=bool),
            "n_cells_by_counts": adata.var["n_cells_by_counts"].to_numpy(dtype=np.int64),
            "total_counts": adata.var["total_counts"].to_numpy(dtype=np.float64),
            "mean_counts": np.round(adata.var["mean_counts"].to_numpy(dtype=np.float64), 6),
        }
    )

    table_paths = {
        "qc_summary_overall": tables_dir / "qc_summary_overall.csv",
        "qc_summary_by_category": tables_dir / "qc_summary_by_category.csv",
        "qc_summary_by_label": tables_dir / "qc_summary_by_label.csv",
        "qc_summary_by_condition_cohort": tables_dir / "qc_summary_by_condition_cohort.csv",
        "qc_summary_by_donor": tables_dir / "qc_summary_by_donor.csv",
        "qc_attrition_table": tables_dir / "qc_attrition_table.csv",
        "gene_qc_summary": tables_dir / "gene_qc_summary.csv",
    }
    overall_df.to_csv(table_paths["qc_summary_overall"], index=False)
    by_cat_df.to_csv(table_paths["qc_summary_by_category"], index=False)
    by_lbl_df.to_csv(table_paths["qc_summary_by_label"], index=False)
    by_cond_cohort_df.to_csv(table_paths["qc_summary_by_condition_cohort"], index=False)
    donor_df.to_csv(table_paths["qc_summary_by_donor"], index=False)
    attrition_df.to_csv(table_paths["qc_attrition_table"], index=False)
    gene_df.to_csv(table_paths["gene_qc_summary"], index=False)

    print("[stage_01] Generating QC diagnostic figures...", flush=True)
    figure_paths = generate_figures(obs_df, donor_df, figures_dir)

    print("[stage_01] Writing H5AD artifacts...", flush=True)
    h5_annotated = artifacts_dir / "IBDverse_TI_atlas_300k_qc_annotated.h5ad"
    h5_focus_pre = artifacts_dir / "IBDverse_focus_69k_doublet_filtered_raw.h5ad"
    h5_focus_clean = artifacts_dir / "IBDverse_focus_69k_qc_clean.h5ad"

    adata.write_h5ad(h5_annotated, compression="gzip")

    focus_doublet_free_mask = (
        adata.obs["is_focus_celltype"].to_numpy()
        & (~adata.obs["predicted_doublet"].to_numpy())
        & (~adata.obs["flag_high_hb_5pct"].to_numpy())
    )
    adata_focus_pre = adata[focus_doublet_free_mask, :].copy()
    adata_focus_pre.write_h5ad(h5_focus_pre, compression="gzip")

    adata_focus_clean = adata[adata.obs["qc_pass_focus_strict"].to_numpy(), :].copy()
    sc.pp.filter_genes(adata_focus_clean, min_cells=3)
    adata_focus_clean.write_h5ad(h5_focus_clean, compression="gzip")

    outputs = [
        {"name": k, "path": p, "tracked_in_git": True} for k, p in table_paths.items()
    ] + [
        {"name": p.stem, "path": p, "tracked_in_git": True} for p in figure_paths
    ] + [
        {"name": "h5ad_300k_qc_annotated", "path": h5_annotated, "tracked_in_git": False},
        {"name": "h5ad_focus_doublet_filtered_raw", "path": h5_focus_pre, "tracked_in_git": False},
        {"name": "h5ad_focus_qc_clean", "path": h5_focus_clean, "tracked_in_git": False},
    ]

    manifest = write_stage_bundle(
        stage_id="stage_01_cell_qc_doublets",
        stage_dir=output_dir,
        script_path=__file__,
        command_argv=[sys.executable, Path(__file__).name, *sys.argv[1:]],
        parent_manifests=[parent_manifest],
        verified_inputs=verified_inputs,
        parameters={
            "random_state": args.random_state,
            "min_genes": 200,
            "min_counts_full_atlas": 500,
            "max_hb_pct": 5.0,
            "max_mt_pct_focus": 20.0,
            "max_mt_pct_epithelial": 50.0,
            "scrublet_expected_doublet_rate": 0.06,
            "scrublet_fallback_threshold": 0.25,
            "hb_regex": HB_PATTERN.pattern,
        },
        outputs=outputs,
        metrics_summary={
            "n_cells_total": int(adata.n_obs),
            "n_pass_lineage_aware": int(obs_df["qc_pass_lineage_aware"].sum()),
            "n_focus_total": int(obs_df["is_focus_celltype"].sum()),
            "n_focus_doublet_filtered_raw": int(adata_focus_pre.n_obs),
            "n_focus_pass_strict": int(adata_focus_clean.n_obs),
            "n_focus_genes_clean": int(adata_focus_clean.n_vars),
            "n_predicted_doublets": int(obs_df["predicted_doublet"].sum()),
        },
        started_at=started_at,
        clawbio_dir=args.clawbio_dir,
        repo_root=args.repo_root,
    )
    print(f"[stage_01] Complete | stage_run_id={manifest['stage_run_id_short']}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
