#!/usr/bin/env python3
"""Stage 02: Donor Sex Concordance, Batch Confounding & ClawBio sample-qc-triage.

Audits all 343 donors for:
1. Transcriptional sex concordance (XIST vs chrY gene panel) vs metadata sex.
2. Technical reagent lot / cohort / sex confounding against clinical condition.
3. Verbatim execution of ClawBio's deterministic `sample-qc-triage` skill.
"""

from __future__ import annotations

import argparse
import math
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.stats import chi2_contingency, kruskal

PIPELINE_DIR = Path(__file__).resolve().parent
if str(PIPELINE_DIR) not in sys.path:
    sys.path.insert(0, str(PIPELINE_DIR))

from provenance import (  # noqa: E402
    find_output_sha256,
    load_stage_manifest,
    verify_inputs,
    write_stage_bundle,
)


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Stage 02: Donor sex concordance, batch audit & ClawBio sample-qc-triage")
    p.add_argument("--donor-table", required=True, type=Path, help="Stage 01 qc_summary_by_donor.csv")
    p.add_argument("--parent-manifest", required=True, type=Path, help="Stage 01 stage_manifest.json")
    p.add_argument("--clawbio-dir", required=True, type=Path, help="Path to pinned ClawBio clone")
    p.add_argument("--output-dir", required=True, type=Path, help="Output directory for stage_02")
    p.add_argument("--repo-root", type=Path, default=None, help="Optional workspace repo root")
    return p.parse_args()


def infer_observed_sex(xist_cpm: float, chry_cpm: float) -> str:
    """Deterministic transcriptional sex classification from pseudobulk CPM."""
    if xist_cpm > 10.0 and chry_cpm < 10.0:
        return "female"
    if chry_cpm > 10.0 and xist_cpm < 10.0:
        return "male"
    return "ambiguous"


def cramers_v(table: pd.DataFrame) -> tuple[float, float, int]:
    """Compute chi-square p-value and bias-free Cramér's V on contingency table."""
    chi2, pval, dof, _ = chi2_contingency(table)
    n = float(table.to_numpy().sum())
    r, k = table.shape
    denom = n * max(1, min(r - 1, k - 1))
    v = math.sqrt(chi2 / denom) if denom > 0 else 0.0
    return float(pval), float(v), int(dof)


def main() -> int:
    started_at = datetime.now(timezone.utc)
    args = parse_args()

    parent_manifest = load_stage_manifest(args.parent_manifest)
    expected_donor_sha = find_output_sha256(parent_manifest, Path(args.donor_table).name)
    clawbio_script = args.clawbio_dir.resolve() / "skills" / "sample-qc-triage" / "sample_qc_triage.py"

    verified_inputs = verify_inputs(
        [
            {"name": "qc_summary_by_donor", "path": args.donor_table, "expected_sha256": expected_donor_sha},
            {"name": "clawbio_sample_qc_triage_script", "path": clawbio_script, "expected_sha256": None},
        ]
    )

    donor_df = pd.read_csv(args.donor_table)
    donor_df["expected_sex"] = donor_df["sex"].astype(str).str.strip().str.lower()
    donor_df["observed_sex"] = [
        infer_observed_sex(float(r.XIST_cpm), float(r.chrY_cpm))
        for r in donor_df.itertuples(index=False)
    ]
    donor_df["sex_log2_ratio"] = np.round(
        np.log2((donor_df["XIST_cpm"].astype(float) + 1.0) / (donor_df["chrY_cpm"].astype(float) + 1.0)),
        4,
    )
    donor_df["sex_concordant"] = donor_df["expected_sex"] == donor_df["observed_sex"]

    output_dir = args.output_dir.resolve()
    tables_dir = output_dir / "tables"
    figures_dir = output_dir / "figures"
    triage_dir = output_dir / "clawbio_sample_qc_triage"
    tables_dir.mkdir(parents=True, exist_ok=True)
    figures_dir.mkdir(parents=True, exist_ok=True)

    sex_cols = [
        "individual_id",
        "sanger_sample_id",
        "condition",
        "cohort",
        "expected_sex",
        "observed_sex",
        "sex_concordant",
        "n_cells",
        "total_umi_counts",
        "XIST_umi",
        "XIST_cpm",
        "chrY_umi",
        "chrY_cpm",
        "sex_log2_ratio",
    ]
    sex_path = tables_dir / "donor_sex_concordance.csv"
    donor_df[sex_cols].to_csv(sex_path, index=False)

    # Batch & covariate confounding vs condition
    confound_rows: list[dict[str, Any]] = []
    categorical_covs = [
        "cohort",
        "atlas",
        "sex",
        "age_binned_10",
        "bead_version",
        "bead_lot",
        "chip_version",
        "chip_lot",
        "enzyme_lot_BLP",
        "gem_lot",
    ]
    for cov in categorical_covs:
        ser = donor_df[cov].fillna("NA").astype(str)
        ct = pd.crosstab(ser, donor_df["condition"])
        if ct.shape[0] >= 2 and ct.shape[1] >= 2:
            pval, v, dof = cramers_v(ct)
        else:
            pval, v, dof = 1.0, 0.0, 0
        confound_rows.append(
            {
                "covariate": cov,
                "test_type": "chi2_vs_condition",
                "n_levels": int(ct.shape[0]),
                "dof": dof,
                "statistic_cramers_v": round(v, 4),
                "p_value": float(f"{pval:.6g}"),
                "significant_p05": bool(pval < 0.05),
            }
        )

    for metric in ("median_pct_mt", "median_genes", "median_umi", "doublet_rate_pct", "median_complexity"):
        groups = [
            donor_df.loc[donor_df["condition"] == c, metric].dropna().to_numpy()
            for c in ("Healthy", "CD_uninflamed", "CD_inflamed")
        ]
        stat, pval = kruskal(*groups)
        confound_rows.append(
            {
                "covariate": metric,
                "test_type": "kruskal_vs_condition",
                "n_levels": 3,
                "dof": 2,
                "statistic_cramers_v": round(float(stat), 4),
                "p_value": float(f"{pval:.6g}"),
                "significant_p05": bool(pval < 0.05),
            }
        )

    confound_df = pd.DataFrame(confound_rows)
    confound_path = tables_dir / "batch_confounding_audit.csv"
    confound_df.to_csv(confound_path, index=False)

    # Sex concordance plot
    sns.set_theme(style="whitegrid", context="paper")
    fig, ax = plt.subplots(figsize=(7, 5.5))
    palette = {"female": "#d95f02", "male": "#1b9e77"}
    sns.scatterplot(
        data=donor_df,
        x=np.log10(donor_df["chrY_cpm"].astype(float) + 1.0),
        y=np.log10(donor_df["XIST_cpm"].astype(float) + 1.0),
        hue="expected_sex",
        style="sex_concordant",
        palette=palette,
        s=38,
        alpha=0.85,
        ax=ax,
    )
    ax.axhline(np.log10(11.0), color="gray", linestyle="--", linewidth=0.9)
    ax.axvline(np.log10(11.0), color="gray", linestyle="--", linewidth=0.9)
    ax.set_xlabel("log10(chrY panel CPM + 1)")
    ax.set_ylabel("log10(XIST CPM + 1)")
    ax.set_title("Donor Transcriptional Sex vs Annotated Sex (n=343)")
    plt.tight_layout()
    sex_fig_path = figures_dir / "donor_sex_check.png"
    fig.savefig(sex_fig_path, dpi=180, bbox_inches="tight")
    plt.close(fig)

    # Prepare ClawBio sample-qc-triage input CSV
    batch_series = donor_df["gem_lot"].fillna("NA").astype(str)
    atlas_series = donor_df["atlas"].fillna("unknown").astype(str)
    batch_clean = np.where(batch_series == "NA", "atlas_" + atlas_series, batch_series)

    triage_input_df = pd.DataFrame(
        {
            "sample_id": donor_df["individual_id"].astype(str),
            "batch": batch_clean,
            "total_reads": donor_df["total_umi_counts"].astype(int),
            "mapped_pct": 100.0,
            "duplicate_pct": 0.0,
            "mitochondrial_pct": donor_df["median_pct_mt"].astype(float),
            "contamination_pct": donor_df["doublet_rate_pct"].astype(float),
            "complexity_score": donor_df["median_complexity"].astype(float),
            "expected_sex": donor_df["expected_sex"],
            "observed_sex": donor_df["observed_sex"],
        }
    )
    triage_input_path = tables_dir / "sample_qc_triage_input.csv"
    triage_input_df.to_csv(triage_input_path, index=False)

    print("[stage_02] Running ClawBio sample-qc-triage verbatim...", flush=True)
    subprocess.run(
        [
            sys.executable,
            str(clawbio_script),
            "--input",
            str(triage_input_path),
            "--output",
            str(triage_dir),
        ],
        check=True,
    )

    clawbio_outputs = [
        {"name": "clawbio_triage_report", "path": triage_dir / "report.md", "tracked_in_git": True},
        {"name": "clawbio_triage_result_json", "path": triage_dir / "result.json", "tracked_in_git": True},
        {"name": "clawbio_triage_sample_flags", "path": triage_dir / "tables" / "sample_flags.csv", "tracked_in_git": True},
        {"name": "clawbio_triage_commands", "path": triage_dir / "reproducibility" / "commands.sh", "tracked_in_git": True},
        {"name": "clawbio_triage_env", "path": triage_dir / "reproducibility" / "environment.yml", "tracked_in_git": True},
        {"name": "clawbio_triage_checksums", "path": triage_dir / "reproducibility" / "checksums.sha256", "tracked_in_git": True},
    ]

    n_concordant = int(donor_df["sex_concordant"].sum())
    n_mismatch = int((donor_df["observed_sex"] != donor_df["expected_sex"]).sum())
    n_ambig = int((donor_df["observed_sex"] == "ambiguous").sum())

    manifest = write_stage_bundle(
        stage_id="stage_02_donor_qc_triage",
        stage_dir=output_dir,
        script_path=__file__,
        command_argv=[sys.executable, Path(__file__).name, *sys.argv[1:]],
        parent_manifests=[parent_manifest],
        verified_inputs=verified_inputs,
        parameters={
            "sex_cpm_threshold": 10.0,
            "chry_panel": ["RPS4Y1", "DDX3Y", "UTY", "EIF1AY", "KDM5D"],
            "clawbio_skill": "sample-qc-triage",
            "mapped_pct_note": "100.0 placeholder (count matrix input; BAMs controlled on EGA EGAD00001015692)",
            "duplicate_pct_note": "0.0 placeholder (UMI-deduplicated count matrix input)",
        },
        outputs=[
            {"name": "donor_sex_concordance", "path": sex_path, "tracked_in_git": True},
            {"name": "batch_confounding_audit", "path": confound_path, "tracked_in_git": True},
            {"name": "donor_sex_check_fig", "path": sex_fig_path, "tracked_in_git": True},
            {"name": "sample_qc_triage_input", "path": triage_input_path, "tracked_in_git": True},
            *clawbio_outputs,
        ],
        metrics_summary={
            "n_donors": int(len(donor_df)),
            "sex_concordant": n_concordant,
            "sex_non_concordant": n_mismatch,
            "sex_ambiguous": n_ambig,
            "significant_confounders_p05": int(confound_df["significant_p05"].sum()),
        },
        started_at=started_at,
        clawbio_dir=args.clawbio_dir,
        repo_root=args.repo_root,
    )
    print(
        f"[stage_02] Complete | sex concordant={n_concordant}/{len(donor_df)} | stage_run_id={manifest['stage_run_id_short']}",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
