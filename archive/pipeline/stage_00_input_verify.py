#!/usr/bin/env python3
"""Stage 00: Input Verification & Schema Freeze.

Verifies the input H5AD SHA-256 against the documented reference digest, runs
ClawBio's deterministic raw-count guardrail (`detect_processed_input_reason`),
audits AnnData slots/obs/var/gene-sets, and emits a content-addressed stage
provenance bundle.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import pandas as pd

PIPELINE_DIR = Path(__file__).resolve().parent
if str(PIPELINE_DIR) not in sys.path:
    sys.path.insert(0, str(PIPELINE_DIR))

from provenance import verify_inputs, write_stage_bundle  # noqa: E402

DEFAULT_EXPECTED_SHA256 = "cf1fbbb1115745fc4e7515f873e0c7a93c0cd9fde1c2c52379ff5f265dba979a"
FOCUS_LABELS = [
    "Fibroblasts",
    "Macrophages CD163-lo",
    "Macrophages CD163-hi",
    "Macrophages ITGA4+",
    "Macrophages CCL3/4+ CXCL9/10+",
    "Monocytes S100A8/9+",
    "Monocytes SOD2+",
]
HB_PATTERN = re.compile(r"^HB[ABDEGMQZ][0-9]*$")


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Stage 00: Verify IBDverse H5AD integrity and schema")
    p.add_argument("--input", required=True, type=Path, help="Path to IBDverse_TI_atlas_300k_cells.h5ad")
    p.add_argument("--expected-sha256", default=DEFAULT_EXPECTED_SHA256, help="Expected SHA-256 of input H5AD")
    p.add_argument("--readme", type=Path, default=None, help="Optional path to data/README.md")
    p.add_argument("--clawbio-dir", required=True, type=Path, help="Path to pinned ClawBio clone")
    p.add_argument("--output-dir", required=True, type=Path, help="Output directory for stage_00")
    p.add_argument("--repo-root", type=Path, default=None, help="Optional workspace repo root")
    return p.parse_args()


def main() -> int:
    started_at = datetime.now(timezone.utc)
    args = parse_args()

    clawbio_dir = args.clawbio_dir.resolve()
    if str(clawbio_dir) not in sys.path:
        sys.path.insert(0, str(clawbio_dir))

    from clawbio.common.checksums import sha256_file as clawbio_sha256_file  # type: ignore
    from clawbio.common.scrna_io import detect_processed_input_reason  # type: ignore

    input_specs: list[dict[str, Any]] = [
        {"name": "raw_atlas_h5ad", "path": args.input, "expected_sha256": args.expected_sha256},
    ]
    if args.readme is not None and args.readme.exists():
        input_specs.append({"name": "data_readme", "path": args.readme, "expected_sha256": None})

    verified_inputs = verify_inputs(input_specs)
    # Cross-check ClawBio's native sha256_file matches buffered SHA-256 on readme or small file
    if args.readme is not None and args.readme.exists():
        assert clawbio_sha256_file(args.readme) == verified_inputs[1]["sha256"]

    adata = ad.read_h5ad(args.input)
    processed_reason = detect_processed_input_reason(
        adata,
        expected_input="raw-count .h5ad or 10x single-cell input",
    )
    if processed_reason is not None:
        raise ValueError(f"ClawBio raw-count guardrail failed: {processed_reason}")

    # Verify integer counts on X data array without densifying
    x_data = adata.X.data if hasattr(adata.X, "data") else np.asarray(adata.X).ravel()
    max_frac_diff = float(np.max(np.abs(x_data - np.rint(x_data)))) if x_data.size else 0.0
    x_min = float(np.min(x_data)) if x_data.size else 0.0
    x_max = float(np.max(x_data)) if x_data.size else 0.0
    if max_frac_diff > 0.0:
        raise ValueError(f"Non-integer counts detected in X: max_frac_diff={max_frac_diff}")

    var_names = pd.Index(adata.var_names.astype(str))
    mt_genes = var_names[var_names.str.startswith("MT-")].tolist()
    ribo_genes = var_names[var_names.str.match(r"^RP[SL]")].tolist()
    hb_genes = [g for g in var_names if HB_PATTERN.match(g)]
    hb_false_positives_avoided = [g for g in var_names if g.startswith("HB") and not HB_PATTERN.match(g)]

    obs_schema_rows = []
    for col in adata.obs.columns:
        ser = adata.obs[col]
        n_unique = int(ser.nunique(dropna=False))
        n_na_literal = int((ser.astype(str) == "NA").sum())
        n_null = int(ser.isna().sum())
        sample_vals = ", ".join(map(str, ser.astype(str).value_counts().head(5).index.tolist()))
        obs_schema_rows.append(
            {
                "column": col,
                "dtype": str(ser.dtype),
                "n_unique": n_unique,
                "n_null": n_null,
                "n_literal_NA": n_na_literal,
                "top_values": sample_vals,
            }
        )
    obs_schema_df = pd.DataFrame(obs_schema_rows)

    focus_counts = {
        lbl: int((adata.obs["label"].astype(str) == lbl).sum())
        for lbl in FOCUS_LABELS
    }

    audit_payload = {
        "input_file": str(Path(args.input).name),
        "input_sha256": verified_inputs[0]["sha256"],
        "input_bytes": verified_inputs[0]["bytes"],
        "clawbio_raw_count_guardrail": "PASS (raw integer UMI counts verified)",
        "shape": {"n_obs": int(adata.n_obs), "n_vars": int(adata.n_vars)},
        "x_stats": {
            "format": type(adata.X).__name__,
            "dtype": str(adata.X.dtype),
            "nnz": int(x_data.size),
            "nonzero_min": x_min,
            "nonzero_max": x_max,
            "max_fractional_diff": max_frac_diff,
        },
        "slots": {
            "layers": list(adata.layers.keys()),
            "obsm": list(adata.obsm.keys()),
            "obsp": list(adata.obsp.keys()),
            "varm": list(adata.varm.keys()),
            "varp": list(adata.varp.keys()),
            "uns_keys": list(adata.uns.keys()),
        },
        "cohort_summary": {
            "n_donors": int(adata.obs["individual_id"].nunique()),
            "n_samples": int(adata.obs["sanger_sample_id"].nunique()),
            "n_categories": int(adata.obs["category"].nunique()),
            "n_labels": int(adata.obs["label"].nunique()),
            "conditions": {str(k): int(v) for k, v in adata.obs["condition"].value_counts().items()},
            "cohorts": {str(k): int(v) for k, v in adata.obs["cohort"].value_counts().items()},
            "focus_cell_counts": focus_counts,
            "focus_total_cells": int(sum(focus_counts.values())),
        },
        "var_audit": {
            "var_columns": list(adata.var.columns),
            "gene_ids_non_null": int(adata.var["gene_ids"].notna().sum()) if "gene_ids" in adata.var else 0,
            "duplicate_suffix_1_genes": int(var_names.str.endswith("-1").sum()),
            "n_mt_genes": len(mt_genes),
            "mt_genes": mt_genes,
            "n_ribo_genes": len(ribo_genes),
            "n_hb_genes": len(hb_genes),
            "hb_genes": hb_genes,
            "hb_false_positives_avoided": hb_false_positives_avoided,
        },
        "raw_reads_status": (
            "Raw FASTQ/BAM reads are controlled-access (EGA EGAD00001015692) and not included in the pack; "
            "this file contains CellRanger 7.2.0 (GRCh38 / Ensembl 93) raw integer UMI counts with no prior filtering or QC columns."
        ),
    }

    output_dir = args.output_dir.resolve()
    tables_dir = output_dir / "tables"
    tables_dir.mkdir(parents=True, exist_ok=True)

    audit_path = tables_dir / "input_audit.json"
    schema_path = tables_dir / "obs_schema.csv"
    audit_path.write_text(json.dumps(audit_payload, indent=2) + "\n", encoding="utf-8")
    obs_schema_df.to_csv(schema_path, index=False)

    manifest = write_stage_bundle(
        stage_id="stage_00_input_verify",
        stage_dir=output_dir,
        script_path=__file__,
        command_argv=[sys.executable, Path(__file__).name, *sys.argv[1:]],
        parent_manifests=[],
        verified_inputs=verified_inputs,
        parameters={"expected_sha256": args.expected_sha256},
        outputs=[
            {"name": "input_audit", "path": audit_path, "tracked_in_git": True},
            {"name": "obs_schema", "path": schema_path, "tracked_in_git": True},
        ],
        metrics_summary={
            "n_obs": int(adata.n_obs),
            "n_vars": int(adata.n_vars),
            "n_donors": int(adata.obs["individual_id"].nunique()),
            "focus_total_cells": int(sum(focus_counts.values())),
        },
        started_at=started_at,
        clawbio_dir=clawbio_dir,
        repo_root=args.repo_root,
    )
    print(f"[stage_00] Verified input SHA-256={verified_inputs[0]['sha256'][:16]}... | stage_run_id={manifest['stage_run_id_short']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
