#!/usr/bin/env python3
"""Stage 03: Deterministic ClawBio `scrna-orchestrator` on Focus Cell Types.

Runs ClawBio's `skills/scrna-orchestrator/scrna_orchestrator.py` verbatim on the
per-donor doublet-filtered raw-count focus subset (Fibroblasts, Macrophages,
Monocytes), producing QC figures, Leiden clustering, Wilcoxon cluster markers,
and dataset + within-label contrastive markers across clinical `condition`.
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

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
    p = argparse.ArgumentParser(description="Stage 03: ClawBio scrna-orchestrator on focus cell types")
    p.add_argument("--input", required=True, type=Path, help="Stage 01 IBDverse_focus_69k_doublet_filtered_raw.h5ad")
    p.add_argument("--parent-manifest", required=True, type=Path, help="Stage 01 stage_manifest.json")
    p.add_argument("--clawbio-dir", required=True, type=Path, help="Path to pinned ClawBio clone")
    p.add_argument("--output-dir", required=True, type=Path, help="Output directory for stage_03")
    p.add_argument("--random-state", type=int, default=42, help="Deterministic random seed")
    p.add_argument("--repo-root", type=Path, default=None, help="Optional workspace repo root")
    return p.parse_args()


def main() -> int:
    started_at = datetime.now(timezone.utc)
    args = parse_args()

    parent_manifest = load_stage_manifest(args.parent_manifest)
    expected_sha = find_output_sha256(parent_manifest, Path(args.input).name)
    scrna_script = args.clawbio_dir.resolve() / "skills" / "scrna-orchestrator" / "scrna_orchestrator.py"

    verified_inputs = verify_inputs(
        [
            {"name": "focus_doublet_filtered_raw_h5ad", "path": args.input, "expected_sha256": expected_sha},
            {"name": "clawbio_scrna_orchestrator_script", "path": scrna_script, "expected_sha256": None},
        ]
    )

    output_dir = args.output_dir.resolve()
    claw_out = output_dir / "clawbio_scrna_orchestrator"
    output_dir.mkdir(parents=True, exist_ok=True)

    claw_params = {
        "min_genes": 200,
        "min_cells": 3,
        "max_mt_pct": 20.0,
        "n_top_hvg": 3000,
        "n_pcs": 50,
        "n_neighbors": 15,
        "leiden_resolution": 0.8,
        "doublet_method": "none",
        "random_state": args.random_state,
        "top_markers": 20,
        "contrast_groupby": "condition",
        "contrast_scope": "both",
        "contrast_clusterby": "label",
        "contrast_top_genes": 100,
    }

    cmd = [
        sys.executable,
        str(scrna_script),
        "--input",
        str(args.input),
        "--output",
        str(claw_out),
        "--min-genes",
        str(claw_params["min_genes"]),
        "--min-cells",
        str(claw_params["min_cells"]),
        "--max-mt-pct",
        str(claw_params["max_mt_pct"]),
        "--n-top-hvg",
        str(claw_params["n_top_hvg"]),
        "--n-pcs",
        str(claw_params["n_pcs"]),
        "--n-neighbors",
        str(claw_params["n_neighbors"]),
        "--leiden-resolution",
        str(claw_params["leiden_resolution"]),
        "--doublet-method",
        str(claw_params["doublet_method"]),
        "--random-state",
        str(claw_params["random_state"]),
        "--top-markers",
        str(claw_params["top_markers"]),
        "--contrast-groupby",
        str(claw_params["contrast_groupby"]),
        "--contrast-scope",
        str(claw_params["contrast_scope"]),
        "--contrast-clusterby",
        str(claw_params["contrast_clusterby"]),
        "--contrast-top-genes",
        str(claw_params["contrast_top_genes"]),
    ]
    print("[stage_03] Executing ClawBio scrna_orchestrator.py verbatim...", flush=True)
    subprocess.run(cmd, check=True)

    result_json = json.loads((claw_out / "result.json").read_text(encoding="utf-8"))

    outputs: list[dict[str, Any]] = []
    for fpath in sorted(claw_out.rglob("*")):
        if not fpath.is_file():
            continue
        rel = fpath.relative_to(claw_out).as_posix()
        is_full_csv = fpath.name.endswith("_full.csv")
        outputs.append(
            {
                "name": f"clawbio_{rel.replace('/', '_')}",
                "path": fpath,
                "tracked_in_git": not is_full_csv,
            }
        )

    manifest = write_stage_bundle(
        stage_id="stage_03_clawbio_scrna_focus",
        stage_dir=output_dir,
        script_path=__file__,
        command_argv=[sys.executable, Path(__file__).name, *sys.argv[1:]],
        parent_manifests=[parent_manifest],
        verified_inputs=verified_inputs,
        parameters=claw_params,
        outputs=outputs,
        metrics_summary=result_json.get("summary", {}),
        started_at=started_at,
        clawbio_dir=args.clawbio_dir,
        repo_root=args.repo_root,
    )
    print(f"[stage_03] Complete | stage_run_id={manifest['stage_run_id_short']}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
