#!/usr/bin/env python3
"""Stage 04: Master Provenance DAG, Checksum Ledger & End-to-End Verification."""

from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

PIPELINE_DIR = Path(__file__).resolve().parent
if str(PIPELINE_DIR) not in sys.path:
    sys.path.insert(0, str(PIPELINE_DIR))

from provenance import sha256_file  # noqa: E402
from verify_trace import EXPECTED_STAGES, verify_pipeline  # noqa: E402


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Stage 04: Build master pipeline_trace and checksum ledgers")
    p.add_argument("--results-dir", required=True, type=Path, help="Path to results/")
    p.add_argument("--artifacts-dir", type=Path, default=None, help="Path to large .h5ad artifacts/")
    p.add_argument("--repo-root", type=Path, default=None, help="Repo root (defaults to results_dir.parent)")
    p.add_argument("--skip-large", action="store_true", help="Skip large artifact verification")
    return p.parse_args()


def main() -> int:
    args = parse_args()
    results_dir = args.results_dir.resolve()
    repo_root = args.repo_root.resolve() if args.repo_root else results_dir.parent

    ok, errors, manifests = verify_pipeline(
        results_dir,
        artifacts_dir=args.artifacts_dir,
        skip_large=args.skip_large,
    )
    if not ok:
        for err in errors:
            print(f"ERROR: {err}", file=sys.stderr)
        return 1

    # Master tracked checksums relative to repo_root (for `shasum -a 256 -c results/checksums.sha256`)
    tracked_lines: list[str] = []
    large_lines: list[str] = []
    stage_summaries: list[dict[str, Any]] = []

    for stage in EXPECTED_STAGES:
        m = manifests[stage]
        stage_dir = results_dir / stage
        cpath = stage_dir / "reproducibility" / "checksums.sha256"
        for line in cpath.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            digest, rel = line.split("  ", 1)
            fpath = (stage_dir / rel).resolve()
            rel_to_root = fpath.relative_to(repo_root).as_posix()
            tracked_lines.append(f"{digest}  {rel_to_root}")
        # Also include stage's checksums.sha256 itself
        rel_cpath = cpath.resolve().relative_to(repo_root).as_posix()
        tracked_lines.append(f"{sha256_file(cpath)}  {rel_cpath}")

        for out in m.get("outputs", []):
            if not out.get("tracked_in_git", True):
                large_lines.append(f"{out['sha256']}  {Path(out['path']).name}  # stage={stage} bytes={out['bytes']}")

        stage_summaries.append(
            {
                "stage_id": m["stage_id"],
                "stage_run_id": m["stage_run_id"],
                "stage_run_id_short": m["stage_run_id_short"],
                "parent_stage_ids": m["parent_stage_ids"],
                "parent_stage_hashes": m["parent_stage_hashes"],
                "script_sha256": m["code"]["script_sha256"],
                "duration_seconds": m["duration_seconds"],
                "n_inputs": len(m["inputs"]),
                "n_outputs": len(m["outputs"]),
                "metrics_summary": m["metrics_summary"],
            }
        )

    trace_payload = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "verification_status": "PASS",
        "dag_edges": [
            {"from": "stage_00_input_verify", "to": "stage_01_cell_qc_doublets"},
            {"from": "stage_01_cell_qc_doublets", "to": "stage_02_donor_qc_triage"},
            {"from": "stage_01_cell_qc_doublets", "to": "stage_03_clawbio_scrna_focus"},
        ],
        "stages": stage_summaries,
    }

    trace_json_path = results_dir / "pipeline_trace.json"
    trace_json_path.write_text(json.dumps(trace_payload, indent=2) + "\n", encoding="utf-8")

    # Markdown provenance ledger
    md_lines = [
        "# Pipeline Provenance & Checksum Trace",
        "",
        f"- **Generated (UTC):** {trace_payload['generated_at_utc']}",
        f"- **Verification status:** `{trace_payload['verification_status']}`",
        "",
        "## Stage DAG",
        "",
        "| Stage | Run ID (short) | Parent Run IDs | Script SHA-256 (16) | Duration (s) | Outputs |",
        "|---|---|---|---|---:|---:|",
    ]
    for s in stage_summaries:
        parents = ", ".join(f"`{k}:{v[:16]}`" for k, v in s["parent_stage_hashes"].items()) or "—"
        md_lines.append(
            f"| `{s['stage_id']}` | `{s['stage_run_id_short']}` | {parents} | `{s['script_sha256'][:16]}` | {s['duration_seconds']:.1f} | {s['n_outputs']} |"
        )

    md_lines.extend(
        [
            "",
            "## Large Artifacts Stored on CX3 RDS (Excluded from Git)",
            "",
            "| File | Stage | Size (bytes) | SHA-256 |",
            "|---|---|---:|---|",
        ]
    )
    for stage in EXPECTED_STAGES:
        for out in manifests[stage].get("outputs", []):
            if not out.get("tracked_in_git", True):
                md_lines.append(
                    f"| `{Path(out['path']).name}` | `{stage}` | {out['bytes']:,} | `{out['sha256']}` |"
                )

    md_lines.extend(
        [
            "",
            "## Verification Commands",
            "",
            "```bash",
            "shasum -a 256 -c results/checksums.sha256",
            "python3 pipeline/verify_trace.py --results-dir results --skip-large",
            "```",
            "",
        ]
    )
    trace_md_path = results_dir / "pipeline_trace.md"
    trace_md_path.write_text("\n".join(md_lines), encoding="utf-8")

    # Add trace_json and trace_md into master checksums
    tracked_lines.append(f"{sha256_file(trace_json_path)}  {trace_json_path.relative_to(repo_root).as_posix()}")
    tracked_lines.append(f"{sha256_file(trace_md_path)}  {trace_md_path.relative_to(repo_root).as_posix()}")
    tracked_lines_sorted = sorted(tracked_lines, key=lambda line: line.split("  ", 1)[1])

    (results_dir / "checksums.sha256").write_text("\n".join(tracked_lines_sorted) + "\n", encoding="utf-8")
    (results_dir / "cx3_large_artifacts.sha256").write_text("\n".join(large_lines) + "\n", encoding="utf-8")

    print(f"[stage_04] Wrote {trace_json_path}, {trace_md_path}, and master checksums.sha256 ({len(tracked_lines_sorted)} files)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
