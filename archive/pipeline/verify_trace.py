#!/usr/bin/env python3
"""Standalone Cryptographic Trace & Checksum Verifier.

Checks every stage manifest in `results/`, validates the parent->child
`stage_run_id` DAG links, verifies SHA-256 digests of all tracked outputs (and
optionally large `.h5ad` / `*_full.csv` artifacts on CX3), and exits non-zero
on any tampering, missing file, or broken hash link.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

PIPELINE_DIR = Path(__file__).resolve().parent
if str(PIPELINE_DIR) not in sys.path:
    sys.path.insert(0, str(PIPELINE_DIR))

from provenance import sha256_file  # noqa: E402

EXPECTED_STAGES = [
    "stage_00_input_verify",
    "stage_01_cell_qc_doublets",
    "stage_02_donor_qc_triage",
    "stage_03_clawbio_scrna_focus",
]
EXPECTED_PARENTS = {
    "stage_00_input_verify": [],
    "stage_01_cell_qc_doublets": ["stage_00_input_verify"],
    "stage_02_donor_qc_triage": ["stage_01_cell_qc_doublets"],
    "stage_03_clawbio_scrna_focus": ["stage_01_cell_qc_doublets"],
}


def verify_pipeline(
    results_dir: Path,
    *,
    artifacts_dir: Path | None = None,
    skip_large: bool = False,
) -> tuple[bool, list[str], dict[str, Any]]:
    results_dir = results_dir.resolve()
    errors: list[str] = []
    manifests: dict[str, dict[str, Any]] = {}

    for stage in EXPECTED_STAGES:
        mpath = results_dir / stage / "reproducibility" / "stage_manifest.json"
        if not mpath.exists():
            errors.append(f"Missing manifest: {mpath}")
            continue
        manifests[stage] = json.loads(mpath.read_text(encoding="utf-8"))

        # Verify stage_manifest.json hash inside checksums.sha256
        cpath = results_dir / stage / "reproducibility" / "checksums.sha256"
        if not cpath.exists():
            errors.append(f"Missing checksums.sha256: {cpath}")
            continue
        stage_dir = results_dir / stage
        for line in cpath.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            digest, rel = line.split("  ", 1)
            fpath = stage_dir / rel
            if not fpath.exists():
                errors.append(f"[{stage}] Missing tracked file: {fpath}")
                continue
            actual = sha256_file(fpath)
            if actual != digest:
                errors.append(f"[{stage}] Checksum mismatch on {rel}: expected {digest}, got {actual}")

    # Verify DAG parent hash links
    for stage, m in manifests.items():
        expected_parents = EXPECTED_PARENTS[stage]
        if m.get("parent_stage_ids") != expected_parents:
            errors.append(
                f"[{stage}] Parent stage IDs mismatch: expected {expected_parents}, got {m.get('parent_stage_ids')}"
            )
        for p_id in expected_parents:
            if p_id not in manifests:
                continue
            recorded_p_hash = m.get("parent_stage_hashes", {}).get(p_id)
            actual_p_hash = manifests[p_id].get("stage_run_id")
            if recorded_p_hash != actual_p_hash:
                errors.append(
                    f"[{stage}] Broken parent hash link to {p_id}: {recorded_p_hash} != {actual_p_hash}"
                )

    # Verify large artifacts if requested
    if not skip_large:
        for stage, m in manifests.items():
            for out in m.get("outputs", []):
                if out.get("tracked_in_git", True):
                    continue
                basename = Path(out["path"]).name
                candidate = (artifacts_dir / basename) if (artifacts_dir and basename.endswith(".h5ad")) else Path(out["path"])
                if not candidate.exists():
                    # Try stage_dir/relpath
                    alt = results_dir / stage / out["relpath"]
                    if alt.exists():
                        candidate = alt
                if not candidate.exists():
                    errors.append(f"[{stage}] Missing large artifact: {candidate}")
                    continue
                actual = sha256_file(candidate)
                if actual != out["sha256"]:
                    errors.append(
                        f"[{stage}] Large artifact checksum mismatch ({basename}): expected {out['sha256']}, got {actual}"
                    )

    return len(errors) == 0, errors, manifests


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Verify cryptographic pipeline trace & checksums")
    p.add_argument("--results-dir", required=True, type=Path, help="Path to results/")
    p.add_argument("--artifacts-dir", type=Path, default=None, help="Path to large .h5ad artifacts/")
    p.add_argument("--skip-large", action="store_true", help="Skip large untracked CX3 files (for local git verification)")
    return p.parse_args()


def main() -> int:
    args = parse_args()
    ok, errors, manifests = verify_pipeline(
        args.results_dir,
        artifacts_dir=args.artifacts_dir,
        skip_large=args.skip_large,
    )
    print(f"Verified stages: {len(manifests)}/{len(EXPECTED_STAGES)}")
    for stage in EXPECTED_STAGES:
        if stage in manifests:
            m = manifests[stage]
            print(f"  - {stage}: run_id={m['stage_run_id_short']} ({len(m['outputs'])} outputs)")
    if not ok:
        print("VERIFICATION FAILED:", file=sys.stderr)
        for err in errors:
            print(f"  * {err}", file=sys.stderr)
        return 1
    print("VERIFICATION PASSED: All stage checksums and DAG parent links valid.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
