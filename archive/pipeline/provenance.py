"""Deterministic SHA-256 provenance and stage-chaining helpers.

Wraps ClawBio's checksum convention (full 64-char SHA-256 + 16-char short ID)
and produces content-addressed stage manifests, sha256sum-compatible checksum
files, and reproducible command scripts for every pipeline stage.
"""

from __future__ import annotations

import hashlib
import json
import os
import platform
import shlex
import socket
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any


def sha256_file(filepath: str | Path, chunk_size: int = 1024 * 1024) -> str:
    """Compute full 64-character SHA-256 hex digest using buffered reads."""
    h = hashlib.sha256()
    with open(filepath, "rb") as handle:
        while True:
            chunk = handle.read(chunk_size)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def sha256_bytes(data: bytes) -> str:
    """Compute SHA-256 hex digest of raw bytes."""
    return hashlib.sha256(data).hexdigest()


def canonical_json_bytes(obj: Any) -> bytes:
    """Serialize any JSON-compatible object deterministically."""
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("utf-8")


def compute_stage_run_id(
    stage_id: str,
    parent_stage_hashes: dict[str, str],
    input_hashes: list[dict[str, Any]],
    script_sha256: str,
    parameters: dict[str, Any],
) -> tuple[str, str]:
    """Compute content-addressed deterministic stage_run_id (full64, short16)."""
    payload = {
        "stage_id": stage_id,
        "parent_stage_hashes": dict(sorted(parent_stage_hashes.items())),
        "inputs": sorted(
            [{"name": item["name"], "sha256": item["sha256"], "bytes": item["bytes"]} for item in input_hashes],
            key=lambda x: x["name"],
        ),
        "script_sha256": script_sha256,
        "parameters": parameters,
    }
    digest = sha256_bytes(canonical_json_bytes(payload))
    return digest, digest[:16]


def load_stage_manifest(manifest_path: str | Path) -> dict[str, Any]:
    """Load and minimally validate an upstream stage_manifest.json."""
    path = Path(manifest_path)
    if not path.exists():
        raise FileNotFoundError(f"Upstream stage manifest not found: {path}")
    data = json.loads(path.read_text(encoding="utf-8"))
    for req in ("stage_id", "stage_run_id", "inputs", "outputs"):
        if req not in data:
            raise ValueError(f"Malformed stage manifest {path}: missing '{req}'")
    return data


def find_output_sha256(manifest: dict[str, Any], filename_or_name: str) -> str:
    """Look up recorded SHA-256 for an output in an upstream stage manifest."""
    for item in manifest.get("outputs", []):
        if item.get("name") == filename_or_name or Path(item.get("relpath", "")).name == filename_or_name:
            return str(item["sha256"])
    for item in manifest.get("inputs", []):
        if item.get("name") == filename_or_name or Path(item.get("path", "")).name == filename_or_name:
            return str(item["sha256"])
    raise KeyError(f"Artifact '{filename_or_name}' not found in manifest {manifest.get('stage_id')}")


def verify_inputs(input_specs: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Verify existence and optional expected SHA-256 for all stage inputs.

    Each spec is {'name': str, 'path': Path|str, 'expected_sha256': str|None}.
    Returns list of verified records {'name', 'path', 'sha256', 'bytes', 'verified'}.
    """
    verified: list[dict[str, Any]] = []
    for spec in input_specs:
        name = str(spec["name"])
        path = Path(spec["path"]).resolve()
        if not path.exists():
            raise FileNotFoundError(f"Missing required input '{name}': {path}")
        actual = sha256_file(path)
        expected = spec.get("expected_sha256")
        if expected:
            if actual != expected:
                raise ValueError(
                    f"Input checksum mismatch for '{name}' ({path}): "
                    f"expected {expected}, got {actual}"
                )
        verified.append(
            {
                "name": name,
                "path": str(path),
                "basename": path.name,
                "sha256": actual,
                "bytes": path.stat().st_size,
                "verified_against_expected": bool(expected),
            }
        )
    return verified


def _git_info(repo_dir: Path | None) -> dict[str, str]:
    """Return current git commit, branch, and dirty flag without failing outside git."""
    if repo_dir is None or not (repo_dir / ".git").exists():
        return {"commit": "", "branch": "", "dirty": ""}
    def _run(args: list[str]) -> str:
        try:
            res = subprocess.run(
                ["git", *args],
                cwd=repo_dir,
                capture_output=True,
                text=True,
                check=True,
            )
            return res.stdout.strip()
        except Exception:
            return ""
    return {
        "commit": _run(["rev-parse", "HEAD"]),
        "branch": _run(["rev-parse", "--abbrev-ref", "HEAD"]),
        "dirty": "true" if _run(["status", "--porcelain"]) else "false",
    }


def _package_versions(packages: list[str]) -> dict[str, str]:
    versions: dict[str, str] = {}
    import importlib.metadata as ilm
    for pkg in packages:
        try:
            versions[pkg] = ilm.version(pkg)
        except Exception:
            pass
    return versions


def write_stage_bundle(
    *,
    stage_id: str,
    stage_dir: str | Path,
    script_path: str | Path,
    command_argv: list[str],
    parent_manifests: list[dict[str, Any]],
    verified_inputs: list[dict[str, Any]],
    parameters: dict[str, Any],
    outputs: list[dict[str, Any]],
    metrics_summary: dict[str, Any],
    started_at: datetime,
    clawbio_dir: str | Path | None = None,
    repo_root: str | Path | None = None,
) -> dict[str, Any]:
    """Hash all stage outputs, compute stage_run_id, and write reproducibility bundle.

    Each entry in `outputs` is:
      {'name': str, 'path': Path|str, 'tracked_in_git': bool}
    Small tracked outputs must reside inside `stage_dir`; large untracked artifacts
    may reside in `artifacts/` and are recorded in `large_artifacts.sha256` and
    `stage_manifest.json`.
    """
    stage_path = Path(stage_dir).resolve()
    repro_dir = stage_path / "reproducibility"
    repro_dir.mkdir(parents=True, exist_ok=True)

    script_resolved = Path(script_path).resolve()
    script_sha = sha256_file(script_resolved)

    parent_stage_ids = [m["stage_id"] for m in parent_manifests]
    parent_stage_hashes = {m["stage_id"]: m["stage_run_id"] for m in parent_manifests}

    stage_run_id, stage_run_id_short = compute_stage_run_id(
        stage_id=stage_id,
        parent_stage_hashes=parent_stage_hashes,
        input_hashes=verified_inputs,
        script_sha256=script_sha,
        parameters=parameters,
    )

    commands_path = repro_dir / "commands.sh"
    cmd_str = " ".join(shlex.quote(arg) for arg in command_argv)
    commands_content = "\n".join(
        [
            "#!/usr/bin/env bash",
            f"# Stage: {stage_id} ({stage_run_id_short})",
            f"# Generated: {datetime.now(timezone.utc).isoformat()}",
            "set -euo pipefail",
            cmd_str,
            "",
        ]
    )
    commands_path.write_text(commands_content, encoding="utf-8")
    commands_path.chmod(0o755)

    output_records: list[dict[str, Any]] = []
    tracked_lines: list[str] = []
    large_lines: list[str] = []

    for spec in outputs:
        out_path = Path(spec["path"]).resolve()
        if not out_path.exists():
            raise FileNotFoundError(f"Expected output '{spec['name']}' missing: {out_path}")
        digest = sha256_file(out_path)
        size = out_path.stat().st_size
        tracked = bool(spec.get("tracked_in_git", True))
        try:
            relpath = out_path.relative_to(stage_path).as_posix()
        except ValueError:
            relpath = out_path.name
        rec = {
            "name": spec["name"],
            "path": str(out_path),
            "relpath": relpath,
            "sha256": digest,
            "bytes": size,
            "tracked_in_git": tracked,
        }
        output_records.append(rec)
        if tracked:
            tracked_lines.append(f"{digest}  {relpath}")
        else:
            large_lines.append(f"{digest}  {out_path.name}")

    # Include commands.sh in tracked checksums
    cmd_digest = sha256_file(commands_path)
    tracked_lines.append(f"{cmd_digest}  reproducibility/commands.sh")

    completed_at = datetime.now(timezone.utc)
    duration_sec = round((completed_at - started_at).total_seconds(), 3)

    repo_path = Path(repo_root).resolve() if repo_root else None
    claw_path = Path(clawbio_dir).resolve() if clawbio_dir else None

    manifest: dict[str, Any] = {
        "schema_version": "1.0.0",
        "stage_id": stage_id,
        "stage_run_id": stage_run_id,
        "stage_run_id_short": stage_run_id_short,
        "parent_stage_ids": parent_stage_ids,
        "parent_stage_hashes": parent_stage_hashes,
        "started_at_utc": started_at.isoformat(),
        "completed_at_utc": completed_at.isoformat(),
        "duration_seconds": duration_sec,
        "inputs": verified_inputs,
        "code": {
            "script_path": script_resolved.name,
            "script_sha256": script_sha,
            "workspace_git": _git_info(repo_path),
            "clawbio_git": _git_info(claw_path),
        },
        "parameters": parameters,
        "environment": {
            "hostname": socket.gethostname(),
            "pbs_jobid": os.environ.get("PBS_JOBID", ""),
            "python_version": platform.python_version(),
            "platform": platform.platform(),
            "packages": _package_versions(
                [
                    "anndata",
                    "scanpy",
                    "scipy",
                    "numpy",
                    "pandas",
                    "matplotlib",
                    "seaborn",
                    "leidenalg",
                    "igraph",
                    "python-igraph",
                    "scikit-image",
                    "h5py",
                    "statsmodels",
                    "pyyaml",
                ]
            ),
        },
        "outputs": output_records,
        "metrics_summary": metrics_summary,
    }

    manifest_path = repro_dir / "stage_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    # Add stage_manifest.json itself into checksums.sha256 (manifest is written last before checksums)
    manifest_digest = sha256_file(manifest_path)
    tracked_lines.append(f"{manifest_digest}  reproducibility/stage_manifest.json")

    tracked_lines_sorted = sorted(tracked_lines, key=lambda line: line.split("  ", 1)[1])
    (repro_dir / "checksums.sha256").write_text("\n".join(tracked_lines_sorted) + "\n", encoding="utf-8")

    if large_lines:
        large_lines_sorted = sorted(large_lines, key=lambda line: line.split("  ", 1)[1])
        (repro_dir / "large_artifacts.sha256").write_text(
            "\n".join(large_lines_sorted) + "\n", encoding="utf-8"
        )

    return manifest
