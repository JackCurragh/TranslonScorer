"""Reproducibility manifests for translon-annotation runs."""

from __future__ import annotations

import hashlib
import json
import subprocess
from dataclasses import asdict, dataclass, field
from pathlib import Path

from .policy import AnnotationPolicy


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _git_revision() -> str | None:
    try:
        return subprocess.check_output(
            ["git", "rev-parse", "HEAD"], stderr=subprocess.DEVNULL, text=True
        ).strip()
    except (OSError, subprocess.CalledProcessError):
        return None


@dataclass(frozen=True)
class AnnotationManifest:
    architecture_version: str
    policy_name: str
    policy_files: dict[str, str]
    input_paths: list[str]
    input_checksums: dict[str, str]
    code_revision: str | None
    command: list[str] = field(default_factory=list)
    stage_counts: dict[str, int] = field(default_factory=dict)
    output_paths: list[str] = field(default_factory=list)
    validation_status: str = "not_run"

    def write(self, path: str | Path) -> None:
        destination = Path(path)
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_text(
            json.dumps(asdict(self), indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )


def build_manifest(
    policy: AnnotationPolicy,
    input_paths: list[str | Path],
    *,
    command: list[str] | None = None,
    stage_counts: dict[str, int] | None = None,
    output_paths: list[str] | None = None,
) -> AnnotationManifest:
    """Build a manifest with checksums for policy and declared input files."""
    policy_files = {
        name: sha256_file(policy.root / name)
        for name in (
            "policy.yaml",
            "thresholds.yaml",
            "categories.yaml",
            "decision_tree.mmd",
            "rationale.md",
        )
    }
    paths = [Path(path).resolve() for path in input_paths]
    missing = [str(path) for path in paths if not path.is_file()]
    if missing:
        raise FileNotFoundError(f"Cannot checksum missing annotation inputs: {', '.join(missing)}")
    return AnnotationManifest(
        architecture_version=policy.architecture_version,
        policy_name=policy.name,
        policy_files=policy_files,
        input_paths=[str(path) for path in paths],
        input_checksums={str(path): sha256_file(path) for path in paths},
        code_revision=_git_revision(),
        command=command or [],
        stage_counts=stage_counts or {},
        output_paths=output_paths or [],
    )
