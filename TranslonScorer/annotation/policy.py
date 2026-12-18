"""Loading and validating versioned translon-annotation policies."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

try:
    import yaml  # type: ignore[import-untyped]
except ImportError:  # pragma: no cover - exercised only in minimal installs
    yaml = None


REQUIRED_FILES = (
    "policy.yaml",
    "thresholds.yaml",
    "categories.yaml",
    "decision_tree.mmd",
    "rationale.md",
)


def _read_yaml(path: Path) -> dict[str, Any]:
    if yaml is None:
        raise RuntimeError(
            "Loading annotation YAML requires PyYAML. Install the project development dependencies."
        )
    with path.open(encoding="utf-8") as handle:
        value = yaml.safe_load(handle)
    if not isinstance(value, dict):
        raise ValueError(f"Expected a mapping in {path}")
    return value


@dataclass(frozen=True)
class AnnotationPolicy:
    """An immutable policy bundle with its source directory."""

    root: Path
    identity: dict[str, Any]
    thresholds: dict[str, Any]
    categories: dict[str, Any]
    decision_tree: str
    rationale: str

    @property
    def architecture_version(self) -> str:
        value = self.identity.get("architecture_version")
        if not isinstance(value, str) or not value:
            raise ValueError("policy.yaml must define a non-empty architecture_version")
        return value

    @property
    def name(self) -> str:
        return str(self.identity.get("name", self.root.name))


def load_policy(root: str | Path) -> AnnotationPolicy:
    """Load one complete policy directory and reject incomplete bundles."""
    policy_root = Path(root).resolve()
    if not policy_root.is_dir():
        raise FileNotFoundError(f"Annotation policy directory does not exist: {policy_root}")
    missing = [name for name in REQUIRED_FILES if not (policy_root / name).is_file()]
    if missing:
        raise ValueError(
            f"Incomplete annotation policy {policy_root}; missing: {', '.join(missing)}"
        )
    return AnnotationPolicy(
        root=policy_root,
        identity=_read_yaml(policy_root / "policy.yaml"),
        thresholds=_read_yaml(policy_root / "thresholds.yaml"),
        categories=_read_yaml(policy_root / "categories.yaml"),
        decision_tree=(policy_root / "decision_tree.mmd").read_text(encoding="utf-8"),
        rationale=(policy_root / "rationale.md").read_text(encoding="utf-8"),
    )
