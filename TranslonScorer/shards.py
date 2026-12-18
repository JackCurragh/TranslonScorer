"""Chromosome-sharded event views and score-store assembly.

The workflow layer may schedule independent chromosome jobs, but it must not
know the event-store or score-store schema.  This module owns the small amount
of filesystem orchestration needed for that boundary: event-store views are
symlink-only, score shards are assembled into a fresh canonical store, and the
existing store validator remains the final integrity gate.
"""

from __future__ import annotations

import hashlib
import json
import shutil
from pathlib import Path
from typing import Any, Iterable

import polars as pl

from .io.store import persist_provenance, validate_store

EVENT_SUBDIRS = (
    "events",
    "feature_event",
    "event_overlap",
    "candidate_relationships",
    "feature_contention",
)
REQUIRED_EVENT_SUBDIRS = ("events", "feature_event")


def _partition_name(value: str) -> str:
    name = str(value)
    if not name or name in {".", ".."} or "/" in name or "\\" in name:
        raise ValueError(f"invalid event partition name: {value!r}")
    return name


def event_partition_inventory(events_dir: str | Path) -> list[dict[str, Any]]:
    """Return the event-store partition inventory without loading event rows."""
    root = Path(events_dir).resolve()
    events_root = root / "events"
    if not events_root.is_dir():
        raise FileNotFoundError(f"event store is missing events/: {root}")
    paths = sorted(events_root.glob("*.parquet"))
    if not paths:
        raise ValueError(f"event store contains no events/*.parquet files: {root}")

    inventory: list[dict[str, Any]] = []
    for event_path in paths:
        partition = _partition_name(event_path.stem)
        files: dict[str, str] = {"events": str(event_path)}
        missing = []
        for subdir in REQUIRED_EVENT_SUBDIRS[1:]:
            sibling = root / subdir / event_path.name
            if sibling.is_file():
                files[subdir] = str(sibling)
            else:
                missing.append(f"{subdir}/{event_path.name}")
        if missing:
            raise FileNotFoundError(
                f"event partition {partition!r} is missing required files: {', '.join(missing)}"
            )
        for subdir in EVENT_SUBDIRS[2:]:
            sibling = root / subdir / event_path.name
            if sibling.is_file():
                files[subdir] = str(sibling)
        rows = int(pl.scan_parquet(event_path).select(pl.len()).collect().item())
        inventory.append({"partition": partition, "rows": rows, "files": files})
    return inventory


def write_event_shard_view(
    events_dir: str | Path,
    partition: str,
    out_dir: str | Path,
) -> dict[str, Any]:
    """Create a lightweight one-partition event-store view.

    The view contains absolute symlinks to the source Parquet files.  Inputs
    are never copied or modified, and the view is safe to stage into a single
    scoring task.  Relationship tables are included when the source store has
    them, preserving the complete within-partition candidate context.
    """
    partition = _partition_name(partition)
    source = Path(events_dir).resolve()
    destination = Path(out_dir).resolve()
    if destination.exists() and any(destination.iterdir()):
        raise FileExistsError(f"refusing to populate non-empty shard view: {destination}")
    destination.mkdir(parents=True, exist_ok=True)
    record = next(
        (item for item in event_partition_inventory(source) if item["partition"] == partition),
        None,
    )
    if record is None:
        raise KeyError(f"event partition not found: {partition}")

    linked: dict[str, str] = {}
    for subdir, source_path in record["files"].items():
        target_dir = destination / subdir
        target_dir.mkdir(parents=True, exist_ok=True)
        target = target_dir / Path(source_path).name
        target.symlink_to(Path(source_path))
        linked[subdir] = str(target)

    payload = {
        "schema_version": 1,
        "source_events_dir": str(source),
        "partition": partition,
        "rows": record["rows"],
        "files": linked,
    }
    (destination / "shard.json").write_text(
        json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return payload


_HASH_CHUNK_BYTES = 1024 * 1024


def _files_equal(left: Path, right: Path) -> bool:
    if left.stat().st_size != right.stat().st_size:
        return False
    with left.open("rb") as lf, right.open("rb") as rf:
        while True:
            a = lf.read(_HASH_CHUNK_BYTES)
            b = rf.read(_HASH_CHUNK_BYTES)
            if a != b:
                return False
            if not a:
                return True


def _update_digest_from_file(digest: "hashlib._Hash", path: Path) -> None:
    with path.open("rb") as handle:
        while True:
            chunk = handle.read(_HASH_CHUNK_BYTES)
            if not chunk:
                break
            digest.update(chunk)


def _copy_unique(source: Path, target: Path) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    if target.exists():
        if _files_equal(source, target):
            return
        raise ValueError(f"score-store artifact collision during assembly: {target}")
    shutil.copy2(source, target)


def _source_artifacts(store_dir: Path, data_version: str) -> list[Path]:
    root = store_dir / f"data_version={data_version}"
    if not root.is_dir():
        raise FileNotFoundError(f"score store is missing data_version={data_version}: {store_dir}")
    paths = sorted(root.glob("tier=*/*.parquet"))
    paths += sorted(root.glob("measurements/family=*/*.parquet"))
    paths += sorted(root.glob("profile_groups/*.parquet"))
    paths += sorted(root.glob("provenance/run-*.json"))
    if not paths:
        raise ValueError(f"score store contains no score artifacts: {store_dir}")
    return paths


def assemble_score_stores(
    shard_stores: Iterable[str | Path],
    out_dir: str | Path,
    *,
    data_version: str,
    events_dir: str | Path | None = None,
) -> dict[str, Any]:
    """Assemble isolated chromosome score stores into a fresh canonical store."""
    sources = [Path(path).resolve() for path in shard_stores]
    if not sources:
        raise ValueError("at least one shard score store is required")
    destination = Path(out_dir).resolve()
    if destination.exists() and any(destination.iterdir()):
        raise FileExistsError(f"refusing to assemble into non-empty directory: {destination}")
    destination.mkdir(parents=True, exist_ok=True)

    copied: list[str] = []
    source_records = []
    for source in sources:
        artifacts = _source_artifacts(source, data_version)
        source_records.append({"store_dir": str(source), "artifacts": [str(p) for p in artifacts]})
        version_root = source / f"data_version={data_version}"
        for path in artifacts:
            relative = path.relative_to(version_root)
            target = destination / f"data_version={data_version}" / relative
            _copy_unique(path, target)
            copied.append(str(target))

    digest = hashlib.sha256()
    for copied_path in sorted(copied):
        _update_digest_from_file(digest, Path(copied_path))
    assembly = {
        "schema_version": 1,
        "data_version": data_version,
        "shard_stores": source_records,
        "artifact_count": len(copied),
        "artifact_sha256": digest.hexdigest(),
    }
    persist_provenance(
        str(destination),
        data_version=data_version,
        name="assembly",
        payload=assembly,
    )

    validation = validate_store(
        str(destination),
        data_version=data_version,
        events_dir=str(Path(events_dir).resolve()) if events_dir is not None else None,
    )
    if not validation["ok"]:
        raise ValueError(
            "assembled score store failed validation: " + "; ".join(validation.get("errors", []))
        )
    return {"assembly": assembly, "validation": validation, "out_dir": str(destination)}
