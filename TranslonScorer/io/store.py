"""Parquet read/write for the fact_event_score store and related tables.

Append-only, partitioned by data_version / tier, one uniquely named shard
per write. Pure I/O: no computation.
"""

from __future__ import annotations

import json
import uuid
from pathlib import Path
from typing import List, Optional

import polars as pl


class ScoreStoreConflict(RuntimeError):
    """A write would score an event a second time under the same data version."""


def _existing_keys(partition: Path) -> Optional[pl.DataFrame]:
    files = sorted(partition.glob("*.parquet"))
    if not files:
        return None
    return pl.concat(
        [pl.read_parquet(f, columns=["event_id", "group"]) for f in files], how="vertical_relaxed"
    ).unique()


def persist_scores(
    scored: pl.DataFrame,
    store_dir: str,
    *,
    data_version: str,
    annotation_version: str = "",
    run_id: Optional[str] = None,
    shard: Optional[str] = None,
) -> str:
    """Append a scored table to the fact_event_score store.

    Append-only (docs/evidence_architecture.md §33): each write goes to its own
    uniquely named shard under ``data_version=<v>/tier=<t>/``, so writing a
    second batch (another chromosome, say) never replaces an earlier one; and
    an (event, group) already scored under that data version and tier is
    refused with :class:`ScoreStoreConflict` rather than stored twice — to
    rescore, write a new data version. Checked for every tier before anything
    is written. ``run_id`` (see ``alignments.provenance.ScoreRunKey``) is
    stamped on every row. Returns the written path(s), semicolon-joined.
    """
    if scored.is_empty():
        return ""
    scored = scored.with_columns(
        [
            pl.lit(data_version).alias("data_version"),
            pl.lit(annotation_version).alias("annotation_version"),
            pl.lit(run_id, dtype=pl.Utf8).alias("run_id"),
        ]
    )
    out = Path(store_dir) / f"data_version={data_version}"
    tiers = scored["tier"].unique().sort().to_list()
    for tier in tiers:
        existing = _existing_keys(out / f"tier={tier}")
        if existing is None:
            continue
        clash = (
            scored.filter(pl.col("tier") == tier)
            .select(["event_id", "group"])
            .join(existing, on=["event_id", "group"], how="inner")
        )
        if clash.height:
            raise ScoreStoreConflict(
                f"{clash.height} event(s) are already scored under data_version="
                f"{data_version!r}, tier={tier!r} in {store_dir}. The store is append-only: "
                f"score into a new data version to rescore."
            )
    name = shard or f"part-{uuid.uuid4().hex[:12]}"
    written = []
    for tier in tiers:
        d = out / f"tier={tier}"
        d.mkdir(parents=True, exist_ok=True)
        path = d / f"{name}.parquet"
        if path.exists():
            raise ScoreStoreConflict(f"shard {path} already exists; shards are never overwritten")
        scored.filter(pl.col("tier") == tier).write_parquet(path)
        written.append(str(path))
    return ";".join(written)


def persist_profile_groups(store_dir: str, *, data_version: str, groups: List[dict]) -> str:
    """Write cluster-group membership (one row per group) beside the scores:
    ``<store>/data_version=<v>/profile_groups/part-<id>.parquet``."""
    if not groups:
        return ""
    d = Path(store_dir) / f"data_version={data_version}" / "profile_groups"
    d.mkdir(parents=True, exist_ok=True)
    path = d / f"part-{uuid.uuid4().hex[:12]}.parquet"
    pl.DataFrame(
        groups,
        schema={
            "group_id": pl.Utf8,
            "locus_id": pl.Utf8,
            "chrom": pl.Utf8,
            "strand": pl.Int64,
            "start": pl.Int64,
            "end": pl.Int64,
            "cluster_id": pl.Int64,
            "samples": pl.List(pl.Utf8),
            "sample_count": pl.Int64,
            "total_raw_reads": pl.Float64,
            "clustering_id": pl.Utf8,
        },
    ).write_parquet(path)
    return str(path)


def read_profile_groups(store_dir: str, *, data_version: str) -> pl.DataFrame:
    """Cluster-group membership written by persist_profile_groups."""
    d = Path(store_dir) / f"data_version={data_version}" / "profile_groups"
    files = sorted(d.glob("*.parquet")) if d.is_dir() else []
    return pl.concat([pl.read_parquet(f) for f in files]) if files else pl.DataFrame()


_MEASUREMENT_COMMON = {
    "event_id",
    "group",
    "tier",
    "aspect",
    "feature_family",
    "family_version",
    "window_side",
    "window_nt",
    "site",
    "signal_unit",
    "measurable",
    "testability_reason",
    "data_version",
    "run_id",
}


def persist_measurements(
    store_dir: str, *, data_version: str, rows: List[dict], run_id: Optional[str] = None
) -> List[str]:
    """Write measurement rows (scoring/registry.py), one shard per feature
    family: ``<store>/data_version=<v>/measurements/family=<name>/part-<id>.parquet``.
    Each shard keeps the common columns plus its own family's columns."""
    if not rows:
        return []
    # event ids are 64-bit hashes: left to inference, ids past 2**63 become Int128
    df = pl.from_dicts(
        rows, infer_schema_length=None, schema_overrides={"event_id": pl.UInt64}
    ).with_columns(
        pl.lit(data_version).alias("data_version"),
        pl.lit(run_id, dtype=pl.Utf8).alias("run_id"),
    )
    name = f"part-{uuid.uuid4().hex[:12]}"
    written = []
    for family in sorted(df["feature_family"].unique().to_list()):
        part = df.filter(pl.col("feature_family") == family)
        keep = [
            c
            for c in part.columns
            if c in _MEASUREMENT_COMMON or part[c].null_count() < part.height
        ]
        d = Path(store_dir) / f"data_version={data_version}" / "measurements" / f"family={family}"
        d.mkdir(parents=True, exist_ok=True)
        path = d / f"{name}.parquet"
        part.select(keep).write_parquet(path)
        written.append(str(path))
    return written


def read_measurements(store_dir: str, *, data_version: str, family: str) -> pl.DataFrame:
    """One feature family's measurement rows for a data version."""
    d = Path(store_dir) / f"data_version={data_version}" / "measurements" / f"family={family}"
    files = sorted(d.glob("*.parquet")) if d.is_dir() else []
    if not files:
        return pl.DataFrame()
    return pl.concat([pl.read_parquet(f) for f in files], how="diagonal_relaxed")


def list_data_versions(store_dir: str) -> List[str]:
    """Data versions present in a store, sorted."""
    root = Path(store_dir)
    if not root.is_dir():
        return []
    return sorted(
        d.name.split("=", 1)[1]
        for d in root.iterdir()
        if d.is_dir() and d.name.startswith("data_version=")
    )


def persist_provenance(store_dir: str, *, data_version: str, name: str, payload: dict) -> str:
    """Write one provenance record (e.g. the registration check) as JSON beside
    the scores it describes: ``<store>/data_version=<v>/provenance/<name>.json``.
    Returns the path written."""
    d = Path(store_dir) / f"data_version={data_version}" / "provenance"
    d.mkdir(parents=True, exist_ok=True)
    path = d / f"{name}.json"
    path.write_text(json.dumps(payload, indent=2, sort_keys=True, default=str) + "\n")
    return str(path)


def read_scores(
    store_dir: str,
    *,
    data_version: Optional[str] = None,
    tier: Optional[str] = None,
) -> pl.DataFrame:
    """Read event scores from the fact_event_score store, optionally filtered."""
    root = Path(store_dir)
    # Score shards only: data_version=*/tier=*/ (or tier=*/ when pointed at one
    # version) — never provenance or profile-group tables beside them.
    shards = list(root.glob("data_version=*/tier=*/*.parquet")) + list(
        root.glob("tier=*/*.parquet")
    )
    paths = [str(p) for p in sorted(shards)]
    if not paths:
        return pl.DataFrame()
    # Stores written by earlier versions lack newer columns (confidence,
    # unavailable_reason); a diagonal concat reads them together with nulls.
    df = pl.concat([pl.read_parquet(p) for p in paths], how="diagonal_relaxed")
    if data_version is not None:
        df = df.filter(pl.col("data_version") == data_version)
    if tier is not None:
        df = df.filter(pl.col("tier") == tier)
    return df


def _read_event_subdir(base: str, subdir: str) -> pl.DataFrame:
    """Read one event-store sub-tree (one Parquet per chrom).

    Accepts either the sub-tree itself (``.../events``) or the extract-events
    output root (``...`` containing ``events/``), so callers can pass whichever
    path is natural.  Reads only direct ``*.parquet`` children (never descends
    into sibling sub-trees, whose schemas differ).
    """
    root = Path(base)
    if (root / subdir).is_dir():
        root = root / subdir
    paths = sorted(root.glob("*.parquet"))
    if not paths:
        return pl.DataFrame()
    frames = [pl.read_parquet(str(p)) for p in paths]
    # Polars may infer large integer IDs differently when one chromosome has
    # no rows or only a narrow value range (e.g. Int128 vs UInt64).  Event IDs
    # are semantically one unsigned integer key; normalise later partitions to
    # the first partition's schema before concatenation.
    target = frames[0].schema.copy()
    # Event keys are declared UInt64 throughout the scorer.  Keeping the
    # canonical width here avoids pushing downstream joins onto Polars' much
    # slower Int128 execution path when one partition was inferred as Int128.
    for name in ("event_id", "other_event_id", "junction_id"):
        if name in target:
            target[name] = pl.UInt64
    normalised = []
    for frame in frames:
        casts = [
            pl.col(name).cast(dtype, strict=False).alias(name)
            for name, dtype in target.items()
            if frame.schema.get(name) != dtype
        ]
        normalised.append(frame.with_columns(casts) if casts else frame)
    return pl.concat(normalised)


def read_events(events_dir: str) -> pl.DataFrame:
    """Read events Parquet (events/, one file per chrom)."""
    return _read_event_subdir(events_dir, "events")


def read_feature_event(feature_event_dir: str) -> pl.DataFrame:
    """Read feature_event Parquet (feature_event/, one file per chrom)."""
    return _read_event_subdir(feature_event_dir, "feature_event")


def read_candidate_relationships(events_dir: str) -> pl.DataFrame:
    """Read candidate_relationships/ (see relationships.candidate_relationships)."""
    return _read_event_subdir(events_dir, "candidate_relationships")


def read_feature_contention(events_dir: str) -> pl.DataFrame:
    """Read feature_contention/ (see relationships.candidate_relationships)."""
    return _read_event_subdir(events_dir, "feature_contention")


def read_event_overlap(event_overlap_dir: str) -> pl.DataFrame:
    """Read event_overlap Parquet (event_overlap/, one file per chrom).

    Columns: event_id, other_event_id, overlap_start, overlap_end -- NOT
    including comp_phase (see events._contention): the overlap table is
    frame-agnostic on disk, so a caller building ``overlaps_df`` for
    ``scoring.run.score_events`` must join ``other_event_id`` back onto
    ``events``'s own ``phase`` column themselves (see
    ``workflows.py``'s ``_overlaps_df_for_scoring``). Empty (not missing)
    when a run produced no elongation overlaps at all.
    """
    return _read_event_subdir(event_overlap_dir, "event_overlap")
