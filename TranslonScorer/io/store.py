"""Parquet read/write for the fact_event_score store and related tables.

Append-only, partitioned by data_version / tier, one uniquely named shard
per write. Pure I/O: no computation.
"""

from __future__ import annotations

import json
import os
import uuid
from pathlib import Path
from typing import Any, Iterator, List, Optional, Tuple

import polars as pl


class ScoreStoreConflict(RuntimeError):
    """A write would score an event a second time under the same data version."""


def _atomic_write_parquet(frame: pl.DataFrame, path: Path) -> None:
    """Write one Parquet file without exposing a partial final path.

    The temporary file stays beside the destination so ``os.replace`` is an
    atomic same-filesystem rename. No fsync is performed: this protects readers
    from partially written files without putting a durability barrier in the
    scoring hot path.
    """
    tmp = path.with_name(f".{path.name}.tmp-{uuid.uuid4().hex[:12]}")
    try:
        frame.write_parquet(tmp)
        os.replace(tmp, path)
    finally:
        tmp.unlink(missing_ok=True)


def _atomic_write_text(text: str, path: Path) -> None:
    """Write a small text artifact and publish it with an atomic rename."""
    tmp = path.with_name(f".{path.name}.tmp-{uuid.uuid4().hex[:12]}")
    try:
        tmp.write_text(text)
        os.replace(tmp, path)
    finally:
        tmp.unlink(missing_ok=True)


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
    check_conflicts: bool = True,
) -> str:
    """Append a scored table to the fact_event_score store.

    Append-only (docs/evidence_architecture.md §33): each write goes to its own
    uniquely named shard under ``data_version=<v>/tier=<t>/``, so writing a
    second batch (another chromosome, say) never replaces an earlier one; and
    an (event, group) already scored under that data version and tier is
    refused with :class:`ScoreStoreConflict` rather than stored twice — to
    rescore, write a new data version. Conflict checking is enabled by default;
    a caller that has established disjoint shard IDs may disable the expensive
    existing-key scan with ``check_conflicts=False``. ``run_id`` (see
    ``alignments.provenance.ScoreRunKey``) is stamped on every row. Returns the
    written path(s), semicolon-joined.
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
    if check_conflicts:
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
        _atomic_write_parquet(scored.filter(pl.col("tier") == tier), path)
        written.append(str(path))
    return ";".join(written)


def persist_profile_groups(
    store_dir: str, *, data_version: str, groups: List[dict], shard: Optional[str] = None
) -> str:
    """Write cluster-group membership (one row per group) beside the scores:
    ``<store>/data_version=<v>/profile_groups/part-<id>.parquet``."""
    if not groups:
        return ""
    d = Path(store_dir) / f"data_version={data_version}" / "profile_groups"
    d.mkdir(parents=True, exist_ok=True)
    name = shard if shard is not None else f"part-{uuid.uuid4().hex[:12]}"
    path = d / f"{name}.parquet"
    frame = pl.DataFrame(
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
            "assay": pl.Utf8,
        },
    ).with_columns(pl.col("assay").fill_null("elongating_riboseq"))
    _atomic_write_parquet(frame, path)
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
    "assay",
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
    store_dir: str,
    *,
    data_version: str,
    rows: List[dict],
    run_id: Optional[str] = None,
    shard: Optional[str] = None,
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
    name = shard or f"part-{uuid.uuid4().hex[:12]}"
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
        _atomic_write_parquet(part.select(keep), path)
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


def validate_store(
    store_dir: str,
    *,
    data_version: Optional[str] = None,
    events_dir: Optional[str] = None,
) -> dict:
    """Audit a score store without changing it.

    This is deliberately not called by scoring or reporting.  It is an
    explicit integrity check for completed runs and for workflow hand-offs.
    The returned dictionary is JSON-serialisable and contains ``errors`` and
    ``warnings`` rather than raising on the first bad shard.

    When ``events_dir`` is supplied, score and measurement event IDs are also
    checked against the extracted event store.  A missing measurement is not
    an error here: unavailable/untestable rows are valid observations, but a
    row referring to an event that does not exist is a broken join.
    """
    root = Path(store_dir)
    result: dict[str, Any] = {
        "ok": True,
        "store_dir": str(root),
        "data_version": data_version,
        "score_shards": 0,
        "measurement_shards": 0,
        "score_rows": 0,
        "measurement_rows": 0,
        "unavailable_score_rows": 0,
        "unmeasurable_rows": 0,
        "errors": [],
        "warnings": [],
    }
    errors: list[str] = result["errors"]
    warnings: list[str] = result["warnings"]
    if not root.is_dir():
        errors.append(f"store directory does not exist: {store_dir}")
        result["ok"] = False
        return result

    versions = list_data_versions(store_dir)
    if data_version is None:
        if len(versions) == 1:
            data_version = versions[0]
        elif not versions:
            errors.append("store contains no data_version=... directory")
        else:
            errors.append(
                "store contains multiple data versions; pass --data-version: "
                + ", ".join(versions)
            )
    elif data_version not in versions:
        errors.append(f"data_version={data_version!r} is not present in the store")
    result["data_version"] = data_version
    if errors or data_version is None:
        result["ok"] = False
        return result

    version_root = root / f"data_version={data_version}"
    score_paths = sorted(version_root.glob("tier=*/*.parquet"))
    measurement_paths = sorted(version_root.glob("measurements/family=*/*.parquet"))
    result["score_shards"] = len(score_paths)
    result["measurement_shards"] = len(measurement_paths)
    if not score_paths:
        warnings.append("no score shards found")

    for path in root.rglob("*"):
        if path.name.startswith(".") and ".tmp-" in path.name:
            errors.append(f"temporary partial artifact remains: {path}")

    score_keys: set[tuple] = set()
    observed_run_ids: set[str] = set()
    measurement_event_ids: set[int] = set()
    score_event_ids: set[int] = set()
    for path in score_paths:
        expected_tier = path.parent.name.removeprefix("tier=")
        try:
            frame = pl.read_parquet(path)
        except Exception as exc:  # pragma: no cover - backend-specific error text
            errors.append(f"cannot read score shard {path}: {exc}")
            continue
        if frame.is_empty():
            errors.append(f"score shard {path} is empty")
            continue
        required = {"event_id", "group", "tier", "data_version", "run_id"}
        missing = sorted(required - set(frame.columns))
        if missing:
            errors.append(f"score shard {path} is missing columns: {', '.join(missing)}")
            continue
        result["score_rows"] += frame.height
        if frame["tier"].n_unique() != 1 or str(frame["tier"][0]) != expected_tier:
            errors.append(f"score shard {path} contains a tier inconsistent with its path")
        if frame["data_version"].n_unique() != 1 or str(frame["data_version"][0]) != data_version:
            errors.append(f"score shard {path} contains a data_version inconsistent with its path")
        if frame["run_id"].null_count():
            errors.append(f"score shard {path} contains rows without run_id provenance")
        observed_run_ids.update(str(value) for value in frame["run_id"].drop_nulls().unique().to_list())
        if "unavailable_reason" in frame.columns:
            unavailable = frame.filter(pl.col("unavailable_reason").is_not_null())
            result["unavailable_score_rows"] += unavailable.height
            if unavailable.height:
                if "metric" in unavailable.columns:
                    bad_metric = unavailable.filter(pl.col("metric").is_not_null())
                    if bad_metric.height:
                        errors.append(
                            f"score shard {path} has {bad_metric.height} unavailable row(s) with a metric"
                        )
                bad_reason = unavailable.filter(
                    pl.col("unavailable_reason").str.strip_chars().str.len_chars() == 0
                )
                if bad_reason.height:
                    errors.append(
                        f"score shard {path} has {bad_reason.height} unavailable row(s) without a reason"
                    )
        for row in frame.select(["event_id", "group", "tier"]).iter_rows():
            key = (int(row[0]), str(row[1]), str(row[2]))
            if key in score_keys:
                errors.append(f"duplicate score key (event_id, group, tier): {key}")
            score_keys.add(key)
            score_event_ids.add(key[0])

    measurement_keys: set[tuple] = set()
    for path in measurement_paths:
        try:
            frame = pl.read_parquet(path)
        except Exception as exc:  # pragma: no cover - backend-specific error text
            errors.append(f"cannot read measurement shard {path}: {exc}")
            continue
        if frame.is_empty():
            errors.append(f"measurement shard {path} is empty")
            continue
        required = {
            "event_id",
            "group",
            "tier",
            "feature_family",
            "data_version",
            "run_id",
        }
        missing = sorted(required - set(frame.columns))
        if missing:
            errors.append(f"measurement shard {path} is missing columns: {', '.join(missing)}")
            continue
        result["measurement_rows"] += frame.height
        if "measurable" in frame.columns:
            result["unmeasurable_rows"] += int((frame["measurable"] == False).sum())
        if frame["data_version"].n_unique() != 1 or str(frame["data_version"][0]) != data_version:
            errors.append(f"measurement shard {path} contains a data_version inconsistent with its path")
        if frame["run_id"].null_count():
            errors.append(f"measurement shard {path} contains rows without run_id provenance")
        observed_run_ids.update(str(value) for value in frame["run_id"].drop_nulls().unique().to_list())
        key_columns = ["event_id", "group", "tier", "feature_family"]
        key_columns += [c for c in ("window_side", "window_nt", "site") if c in frame.columns]
        for row in frame.select(key_columns).iter_rows():
            measurement_key = tuple(int(v) if i == 0 else v for i, v in enumerate(row))
            if measurement_key in measurement_keys:
                errors.append(f"duplicate measurement key: {measurement_key}")
            measurement_keys.add(measurement_key)
            measurement_event_ids.add(int(row[0]))
        if "measurable" in frame.columns and "testability_reason" in frame.columns:
            bad = frame.filter((pl.col("measurable") == False) & pl.col("testability_reason").is_null())
            if bad.height:
                errors.append(
                    f"measurement shard {path} has {bad.height} unmeasurable row(s) without testability_reason"
                )

    provenance_dir = version_root / "provenance"
    if not provenance_dir.is_dir():
        errors.append(f"missing provenance directory for data_version={data_version}")
    elif score_paths and not list(provenance_dir.glob("run-*.json")):
        warnings.append("score shards exist but no run-*.json provenance manifest was found")
    else:
        manifest_run_ids: set[str] = set()
        for manifest_path in sorted(provenance_dir.glob("run-*.json")):
            try:
                payload = json.loads(manifest_path.read_text())
            except Exception as exc:  # pragma: no cover - backend-specific error text
                errors.append(f"cannot read provenance manifest {manifest_path}: {exc}")
                continue
            manifest_id = payload.get("run_id")
            if not manifest_id:
                errors.append(f"provenance manifest {manifest_path} is missing run_id")
            else:
                manifest_run_ids.add(str(manifest_id))
        for run_id in sorted(observed_run_ids - manifest_run_ids):
            errors.append(f"score/measurement rows reference run_id without manifest: {run_id}")

    if events_dir is not None:
        event_root = Path(events_dir)
        event_paths = sorted((event_root / "events").glob("*.parquet"))
        if not event_paths:
            errors.append(f"events directory contains no events/*.parquet: {events_dir}")
        event_ids: set[int] = set()
        feature_event_ids: set[int] = set()
        feature_ids: set[str] = set()
        for path in event_paths:
            try:
                frame = pl.read_parquet(path)
                if "event_id" not in frame.columns:
                    errors.append(f"event shard {path} is missing event_id")
                    continue
                for event_id in frame["event_id"].cast(pl.UInt64).to_list():
                    value = int(event_id)
                    if value in event_ids:
                        errors.append(f"duplicate event_id across event shards: {value}")
                    event_ids.add(value)
                sibling = event_root / "feature_event" / path.name
                if not sibling.is_file():
                    errors.append(f"missing feature_event shard for {path.name}")
            except Exception as exc:  # pragma: no cover - backend-specific error text
                errors.append(f"cannot read event shard {path}: {exc}")
        for path in sorted((event_root / "feature_event").glob("*.parquet")):
            try:
                frame = pl.read_parquet(path, columns=["event_id", "feature_id"])
                feature_event_ids.update(int(v) for v in frame["event_id"].cast(pl.UInt64).to_list())
                feature_ids.update(str(v) for v in frame["feature_id"].drop_nulls().to_list())
            except Exception as exc:  # pragma: no cover
                errors.append(f"cannot read feature_event shard {path}: {exc}")

        relationship_specs: dict[str, Any] = {
            "event_overlap": (
                {"event_id", "other_event_id", "overlap_start", "overlap_end"},
                ("event_id", "other_event_id"),
                event_ids,
                "event",
            ),
            "candidate_relationships": (
                {"feature_id", "other_feature_id", "relation"},
                ("feature_id", "other_feature_id"),
                feature_ids,
                "feature",
            ),
            "feature_contention": (
                {"feature_id"},
                ("feature_id",),
                feature_ids,
                "feature",
            ),
        }
        for subdir, (required, key_columns, valid_ids, kind) in relationship_specs.items():
            relationship_paths = sorted((event_root / subdir).glob("*.parquet"))
            if not relationship_paths:
                warnings.append(f"{subdir} directory is missing or empty")
                continue
            valid_id_strings = {str(valid_id) for valid_id in valid_ids}
            for path in relationship_paths:
                try:
                    frame = pl.read_parquet(path)
                    missing = sorted(required - set(frame.columns))
                    if missing:
                        errors.append(
                            f"{subdir} shard {path} is missing columns: {', '.join(missing)}"
                        )
                        continue
                    for row in frame.select(list(key_columns)).iter_rows():
                        for value in row:
                            if value is not None and str(value) not in valid_id_strings:
                                errors.append(
                                    f"{subdir} {kind}_id reference is absent from its source: {value}"
                                )
                except Exception as exc:  # pragma: no cover - backend-specific error text
                    errors.append(f"cannot read {subdir} shard {path}: {exc}")
        dangling_scores = sorted(score_event_ids - event_ids)
        dangling_measurements = sorted(measurement_event_ids - event_ids)
        dangling_memberships = sorted(feature_event_ids - event_ids)
        missing_scores = sorted(event_ids - score_event_ids)
        if dangling_scores:
            errors.append(f"{len(dangling_scores)} score event_id reference(s) are absent from events")
        if missing_scores:
            errors.append(
                f"{len(missing_scores)} event_id(s) have no score row in data_version={data_version}"
            )
        if dangling_measurements:
            errors.append(
                f"{len(dangling_measurements)} measurement event_id reference(s) are absent from events"
            )
        if dangling_memberships:
            errors.append(
                f"{len(dangling_memberships)} feature_event event_id reference(s) are absent from events"
            )

    result["ok"] = not errors
    return result


def persist_provenance(store_dir: str, *, data_version: str, name: str, payload: dict) -> str:
    """Write one provenance record (e.g. the registration check) as JSON beside
    the scores it describes: ``<store>/data_version=<v>/provenance/<name>.json``.
    Returns the path written."""
    d = Path(store_dir) / f"data_version={data_version}" / "provenance"
    d.mkdir(parents=True, exist_ok=True)
    path = d / f"{name}.json"
    _atomic_write_text(json.dumps(payload, indent=2, sort_keys=True, default=str) + "\n", path)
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


def iter_event_partitions(
    base: str, subdir: str = "events"
) -> Iterator[Tuple[str, pl.DataFrame]]:
    """Yield one Parquet partition at a time from an event-store subtree.

    This is intentionally a small iterator rather than a lazy Polars frame:
    callers need a clear batch lifetime so coverage arrays and derived rows can
    be released before the next chromosome is loaded.
    """
    root = Path(base)
    if (root / subdir).is_dir():
        root = root / subdir
    for path in sorted(root.glob("*.parquet")):
        yield path.stem, pl.read_parquet(path)


def iter_event_batches(
    base: str, subdir: str = "events", *, batch_rows: Optional[int] = None
) -> Iterator[Tuple[str, pl.DataFrame]]:
    """Yield event-store partitions, optionally as bounded Parquet batches.

    With ``batch_rows`` set, Polars streams row groups from each partition and
    releases each collected batch before the next one is requested.  The
    unbounded form retains the old one-partition behaviour for callers that
    need the complete partition.
    """
    root = Path(base)
    if (root / subdir).is_dir():
        root = root / subdir
    for path in sorted(root.glob("*.parquet")):
        if batch_rows is None:
            yield path.stem, pl.read_parquet(path)
            continue
        if batch_rows <= 0:
            raise ValueError("batch_rows must be a positive integer")
        for frame in pl.scan_parquet(path).collect_batches(chunk_size=batch_rows):
            if not frame.is_empty():
                yield path.stem, frame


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
