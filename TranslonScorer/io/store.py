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


def _atomic_write_parquet(frame: pl.DataFrame, path: Path, *, statistics: bool = True) -> None:
    """Write one Parquet file without exposing a partial final path."""
    tmp = path.with_name(f".{path.name}.tmp-{uuid.uuid4().hex[:12]}")
    try:
        frame.write_parquet(tmp, statistics=statistics)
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
        tier_df = scored.filter(pl.col("tier") == tier)
        sort_cols = [c for c in ("aspect", "event_id") if c in tier_df.columns]
        if sort_cols:
            tier_df = tier_df.sort(sort_cols)
        _atomic_write_parquet(tier_df, path)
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
    by_family: dict[str, list[dict]] = {}
    for row in rows:
        by_family.setdefault(str(row["feature_family"]), []).append(row)
    name = shard or f"part-{uuid.uuid4().hex[:12]}"
    written = []
    for family in sorted(list(by_family)):
        family_rows = by_family.pop(family)
        # event ids are 64-bit hashes: left to inference, ids past 2**63 become Int128
        part = pl.from_dicts(
            family_rows,
            infer_schema_length=None,
            schema_overrides={"event_id": pl.UInt64},
        ).with_columns(
            pl.lit(data_version).alias("data_version"),
            pl.lit(run_id, dtype=pl.Utf8).alias("run_id"),
        )
        del family_rows
        keep = [
            c
            for c in part.columns
            if c in _MEASUREMENT_COMMON or part[c].null_count() < part.height
        ]
        out_part = part.select(keep)
        sort_cols = [c for c in ("event_id", "aspect", "window_nt", "window_side") if c in keep]
        if sort_cols:
            out_part = out_part.sort(sort_cols)
        d = Path(store_dir) / f"data_version={data_version}" / "measurements" / f"family={family}"
        d.mkdir(parents=True, exist_ok=True)
        path = d / f"{name}.parquet"
        _atomic_write_parquet(out_part, path, statistics=False)
        written.append(str(path))
    return written


def _read_parquet_projected(path: Path, columns: Optional[List[str]]) -> pl.DataFrame:
    """Read a Parquet file, projecting to the intersection of requested and present columns."""
    if columns is None:
        return pl.read_parquet(path)
    present = set(pl.read_parquet_schema(path).keys())
    keep = [c for c in columns if c in present]
    return pl.read_parquet(path, columns=keep) if keep else pl.DataFrame()


def read_measurements(
    store_dir: str,
    *,
    data_version: str,
    family: str,
    columns: Optional[List[str]] = None,
) -> pl.DataFrame:
    """One feature family's measurement rows for a data version."""
    d = Path(store_dir) / f"data_version={data_version}" / "measurements" / f"family={family}"
    files = sorted(d.glob("*.parquet")) if d.is_dir() else []
    if not files:
        return pl.DataFrame()
    return pl.concat([_read_parquet_projected(f, columns) for f in files], how="diagonal_relaxed")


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
                "store contains multiple data versions; pass --data-version: " + ", ".join(versions)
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

    observed_run_ids: set[str] = set()
    valid_score_paths: list[Path] = []
    for path in score_paths:
        expected_tier = path.parent.name.removeprefix("tier=")
        try:
            schema = pl.read_parquet_schema(path)
        except Exception as exc:  # pragma: no cover - backend-specific error text
            errors.append(f"cannot read score shard {path}: {exc}")
            continue
        required = {"event_id", "group", "tier", "data_version", "run_id"}
        missing = sorted(required - set(schema.keys()))
        if missing:
            errors.append(f"score shard {path} is missing columns: {', '.join(missing)}")
            continue
        score_read_cols: list[str] = [
            c
            for c in (
                "event_id",
                "group",
                "tier",
                "data_version",
                "run_id",
                "unavailable_reason",
                "metric",
            )
            if c in schema
        ]
        try:
            frame = pl.read_parquet(path, columns=score_read_cols)
        except Exception as exc:  # pragma: no cover - backend-specific error text
            errors.append(f"cannot read score shard {path}: {exc}")
            continue
        if frame.is_empty():
            errors.append(f"score shard {path} is empty")
            continue
        result["score_rows"] += frame.height
        if frame["tier"].n_unique() != 1 or str(frame["tier"][0]) != expected_tier:
            errors.append(f"score shard {path} contains a tier inconsistent with its path")
        if frame["data_version"].n_unique() != 1 or str(frame["data_version"][0]) != data_version:
            errors.append(f"score shard {path} contains a data_version inconsistent with its path")
        if frame["run_id"].null_count():
            errors.append(f"score shard {path} contains rows without run_id provenance")
        observed_run_ids.update(
            str(value) for value in frame["run_id"].drop_nulls().unique().to_list()
        )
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
        valid_score_paths.append(path)

    if valid_score_paths:
        score_keys_lf = pl.concat(
            [
                pl.scan_parquet(p).select(
                    pl.col("event_id").cast(pl.UInt64),
                    pl.col("group").cast(pl.Utf8),
                    pl.col("tier").cast(pl.Utf8),
                )
                for p in valid_score_paths
            ],
            how="vertical",
        )
        dup_scores = (
            score_keys_lf.group_by(["event_id", "group", "tier"])
            .len()
            .filter(pl.col("len") > 1)
            .head(20)
            .collect()
        )
        for row in dup_scores.iter_rows():
            errors.append(
                f"duplicate score key (event_id, group, tier): ({int(row[0])}, {row[1]!r}, {row[2]!r})"
            )

    valid_measurement_by_family: dict[str, list[Path]] = {}
    for path in measurement_paths:
        try:
            schema = pl.read_parquet_schema(path)
        except Exception as exc:  # pragma: no cover - backend-specific error text
            errors.append(f"cannot read measurement shard {path}: {exc}")
            continue
        required = {
            "event_id",
            "group",
            "tier",
            "feature_family",
            "data_version",
            "run_id",
        }
        missing = sorted(required - set(schema.keys()))
        if missing:
            errors.append(f"measurement shard {path} is missing columns: {', '.join(missing)}")
            continue
        measurement_read_cols: list[str] = [
            c
            for c in (
                "event_id",
                "group",
                "tier",
                "feature_family",
                "data_version",
                "run_id",
                "measurable",
                "testability_reason",
            )
            if c in schema
        ]
        try:
            frame = pl.read_parquet(path, columns=measurement_read_cols)
        except Exception as exc:  # pragma: no cover - backend-specific error text
            errors.append(f"cannot read measurement shard {path}: {exc}")
            continue
        if frame.is_empty():
            errors.append(f"measurement shard {path} is empty")
            continue
        result["measurement_rows"] += frame.height
        if "measurable" in frame.columns:
            result["unmeasurable_rows"] += int((frame["measurable"] == False).sum())
        if frame["data_version"].n_unique() != 1 or str(frame["data_version"][0]) != data_version:
            errors.append(
                f"measurement shard {path} contains a data_version inconsistent with its path"
            )
        if frame["run_id"].null_count():
            errors.append(f"measurement shard {path} contains rows without run_id provenance")
        observed_run_ids.update(
            str(value) for value in frame["run_id"].drop_nulls().unique().to_list()
        )
        if "measurable" in frame.columns and "testability_reason" in frame.columns:
            bad = frame.filter(
                (pl.col("measurable") == False) & pl.col("testability_reason").is_null()
            )
            if bad.height:
                errors.append(
                    f"measurement shard {path} has {bad.height} unmeasurable row(s) without testability_reason"
                )
        fam_name = path.parent.name
        valid_measurement_by_family.setdefault(fam_name, []).append(path)

    for _fam_name, fam_paths in sorted(valid_measurement_by_family.items()):
        fam_scans = []
        for p in fam_paths:
            schema = pl.read_parquet_schema(p)
            exprs = [
                pl.col("event_id").cast(pl.UInt64),
                pl.col("group").cast(pl.Utf8),
                pl.col("tier").cast(pl.Utf8),
                pl.col("feature_family").cast(pl.Utf8),
                (
                    pl.col("window_side").cast(pl.Utf8)
                    if "window_side" in schema
                    else pl.lit(None, dtype=pl.Utf8).alias("window_side")
                ),
                (
                    pl.col("window_nt").cast(pl.Int64)
                    if "window_nt" in schema
                    else pl.lit(None, dtype=pl.Int64).alias("window_nt")
                ),
                (
                    pl.col("site").cast(pl.Utf8)
                    if "site" in schema
                    else pl.lit(None, dtype=pl.Utf8).alias("site")
                ),
            ]
            fam_scans.append(pl.scan_parquet(p).select(exprs))
        key_cols = [
            "event_id",
            "group",
            "tier",
            "feature_family",
            "window_side",
            "window_nt",
            "site",
        ]
        dup_meas = (
            pl.concat(fam_scans, how="vertical")
            .group_by(key_cols)
            .len()
            .filter(pl.col("len") > 1)
            .head(20)
            .collect()
        )
        for row in dup_meas.iter_rows():
            errors.append(f"duplicate measurement key: {row[:-1]}")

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
        valid_event_paths: list[Path] = []
        for path in event_paths:
            try:
                schema = pl.read_parquet_schema(path)
                if "event_id" not in schema:
                    errors.append(f"event shard {path} is missing event_id")
                    continue
                valid_event_paths.append(path)
                sibling = event_root / "feature_event" / path.name
                if not sibling.is_file():
                    errors.append(f"missing feature_event shard for {path.name}")
            except Exception as exc:  # pragma: no cover - backend-specific error text
                errors.append(f"cannot read event shard {path}: {exc}")

        if valid_event_paths:
            events_id_lf = pl.concat(
                [
                    pl.scan_parquet(
                        p, use_statistics=pl.read_parquet_schema(p).get("event_id") != pl.Int128
                    ).select(pl.col("event_id").cast(pl.UInt64).alias("event_id"))
                    for p in valid_event_paths
                ],
                how="vertical",
            )
            dup_events = (
                events_id_lf.group_by("event_id").len().filter(pl.col("len") > 1).head(20).collect()
            )
            for row in dup_events.iter_rows():
                errors.append(f"duplicate event_id across event shards: {int(row[0])}")
            unique_events_lf = events_id_lf.unique()
        else:
            unique_events_lf = pl.DataFrame(schema={"event_id": pl.UInt64}).lazy()

        fe_paths = sorted((event_root / "feature_event").glob("*.parquet"))
        valid_fe_paths: list[Path] = []
        for path in fe_paths:
            try:
                schema = pl.read_parquet_schema(path)
                if not {"event_id", "feature_id"}.issubset(schema.keys()):
                    errors.append(f"cannot read feature_event shard {path}: missing columns")
                    continue
                valid_fe_paths.append(path)
            except Exception as exc:  # pragma: no cover
                errors.append(f"cannot read feature_event shard {path}: {exc}")

        if valid_fe_paths:
            fe_lf = pl.concat(
                [
                    pl.scan_parquet(
                        p, use_statistics=pl.read_parquet_schema(p).get("event_id") != pl.Int128
                    ).select(
                        pl.col("event_id").cast(pl.UInt64).alias("event_id"),
                        pl.col("feature_id").cast(pl.Utf8).alias("feature_id"),
                    )
                    for p in valid_fe_paths
                ],
                how="vertical",
            )
            unique_fe_events_lf = fe_lf.select("event_id").unique()
            unique_features_lf = (
                fe_lf.select("feature_id").filter(pl.col("feature_id").is_not_null()).unique()
            )
        else:
            unique_fe_events_lf = pl.DataFrame(schema={"event_id": pl.UInt64}).lazy()
            unique_features_lf = pl.DataFrame(schema={"feature_id": pl.Utf8}).lazy()

        relationship_specs: dict[str, Any] = {
            "event_overlap": (
                {"event_id", "other_event_id", "overlap_start", "overlap_end"},
                ("event_id", "other_event_id"),
                unique_events_lf,
                "event_id",
                pl.UInt64,
                "event",
            ),
            "candidate_relationships": (
                {"feature_id", "other_feature_id", "relation"},
                ("feature_id", "other_feature_id"),
                unique_features_lf,
                "feature_id",
                pl.Utf8,
                "feature",
            ),
            "feature_contention": (
                {"feature_id"},
                ("feature_id",),
                unique_features_lf,
                "feature_id",
                pl.Utf8,
                "feature",
            ),
        }
        for subdir, (
            required,
            key_columns,
            valid_lf,
            valid_col,
            key_dtype,
            kind,
        ) in relationship_specs.items():
            relationship_paths = sorted((event_root / subdir).glob("*.parquet"))
            if not relationship_paths:
                warnings.append(f"{subdir} directory is missing or empty")
                continue
            for path in relationship_paths:
                try:
                    schema = pl.read_parquet_schema(path)
                    missing = sorted(required - set(schema.keys()))
                    if missing:
                        errors.append(
                            f"{subdir} shard {path} is missing columns: {', '.join(missing)}"
                        )
                        continue
                    use_stats = all(schema.get(c) != pl.Int128 for c in key_columns)
                    rel_lf = pl.scan_parquet(path, use_statistics=use_stats)
                    for key_col in key_columns:
                        dangling = (
                            rel_lf.select(pl.col(key_col).cast(key_dtype).alias(valid_col))
                            .filter(pl.col(valid_col).is_not_null())
                            .unique()
                            .join(valid_lf, on=valid_col, how="anti")
                            .head(20)
                            .collect()
                        )
                        for val in dangling[valid_col].to_list():
                            errors.append(
                                f"{subdir} {kind}_id reference is absent from its source: {val}"
                            )
                except Exception as exc:  # pragma: no cover - backend-specific error text
                    errors.append(f"cannot read {subdir} shard {path}: {exc}")

        if valid_score_paths:
            unique_score_events_lf = pl.concat(
                [
                    pl.scan_parquet(p).select(pl.col("event_id").cast(pl.UInt64).alias("event_id"))
                    for p in valid_score_paths
                ],
                how="vertical",
            ).unique()
        else:
            unique_score_events_lf = pl.DataFrame(schema={"event_id": pl.UInt64}).lazy()

        all_meas_paths = [p for paths in valid_measurement_by_family.values() for p in paths]
        if all_meas_paths:
            unique_meas_events_lf = pl.concat(
                [
                    pl.scan_parquet(p).select(pl.col("event_id").cast(pl.UInt64).alias("event_id"))
                    for p in all_meas_paths
                ],
                how="vertical",
            ).unique()
        else:
            unique_meas_events_lf = pl.DataFrame(schema={"event_id": pl.UInt64}).lazy()

        n_dangling_scores = int(
            unique_score_events_lf.join(unique_events_lf, on="event_id", how="anti")
            .select(pl.len())
            .collect()
            .item()
        )
        n_missing_scores = int(
            unique_events_lf.join(unique_score_events_lf, on="event_id", how="anti")
            .select(pl.len())
            .collect()
            .item()
        )
        n_dangling_measurements = int(
            unique_meas_events_lf.join(unique_events_lf, on="event_id", how="anti")
            .select(pl.len())
            .collect()
            .item()
        )
        n_dangling_memberships = int(
            unique_fe_events_lf.join(unique_events_lf, on="event_id", how="anti")
            .select(pl.len())
            .collect()
            .item()
        )
        if n_dangling_scores:
            errors.append(f"{n_dangling_scores} score event_id reference(s) are absent from events")
        if n_missing_scores:
            errors.append(
                f"{n_missing_scores} event_id(s) have no score row in data_version={data_version}"
            )
        if n_dangling_measurements:
            errors.append(
                f"{n_dangling_measurements} measurement event_id reference(s) are absent from events"
            )
        if n_dangling_memberships:
            errors.append(
                f"{n_dangling_memberships} feature_event event_id reference(s) are absent from events"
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
    columns: Optional[List[str]] = None,
) -> pl.DataFrame:
    """Read event scores from the fact_event_score store, pruning partitions and columns."""
    root = Path(store_dir)
    dv_glob = f"data_version={data_version}" if data_version is not None else "data_version=*"
    tier_glob = f"tier={tier}" if tier is not None else "tier=*"
    shards = list(root.glob(f"{dv_glob}/{tier_glob}/*.parquet")) + list(
        root.glob(f"{tier_glob}/*.parquet")
    )
    paths = sorted(shards)
    if not paths:
        return pl.DataFrame()
    read_cols = list(columns) if columns is not None else None
    if read_cols is not None:
        if data_version is not None and "data_version" not in read_cols:
            read_cols.append("data_version")
        if tier is not None and "tier" not in read_cols:
            read_cols.append("tier")
    # Stores written by earlier versions lack newer columns (confidence,
    # unavailable_reason); a diagonal concat reads them together with nulls.
    df = pl.concat([_read_parquet_projected(p, read_cols) for p in paths], how="diagonal_relaxed")
    if data_version is not None and "data_version" in df.columns:
        df = df.filter(pl.col("data_version") == data_version)
    if tier is not None and "tier" in df.columns:
        df = df.filter(pl.col("tier") == tier)
    return df


def _read_event_subdir(
    base: str, subdir: str, *, columns: Optional[List[str]] = None
) -> pl.DataFrame:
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
    frames = [_read_parquet_projected(p, columns) for p in paths]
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


def read_events(events_dir: str, *, columns: Optional[List[str]] = None) -> pl.DataFrame:
    """Read events Parquet (events/, one file per chrom)."""
    return _read_event_subdir(events_dir, "events", columns=columns)


def iter_event_partitions(base: str, subdir: str = "events") -> Iterator[Tuple[str, pl.DataFrame]]:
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


def read_feature_event(
    feature_event_dir: str, *, columns: Optional[List[str]] = None
) -> pl.DataFrame:
    """Read feature_event Parquet (feature_event/, one file per chrom)."""
    return _read_event_subdir(feature_event_dir, "feature_event", columns=columns)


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
