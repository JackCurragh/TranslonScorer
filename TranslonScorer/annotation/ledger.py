"""Source-linked evidence ledgers for the mouse annotation pass.

This module deliberately stops at evidence assembly.  It does not apply
thresholds or make candidate calls.  A ledger row retains the event identity,
the feature relationship, the raw measurement and the information needed to
decide whether that measurement is interpretable later.
"""

from __future__ import annotations

import json
from collections.abc import Iterable, Iterator
from pathlib import Path
from typing import Any, cast

import polars as pl

ASPECTS = ("stop", "block", "start")
MEASURABILITY = ("MEASURABLE", "UNMEASURABLE", "UNKNOWN")
INFORMATION = ("ADEQUATE", "LOW", "MISSING")
OBSERVATION = ("PRESENT", "ABSENT", "MIXED", "UNKNOWN")
ATTRIBUTION = ("DISCRIMINATING", "SHARED", "UNRESOLVED", "NOT_ASSESSED")

LEDGER_SCHEMA: dict[str, Any] = {
    "feature_id": pl.Utf8,
    "event_id": pl.UInt64,
    "aspect": pl.Utf8,
    "role": pl.Utf8,
    "block_rank": pl.Int64,
    "event_type": pl.Utf8,
    "chrom": pl.Utf8,
    "strand": pl.Int64,
    "event_start": pl.Int64,
    "event_end": pl.Int64,
    "event_phase": pl.Int64,
    "metric_name": pl.Utf8,
    "metric": pl.Float64,
    "n_reads": pl.Float64,
    "measurement_aspect": pl.Utf8,
    "feature_family": pl.Utf8,
    "family_version": pl.Int64,
    "window_side": pl.Utf8,
    "window_nt": pl.Int64,
    "raw_measurements": pl.Utf8,
    "signal_unit": pl.Utf8,
    "measurable": pl.Boolean,
    "measurability": pl.Utf8,
    "information": pl.Utf8,
    "observation": pl.Utf8,
    "attribution": pl.Utf8,
    "testability_reason": pl.Utf8,
    "observation_reason": pl.Utf8,
    "shared_event": pl.Boolean,
    "n_feature_links": pl.Int64,
    "alternative_feature_ids": pl.List(pl.Utf8),
    "source_measurement_id": pl.Utf8,
    "source_event_id": pl.UInt64,
    "data_version": pl.Utf8,
    "run_id": pl.Utf8,
}


def _aspects(role: str) -> str | None:
    return {"term": "stop", "elongation": "block", "init": "start"}.get(role)


def _measurement_id(row: dict[str, Any]) -> str:
    return ":".join(
        str(row.get(key, ""))
        for key in (
            "event_id",
            "aspect",
            "measurement_aspect",
            "group",
            "method_version",
            "feature_family",
            "family_version",
            "window_side",
            "window_nt",
        )
    )


def _raw_measurement_json(row: dict[str, Any]) -> str | None:
    present = row.pop("_measurement_present", None)
    if present is not True:
        return None
    return json.dumps(row, sort_keys=True, default=str, separators=(",", ":"))


def _iter_parquet(paths: Iterable[str | Path]) -> Iterator[pl.DataFrame]:
    """Read shards one at a time, preserving resumable/partitioned execution."""
    for path in sorted(Path(p) for p in paths):
        yield pl.read_parquet(path)


def parquet_shards(root: str | Path) -> list[Path]:
    """Return direct parquet shards below a store subtree in stable order."""
    path = Path(root)
    return sorted(path.glob("*.parquet")) if path.is_dir() else []


def build_evidence_ledger(
    feature_event: pl.DataFrame,
    events: pl.DataFrame,
    measurements: pl.DataFrame,
    *,
    alternatives: pl.DataFrame | None = None,
    signal_unit: str = "track_units",
) -> pl.DataFrame:
    """Join source events, feature links and raw measurements into one ledger.

    ``feature_event`` uses the canonical event extractor columns
    (``feature_id,event_id,role,rank,phase``).  Measurements are the stored
    long-form score rows.  A measurement is joined by event and is never
    reinterpreted as an independent read count: ``signal_unit`` is copied
    verbatim and ``n_reads`` is retained only as a raw field.

    The returned rows are exhaustive over feature-event links with a matching
    measurement; missing measurements are represented by a null metric row.
    """
    required_fe = {"feature_id", "event_id", "role"}
    required_ev = {"event_id", "type", "chrom", "strand", "start", "end"}
    missing = (required_fe - set(feature_event.columns)) | (required_ev - set(events.columns))
    if missing:
        raise ValueError(f"missing source columns: {', '.join(sorted(missing))}")

    links = feature_event.with_columns(
        pl.col("event_id").cast(pl.UInt64),
        pl.col("rank", "phase") if "rank" in feature_event.columns else pl.lit(None),
    )
    links = links.with_columns(
        pl.col("role").map_elements(_aspects, return_dtype=pl.Utf8).alias("aspect")
    )
    links = links.filter(pl.col("aspect").is_not_null())
    ev = events.select(
        "event_id",
        pl.col("type").alias("event_type"),
        pl.col("chrom"),
        pl.col("strand").cast(pl.Int64),
        pl.col("start").alias("event_start"),
        pl.col("end").alias("event_end"),
        pl.col("phase").alias("event_phase") if "phase" in events.columns else pl.lit(None),
    ).unique("event_id")
    base = links.join(ev, on="event_id", how="left").rename({"rank": "block_rank"})

    if measurements.is_empty():
        scored = base.with_columns(
            [
                pl.lit(None, dtype=typ).alias(name)
                for name, typ in {
                    "metric_name": pl.Utf8,
                    "metric": pl.Float64,
                    "n_reads": pl.Float64,
                    "signal_unit": pl.Utf8,
                    "measurable": pl.Boolean,
                    "testability_reason": pl.Utf8,
                    "data_version": pl.Utf8,
                    "run_id": pl.Utf8,
                    "_measurement_present": pl.Boolean,
                }.items()
            ]
        )
    else:
        keep = [c for c in measurements.columns if c != "event_id"]
        measurement_source = measurements.select(["event_id", *keep])
        if "aspect" in measurement_source.columns:
            measurement_source = measurement_source.rename({"aspect": "measurement_aspect"})
        scored = base.join(
            measurement_source.with_columns(pl.lit(True).alias("_measurement_present")),
            on="event_id",
            how="left",
        )
        if "unavailable_reason" not in scored.columns:
            scored = scored.with_columns(pl.lit(None, dtype=pl.Utf8).alias("unavailable_reason"))
        if "measurable" not in scored.columns:
            scored = scored.with_columns(
                pl.when(pl.col("_measurement_present").is_null())
                .then(pl.lit(None, dtype=pl.Boolean))
                .otherwise(~pl.col("unavailable_reason").is_not_null())
                .alias("measurable")
            )
        if "testability_reason" not in scored.columns:
            scored = scored.with_columns(
                pl.when(pl.col("_measurement_present") == True)
                .then(pl.col("unavailable_reason"))
                .otherwise(pl.lit(None, dtype=pl.Utf8))
                .alias("testability_reason")
            )
    if "signal_unit" not in scored.columns:
        scored = scored.with_columns(pl.lit(signal_unit).alias("signal_unit"))
    else:
        scored = scored.with_columns(pl.col("signal_unit").fill_null(signal_unit))
    for name, typ in {
        "metric_name": pl.Utf8,
        "metric": pl.Float64,
        "n_reads": pl.Float64,
    }.items():
        if name not in scored.columns:
            scored = scored.with_columns(pl.lit(None, dtype=typ).alias(name))

    raw_columns = [
        c
        for c in scored.columns
        if c
        not in {
            "feature_id",
            "event_id",
            "role",
            "block_rank",
            "phase",
            "aspect",
            "event_type",
            "chrom",
            "strand",
            "event_start",
            "event_end",
            "event_phase",
            "n_feature_links",
            "shared_event",
            "alternative_feature_ids",
            "source_event_id",
        }
    ]
    scored = scored.with_columns(
        pl.struct(raw_columns)
        .map_elements(_raw_measurement_json, return_dtype=pl.Utf8)
        .alias("raw_measurements")
    )

    link_counts = feature_event.group_by("event_id").agg(pl.len().alias("n_feature_links"))
    scored = scored.join(link_counts, on="event_id", how="left").with_columns(
        (pl.col("n_feature_links") > 1).fill_null(False).alias("shared_event"),
        pl.when(pl.col("measurable") == True)
        .then(pl.lit("MEASURABLE"))
        .when(pl.col("measurable") == False)
        .then(pl.lit("UNMEASURABLE"))
        .otherwise(pl.lit("UNKNOWN"))
        .alias("measurability"),
        pl.when(pl.col("measurable") == False)
        .then(pl.lit("MISSING"))
        .when(pl.col("metric").is_null())
        .then(pl.lit("MISSING"))
        .otherwise(pl.lit("ADEQUATE"))
        .alias("information"),
        pl.when(pl.col("measurable") != True)
        .then(pl.lit("UNKNOWN"))
        .when(pl.col("n_reads").is_null())
        .then(pl.lit("UNKNOWN"))
        .when(pl.col("n_reads") > 0)
        .then(pl.lit("PRESENT"))
        .when(pl.col("n_reads") == 0)
        .then(pl.lit("ABSENT"))
        .otherwise(pl.lit("MIXED"))
        .alias("observation"),
        pl.when(pl.col("n_feature_links") > 1)
        .then(pl.lit("SHARED"))
        .otherwise(pl.lit("DISCRIMINATING"))
        .alias("attribution"),
        pl.col("event_id").alias("source_event_id"),
    )
    if alternatives is None:
        scored = scored.with_columns(
            pl.lit([], dtype=pl.List(pl.Utf8)).alias("alternative_feature_ids")
        )
    else:
        alt = alternatives.group_by("feature_id").agg(
            pl.col("other_feature_id")
            .cast(pl.Utf8)
            .unique()
            .sort()
            .alias("alternative_feature_ids")
        )
        scored = scored.join(alt, on="feature_id", how="left").with_columns(
            pl.col("alternative_feature_ids").fill_null(pl.lit([], dtype=pl.List(pl.Utf8)))
        )
    id_columns = [
        c
        for c in (
            "event_id",
            "aspect",
            "measurement_aspect",
            "group",
            "method_version",
            "feature_family",
            "family_version",
            "window_side",
            "window_nt",
        )
        if c in scored.columns
    ]
    scored = scored.with_columns(
        pl.struct(id_columns)
        .map_elements(_measurement_id, return_dtype=pl.Utf8)
        .alias("source_measurement_id")
    )
    for name, typ in LEDGER_SCHEMA.items():
        if name not in scored.columns:
            scored = scored.with_columns(pl.lit(None, dtype=typ).alias(name))
    return scored.select(list(LEDGER_SCHEMA)).cast(cast(Any, LEDGER_SCHEMA))


def validate_evidence_ledger(
    ledger: pl.DataFrame,
    feature_event: pl.DataFrame,
    events: pl.DataFrame,
) -> tuple[str, ...]:
    """Validate source-key reconciliation for one ledger partition."""
    errors: list[str] = []
    expected = (
        feature_event.filter(pl.col("role").is_in(["term", "elongation", "init"]))
        .select("feature_id", "event_id")
        .unique()
    )
    actual = ledger.select("feature_id", "event_id").unique()
    if expected.height != actual.height:
        errors.append(f"feature-event key count {actual.height} != {expected.height}")
    missing = expected.join(actual, on=["feature_id", "event_id"], how="anti")
    extra = actual.join(expected, on=["feature_id", "event_id"], how="anti")
    if missing.height:
        errors.append(f"missing feature-event keys: {missing.height}")
    if extra.height:
        errors.append(f"unexpected feature-event keys: {extra.height}")
    event_ids = set(events["event_id"].cast(pl.UInt64).to_list())
    ledger_event_ids = set(ledger["event_id"].to_list())
    if not ledger_event_ids <= event_ids:
        errors.append(
            f"ledger event IDs absent from event source: {len(ledger_event_ids - event_ids)}"
        )
    if ledger.filter(~pl.col("aspect").is_in(ASPECTS)).height:
        errors.append("unexpected ledger aspect")
    if ledger.filter(pl.col("signal_unit").is_null()).height:
        errors.append("null signal_unit")
    if ledger.filter(pl.col("n_feature_links") < 1).height:
        errors.append("non-positive feature-link count")
    return tuple(errors)


def build_partitioned_ledgers(
    feature_event_shards: Iterable[str | Path],
    event_shards: Iterable[str | Path],
    measurement_shards: Iterable[str | Path],
    output_dir: str | Path,
) -> dict[str, int]:
    """Build compact, resumable link and event-evidence shards.

    Candidate/path links are written once, while each measurement shard is
    joined to one unique event row and written independently. Shared evidence
    is therefore never copied once per candidate.
    """
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    for aspect in ASPECTS:
        (out / aspect / "links").mkdir(parents=True, exist_ok=True)
        (out / aspect / "evidence").mkdir(parents=True, exist_ok=True)
    event_by_name = {Path(p).name: Path(p) for p in event_shards}
    measurement_paths = [Path(p) for p in measurement_shards]

    def measurement_paths_for(events: pl.DataFrame) -> list[Path]:
        """Select score shards by chromosome when shards use ``chrom-part`` names."""
        chroms = {str(value) for value in events["chrom"].unique().to_list()}
        selected = [
            path
            for path in measurement_paths
            if any(path.stem.startswith(f"{chrom}-") for chrom in chroms)
        ]
        # Keep the primitive usable with arbitrary shard names.  In that case
        # the caller pays the full scan once per partition, but correctness is
        # preserved and the fallback is explicit.
        if selected:
            return selected
        if any("-" in path.stem for path in measurement_paths):
            return []
        return measurement_paths

    counts = {aspect: 0 for aspect in ASPECTS}
    counts["rows"] = 0
    for fe_path in sorted(Path(p) for p in feature_event_shards):
        link_destinations = {aspect: out / aspect / "links" / fe_path.name for aspect in ASPECTS}
        ev_path = event_by_name.get(fe_path.name)
        if ev_path is None:
            raise FileNotFoundError(f"no event shard for feature-event shard {fe_path.name}")
        fe = pl.read_parquet(fe_path)
        ev = pl.read_parquet(ev_path)
        link_ledger = build_evidence_ledger(fe, ev, pl.DataFrame())
        links_written = False
        for aspect in ASPECTS:
            if not link_destinations[aspect].exists():
                links_written = True
                link_ledger.filter(pl.col("aspect") == aspect).select(
                    "feature_id",
                    "event_id",
                    "aspect",
                    "role",
                    "block_rank",
                    "event_type",
                    "chrom",
                    "strand",
                    "event_start",
                    "event_end",
                    "event_phase",
                    "shared_event",
                    "n_feature_links",
                    "alternative_feature_ids",
                    "source_event_id",
                ).unique().write_parquet(link_destinations[aspect])
        if links_written:
            for aspect in ASPECTS:
                counts[aspect] += link_ledger.filter(pl.col("aspect") == aspect).height
            counts["rows"] += link_ledger.height

        event_links = (
            link_ledger.unique("event_id")
            .rename({"block_rank": "rank"})
            .with_columns(pl.col("event_phase").alias("phase"))
        )
        evidence_links = event_links.select("event_id", "role", "rank", "phase").with_columns(
            pl.col("event_id").cast(pl.Utf8).alias("feature_id")
        )
        evidence_metadata = event_links.select(
            "event_id", "shared_event", "n_feature_links", "alternative_feature_ids"
        )
        event_ids = event_links["event_id"].unique()
        covered_ids: set[int] = set()
        for measurement_path in measurement_paths_for(ev):
            family = measurement_path.parent.name.replace("=", "_")
            stem = f"{fe_path.stem}--{family}--{measurement_path.stem}.parquet"
            destinations = {aspect: out / aspect / "evidence" / stem for aspect in ASPECTS}
            if all(path.exists() for path in destinations.values()):
                for path in destinations.values():
                    covered_ids.update(
                        int(value)
                        for value in pl.read_parquet(path, columns=["event_id"])[
                            "event_id"
                        ].unique()
                    )
                continue
            measurements = pl.read_parquet(measurement_path).filter(
                pl.col("event_id").is_in(event_ids.implode())
            )
            if measurements.is_empty():
                continue
            matched_ids = measurements["event_id"].unique()
            covered_ids.update(int(value) for value in matched_ids)
            matched_links = evidence_links.filter(pl.col("event_id").is_in(matched_ids.implode()))
            evidence = build_evidence_ledger(matched_links, ev, measurements)
            evidence = (
                evidence.drop("feature_id")
                .with_columns(pl.lit(None, dtype=pl.Utf8).alias("feature_id"))
                .drop(["shared_event", "n_feature_links", "alternative_feature_ids"])
                .join(evidence_metadata, on="event_id", how="left")
            )
            for aspect in ASPECTS:
                evidence.filter(pl.col("aspect") == aspect).unique(
                    ["event_id", "source_measurement_id"]
                ).write_parquet(destinations[aspect])

        missing_ids = event_ids.filter(~event_ids.is_in(list(covered_ids)))
        if missing_ids.len():
            missing_name = f"{fe_path.stem}--missing.parquet"
            destinations = {aspect: out / aspect / "evidence" / missing_name for aspect in ASPECTS}
            if not all(path.exists() for path in destinations.values()):
                missing_links = evidence_links.filter(
                    pl.col("event_id").is_in(missing_ids.implode())
                )
                missing_evidence = build_evidence_ledger(missing_links, ev, pl.DataFrame())
                missing_evidence = (
                    missing_evidence.drop("feature_id")
                    .with_columns(pl.lit(None, dtype=pl.Utf8).alias("feature_id"))
                    .drop(["shared_event", "n_feature_links", "alternative_feature_ids"])
                    .join(evidence_metadata, on="event_id", how="left")
                )
                for aspect in ASPECTS:
                    missing_evidence.filter(pl.col("aspect") == aspect).write_parquet(
                        destinations[aspect]
                    )
    return counts
