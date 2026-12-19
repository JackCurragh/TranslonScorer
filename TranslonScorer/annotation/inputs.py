"""Adapters from TranslonScorer evidence stores to strategy inputs.

Strategies deliberately know nothing about event-store layout.  This module is
the small bridge from canonical ``events``/``feature_event``/score rows to the
per-locus candidate and metric tables accepted by :mod:`.strategies`.
"""

from __future__ import annotations

import json
import math
from statistics import median
from typing import Any

import polars as pl

from TranslonScorer.coverage.profile_groups import loci_for_events


def _periodicity_delta(evidence: Any) -> float | None:
    """Return the median stored boundary periodicity delta, if available."""
    if not evidence:
        return None
    try:
        value = json.loads(evidence) if isinstance(evidence, str) else evidence
    except (TypeError, json.JSONDecodeError):
        return None
    axes = value.get("boundary_axes_by_flank", {}) if isinstance(value, dict) else {}
    values = []
    for axis in axes.values() if isinstance(axes, dict) else []:
        delta = axis.get("periodicity_delta") if isinstance(axis, dict) else None
        if isinstance(delta, (int, float)) and math.isfinite(float(delta)):
            values.append(float(delta))
    return float(median(values)) if values else None


def _empty_candidates() -> pl.DataFrame:
    return pl.DataFrame(
        schema={
            "locus_id": pl.Utf8,
            "candidate_id": pl.Utf8,
            "feature_id": pl.Utf8,
            "candidate_start": pl.Int64,
            "candidate_end": pl.Int64,
        }
    )


def _empty_metrics() -> pl.DataFrame:
    return pl.DataFrame(
        schema={
            "candidate_id": pl.Utf8,
            "density_delta": pl.Float64,
            "periodicity_delta": pl.Float64,
            "init_density_delta": pl.Float64,
            "term_density_delta": pl.Float64,
            "init_periodicity_delta": pl.Float64,
            "term_periodicity_delta": pl.Float64,
        }
    )


def candidate_tables_from_evidence(
    events: pl.DataFrame,
    feature_event: pl.DataFrame,
    scores: pl.DataFrame,
    *,
    event_tests: pl.DataFrame | None = None,
    group: str | None = None,
    tier: str | None = None,
) -> tuple[pl.DataFrame, pl.DataFrame]:
    """Build candidate and metric tables from canonical scorer outputs.

    A candidate is one ``feature_id``.  Its locus is derived from the merged
    candidate spans using the same geometry used by profile clustering.  The
    default density and periodicity columns describe the candidate's ``init``
    event; the aspect-specific columns retain the corresponding ``term``
    values for strategies that want both boundaries.

    This is an adapter, not an annotation policy: it only reshapes stored
    evidence and does not use truth or decide which candidate is correct.
    """
    required_events = {"event_id", "chrom", "strand", "start", "end"}
    required_links = {"feature_id", "event_id", "role"}
    missing = (required_events - set(events.columns)) | (
        required_links - set(feature_event.columns)
    )
    if missing:
        raise ValueError(f"missing evidence columns: {', '.join(sorted(missing))}")

    event_loci = loci_for_events(events, feature_event)
    links = feature_event.filter(pl.col("role").is_in(["init", "term", "elongation"])).join(
        events.select("event_id", "start", "end"), on="event_id", how="left"
    )
    links = links.join(event_loci.select("event_id", "locus_id"), on="event_id", how="left")
    links = links.filter(pl.col("locus_id").is_not_null())
    if links.is_empty():
        return _empty_candidates(), _empty_metrics()

    candidates = (
        links.group_by("feature_id")
        .agg(
            pl.col("locus_id").first(),
            pl.col("start").min().alias("candidate_start"),
            pl.col("end").max().alias("candidate_end"),
        )
        .with_columns(
            pl.col("feature_id").cast(pl.Utf8).alias("candidate_id"),
            pl.col("feature_id").cast(pl.Utf8),
        )
        .select("locus_id", "candidate_id", "feature_id", "candidate_start", "candidate_end")
        .sort(["locus_id", "candidate_id"])
    )

    score_rows = scores
    if group is not None and "group" in score_rows.columns:
        score_rows = score_rows.filter(pl.col("group") == group)
    if tier is not None and "tier" in score_rows.columns:
        score_rows = score_rows.filter(pl.col("tier") == tier)
    if score_rows.is_empty() or "event_id" not in score_rows.columns:
        return candidates, _empty_metrics()

    score_rows = score_rows.with_columns(pl.col("event_id").cast(pl.UInt64))
    joined = links.select("feature_id", "event_id", "role").join(
        score_rows.select(
            [
                c
                for c in (
                    "event_id",
                    "aspect",
                    "metric",
                    "n_reads",
                    "evidence",
                    "unavailable_reason",
                )
                if c in score_rows.columns
            ]
        ),
        on="event_id",
        how="left",
    )
    if event_tests is not None and not event_tests.is_empty():
        test_columns = [
            c
            for c in (
                "event_id",
                "density_effect",
                "periodicity_effect",
                "density_p_value",
                "density_test_status",
                "periodicity_p_value",
                "periodicity_test_status",
            )
            if c in event_tests.columns
        ]
        if len(test_columns) > 1:
            joined = joined.join(event_tests.select(test_columns), on="event_id", how="left")

    per_feature: dict[str, dict[str, dict[str, Any]]] = {}
    feature_order: list[str] = []
    for rec in joined.iter_rows(named=True):
        fid = str(rec["feature_id"])
        role = str(rec["role"])
        bucket = per_feature.get(fid)
        if bucket is None:
            bucket = {}
            per_feature[fid] = bucket
            feature_order.append(fid)
        if role in ("init", "term") and role not in bucket:
            bucket[role] = rec

    rows: list[dict[str, Any]] = []
    for fid in feature_order:
        bucket = per_feature[fid]
        row: dict[str, Any] = {"candidate_id": fid}
        for aspect, prefix in (("init", "init"), ("term", "term")):
            score = bucket.get(aspect)
            if score is None:
                row[f"{prefix}_density_delta"] = None
                row[f"{prefix}_periodicity_delta"] = None
                row[f"{prefix}_density_test_p"] = None
                row[f"{prefix}_density_test_status"] = None
                row[f"{prefix}_periodicity_test_p"] = None
                row[f"{prefix}_periodicity_test_status"] = None
                continue
            row[f"{prefix}_density_delta"] = score.get("metric")
            pdelta = _periodicity_delta(score.get("evidence"))
            if pdelta is None:
                pdelta = score.get("periodicity_effect")
            row[f"{prefix}_periodicity_delta"] = pdelta
            row[f"{prefix}_density_test_p"] = score.get("density_p_value")
            row[f"{prefix}_density_test_status"] = score.get("density_test_status")
            row[f"{prefix}_periodicity_test_p"] = score.get("periodicity_p_value")
            row[f"{prefix}_periodicity_test_status"] = score.get("periodicity_test_status")
        row["density_delta"] = row["init_density_delta"]
        row["periodicity_delta"] = row["init_periodicity_delta"]
        row["density_test_p"] = row["init_density_test_p"]
        row["density_test_status"] = row["init_density_test_status"]
        row["periodicity_test_p"] = row["init_periodicity_test_p"]
        row["periodicity_test_status"] = row["init_periodicity_test_status"]
        rows.append(row)

    metrics = pl.DataFrame(rows) if rows else _empty_metrics()
    return candidates, metrics
