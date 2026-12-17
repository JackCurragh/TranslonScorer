"""Per-feature report composition — pure transform.

Consumes scored event DataFrames and assembles per-translon / per-feature
summary rows by joining the long-form event scores onto the translon→event
membership table (``feature_event`` from ``events.extract_events``).  No file
I/O; the caller writes parquet/JSON.

Why compose here: events are scored once and shared by many translons (≈78×
dedup). Composition fans the shared evidence back out so two isoforms sharing a
CDS exon get the *same* elongation score, never two contradictory ones.

Public API
----------
compose_report        — scored events [+ feature_event] → per-translon summary
compose_block_detail  — per-block CIF, preserved exactly (no aggregation)
"""

from __future__ import annotations

import json

import polars as pl

from TranslonScorer.scoring.primitives import compose_cif_fragments

_SUPPORTED = "SUPPORTED"
_AMBIGUOUS = "AMBIGUOUS"
_UNSUPPORTED = "UNSUPPORTED"
# An aspect none of whose events could be tested: never folded into UNSUPPORTED.
UNTESTABLE = "UNTESTABLE"

# Display order only — aspects not listed here still appear, sorted after these.
# Membership is discovered from the data, never fixed here, so a new scorer's
# aspect flows into the report with no change to this file.
_ASPECT_ORDER = ("init", "elongation", "term", "junction")


def _ordered_aspects(aspects: list[str]) -> list[str]:
    rank = {a: i for i, a in enumerate(_ASPECT_ORDER)}
    return sorted(aspects, key=lambda a: (rank.get(a, len(_ASPECT_ORDER)), a))


def compose_report(
    scores: pl.DataFrame,
    feature_event: pl.DataFrame | None = None,
    *,
    cif_fragments: pl.DataFrame | None = None,
    group: str = "",
    tier: str = "",
    supported_frac_min: float = 0.5,
) -> pl.DataFrame:
    """Compose a per-translon summary from a scored-events DataFrame.

    Parameters
    ----------
    scores : score rows with calls — the output of ``score_events`` passed
             through ``policy.apply_aspect_calls`` — with columns event_id,
             aspect, call, group, tier and (for composition) n_reads, metric.
    feature_event : translon→event membership (feature_id, event_id, role[,
             rank, phase]) from ``events.extract_events``.  When ``None`` the
             function preserves the legacy filter-only behaviour and returns the
             (optionally group/tier-filtered) scores unchanged.
    group  : filter to this group label (empty string = all groups).
    tier   : filter to this tier label (empty string = all tiers).
    supported_frac_min : a feature's ``{aspect}_call`` is SUPPORTED when at least
             this fraction of the aspect's events are individually SUPPORTED.

    Returns
    -------
    When ``feature_event`` is None: the filtered long-form scores.
    Otherwise: one row per ``feature_id`` with, for **every** aspect present in
    ``scores``, the four-state ``{aspect}_call`` (SUPPORTED | AMBIGUOUS |
    UNSUPPORTED | UNTESTABLE), its event counts and
    ``{aspect}_untestable_reason``, ``{aspect}_metric``,
    ``{aspect}_n_reads`` and ``{aspect}_supported_frac`` (plus
    ``{aspect}_map_track_*`` when a mappability track was used); plus
    ``total_reads`` (sum across the translon's events) and ``n_events``.
    """
    df = scores
    if group:
        df = df.filter(pl.col("group") == group)
    if tier:
        df = df.filter(pl.col("tier") == tier)

    if feature_event is None:
        return df
    if "call" not in df.columns:
        raise ValueError(
            "scores carry no calls: apply an aspect-call policy first "
            "(policy.apply_aspect_calls) — the scorer itself never makes calls"
        )
    report = _compose_per_translon(df, feature_event, supported_frac_min)
    if cif_fragments is not None and not report.is_empty():
        report = report.join(
            compose_exact_cif(df, feature_event, cif_fragments),
            on="feature_id",
            how="left",
        )
    return report


def compose_exact_cif(
    scores: pl.DataFrame,
    feature_event: pl.DataFrame,
    cif_fragments: pl.DataFrame,
) -> pl.DataFrame:
    """Compose exact transcript CIF from ranked block fragments when complete.

    This is deliberately a report-stage operation. The scorer stores one compact
    fragment per elongation event; this function joins those rows to each
    feature's ranked block membership, composes codons in transcript order, and
    refuses to label a partial join as exact. Shared genomic events may occur at
    different ranks for different isoforms, so composition is repeated per
    ``feature_id`` without copying nucleotide vectors.
    """
    result_schema = {
        "feature_id": pl.Utf8,
        "elongation_cif_exact": pl.Float64,
        "elongation_cif_exact_status": pl.Utf8,
        "elongation_cif_exact_n_blocks": pl.Int64,
    }
    if cif_fragments.is_empty() or "fragment_json" not in cif_fragments.columns:
        return pl.DataFrame(schema=result_schema)

    elongation_ids = {
        int(value)
        for value in scores.filter(pl.col("aspect") == "elongation")["event_id"].to_list()
    }
    if not elongation_ids:
        return pl.DataFrame(schema=result_schema)

    fragments: dict[int, dict] = {}
    for row in cif_fragments.filter(
        pl.col("feature_family") == "cif_block_fragment"
    ).iter_rows(named=True):
        event_id = int(row["event_id"])
        if event_id not in elongation_ids or event_id in fragments:
            continue
        payload = row.get("fragment_json")
        if payload:
            fragments[event_id] = json.loads(str(payload))

    rows: list[dict] = []
    for feature_key, members in feature_event.filter(
        pl.col("event_id").is_in(list(elongation_ids))
    ).group_by("feature_id", maintain_order=True):
        feature_id = feature_key[0] if isinstance(feature_key, tuple) else feature_key
        sort_cols = [c for c in ("rank", "event_id") if c in members.columns]
        ordered = members.sort(sort_cols) if sort_cols else members
        event_ids = [int(value) for value in ordered["event_id"].to_list()]
        available = [fragments[event_id] for event_id in event_ids if event_id in fragments]
        if len(available) != len(event_ids):
            rows.append(
                {
                    "feature_id": feature_id,
                    "elongation_cif_exact": None,
                    "elongation_cif_exact_status": "INCOMPLETE",
                    "elongation_cif_exact_n_blocks": len(available),
                }
            )
            continue
        exact = compose_cif_fragments(available)
        rows.append(
            {
                "feature_id": feature_id,
                "elongation_cif_exact": exact,
                "elongation_cif_exact_status": (
                    "COMPOSED" if exact is not None else "NO_COMPLETE_CODON"
                ),
                "elongation_cif_exact_n_blocks": len(available),
            }
        )
    return pl.DataFrame(rows, schema=result_schema) if rows else pl.DataFrame(schema=result_schema)


def _aspect_state(supported_frac_min: float) -> pl.Expr:
    """Four-state aspect verdict from its event counts (see _compose_per_translon)."""
    testable = pl.col("n_testable")
    return (
        pl.when(testable == 0)
        .then(pl.lit(UNTESTABLE))
        .when(pl.col("n_supported") >= supported_frac_min * testable)
        .then(pl.lit(_SUPPORTED))
        .when((pl.col("n_supported") + pl.col("n_ambiguous")) >= supported_frac_min * testable)
        .then(pl.lit(_AMBIGUOUS))
        .otherwise(pl.lit(_UNSUPPORTED))
    )


def _compose_per_translon(
    scores: pl.DataFrame,
    feature_event: pl.DataFrame,
    supported_frac_min: float = 0.5,
) -> pl.DataFrame:
    """Join scores onto translon membership and aggregate to one row/translon.

    Each aspect gets one of four states, with the event counts behind it
    (docs/evidence_architecture.md §32):

      UNTESTABLE   none of the aspect's events could be tested (every call
                   null); ``{aspect}_untestable_reason`` says why.
      SUPPORTED    at least ``supported_frac_min`` of its testable events are
                   SUPPORTED.
      AMBIGUOUS    not SUPPORTED, but SUPPORTED + AMBIGUOUS events reach it.
      UNSUPPORTED  otherwise.

    Untestable events never count against an aspect: fractions are over
    testable events only, and the counts (``n_events``, ``n_testable``,
    ``n_supported``, ``n_ambiguous``, ``n_unsupported``) are kept so any other
    rule can be applied later. Events in ``feature_event`` with no score row
    at all are counted in ``n_events_unscored``.
    """
    score_cols = [
        "event_id",
        "aspect",
        "call",
        "eligibility",
        "n_reads",
        "metric",
        "map_track_mean",
        "map_track_low",
        "cif",
        "n_codons",
        "unavailable_reason",
    ]
    have = [c for c in score_cols if c in scores.columns]
    joined = feature_event.select(["feature_id", "event_id"]).join(
        scores.select(have), on="event_id", how="left"
    )
    if joined.is_empty():
        return pl.DataFrame(schema={"feature_id": pl.Utf8})
    if "unavailable_reason" not in joined.columns:
        joined = joined.with_columns(pl.lit(None, dtype=pl.Utf8).alias("unavailable_reason"))

    totals = joined.group_by("feature_id").agg(
        pl.col("n_reads").sum().alias("total_reads"),
        pl.col("event_id").n_unique().alias("n_events"),
        pl.col("aspect").is_null().sum().alias("n_events_unscored"),
    )
    scored = joined.filter(pl.col("aspect").is_not_null())

    has_map_track = "map_track_mean" in scored.columns
    map_track_aggs = (
        [
            # Unweighted mean (NOT read-weighted like `metric`): read-weighting
            # would wash out the signal for exactly the zero/low-read events
            # this annotation exists to explain.
            pl.col("map_track_mean").mean().alias("map_track_mean"),
            # True if ANY contributing event was individually flagged low.
            pl.col("map_track_low").any().alias("map_track_low"),
        ]
        if has_map_track
        else []
    )

    has_cif = "cif" in scored.columns
    cif_aggs = (
        [
            # Codon-count-weighted, NOT read-weighted like `metric` — CIF's
            # denominator is codons. Still an approximation: the exact
            # translon-level CIF needs codons concatenated across blocks in
            # transcript order (see compose_block_detail).
            pl.when(pl.col("n_codons").sum() > 0)
            .then((pl.col("cif") * pl.col("n_codons")).sum() / pl.col("n_codons").sum())
            .otherwise(None)
            .alias("cif_approx"),
        ]
        if has_cif
        else []
    )

    untestable_reason = (
        pl.when(pl.col("call").is_null())
        .then(pl.col("unavailable_reason").fill_null("insufficient_reads"))
        .drop_nulls()
        .mode()
        .sort()
        .first()
        .alias("untestable_reason")
    )
    per_aspect = (
        scored.group_by(["feature_id", "aspect"])
        .agg(
            pl.len().alias("n_events"),
            pl.col("call").is_not_null().sum().alias("n_testable"),
            (pl.col("call") == _SUPPORTED).fill_null(False).sum().alias("n_supported"),
            (pl.col("call") == _AMBIGUOUS).fill_null(False).sum().alias("n_ambiguous"),
            (pl.col("call") == _UNSUPPORTED).fill_null(False).sum().alias("n_unsupported"),
            pl.col("n_reads").sum().alias("n_reads"),
            (
                (pl.col("metric") * pl.col("n_reads")).sum()
                / pl.when(pl.col("n_reads").sum() > 0).then(pl.col("n_reads").sum()).otherwise(None)
            ).alias("metric"),
            untestable_reason,
            *map_track_aggs,
            *cif_aggs,
        )
        .with_columns(
            pl.when(pl.col("n_testable") > 0)
            .then(pl.col("n_supported") / pl.col("n_testable"))
            .otherwise(None)
            .alias("supported_frac"),
            _aspect_state(supported_frac_min).alias("state"),
        )
    )

    out = totals
    for aspect in _ordered_aspects(per_aspect["aspect"].unique().to_list()):
        select_cols: list = [
            "feature_id",
            pl.col("state").alias(f"{aspect}_call"),
            pl.col("metric").alias(f"{aspect}_metric"),
            pl.col("n_reads").alias(f"{aspect}_n_reads"),
            pl.col("supported_frac").alias(f"{aspect}_supported_frac"),
            pl.col("n_events").alias(f"{aspect}_n_events"),
            pl.col("n_testable").alias(f"{aspect}_n_testable"),
            pl.col("n_supported").alias(f"{aspect}_n_supported"),
            pl.col("n_ambiguous").alias(f"{aspect}_n_ambiguous"),
            pl.col("n_unsupported").alias(f"{aspect}_n_unsupported"),
            pl.col("untestable_reason").alias(f"{aspect}_untestable_reason"),
        ]
        if has_map_track:
            select_cols += [
                pl.col("map_track_mean").alias(f"{aspect}_map_track_mean"),
                pl.col("map_track_low").alias(f"{aspect}_map_track_low"),
            ]
        if has_cif and aspect == "elongation":
            select_cols.append(pl.col("cif_approx").alias(f"{aspect}_cif_approx"))
        a = per_aspect.filter(pl.col("aspect") == aspect).select(*select_cols)
        out = out.join(a, on="feature_id", how="left")

    return out.sort("feature_id")


def compose_group_consistency(
    scores: pl.DataFrame,
    feature_event: pl.DataFrame,
    *,
    supported_frac_min: float = 0.5,
) -> pl.DataFrame:
    """Per translon and aspect, across profile groups (the clusters at its
    locus): how many groups there are, how many could test the aspect, and how
    many support it — ``{aspect}_n_cluster_groups``,
    ``{aspect}_n_cluster_groups_testable``, ``{aspect}_n_cluster_groups_supported``.

    Each group's aspect state uses the same four-state rule as the report, so
    "supported in 1 of 3 clusters" and "supported everywhere it could be
    tested" are distinguishable (docs/evidence_architecture.md §25, §26).
    """
    joined = feature_event.select(["feature_id", "event_id"]).join(
        scores.select(["event_id", "group", "aspect", "call"]), on="event_id"
    )
    if joined.is_empty():
        return pl.DataFrame(schema={"feature_id": pl.Utf8})
    per_group = (
        joined.group_by(["feature_id", "group", "aspect"])
        .agg(
            pl.col("call").is_not_null().sum().alias("n_testable"),
            (pl.col("call") == _SUPPORTED).fill_null(False).sum().alias("n_supported"),
            (pl.col("call") == _AMBIGUOUS).fill_null(False).sum().alias("n_ambiguous"),
        )
        .with_columns(_aspect_state(supported_frac_min).alias("state"))
    )
    per_aspect = per_group.group_by(["feature_id", "aspect"]).agg(
        pl.len().alias("n_groups"),
        (pl.col("state") != UNTESTABLE).sum().alias("n_groups_testable"),
        (pl.col("state") == _SUPPORTED).sum().alias("n_groups_supported"),
    )
    out = joined.select("feature_id").unique()
    for aspect in _ordered_aspects(per_aspect["aspect"].unique().to_list()):
        out = out.join(
            per_aspect.filter(pl.col("aspect") == aspect).select(
                "feature_id",
                pl.col("n_groups").alias(f"{aspect}_n_cluster_groups"),
                pl.col("n_groups_testable").alias(f"{aspect}_n_cluster_groups_testable"),
                pl.col("n_groups_supported").alias(f"{aspect}_n_cluster_groups_supported"),
            ),
            on="feature_id",
            how="left",
        )
    return out.sort("feature_id")


def compose_block_detail(
    scores: pl.DataFrame,
    feature_event: pl.DataFrame,
) -> pl.DataFrame:
    """Per-block CIF, preserved exactly — one row per (feature_id, event_id)
    elongation block, no aggregation.

    The companion to `_compose_per_translon`'s codon-weighted
    `elongation_cif_approx`: this is the un-collapsed data that approximation
    is built from, kept around because "belief in a translon is an
    assessment over the set of blocks it claims" (scoring_model.md) and a
    single weighted number can't carry that — a translon with one clean
    block and one scrambled block looks identical, in the composite, to one
    with two mediocre blocks.

    `feature_event`'s `rank` column (`translation_block_rank`, from
    `events.extract_events`) gives block order for free when present.

    Returns columns `feature_id, event_id[, rank], n_codons, cif`, one row
    per elongation event a translon claims, sorted by feature then block
    order.
    """
    elong = scores.filter(pl.col("aspect") == "elongation").select(
        [c for c in ("event_id", "cif", "n_codons") if c in scores.columns]
    )
    has_rank = "rank" in feature_event.columns
    fe_cols = ["feature_id", "event_id"] + (["rank"] if has_rank else [])
    joined = feature_event.select(fe_cols).join(elong, on="event_id", how="inner")
    sort_cols = ["feature_id"] + (["rank"] if has_rank else []) + ["event_id"]
    return joined.sort(sort_cols)
