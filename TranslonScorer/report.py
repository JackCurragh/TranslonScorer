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

import polars as pl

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
    group: str = "",
    tier: str = "",
    supported_frac_min: float = 0.5,
) -> pl.DataFrame:
    """Compose a per-translon summary from a scored-events DataFrame.

    Parameters
    ----------
    scores : output of score_events — must have
             columns event_id, aspect, eligibility, call, group, tier and
             (for composition) n_reads, metric.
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
    ``{aspect}_map_track_*`` when a mappability track was used, and
    ``{aspect}_confidence`` -- read-weighted mean of the per-event
    ``confidence`` column, docs/significance_testing_plan.md §6 -- when the
    scores carry one); plus ``total_reads`` (sum across the translon's
    events) and ``n_events``.
    """
    df = scores
    if group:
        df = df.filter(pl.col("group") == group)
    if tier:
        df = df.filter(pl.col("tier") == tier)

    if feature_event is None:
        return df

    return _compose_per_translon(df, feature_event, supported_frac_min)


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
        "confidence",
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

    has_confidence = "confidence" in scored.columns
    with_conf = pl.col("confidence").is_not_null()
    conf_reads = pl.col("n_reads").filter(with_conf).sum()
    confidence_aggs = (
        [
            # Read-weighted over the events that HAVE a confidence; events whose
            # lenses could not be evaluated are left out rather than counted as 0.
            pl.when(conf_reads > 0)
            .then((pl.col("confidence") * pl.col("n_reads")).filter(with_conf).sum() / conf_reads)
            .otherwise(None)
            .alias("confidence"),
        ]
        if has_confidence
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
            *confidence_aggs,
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
        if has_confidence:
            select_cols.append(pl.col("confidence").alias(f"{aspect}_confidence"))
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
