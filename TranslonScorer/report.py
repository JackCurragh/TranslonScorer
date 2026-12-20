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

from TranslonScorer.scoring import derived as _derived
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
    frame_composition: pl.DataFrame | None = None,
    frame_windows: pl.DataFrame | None = None,
    site_peak: pl.DataFrame | None = None,
    boundary_window: pl.DataFrame | None = None,
    dropoff_window: pl.DataFrame | None = None,
    feature_contention: pl.DataFrame | None = None,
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
    if report.is_empty():
        return report

    def _filter_meas(m: pl.DataFrame | None) -> pl.DataFrame | None:
        if m is None or m.is_empty():
            return None
        out_m = m
        if group and "group" in out_m.columns:
            out_m = out_m.filter(pl.col("group") == group)
        if tier and "tier" in out_m.columns:
            out_m = out_m.filter(pl.col("tier") == tier)
        return out_m if not out_m.is_empty() else None

    cif_f = _filter_meas(cif_fragments)
    if cif_f is not None:
        report = report.join(
            compose_exact_cif(df, feature_event, cif_f),
            on="feature_id",
            how="left",
        )

    fc = _filter_meas(frame_composition)
    fw = _filter_meas(frame_windows)
    if fc is not None:
        report = report.join(
            compose_frame_composition_summary(fc, feature_event, frame_windows=fw),
            on="feature_id",
            how="left",
        )
    if fw is not None:
        report = report.join(
            compose_frame_windows_summary(fw, feature_event),
            on="feature_id",
            how="left",
        )

    sp = _filter_meas(site_peak)
    if sp is not None:
        report = report.join(
            compose_site_peak_summary(sp, feature_event),
            on="feature_id",
            how="left",
        )

    bw = _filter_meas(boundary_window)
    if bw is not None:
        report = report.join(
            compose_boundary_window_summary(bw, feature_event),
            on="feature_id",
            how="left",
        )

    dw = _filter_meas(dropoff_window)
    if dw is not None:
        report = report.join(
            compose_dropoff_summary(dw, feature_event),
            on="feature_id",
            how="left",
        )

    if feature_contention is not None and not feature_contention.is_empty():
        report = report.join(
            compose_contention_summary(feature_contention),
            on="feature_id",
            how="left",
        )

    if (
        "contention_other_frame_overlap_nt" in report.columns
        and "elongation_clean_reads" in report.columns
        and "elongation_clean_in_frame" in report.columns
        and "elongation_bleed_adjusted_pif" in report.columns
    ):
        has_clean_support = (pl.col("elongation_clean_reads").fill_null(0.0) >= 20.0) & (
            pl.col("elongation_clean_in_frame").fill_null(0.0) >= 0.50
        )
        has_bleed_adj_support = pl.col("elongation_bleed_adjusted_pif").fill_null(0.0) >= 0.50
        report = report.with_columns(
            (
                (pl.col("contention_other_frame_overlap_nt").fill_null(0) > 0)
                & (~has_clean_support)
                & (~has_bleed_adj_support)
            ).alias("overlapping_frame_unresolved")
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
    for row in cif_fragments.filter(pl.col("feature_family") == "cif_block_fragment").iter_rows(
        named=True
    ):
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
        "boundary_evidence_state",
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
            *(
                [
                    pl.col("boundary_evidence_state")
                    .drop_nulls()
                    .first()
                    .alias("boundary_evidence_state")
                ]
                if "boundary_evidence_state" in scored.columns
                else []
            ),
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
        if "boundary_evidence_state" in scored.columns and aspect in ("init", "term"):
            select_cols.append(pl.col("boundary_evidence_state").alias(f"{aspect}_boundary_state"))
        a = per_aspect.filter(pl.col("aspect") == aspect).select(*select_cols)
        out = out.join(a, on="feature_id", how="left")

    # Cross-exon density & periodicity consistency (purely from elongation scores)
    exon_cons = _compose_exon_consistency(scored)
    if not exon_cons.is_empty():
        out = out.join(exon_cons, on="feature_id", how="left")

    return out.sort("feature_id")


def _compose_exon_consistency(scored: pl.DataFrame) -> pl.DataFrame:
    """Cross-exon density CV, min/median density ratio, and worst-exon periodicity."""
    if "n_codons" not in scored.columns:
        return pl.DataFrame(schema={"feature_id": pl.Utf8})
    elong = scored.filter(pl.col("aspect") == "elongation").with_columns(
        pl.when(pl.col("n_codons").is_not_null() & (pl.col("n_codons") > 0))
        .then(pl.col("n_reads").fill_null(0.0) / pl.col("n_codons").cast(pl.Float64))
        .otherwise(None)
        .alias("_density"),
        pl.when(pl.col("n_reads").fill_null(0.0) > 0.0)
        .then(pl.col("metric"))
        .otherwise(None)
        .alias("_active_metric"),
    )
    if elong.is_empty():
        return pl.DataFrame(schema={"feature_id": pl.Utf8})
    agg = elong.group_by("feature_id").agg(
        pl.col("_density").is_not_null().sum().alias("_n_blocks"),
        pl.col("_density").mean().alias("_mean_d"),
        pl.col("_density").std(ddof=0).alias("_std_d"),
        pl.col("_density").min().alias("_min_d"),
        pl.col("_density").median().alias("_med_d"),
        pl.col("_active_metric").min().alias("elongation_exon_min_periodicity"),
    )
    return agg.select(
        "feature_id",
        pl.when((pl.col("_n_blocks") >= 2) & (pl.col("_mean_d") > 0.0))
        .then(pl.col("_std_d") / pl.col("_mean_d"))
        .otherwise(None)
        .alias("elongation_exon_density_cv"),
        pl.when((pl.col("_n_blocks") >= 2) & (pl.col("_med_d") > 0.0))
        .then(pl.col("_min_d") / pl.col("_med_d"))
        .otherwise(None)
        .alias("elongation_exon_density_min_median_ratio"),
        "elongation_exon_min_periodicity",
    )


def _ratio_expr(num: pl.Expr, den: pl.Expr) -> pl.Expr:
    return pl.when(den > 0).then(num / den).otherwise(None)


def _compose_multi_exon_active_span(
    frame_windows: pl.DataFrame, feature_event: pl.DataFrame
) -> pl.DataFrame:
    """Vectorised transcript-order 5th–95th percentile active span for multi-exon ORFs."""
    fe = (
        feature_event.filter(pl.col("role") == "elongation")
        if "role" in feature_event.columns
        else feature_event
    )
    sort_cols = ["feature_id"] + ([c for c in ("rank", "event_id") if c in fe.columns])
    fw_cols = [
        "event_id",
        "window_n_codons",
        "window_candidate_frame_reads",
        "window_alt_frame_1_reads",
        "window_alt_frame_2_reads",
    ]
    if not all(c in frame_windows.columns for c in fw_cols):
        return pl.DataFrame(
            schema={
                "feature_id": pl.Utf8,
                "_me_start": pl.Float64,
                "_me_end": pl.Float64,
                "_me_span": pl.Float64,
            }
        )
    fw_dedup = frame_windows.select(fw_cols).unique(subset=["event_id"], keep="first")
    fe_sel = fe.select([c for c in ("feature_id", "event_id", "rank") if c in fe.columns])
    multi_ids = fe_sel.group_by("feature_id").len().filter(pl.col("len") >= 2).select("feature_id")
    if multi_ids.is_empty():
        return pl.DataFrame(
            schema={
                "feature_id": pl.Utf8,
                "_me_start": pl.Float64,
                "_me_end": pl.Float64,
                "_me_span": pl.Float64,
            }
        )
    joined = (
        fe_sel.join(multi_ids, on="feature_id", how="inner")
        .join(fw_dedup, on="event_id", how="inner")
        .sort(sort_cols)
    )
    if joined.is_empty():
        return pl.DataFrame(
            schema={
                "feature_id": pl.Utf8,
                "_me_start": pl.Float64,
                "_me_end": pl.Float64,
                "_me_span": pl.Float64,
            }
        )
    exploded = (
        joined.explode(
            [
                "window_n_codons",
                "window_candidate_frame_reads",
                "window_alt_frame_1_reads",
                "window_alt_frame_2_reads",
            ]
        )
        .filter(pl.col("window_n_codons").is_not_null() & (pl.col("window_n_codons") > 0))
        .with_columns(
            (
                pl.col("window_candidate_frame_reads").fill_null(0.0)
                + pl.col("window_alt_frame_1_reads").fill_null(0.0)
                + pl.col("window_alt_frame_2_reads").fill_null(0.0)
            ).alias("_w_reads"),
            pl.col("window_n_codons").cast(pl.Float64).alias("_w_cod"),
        )
        .with_columns(
            pl.col("_w_cod").cum_sum().over("feature_id").alias("_cum_cod_end"),
            pl.col("_w_reads").cum_sum().over("feature_id").alias("_cum_reads_end"),
            pl.col("_w_cod").sum().over("feature_id").alias("_tot_cod"),
            pl.col("_w_reads").sum().over("feature_id").alias("_tot_reads"),
        )
        .with_columns(
            (pl.col("_cum_cod_end") - pl.col("_w_cod")).alias("_cum_cod_start"),
            (pl.col("_cum_reads_end") - pl.col("_w_reads")).alias("_cum_reads_start"),
        )
    )

    def _interp_pos(q: float) -> pl.Expr:
        target = q * pl.col("_tot_reads")
        frac_in_win = (
            pl.when(pl.col("_w_reads") > 0.0)
            .then(((target - pl.col("_cum_reads_start")) / pl.col("_w_reads")).clip(0.0, 1.0))
            .otherwise(0.0)
        )
        return (pl.col("_cum_cod_start") + frac_in_win * pl.col("_w_cod")) / pl.col("_tot_cod")

    return (
        exploded.filter((pl.col("_tot_reads") > 0.0) & (pl.col("_tot_cod") > 0.0))
        .group_by("feature_id")
        .agg(
            _interp_pos(0.05)
            .filter(pl.col("_cum_reads_end") >= 0.05 * pl.col("_tot_reads"))
            .first()
            .alias("_me_start"),
            _interp_pos(0.95)
            .filter(pl.col("_cum_reads_end") >= 0.95 * pl.col("_tot_reads"))
            .first()
            .alias("_me_end"),
        )
        .with_columns(
            (pl.col("_me_end") - pl.col("_me_start"))
            .clip(lower_bound=0.0, upper_bound=1.0)
            .alias("_me_span")
        )
    )


def compose_frame_composition_summary(
    frame_composition: pl.DataFrame,
    feature_event: pl.DataFrame,
    *,
    frame_windows: pl.DataFrame | None = None,
) -> pl.DataFrame:
    """Per-feature codon breadth, expected-breadth ratio, profile shape,
    active-span tightness, exclusive-region PIF, and empirical +1/+2 bleed-adjusted signal."""
    fe = (
        (
            feature_event.filter(pl.col("role") == "elongation")
            if "role" in feature_event.columns
            else feature_event
        )
        .select(["feature_id", "event_id"])
        .unique()
    )
    whole = frame_composition.filter(pl.col("window_side") == "whole").unique(
        subset=["event_id"], keep="first"
    )
    if whole.is_empty() or fe.is_empty():
        return pl.DataFrame(schema={"feature_id": pl.Utf8})

    bleed = _derived.bleed_adjusted_signal(frame_composition).unique(
        subset=["event_id"], keep="first"
    )
    ev_tbl = whole.join(
        bleed.select(
            [
                "event_id",
                "clean_f0",
                "clean_total",
                "cont_f0",
                "cont_total",
                "expected_bleed_reads",
                "bleed_adjusted_in_frame_reads",
            ]
        ),
        on="event_id",
        how="left",
    )

    has_active = "active_span_start_frac" in ev_tbl.columns
    has_top5 = "top5pct_codon_reads" in ev_tbl.columns
    has_long_gaps = "n_codons_in_long_zero_gaps" in ev_tbl.columns

    joined = fe.join(ev_tbl, on="event_id", how="inner")
    if joined.is_empty():
        return pl.DataFrame(schema={"feature_id": pl.Utf8})

    aggs: list[pl.Expr] = [
        pl.len().alias("_n_fc_blocks"),
        pl.col("n_codons").fill_null(0).sum().cast(pl.Int64).alias("elongation_n_codons"),
        pl.col("n_codons_any").fill_null(0).sum().cast(pl.Int64).alias("elongation_n_codons_any"),
        pl.col("n_codons_candidate_frame")
        .fill_null(0)
        .sum()
        .cast(pl.Int64)
        .alias("elongation_n_codons_candidate_frame"),
        pl.col("candidate_frame_reads").fill_null(0.0).sum().alias("_tot_f0"),
        pl.col("alt_frame_1_reads").fill_null(0.0).sum().alias("_tot_a1"),
        pl.col("alt_frame_2_reads").fill_null(0.0).sum().alias("_tot_a2"),
        pl.col("total_reads").fill_null(0.0).sum().alias("_tot_reads"),
        pl.col("top_codon_reads").fill_null(0.0).max().alias("_max_top1"),
        pl.col("top3_codon_reads").fill_null(0.0).sum().alias("_sum_top3"),
        pl.col("longest_zero_signal_gap_codons")
        .fill_null(0)
        .max()
        .cast(pl.Int64)
        .alias("elongation_longest_zero_gap_codons"),
        pl.col("clean_f0").fill_null(0.0).sum().alias("_clean_f0"),
        pl.col("clean_total").fill_null(0.0).sum().alias("elongation_clean_reads"),
        pl.col("cont_f0").fill_null(0.0).sum().alias("_cont_f0"),
        pl.col("cont_total").fill_null(0.0).sum().alias("elongation_contended_reads"),
        pl.col("expected_bleed_reads")
        .fill_null(0.0)
        .sum()
        .alias("elongation_expected_bleed_reads"),
        pl.col("bleed_adjusted_in_frame_reads")
        .fill_null(0.0)
        .sum()
        .alias("elongation_bleed_adjusted_in_frame_reads"),
    ]
    if has_top5:
        aggs.append(pl.col("top5pct_codon_reads").fill_null(0.0).sum().alias("_sum_top5"))
    if has_long_gaps:
        aggs.append(pl.col("n_codons_in_long_zero_gaps").fill_null(0).sum().alias("_sum_long_gaps"))
    if has_active:
        aggs.extend(
            [
                pl.col("active_span_start_frac").first().alias("_se_start"),
                pl.col("active_span_end_frac").first().alias("_se_end"),
                pl.col("active_span_p05_p95_frac").first().alias("_se_span"),
            ]
        )

    feat = joined.group_by("feature_id").agg(*aggs)
    obs_b = _ratio_expr(
        pl.col("elongation_n_codons_candidate_frame").cast(pl.Float64),
        pl.col("elongation_n_codons").cast(pl.Float64),
    )
    exp_b = _derived.expected_codon_breadth_expr(pl.col("elongation_n_codons"), pl.col("_tot_f0"))
    removed_bleed = pl.min_horizontal("elongation_expected_bleed_reads", "_cont_f0")
    derived_exprs: list[pl.Expr] = [
        obs_b.alias("elongation_obs_breadth"),
        exp_b.alias("elongation_expected_breadth"),
        _ratio_expr(obs_b, exp_b).alias("elongation_obs_exp_breadth_ratio"),
        _ratio_expr(pl.col("_max_top1"), pl.col("_tot_reads")).alias("elongation_top_codon_frac"),
        _ratio_expr(pl.min_horizontal("_sum_top3", "_tot_reads"), pl.col("_tot_reads")).alias(
            "elongation_top3_codon_frac"
        ),
        (
            _ratio_expr(pl.col("_tot_f0"), pl.col("_tot_reads"))
            - _ratio_expr(pl.max_horizontal("_tot_a1", "_tot_a2"), pl.col("_tot_reads"))
        ).alias("elongation_candidate_minus_best_decoy"),
        _ratio_expr(pl.col("_clean_f0"), pl.col("elongation_clean_reads")).alias(
            "elongation_clean_in_frame"
        ),
        _ratio_expr(pl.col("_cont_f0"), pl.col("elongation_contended_reads")).alias(
            "elongation_identifiability"
        ),
        _ratio_expr(
            pl.col("elongation_bleed_adjusted_in_frame_reads"),
            (pl.col("_tot_reads") - removed_bleed).clip(lower_bound=0.0),
        ).alias("elongation_bleed_adjusted_pif"),
    ]
    if has_top5:
        derived_exprs.append(
            _ratio_expr(pl.min_horizontal("_sum_top5", "_tot_reads"), pl.col("_tot_reads")).alias(
                "elongation_top5pct_codon_frac"
            )
        )
    if has_long_gaps:
        derived_exprs.append(
            _ratio_expr(
                pl.col("_sum_long_gaps").cast(pl.Float64),
                pl.col("elongation_n_codons").cast(pl.Float64),
            ).alias("elongation_frac_body_in_long_gaps")
        )
    feat = feat.with_columns(*derived_exprs)

    if has_active:
        if frame_windows is not None and not frame_windows.is_empty():
            me_span = _compose_multi_exon_active_span(frame_windows, feature_event)
            feat = feat.join(me_span, on="feature_id", how="left").with_columns(
                pl.when(pl.col("_n_fc_blocks") == 1)
                .then(pl.col("_se_start"))
                .otherwise(pl.col("_me_start"))
                .alias("elongation_active_span_start_frac"),
                pl.when(pl.col("_n_fc_blocks") == 1)
                .then(pl.col("_se_end"))
                .otherwise(pl.col("_me_end"))
                .alias("elongation_active_span_end_frac"),
                pl.when(pl.col("_n_fc_blocks") == 1)
                .then(pl.col("_se_span"))
                .otherwise(pl.col("_me_span"))
                .alias("elongation_active_span_p05_p95_frac"),
            )
        else:
            feat = feat.with_columns(
                pl.when(pl.col("_n_fc_blocks") == 1)
                .then(pl.col("_se_start"))
                .otherwise(None)
                .alias("elongation_active_span_start_frac"),
                pl.when(pl.col("_n_fc_blocks") == 1)
                .then(pl.col("_se_end"))
                .otherwise(None)
                .alias("elongation_active_span_end_frac"),
                pl.when(pl.col("_n_fc_blocks") == 1)
                .then(pl.col("_se_span"))
                .otherwise(None)
                .alias("elongation_active_span_p05_p95_frac"),
            )

    drop_internal = [c for c in feat.columns if c.startswith("_")]
    return feat.drop(drop_internal)


def compose_frame_windows_summary(
    frame_windows: pl.DataFrame, feature_event: pl.DataFrame
) -> pl.DataFrame:
    """Per-feature local frame stability aggregated from 20-codon frame_windows."""
    fe = (
        (
            feature_event.filter(pl.col("role") == "elongation")
            if "role" in feature_event.columns
            else feature_event
        )
        .select(["feature_id", "event_id"])
        .unique()
    )
    stab = _derived.local_frame_stability(frame_windows).unique(subset=["event_id"], keep="first")
    joined = fe.join(stab, on="event_id", how="inner")
    if joined.is_empty():
        return pl.DataFrame(schema={"feature_id": pl.Utf8})
    return joined.group_by("feature_id").agg(
        pl.col("n_informative_windows")
        .fill_null(0)
        .sum()
        .cast(pl.Int64)
        .alias("elongation_n_informative_windows"),
        (
            (
                pl.col("fraction_candidate_dominant")
                * pl.col("n_informative_windows").cast(pl.Float64)
            ).sum()
            / pl.when(pl.col("n_informative_windows").sum() > 0)
            .then(pl.col("n_informative_windows").sum().cast(pl.Float64))
            .otherwise(None)
        ).alias("elongation_local_frame_dominant_frac"),
        (
            (
                pl.col("candidate_fraction_mean") * pl.col("n_informative_windows").cast(pl.Float64)
            ).sum()
            / pl.when(pl.col("n_informative_windows").sum() > 0)
            .then(pl.col("n_informative_windows").sum().cast(pl.Float64))
            .otherwise(None)
        ).alias("elongation_local_frame_mean"),
        pl.col("candidate_fraction_variance").mean().alias("elongation_local_frame_var"),
    )


def compose_site_peak_summary(
    site_peak: pl.DataFrame,
    feature_event: pl.DataFrame,
    *,
    window_nt: int = 30,
) -> pl.DataFrame:
    """Per-feature start/stop site-peak enrichment at reference window_nt (default 30 nt)."""
    sp = site_peak
    if "window_nt" in sp.columns:
        sp = sp.filter(pl.col("window_nt") == window_nt)
    if sp.is_empty():
        return pl.DataFrame(schema={"feature_id": pl.Utf8})
    enriched = _derived.site_peak_enrichment(sp)
    out = feature_event.select("feature_id").unique()

    for asp, extra_cols in (
        (
            "init",
            [
                pl.col("candidate_codon_signal").first().alias("init_site_peak_codon_signal"),
                pl.col("background_median_codon_signal").first().alias("init_site_peak_bg_median"),
                pl.col("log2_enrichment_over_median")
                .first()
                .alias("init_site_peak_enrichment_log2"),
                pl.col("candidate_rank").first().cast(pl.Int64).alias("init_site_peak_rank"),
                pl.col("max_codon_offset").first().cast(pl.Int64).alias("init_site_peak_offset"),
            ],
        ),
        (
            "term",
            [
                pl.col("candidate_codon_signal").first().alias("term_site_peak_codon_signal"),
                pl.col("background_median_codon_signal").first().alias("term_site_peak_bg_median"),
                pl.col("log2_enrichment_over_median")
                .first()
                .alias("term_site_peak_enrichment_log2"),
            ],
        ),
    ):
        sub = enriched.filter(pl.col("aspect") == asp).unique(subset=["event_id"], keep="first")
        if sub.is_empty():
            continue
        fe = (
            (
                feature_event.filter(pl.col("role") == asp)
                if "role" in feature_event.columns
                else feature_event
            )
            .select(["feature_id", "event_id"])
            .unique()
        )
        agg = fe.join(sub, on="event_id", how="inner").group_by("feature_id").agg(*extra_cols)
        out = out.join(agg, on="feature_id", how="left")
    return out


def compose_boundary_window_summary(
    boundary_window: pl.DataFrame, feature_event: pl.DataFrame
) -> pl.DataFrame:
    """Per-feature 5' step-up and 3' drop-off multi-scale boundary metrics & readthrough."""
    if boundary_window.is_empty():
        return pl.DataFrame(schema={"feature_id": pl.Utf8})
    bdc = _derived.boundary_density_change(boundary_window)
    rt = _derived.readthrough(boundary_window)
    sig_up = (
        boundary_window.filter((pl.col("window_side") == "upstream") & (pl.col("window_nt") == 30))
        .unique(subset=["event_id"], keep="first")
        .select("event_id", pl.col("signal").alias("_up_sig_30"))
    )
    sig_down = (
        boundary_window.filter(
            (pl.col("window_side") == "downstream") & (pl.col("window_nt") == 30)
        )
        .unique(subset=["event_id"], keep="first")
        .select("event_id", pl.col("signal").alias("_down_sig_30"))
    )

    out = feature_event.select("feature_id").unique()
    for asp, sign, prefix in (("init", 1.0, "init"), ("term", -1.0, "term")):
        fe = (
            (
                feature_event.filter(pl.col("role") == asp)
                if "role" in feature_event.columns
                else feature_event
            )
            .select(["feature_id", "event_id"])
            .unique()
        )
        if fe.is_empty():
            continue
        b9 = (
            bdc.filter(pl.col("window_nt") == 9)
            .unique(subset=["event_id"], keep="first")
            .select("event_id", (pl.col("log_density_change") * sign).alias("_step_9"))
        )
        b30 = (
            bdc.filter(pl.col("window_nt") == 30)
            .unique(subset=["event_id"], keep="first")
            .select(
                "event_id",
                (pl.col("log_density_change") * sign).alias("_step_30"),
                pl.col("candidate_frame_fraction_upstream").alias("_up_f0"),
                pl.col("candidate_frame_fraction_downstream").alias("_down_f0"),
                (pl.col("candidate_frame_change") * sign).alias("_delta_f0"),
            )
        )
        ev_df = fe.join(b9, on="event_id", how="left").join(b30, on="event_id", how="left")
        step_name = "rise" if asp == "init" else "drop"
        agg_exprs: list[pl.Expr] = [
            pl.col("_step_9").first().alias(f"{prefix}_{step_name}_9nt"),
            pl.col("_step_30").first().alias(f"{prefix}_{step_name}_30nt"),
            pl.col("_up_f0").first().alias(f"{prefix}_upstream_frame0_frac"),
            pl.col("_down_f0").first().alias(f"{prefix}_downstream_frame0_frac"),
            pl.col("_delta_f0").first().alias(f"{prefix}_frame0_delta_30nt"),
        ]
        if asp == "init":
            ev_df = ev_df.join(sig_up, on="event_id", how="left").join(
                sig_down, on="event_id", how="left"
            )
            agg_exprs.extend(
                [
                    pl.col("_up_sig_30").first().alias("init_upstream_signal_30nt"),
                    pl.col("_down_sig_30").first().alias("init_downstream_signal_30nt"),
                ]
            )
        else:
            rt30 = (
                rt.filter(pl.col("window_nt") == 30)
                .unique(subset=["event_id"], keep="first")
                .select("event_id", pl.col("candidate_frame_persistence").alias("_rt_30"))
            )
            ev_df = ev_df.join(rt30, on="event_id", how="left")
            agg_exprs.append(pl.col("_rt_30").first().alias("term_readthrough_persistence"))

        out = out.join(ev_df.group_by("feature_id").agg(*agg_exprs), on="feature_id", how="left")
    return out


def compose_dropoff_summary(
    dropoff_window: pl.DataFrame, feature_event: pl.DataFrame
) -> pl.DataFrame:
    """Per-feature Chothani drop-off from dropoff_window measurements."""
    if dropoff_window.is_empty():
        return pl.DataFrame(schema={"feature_id": pl.Utf8})
    fe = (
        (
            feature_event.filter(pl.col("role") == "term")
            if "role" in feature_event.columns
            else feature_event
        )
        .select(["feature_id", "event_id"])
        .unique()
    )
    do = (
        _derived.dropoff(dropoff_window)
        .unique(subset=["event_id"], keep="first")
        .select("event_id", pl.col("dropoff").alias("term_dropoff"))
    )
    return (
        fe.join(do, on="event_id", how="inner")
        .group_by("feature_id")
        .agg(pl.col("term_dropoff").first().alias("term_dropoff"))
    )


def compose_contention_summary(feature_contention: pl.DataFrame) -> pl.DataFrame:
    """Rename and enrich feature_contention with continuous unique/overlap fractions."""
    return feature_contention.select(
        "feature_id",
        pl.col("elongation_nt").alias("contention_elongation_nt"),
        pl.col("unique_nt").alias("contention_unique_nt"),
        pl.col("same_frame_overlap_nt").alias("contention_same_frame_overlap_nt"),
        pl.col("other_frame_overlap_nt").alias("contention_other_frame_overlap_nt"),
        _ratio_expr(
            pl.col("unique_nt").cast(pl.Float64), pl.col("elongation_nt").cast(pl.Float64)
        ).alias("contention_unique_frac"),
        _ratio_expr(
            pl.col("other_frame_overlap_nt").cast(pl.Float64),
            pl.col("elongation_nt").cast(pl.Float64),
        ).alias("contention_other_frame_frac"),
        pl.col("unique_segment_present").alias("contention_unique_segment_present"),
        pl.col("fully_contended_other_frame").alias("contention_fully_contended_other_frame"),
    )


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
