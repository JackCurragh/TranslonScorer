"""Aspect-call policy: versioned cut-offs applied to stored evidence.

The scorer measures and never decides (docs/evidence_architecture.md §5, §9,
§28). Calls are made here, from score rows that are already in the store, by a
named and versioned policy — so a cut-off can change without rescoring, and a
report says which policy made its calls (§32).

This is the one rule the per-translon report needs: for each scored event, is
there enough information for this policy (``eligibility``), and if so, is the
aspect SUPPORTED, AMBIGUOUS or UNSUPPORTED (``call``), with ``call_reason``
saying which branch decided. The cut-offs are those of ``ScoreThresholds`` v2,
unchanged, so every call is the same as when the scorer made it.

Public API
----------
AspectCallPolicy    — the cut-offs, with a name and version
apply_aspect_calls  — score rows → the same rows with eligibility, call, call_reason,
                      map_track_low, policy and policy_version
decide              — one raw evidence dict → {eligibility, call, call_reason}
"""

from __future__ import annotations

import json
from dataclasses import dataclass

import polars as pl

from TranslonScorer.scoring.boundary import summarize_boundary_evidence

# Boundary window sizes whose periodicity tests can resolve a borderline step.
FLANKS = (9, 18, 30, 60)

_ELIGIBLE, _INSUFFICIENT = "ELIGIBLE", "INSUFFICIENT"

# call_reason -> (eligibility, call)
_OUTCOMES = {
    "unavailable": (_INSUFFICIENT, None),
    "below_min_reads": (_INSUFFICIENT, None),
    "too_few_spanning_reads": (_INSUFFICIENT, None),
    "no_rule_for_aspect": (None, None),
    "step_at_threshold": (_ELIGIBLE, "SUPPORTED"),
    "borderline_step_periodic": (_ELIGIBLE, "SUPPORTED"),
    "borderline_step": (_ELIGIBLE, "AMBIGUOUS"),
    "no_step": (_ELIGIBLE, "UNSUPPORTED"),
    "in_frame_and_broad": (_ELIGIBLE, "SUPPORTED"),
    "contended_attribution": (_ELIGIBLE, "AMBIGUOUS"),
    "low_in_frame": (_ELIGIBLE, "UNSUPPORTED"),
    "low_breadth": (_ELIGIBLE, "UNSUPPORTED"),
    "confident_spanning": (_ELIGIBLE, "SUPPORTED"),
    "short_overhang_spanning": (_ELIGIBLE, "AMBIGUOUS"),
}


@dataclass(frozen=True)
class AspectCallPolicy:
    """Cut-offs for per-event aspect calls. Versioned independently of the
    measurements they read (§23): a new cut-off is a new policy version, never
    a rescore."""

    name: str = "aspect_calls"
    version: str = "v2"
    min_reads: float = 20.0  # init, elongation, term: reads needed for any call
    init_rise: float = 1.0  # log2 density change into the body for SUPPORTED
    term_drop: float = 1.0  # log2 density drop out of the body for SUPPORTED
    elong_in_frame: float = 0.5  # candidate-frame fraction (uncontended where possible)
    elong_breadth: float = 0.2  # fraction of codons with candidate-frame signal
    elong_identifiability: float = 0.5  # contended reads in the candidate frame; below → AMBIGUOUS
    junc_min_spanning: float = 20.0  # spanning reads (confident → SUPPORTED, any → AMBIGUOUS)
    # A borderline step (0 < change < cut-off) is SUPPORTED when at least this
    # fraction of window sizes has a significant codon-position-1 gain.
    periodicity_alpha: float = 0.05
    periodicity_min_agree_frac: float = 0.5
    mappability_low: float = 0.5  # map_track_mean below this → map_track_low (a flag, never a gate)


def _evidence_float(scores: pl.DataFrame, path: str) -> pl.Expr:
    if "evidence" not in scores.columns:
        return pl.lit(None, dtype=pl.Float64)
    return pl.col("evidence").str.json_path_match(path).cast(pl.Float64, strict=False)


def _call_reason(scores: pl.DataFrame, policy: AspectCallPolicy) -> pl.Expr:
    aspect = pl.col("aspect")
    n = pl.col("n_reads").fill_null(0.0)
    metric = pl.col("metric")
    unavailable = (
        pl.col("unavailable_reason").is_not_null()
        if "unavailable_reason" in scores.columns
        else pl.lit(False)
    )

    p_vals = [
        _evidence_float(scores, f"$.boundary_axes_by_flank['{flank}'].periodicity_p")
        for flank in FLANKS
    ]
    n_tested = pl.sum_horizontal([p.is_not_null().cast(pl.Int32) for p in p_vals])
    n_significant = pl.sum_horizontal(
        [(p < policy.periodicity_alpha).fill_null(False).cast(pl.Int32) for p in p_vals]
    )
    periodic = (n_tested > 0) & (
        n_significant >= policy.periodicity_min_agree_frac * n_tested.cast(pl.Float64)
    )
    step_cut = pl.when(aspect == "init").then(policy.init_rise).otherwise(policy.term_drop)
    step = (
        pl.when(n < policy.min_reads)
        .then(pl.lit("below_min_reads"))
        .when(metric.is_null())
        .then(pl.lit("unavailable"))
        .when(metric >= step_cut)
        .then(pl.lit("step_at_threshold"))
        .when(metric <= 0)
        .then(pl.lit("no_step"))
        .when(periodic)
        .then(pl.lit("borderline_step_periodic"))
        .otherwise(pl.lit("borderline_step"))
    )

    identifiability = _evidence_float(scores, "$.identifiability")
    breadth = _evidence_float(scores, "$.breadth")
    elongation = (
        pl.when(n < policy.min_reads)
        .then(pl.lit("below_min_reads"))
        .when(identifiability < policy.elong_identifiability)
        .then(pl.lit("contended_attribution"))
        .when(metric.is_null())
        .then(pl.lit("unavailable"))
        .when(metric < policy.elong_in_frame)
        .then(pl.lit("low_in_frame"))
        .when(breadth.is_null())
        .then(pl.lit("unavailable"))
        .when(breadth >= policy.elong_breadth)
        .then(pl.lit("in_frame_and_broad"))
        .otherwise(pl.lit("low_breadth"))
    )

    junction = (
        pl.when(metric >= policy.junc_min_spanning)
        .then(pl.lit("confident_spanning"))
        .when(n >= policy.junc_min_spanning)
        .then(pl.lit("short_overhang_spanning"))
        .otherwise(pl.lit("too_few_spanning_reads"))
    )

    return (
        pl.when(unavailable)
        .then(pl.lit("unavailable"))
        .when(aspect.is_in(["init", "term"]))
        .then(step)
        .when(aspect == "elongation")
        .then(elongation)
        .when(aspect == "junction")
        .then(junction)
        .otherwise(pl.lit("no_rule_for_aspect"))
    )


def apply_aspect_calls(
    scores: pl.DataFrame, policy: AspectCallPolicy = AspectCallPolicy()
) -> pl.DataFrame:
    """Score rows → the same rows with the policy's ``eligibility``, ``call``
    and ``call_reason``, ``map_track_low`` (from ``map_track_mean``), and the
    ``policy`` / ``policy_version`` that made them. Any calls already on the
    rows (stores written before calls left the scorer) are replaced: the policy
    is the authority, never a stored call.

    Needs ``aspect``, ``n_reads`` and ``metric``; reads ``unavailable_reason``
    and the ``evidence`` JSON when present.
    """
    stale = [c for c in ("eligibility", "call", "call_reason", "confidence") if c in scores.columns]
    out = scores.drop(stale).with_columns(_call_reason(scores, policy).alias("call_reason"))
    out = out.with_columns(
        pl.col("call_reason")
        .replace_strict({k: v[0] for k, v in _OUTCOMES.items()}, return_dtype=pl.Utf8)
        .alias("eligibility"),
        pl.col("call_reason")
        .replace_strict({k: v[1] for k, v in _OUTCOMES.items()}, return_dtype=pl.Utf8)
        .alias("call"),
        pl.lit(policy.name).alias("policy"),
        pl.lit(policy.version).alias("policy_version"),
    )
    # Keep the multi-scale evidence summary separate from the aspect call.
    # It is derived from the stored evidence and never replaces raw metrics or
    # changes the existing call thresholds.
    if "evidence" in out.columns:
        out = out.with_columns(
            pl.when(pl.col("aspect").is_in(["init", "term"]))
            .then(
                pl.col("evidence").map_elements(
                    lambda value: summarize_boundary_evidence(json.loads(value) if value else {}),
                    return_dtype=pl.Struct(
                        [
                            pl.Field("boundary_evidence_state", pl.Utf8),
                            pl.Field("n_flanks_available", pl.Int64),
                            pl.Field("n_density_tested", pl.Int64),
                            pl.Field("n_density_support", pl.Int64),
                            pl.Field("n_density_contradicted", pl.Int64),
                            pl.Field("n_periodicity_tested", pl.Int64),
                            pl.Field("n_periodicity_support", pl.Int64),
                            pl.Field("n_uniformity_tested", pl.Int64),
                            pl.Field("n_uniformity_support", pl.Int64),
                            pl.Field("n_lens_support", pl.Int64),
                            pl.Field("n_scales_supported", pl.Int64),
                        ]
                    ),
                )
            )
            .otherwise(None)
            .alias("boundary_evidence_summary")
        ).unnest("boundary_evidence_summary")
    if "map_track_mean" in out.columns:
        out = out.with_columns(
            pl.when(pl.col("map_track_mean").is_not_null())
            .then(pl.col("map_track_mean") < policy.mappability_low)
            .otherwise(None)
            .alias("map_track_low")
        )
    return out


def decide(aspect: str, raw: dict, policy: AspectCallPolicy = AspectCallPolicy()) -> dict:
    """The policy applied to one scorer output dict (e.g. from
    ``scoring.aspects.score_initiation_event``): ``{eligibility, call,
    call_reason}``. The same rule as :func:`apply_aspect_calls`, which it calls."""
    from TranslonScorer.scoring.evidence import _RECORD_SCHEMA, event_record

    row = pl.from_dicts([event_record(0, aspect, "", "", raw)], schema=_RECORD_SCHEMA)
    out = apply_aspect_calls(row, policy).row(0, named=True)
    return {k: out[k] for k in ("eligibility", "call", "call_reason")}
