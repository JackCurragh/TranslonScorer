"""Aspect-call policy: versioned cut-offs applied to stored evidence.

The scorer measures and never decides (docs/evidence_architecture.md §5, §9,
§28). Calls are made here, from score rows that are already in the store, by a
named and versioned policy — so a cut-off can change without rescoring, and a
report says which policy made its calls (§32).

This module provides two complementary views over the same stored evidence and
a single :class:`AspectCallPolicy` dataclass:

* :func:`apply_aspect_calls` — the existing per-event call interface
  (``eligibility``, ``call``, ``call_reason``, ``map_track_low``, ``policy``,
  ``policy_version``), preserved unchanged for 0.5.2 callers.
* :func:`classify_events` — the multi-axis interpretation interface, adding
  orthogonal semantic columns (``observability``, ``state``, ``attribution``,
  ``reason``, ``policy``, ``policy_version``) without modifying raw metrics or
  requiring rescoring.  Accepts the optional measurement tables written by
  0.5.2 (``boundary_window`` and ``frame_composition``) for ORF-capped flank
  depth, count-based step z-tests, depth-aware breadth, clean-vs-contended
  attribution decoupling, and empirical single-frame mixture fitting.

Public API
----------
AspectCallPolicy            — versioned cut-offs for both interfaces
apply_aspect_calls          — score rows → legacy eligibility/call/call_reason
decide                      — one raw evidence dict → {eligibility, call, call_reason}
classify_events             — score rows → multi-axis observability/state/attribution/reason
decide_event                — one raw evidence dict → {observability, state, attribution, reason}
fit_library_frame_signature — estimate (cand, +1, +2) from reference elongation blocks
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from itertools import combinations
from typing import Any, Mapping, Optional

import numpy as np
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

    # Multi-axis classification parameters (used by classify_events / decide_event)
    boundary_flanks: tuple[int, ...] = FLANKS
    boundary_preferred_flank: int = 18
    boundary_min_reads_unassessable: float = 10.0
    boundary_min_body_rpc_unassessable: float = 0.5
    boundary_step_z: float = 2.0
    boundary_borderline_log2: float = 0.6
    boundary_borderline_z: float = 3.0
    boundary_local_log2: float = 0.6
    boundary_contradict_log2: float = -0.5
    boundary_contradict_z: float = -3.0
    boundary_pseudocount_body_max: float = 3.0
    term_readthrough_after_share: float = 0.5
    term_dropoff_min_body_reads: float = 15.0
    elong_min_reads_unassessable: float = 10.0
    elong_min_reads_testable: float = 30.0
    elong_min_reads_clean_preferred: float = 20.0
    elong_min_reads_multiframe: float = 50.0
    elong_in_frame_min: float = 0.45
    elong_decoy_z_min: float = 2.0
    elong_decoy_z_contradict: float = -2.0
    elong_borderline_in_frame: float = 0.40
    elong_borderline_z: float = 1.0
    elong_breadth_expectation_frac: float = 0.5
    elong_partly_shared_max_frac: float = 0.25
    elong_mostly_shared_max_frac: float = 0.75
    elong_mix_min_reads: float = 20.0
    elong_mix_cand_min: float = 0.25
    elong_mix_alt_min: float = 0.25
    elong_mix_three_frame_min: float = 0.20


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


# ---------------------------------------------------------------------------
# Multi-axis event classification (semantic columns, no rescoring required)
# ---------------------------------------------------------------------------


def _nnls_small(matrix: np.ndarray, target: np.ndarray) -> np.ndarray:
    """Exact non-negative least squares for small basis matrices (no scipy)."""
    best = np.zeros(matrix.shape[1], dtype=float)
    best_resid = math.inf
    for k in range(1, matrix.shape[1] + 1):
        for cols in combinations(range(matrix.shape[1]), k):
            sub = matrix[:, cols]
            sol, *_ = np.linalg.lstsq(sub, target, rcond=None)
            if (sol < -1e-12).any():
                continue
            resid = float(np.sum((sub @ sol - target) ** 2))
            if resid < best_resid - 1e-15:
                best_resid = resid
                best = np.zeros(matrix.shape[1], dtype=float)
                best[list(cols)] = np.clip(sol, 0.0, None)
    return best


def _z_diff_rate(body_total: Optional[float], outer_total: Optional[float]) -> Optional[float]:
    """Signed Poisson/binomial rate-difference z-score: (a - b) / sqrt(a + b)."""
    if body_total is None or outer_total is None:
        return None
    total = body_total + outer_total
    if total <= 0.0:
        return 0.0
    return (body_total - outer_total) / math.sqrt(total)


def _safe_float(value: Any) -> Optional[float]:
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        f = float(value)
        return f if math.isfinite(f) else None
    return None


def fit_library_frame_signature(
    frame_composition: Optional[pl.DataFrame],
    *,
    min_reads: float = 200.0,
    min_codons: int = 50,
    min_in_frame: float = 0.5,
    min_ref_blocks: int = 20,
    default: tuple[float, float, float] = (0.70, 0.15, 0.15),
) -> tuple[float, float, float]:
    """Estimate empirical single-frame ``(cand, +1, +2)`` proportions.

    Uses deep, candidate-dominant whole blocks.  Falls back to ``default`` when
    too few reference blocks are available.
    """
    if frame_composition is None or frame_composition.is_empty():
        return default
    fw = frame_composition
    if "window_side" in fw.columns:
        fw = fw.filter(pl.col("window_side") == "whole")
    needed = {"candidate_frame_reads", "alt_frame_1_reads", "alt_frame_2_reads", "total_reads"}
    if not needed.issubset(fw.columns):
        return default
    filt = (pl.col("total_reads") >= min_reads) & (
        pl.col("candidate_frame_reads") / pl.col("total_reads") >= min_in_frame
    )
    if "n_codons" in fw.columns:
        filt = filt & (pl.col("n_codons") >= min_codons)
    ref = fw.filter(filt)
    if ref.height < min_ref_blocks:
        return default
    p0, p1, p2 = ref.select(
        (pl.col("candidate_frame_reads") / pl.col("total_reads")).median(),
        (pl.col("alt_frame_1_reads") / pl.col("total_reads")).median(),
        (pl.col("alt_frame_2_reads") / pl.col("total_reads")).median(),
    ).row(0)
    arr = np.array([p0 or 0.0, p1 or 0.0, p2 or 0.0], dtype=float)
    total = float(arr.sum())
    if total <= 0.0 or not np.isfinite(arr).all():
        return default
    arr /= total
    return (float(arr[0]), float(arr[1]), float(arr[2]))


def _periodicity_ok(evidence: Mapping[str, Any], policy: AspectCallPolicy) -> bool:
    axes = evidence.get("boundary_axes_by_flank") or {}
    tested = 0
    significant = 0
    for flank in policy.boundary_flanks:
        axis = axes.get(str(flank), axes.get(flank))
        if not isinstance(axis, Mapping):
            continue
        p = _safe_float(axis.get("periodicity_p"))
        if p is not None:
            tested += 1
            if p < policy.periodicity_alpha:
                significant += 1
    return tested > 0 and significant >= policy.periodicity_min_agree_frac * tested


def _classify_boundary(
    aspect: str,
    n_reads: float,
    metric: Optional[float],
    unavailable_reason: Optional[str],
    evidence: Mapping[str, Any],
    policy: AspectCallPolicy,
    *,
    flank_values: Optional[
        Mapping[tuple[str, int], tuple[float, Optional[float], Optional[float]]]
    ] = None,
    min_orf_nt: Optional[int] = None,
    max_feature_rpc: float = 0.0,
    some_feature_elong_supported: bool = False,
    count_units: bool = True,
) -> dict[str, Optional[str]]:
    if unavailable_reason is not None:
        return {
            "observability": "unassessable",
            "state": f"{aspect}_unassessable",
            "attribution": "not_applicable",
            "reason": unavailable_reason,
        }

    step_cut = policy.init_rise if aspect == "init" else policy.term_drop
    body_side, out_side = (
        ("downstream", "upstream") if aspect == "init" else ("upstream", "downstream")
    )
    bes = summarize_boundary_evidence(evidence, periodicity_alpha=policy.periodicity_alpha)[
        "boundary_evidence_state"
    ]
    periodic = _periodicity_ok(evidence, policy)

    # Hard eligibility mask: flanks longer than the feature get weight 0 and
    # are excluded from the denominator — a 3-codon (9 nt) feature is never
    # downscored for missing 18/30/60 nt windows.
    valid_flanks = (
        [fl for fl in policy.boundary_flanks if fl <= min_orf_nt]
        if (min_orf_nt is not None and min_orf_nt > 0)
        else list(policy.boundary_flanks)
    )
    if not valid_flanks:
        valid_flanks = [policy.boundary_flanks[0]]

    if flank_values:
        # Inverse-variance (depth) weighting with mild non-spike downweighting
        w_sum = 0.0
        rise_w_sum = 0.0
        z_w_sum = 0.0
        b_sig_best = 0.0
        o_sig_best = 0.0
        best_w = -1.0
        n_eligible = 0
        n_pseudo = 0
        for fl in valid_flanks:
            if (body_side, fl) not in flank_values and (out_side, fl) not in flank_values:
                continue
            b_sig_f, b_med_f, b_top_f = flank_values.get((body_side, fl), (0.0, None, None))
            o_sig_f, o_med_f, _ = flank_values.get((out_side, fl), (0.0, None, None))
            if b_sig_f <= 0.0 and o_sig_f <= 0.0:
                continue
            n_eligible += 1
            if (
                o_med_f is not None
                and o_med_f == 0.0
                and (b_med_f or 0.0) <= policy.boundary_pseudocount_body_max
            ):
                n_pseudo += 1
            rise_f = (
                math.log2(((b_med_f or 0.0) + 1.0) / ((o_med_f or 0.0) + 1.0))
                if (b_med_f is not None and o_med_f is not None)
                else (metric if metric is not None else 0.0)
            )
            inv_var = 1.0 / ((1.0 / (b_sig_f + 1.0)) + (1.0 / (o_sig_f + 1.0)))
            top_frac = (
                min(1.0, max(0.0, b_top_f / b_sig_f))
                if (b_top_f is not None and b_sig_f > 0.0)
                else 0.0
            )
            w = inv_var * (1.0 - 0.5 * top_frac)
            w_sum += w
            rise_w_sum += w * rise_f
            if count_units:
                zf = _z_diff_rate(b_sig_f, o_sig_f)
                if zf is not None:
                    z_w_sum += w * zf
            if w > best_w:
                best_w = w
                b_sig_best, o_sig_best = b_sig_f, o_sig_f

        if n_eligible > 0 and w_sum > 0.0:
            b_sig, o_sig = b_sig_best, o_sig_best
            rise_used: Optional[float] = rise_w_sum / w_sum
            z: Optional[float] = (z_w_sum / w_sum) if count_units else None
            pseudo_only = n_pseudo == n_eligible
        else:
            b_sig, o_sig, rise_used, z, pseudo_only = 0.0, 0.0, metric, None, False
    else:
        b_sig = n_reads
        o_sig = 0.0
        rise_used = metric
        z = None
        pseudo_only = False

    if (
        b_sig < policy.boundary_min_reads_unassessable
        and o_sig < policy.boundary_min_reads_unassessable
        and max_feature_rpc < policy.boundary_min_body_rpc_unassessable
    ):
        return {
            "observability": "unassessable",
            "state": f"{aspect}_unassessable",
            "attribution": "not_applicable",
            "reason": "low_depth",
        }

    limited_flanks = min_orf_nt is not None and len(valid_flanks) <= 1
    obs = "limited" if (limited_flanks or b_sig < policy.min_reads) else "testable"

    if (
        (b_sig >= policy.min_reads or o_sig >= policy.min_reads)
        and rise_used is not None
        and rise_used <= policy.boundary_contradict_log2
        and (z is None or z <= policy.boundary_contradict_z)
    ):
        return {
            "observability": obs,
            "state": f"{aspect}_contradicted",
            "attribution": "not_applicable",
            "reason": "opposite_direction_step",
        }

    dropoff_after = _safe_float(evidence.get("dropoff_after_share"))
    dropoff_sig_p = _safe_float(evidence.get("dropoff_significance_p"))
    if (
        aspect == "term"
        and dropoff_after is not None
        and dropoff_after >= policy.term_readthrough_after_share
        and o_sig >= policy.min_reads
        and rise_used is not None
        and rise_used < step_cut
    ):
        return {
            "observability": obs,
            "state": "termination_readthrough_or_ambiguous",
            "attribution": "not_applicable",
            "reason": "downstream_in_frame_signal",
        }

    z_ok = True if z is None else (z >= policy.boundary_step_z)
    z_deep = False if z is None else (z >= policy.boundary_borderline_z)
    z_border = True if z is None else (z >= 1.65)
    strong_step = (
        rise_used is not None
        and not pseudo_only
        and (
            (rise_used >= step_cut and z_ok)
            or (
                rise_used >= policy.boundary_borderline_log2
                and z_deep
                and bes in ("strong", "supported")
            )
        )
    )
    periodic_rescue = rise_used is not None and 0.0 < rise_used < step_cut and periodic and z_border
    term_dropoff_ok = (
        aspect == "term"
        and dropoff_sig_p is not None
        and dropoff_sig_p < policy.periodicity_alpha
        and rise_used is not None
        and rise_used > 0.0
        and b_sig >= policy.term_dropoff_min_body_reads
    )
    if strong_step or periodic_rescue or term_dropoff_ok:
        if limited_flanks:
            state, reason = f"{aspect}_local_supported", "short_orf_local_window"
        elif bes == "ambiguous" and rise_used is not None and rise_used < step_cut:
            state, reason = f"{aspect}_local_supported", "flank_conflict_borderline"
        elif term_dropoff_ok and not strong_step:
            state, reason = f"{aspect}_supported", "dropoff_periodicity_supported"
        elif rise_used is not None and rise_used < step_cut:
            state, reason = f"{aspect}_supported", "deep_step_with_multiscale_support"
        else:
            state, reason = f"{aspect}_supported", "step_and_count_test"
        return {
            "observability": obs,
            "state": state,
            "attribution": "not_applicable",
            "reason": reason,
        }

    if (
        limited_flanks
        and rise_used is not None
        and rise_used >= policy.boundary_local_log2
        and b_sig >= policy.boundary_min_reads_unassessable
        and not pseudo_only
    ):
        return {
            "observability": obs,
            "state": f"{aspect}_local_supported",
            "attribution": "not_applicable",
            "reason": "short_orf_local_step",
        }

    if pseudo_only and rise_used is not None and rise_used >= step_cut:
        return {
            "observability": obs,
            "state": f"{aspect}_weak",
            "attribution": "not_applicable",
            "reason": "pseudocount_low_depth",
        }

    if rise_used is not None and rise_used > 0.0:
        return {
            "observability": obs,
            "state": f"{aspect}_weak",
            "attribution": "not_applicable",
            "reason": "small_effect_or_low_power",
        }
    if some_feature_elong_supported:
        return {
            "observability": obs,
            "state": f"{aspect}_unresolved",
            "attribution": "not_applicable",
            "reason": "body_translated_no_clear_boundary",
        }
    return {
        "observability": obs,
        "state": f"{aspect}_weak",
        "attribution": "not_applicable",
        "reason": "no_boundary_transition",
    }


def _classify_elongation(
    n_reads: float,
    metric: Optional[float],
    unavailable_reason: Optional[str],
    evidence: Mapping[str, Any],
    policy: AspectCallPolicy,
    basis: np.ndarray,
    *,
    whole_fc: Optional[Mapping[str, Any]] = None,
    clean_fc: Optional[Mapping[str, Any]] = None,
    n_competitors: int = 0,
    count_units: bool = True,
) -> dict[str, Optional[str]]:
    if unavailable_reason is not None:
        return {
            "observability": "unassessable",
            "state": "elongation_unassessable",
            "attribution": "not_applicable",
            "reason": unavailable_reason,
        }

    contended_nt = _safe_float(evidence.get("contended_nt")) or 0.0
    span_nt = _safe_float(evidence.get("span_nt")) or 0.0
    cfrac = (contended_nt / span_nt) if span_nt > 0.0 else 0.0
    if contended_nt <= 0.0:
        attr = "unique"
    elif cfrac < policy.elong_partly_shared_max_frac:
        attr = "partly_shared"
    elif cfrac < policy.elong_mostly_shared_max_frac:
        attr = "mostly_shared"
    else:
        attr = "fully_shared"

    tot = _safe_float(whole_fc.get("total_reads")) if whole_fc else n_reads
    tot = tot or 0.0
    breadth = _safe_float(evidence.get("breadth")) or 0.0
    n_codons = _safe_float(whole_fc.get("n_codons")) if whole_fc else None
    c_w = _safe_float(whole_fc.get("candidate_frame_reads")) if whole_fc else None
    a1_w = _safe_float(whole_fc.get("alt_frame_1_reads")) if whole_fc else None
    a2_w = _safe_float(whole_fc.get("alt_frame_2_reads")) if whole_fc else None

    if n_codons and n_codons > 0 and c_w is not None:
        lam = c_w / n_codons
        exp_b = 1.0 - math.exp(-lam)
        if (
            breadth >= policy.elong_breadth
            or breadth >= policy.elong_breadth_expectation_frac * exp_b
        ):
            b_state = "adequate_for_depth"
        elif lam < -math.log(1.0 - policy.elong_breadth):
            b_state = "underpowered"
        else:
            b_state = "spiky_concentrated"
    else:
        b_state = "adequate_for_depth" if breadth >= policy.elong_breadth else "spiky_concentrated"

    if tot < policy.elong_min_reads_unassessable:
        return {
            "observability": "unassessable",
            "state": "elongation_unassessable",
            "attribution": attr,
            "reason": "low_depth",
        }
    obs = "limited" if tot < policy.elong_min_reads_testable else "testable"

    fmix: Optional[str] = None
    if (
        c_w is not None
        and a1_w is not None
        and a2_w is not None
        and tot >= policy.elong_mix_min_reads
    ):
        w = _nnls_small(basis, np.array([c_w, a1_w, a2_w], dtype=float) / tot)
        ws = float(w.sum())
        w = (w / ws) if ws > 0.0 else np.array([1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0])
        alt_max = float(max(w[1], w[2]))
        alt_min = float(min(w[1], w[2]))
        if w[0] >= policy.elong_mix_three_frame_min and alt_min >= policy.elong_mix_three_frame_min:
            fmix = "three_frame_or_frameless"
        elif w[0] >= policy.elong_mix_cand_min and alt_max >= policy.elong_mix_alt_min:
            fmix = "candidate_plus_alt"
        elif w[0] >= policy.elong_mix_cand_min:
            fmix = "candidate_dominant"
        elif alt_max >= policy.elong_mix_alt_min:
            fmix = "alt_frame_dominant"
        else:
            fmix = "unstructured"

    used_clean = False
    z_decoy: Optional[float] = None
    cl_tot = _safe_float(clean_fc.get("total_reads")) if clean_fc else None
    if (
        cl_tot is not None
        and cl_tot >= policy.elong_min_reads_clean_preferred
        and clean_fc is not None
    ):
        cc = _safe_float(clean_fc.get("candidate_frame_reads")) or 0.0
        dd = max(
            _safe_float(clean_fc.get("alt_frame_1_reads")) or 0.0,
            _safe_float(clean_fc.get("alt_frame_2_reads")) or 0.0,
        )
        eff_if: Optional[float] = cc / cl_tot
        z_decoy = _z_diff_rate(cc, dd) if count_units else None
        used_clean = True
    elif c_w is not None and a1_w is not None and a2_w is not None and tot > 0.0:
        eff_if = c_w / tot
        z_decoy = _z_diff_rate(c_w, max(a1_w, a2_w)) if count_units else None
    else:
        eff_if = _safe_float(evidence.get("clean_in_frame"))
        if eff_if is None:
            eff_if = metric

    if tot < policy.elong_min_reads_testable and not (
        fmix == "alt_frame_dominant"
        and z_decoy is not None
        and z_decoy <= policy.elong_decoy_z_contradict
    ):
        state, reason = "elongation_weak_low_depth", "low_depth"
    elif (
        eff_if is not None
        and eff_if >= policy.elong_in_frame_min
        and (True if z_decoy is None else z_decoy >= policy.elong_decoy_z_min)
        and b_state != "spiky_concentrated"
    ):
        if attr == "unique":
            state, reason = "elongation_supported_unique", "in_frame_and_broad"
        else:
            state = "elongation_supported_shared"
            reason = "clean_region_supported" if used_clean else "candidate_dominant_shared"
    elif (
        fmix == "candidate_plus_alt"
        and tot >= policy.elong_min_reads_multiframe
        and b_state != "spiky_concentrated"
    ):
        state = "elongation_supported_multiframe"
        reason = "known_competitor_multiframe" if n_competitors > 0 else "unannotated_second_frame"
    elif (
        b_state == "spiky_concentrated"
        and eff_if is not None
        and eff_if >= policy.elong_in_frame_min
    ):
        state, reason = "elongation_local_supported", "concentrated_in_frame"
    elif (
        fmix == "alt_frame_dominant"
        and tot >= policy.elong_min_reads_testable
        and z_decoy is not None
        and z_decoy <= policy.elong_decoy_z_contradict
    ):
        state, reason = "elongation_contradicted", "alt_frame_dominant"
    elif fmix == "three_frame_or_frameless" and tot >= policy.elong_min_reads_multiframe:
        state, reason = "elongation_ambiguous", "three_frame_or_frameless"
    elif (
        eff_if is not None
        and eff_if >= policy.elong_borderline_in_frame
        and z_decoy is not None
        and z_decoy >= policy.elong_borderline_z
    ):
        state, reason = "elongation_weak_low_depth", "borderline_frame_margin"
    else:
        state = (
            "elongation_contradicted"
            if tot >= policy.elong_min_reads_multiframe
            else "elongation_weak_low_depth"
        )
        reason = "weak_candidate_frame"

    return {
        "observability": obs,
        "state": state,
        "attribution": attr,
        "reason": reason,
    }


def _classify_junction(
    n_reads: float,
    metric: Optional[float],
    unavailable_reason: Optional[str],
    policy: AspectCallPolicy,
) -> dict[str, Optional[str]]:
    if unavailable_reason is not None:
        return {
            "observability": "unassessable",
            "state": "junction_unassessable",
            "attribution": "not_applicable",
            "reason": (
                "coverage_only_input"
                if unavailable_reason == "provider_cannot_measure"
                else unavailable_reason
            ),
        }
    conf = metric or 0.0
    if conf >= policy.junc_min_spanning:
        return {
            "observability": "testable",
            "state": "junction_supported",
            "attribution": "not_applicable",
            "reason": "confident_spanning",
        }
    if n_reads >= policy.junc_min_spanning:
        return {
            "observability": "limited",
            "state": "junction_supported_low_confidence",
            "attribution": "not_applicable",
            "reason": "short_overhang_spanning",
        }
    return {
        "observability": "unassessable",
        "state": "junction_unassessable",
        "attribution": "not_applicable",
        "reason": "too_few_spanning_reads",
    }


def _looks_like_counts(
    boundary_windows: Optional[pl.DataFrame],
    frame_composition: Optional[pl.DataFrame],
) -> bool:
    """Heuristic check: are positive signals integer-scale counts?

    Prevents applying Poisson/binomial z-tests to fractional CPM/RPM tracks.
    """
    for df, col in ((boundary_windows, "signal"), (frame_composition, "total_reads")):
        if df is not None and not df.is_empty() and col in df.columns:
            pos = df.filter(pl.col(col) > 0)[col].head(500)
            if pos.len() > 0:
                mean_val = ((pos - pos.round()).abs() < 1e-6).mean()
                frac_int = float(mean_val) if isinstance(mean_val, (int, float)) else 0.0
                return frac_int >= 0.99
    return True


def classify_events(
    scores: pl.DataFrame,
    policy: AspectCallPolicy = AspectCallPolicy(),
    *,
    boundary_windows: Optional[pl.DataFrame] = None,
    frame_composition: Optional[pl.DataFrame] = None,
    event_min_orf_nt: Optional[Mapping[int, int]] = None,
    boundary_body_context: Optional[Mapping[int, tuple[float, bool]]] = None,
    library_signature: Optional[tuple[float, float, float]] = None,
    count_units: Optional[bool] = None,
) -> pl.DataFrame:
    """Attach orthogonal semantic columns to stored score rows without modifying
    raw metrics or requiring rescoring.

    Adds ``observability``, ``state``, ``attribution``, ``reason``, ``policy``,
    and ``policy_version``.  All measurement context arguments are optional and
    directly accept the tables written by TranslonScorer 0.5.2.
    """
    is_count = (
        _looks_like_counts(boundary_windows, frame_composition)
        if count_units is None
        else count_units
    )

    flank_lookup: dict[
        int, dict[tuple[str, int], tuple[float, Optional[float], Optional[float]]]
    ] = {}
    if boundary_windows is not None and not boundary_windows.is_empty():
        has_top = "top_codon_signal" in boundary_windows.columns
        cols = ["event_id", "window_side", "window_nt", "signal", "median_codon_signal"]
        if has_top:
            cols.append("top_codon_signal")
        bw = boundary_windows.select(cols)
        for row_t in bw.iter_rows():
            eid, side, wnt, sig_v, med_v = row_t[:5]
            top_v = float(row_t[5]) if (has_top and row_t[5] is not None) else None
            flank_lookup.setdefault(int(eid), {})[(str(side), int(wnt))] = (
                float(sig_v) if sig_v is not None else 0.0,
                float(med_v) if med_v is not None else None,
                top_v,
            )

    whole_lookup: dict[int, dict[str, Any]] = {}
    clean_lookup: dict[int, dict[str, Any]] = {}
    comp_lookup: dict[int, int] = {}
    if frame_composition is not None and not frame_composition.is_empty():
        for row in frame_composition.iter_rows(named=True):
            eid = int(row["event_id"])
            side = row.get("window_side")
            if side == "whole":
                whole_lookup[eid] = row
            elif side == "clean":
                clean_lookup[eid] = row
            elif side == "contended":
                comp_lookup[eid] = int(row.get("n_competitors") or 0)

    sig = library_signature or fit_library_frame_signature(frame_composition)
    p = np.array(sig, dtype=float)
    p = p / float(p.sum())
    basis = np.column_stack([p, [p[2], p[0], p[1]], [p[1], p[2], p[0]]])

    has_ev = "evidence" in scores.columns
    has_unavail = "unavailable_reason" in scores.columns
    has_eid = "event_id" in scores.columns

    obs_col: list[Optional[str]] = []
    state_col: list[Optional[str]] = []
    attr_col: list[Optional[str]] = []
    reason_col: list[Optional[str]] = []

    for row in scores.iter_rows(named=True):
        aspect = row["aspect"]
        eid = int(row["event_id"]) if (has_eid and row["event_id"] is not None) else -1
        n_reads = float(row["n_reads"] or 0.0)
        metric = _safe_float(row.get("metric"))
        unavail = row.get("unavailable_reason") if has_unavail else None
        ev_raw = row.get("evidence") if has_ev else None
        ev = (
            json.loads(ev_raw)
            if isinstance(ev_raw, str) and ev_raw
            else (ev_raw if isinstance(ev_raw, dict) else {})
        )

        if aspect in ("init", "term"):
            min_orf = event_min_orf_nt.get(eid) if event_min_orf_nt else None
            max_rpc, some_elong = (
                boundary_body_context.get(eid, (0.0, False))
                if boundary_body_context
                else (0.0, False)
            )
            res = _classify_boundary(
                aspect,
                n_reads,
                metric,
                unavail,
                ev,
                policy,
                flank_values=flank_lookup.get(eid),
                min_orf_nt=min_orf,
                max_feature_rpc=max_rpc,
                some_feature_elong_supported=some_elong,
                count_units=is_count,
            )
        elif aspect == "elongation":
            res = _classify_elongation(
                n_reads,
                metric,
                unavail,
                ev,
                policy,
                basis,
                whole_fc=whole_lookup.get(eid),
                clean_fc=clean_lookup.get(eid),
                n_competitors=comp_lookup.get(eid, 0),
                count_units=is_count,
            )
        elif aspect == "junction":
            res = _classify_junction(n_reads, metric, unavail, policy)
        else:
            res = {
                "observability": None,
                "state": None,
                "attribution": None,
                "reason": "no_rule_for_aspect",
            }

        obs_col.append(res["observability"])
        state_col.append(res["state"])
        attr_col.append(res["attribution"])
        reason_col.append(res["reason"])

    stale = [
        c
        for c in ("observability", "state", "attribution", "reason", "policy", "policy_version")
        if c in scores.columns
    ]
    return scores.drop(stale).with_columns(
        pl.Series("observability", obs_col, dtype=pl.Utf8),
        pl.Series("state", state_col, dtype=pl.Utf8),
        pl.Series("attribution", attr_col, dtype=pl.Utf8),
        pl.Series("reason", reason_col, dtype=pl.Utf8),
        pl.lit(policy.name).alias("policy"),
        pl.lit(policy.version).alias("policy_version"),
    )


def decide_event(
    aspect: str,
    raw: dict,
    policy: AspectCallPolicy = AspectCallPolicy(),
) -> dict[str, Optional[str]]:
    """Apply :func:`classify_events` to a single raw scorer output dict."""
    from TranslonScorer.scoring.evidence import _RECORD_SCHEMA, event_record

    row = pl.from_dicts([event_record(0, aspect, "", "", raw)], schema=_RECORD_SCHEMA)
    out = classify_events(row, policy).row(0, named=True)
    return {k: out[k] for k in ("observability", "state", "attribution", "reason")}
