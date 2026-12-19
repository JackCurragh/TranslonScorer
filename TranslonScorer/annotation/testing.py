"""Context-aware tests for already-scored boundary events.

The scorer supplies continuous effects.  These functions test those effects
against count-aware nulls while retaining the amount of information available
for the event.  They never turn low information into a biological negative.
"""

from __future__ import annotations

import json
import math
from typing import Any

import polars as pl


def _pvalue_binomial(k: int, n: int, p: float) -> float:
    """Two-sided exact binomial p-value, with a normal fallback."""
    if n <= 0:
        return 1.0
    try:
        from scipy.stats import binomtest

        return float(binomtest(k, n, p=p, alternative="two-sided").pvalue)
    except ImportError:
        variance = n * p * (1.0 - p)
        if variance <= 0:
            return 1.0
        z = (k - n * p) / math.sqrt(variance)
        return float(math.erfc(abs(z) / math.sqrt(2.0)))


def _pvalue_fisher(table: list[list[int]]) -> float:
    """Two-sided Fisher exact p-value, with a proportion-test fallback."""
    try:
        from scipy.stats import fisher_exact

        return float(fisher_exact(table, alternative="two-sided").pvalue)
    except ImportError:
        body_f0, body_other = table[0]
        outer_f0, outer_other = table[1]
        body_total = body_f0 + body_other
        outer_total = outer_f0 + outer_other
        total = body_total + outer_total
        if body_total <= 0 or outer_total <= 0 or total <= 0:
            return 1.0
        p_body = body_f0 / body_total
        p_outer = outer_f0 / outer_total
        pooled = (body_f0 + outer_f0) / total
        variance = pooled * (1.0 - pooled) * (1.0 / body_total + 1.0 / outer_total)
        if variance <= 0:
            return 1.0
        z = (p_body - p_outer) / math.sqrt(variance)
        return float(math.erfc(abs(z) / math.sqrt(2.0)))


def _pvalue_welch_from_summary(
    body_signal: float,
    body_sumsq: float,
    body_codons: int,
    outer_signal: float,
    outer_sumsq: float,
    outer_codons: int,
) -> float | None:
    """Welch p-value from per-codon sums and sums of squares."""
    if body_codons < 2 or outer_codons < 2:
        return None
    body_mean = body_signal / body_codons
    outer_mean = outer_signal / outer_codons
    body_var = max((body_sumsq - body_codons * body_mean**2) / (body_codons - 1), 0.0)
    outer_var = max((outer_sumsq - outer_codons * outer_mean**2) / (outer_codons - 1), 0.0)
    variance = body_var / body_codons + outer_var / outer_codons
    if variance <= 0:
        return 1.0 if body_mean == outer_mean else 0.0
    t_value = (body_mean - outer_mean) / math.sqrt(variance)
    numerator = variance**2
    denominator = (body_var / body_codons) ** 2 / (body_codons - 1) + (
        outer_var / outer_codons
    ) ** 2 / (outer_codons - 1)
    degrees_freedom = numerator / denominator if denominator else float("inf")
    try:
        from scipy.stats import t

        return float(2.0 * t.sf(abs(t_value), degrees_freedom))
    except ImportError:
        return float(math.erfc(abs(t_value) / math.sqrt(2.0)))


def _status(effect: float | None, p_value: float | None, alpha: float) -> str:
    if p_value is None or effect is None:
        return "INCONCLUSIVE"
    if p_value <= alpha and effect > 0:
        return "DETECTED"
    if p_value <= alpha and effect < 0:
        return "CONTRADICTED"
    return "INCONCLUSIVE"


def evaluate_density_change(
    body_signal: float,
    outer_signal: float,
    body_codons: int,
    outer_codons: int,
    *,
    alpha: float = 1.0,
    test_alpha: float = 0.05,
    body_sumsq: float | None = None,
    outer_sumsq: float | None = None,
    signal_unit: str = "raw_count",
) -> dict[str, Any]:
    """Test a body/outer density change with codon exposure accounted for.

    Under the null, reads are allocated between the two sides in proportion to
    their available codon exposure.  This is an exact conditional Poisson
    comparison when the signal is raw counts.  The returned effect is the
    exposure-normalised log2 rate ratio, so effect size and statistical
    evidence remain separate.
    """
    body_codons = max(int(body_codons or 0), 0)
    outer_codons = max(int(outer_codons or 0), 0)
    body = max(float(body_signal or 0.0), 0.0)
    outer = max(float(outer_signal or 0.0), 0.0)
    body_rate = body / body_codons if body_codons else 0.0
    outer_rate = outer / outer_codons if outer_codons else 0.0
    effect = math.log2((body_rate + alpha) / (outer_rate + alpha))
    total = int(round(body + outer))
    expected_body_fraction = (
        body_codons / (body_codons + outer_codons) if body_codons + outer_codons else 0.5
    )
    if signal_unit == "raw_count":
        p_value = (
            _pvalue_binomial(int(round(body)), total, expected_body_fraction)
            if body_codons and outer_codons
            else None
        )
        method = "conditional_poisson_binomial" if p_value is not None else "none"
    else:
        p_value = (
            _pvalue_welch_from_summary(
                body,
                float(body_sumsq or 0.0),
                body_codons,
                outer,
                float(outer_sumsq or 0.0),
                outer_codons,
            )
            if body_sumsq is not None and outer_sumsq is not None
            else None
        )
        method = "welch_t_from_codon_summaries" if p_value is not None else "none"
    return {
        "density_effect": effect,
        "density_p_value": p_value,
        "density_test_status": _status(effect, p_value, test_alpha),
        "density_test_method": method,
        "body_signal": body,
        "outer_signal": outer,
        "body_codons": body_codons,
        "outer_codons": outer_codons,
        "total_signal": body + outer,
    }


def evaluate_periodicity_change(
    body_frame0: float,
    body_total: float,
    outer_frame0: float,
    outer_total: float,
    *,
    test_alpha: float = 0.05,
    signal_unit: str = "raw_count",
    stored_p_value: float | None = None,
) -> dict[str, Any]:
    """Test a change in candidate-frame share with a 2x2 exact test.

    The table is candidate frame versus all other frames, crossed with body
    versus outer side.  Fisher's exact test is appropriate for sparse counts;
    it is not a Wilcoxon test because the evidence is categorical read counts,
    not paired continuous observations.
    """
    body_total = max(float(body_total or 0.0), 0.0)
    outer_total = max(float(outer_total or 0.0), 0.0)
    body_frame0 = min(max(float(body_frame0 or 0.0), 0.0), body_total)
    outer_frame0 = min(max(float(outer_frame0 or 0.0), 0.0), outer_total)
    body_share = body_frame0 / body_total if body_total else 0.0
    outer_share = outer_frame0 / outer_total if outer_total else 0.0
    effect = body_share - outer_share
    table = [
        [int(round(body_frame0)), int(round(body_total - body_frame0))],
        [int(round(outer_frame0)), int(round(outer_total - outer_frame0))],
    ]
    if signal_unit == "raw_count":
        p_value = _pvalue_fisher(table) if body_total and outer_total else None
        method = "fisher_exact_frame_vs_other" if p_value is not None else "none"
    else:
        p_value = stored_p_value
        method = "mann_whitney_u_codon_share" if p_value is not None else "none"
    return {
        "periodicity_effect": effect,
        "periodicity_p_value": p_value,
        "periodicity_test_status": _status(effect, p_value, test_alpha),
        "periodicity_test_method": method,
        "body_frame0": body_frame0,
        "outer_frame0": outer_frame0,
        "body_total": body_total,
        "outer_total": outer_total,
    }


def evaluate_boundary_measurements(
    measurements: pl.DataFrame,
    *,
    test_alpha: float = 0.05,
    scores: pl.DataFrame | None = None,
) -> pl.DataFrame:
    """Test one largest complete boundary window for every measured event.

    Every event with a boundary measurement gets a row.  Missing or
    non-count measurements remain present with ``INCONCLUSIVE`` status and
    their context; they are not silently discarded.
    """
    schema = {
        "event_id": pl.UInt64,
        "aspect": pl.Utf8,
        "test_window_nt": pl.Int64,
        "signal_unit": pl.Utf8,
        "density_effect": pl.Float64,
        "density_p_value": pl.Float64,
        "density_test_status": pl.Utf8,
        "density_test_method": pl.Utf8,
        "periodicity_effect": pl.Float64,
        "periodicity_p_value": pl.Float64,
        "periodicity_test_status": pl.Utf8,
        "periodicity_test_method": pl.Utf8,
        "body_codons": pl.Int64,
        "outer_codons": pl.Int64,
        "body_signal": pl.Float64,
        "outer_signal": pl.Float64,
        "body_frame0": pl.Float64,
        "outer_frame0": pl.Float64,
        "body_total": pl.Float64,
        "outer_total": pl.Float64,
    }
    if measurements.is_empty():
        return pl.DataFrame(schema=schema)

    score_periodicity_p: dict[tuple[int, str], float] = {}
    if scores is not None and not scores.is_empty() and "evidence" in scores.columns:
        for score in scores.filter(pl.col("aspect").is_in(["init", "term"])).iter_rows(named=True):
            try:
                evidence = score.get("evidence")
                value = json.loads(evidence) if isinstance(evidence, str) else evidence
                axes = value.get("boundary_axes_by_flank", {}) if isinstance(value, dict) else {}
                p_values = [
                    (int(flank), float(axis["periodicity_p"]))
                    for flank, axis in axes.items()
                    if isinstance(axis, dict)
                    and isinstance(axis.get("periodicity_p"), (int, float))
                    and math.isfinite(float(axis["periodicity_p"]))
                ]
            except (TypeError, ValueError, KeyError, json.JSONDecodeError):
                p_values = []
            if p_values:
                score_periodicity_p[(int(score["event_id"]), str(score["aspect"]))] = max(
                    p_values, key=lambda item: item[0]
                )[1]

    rows: list[dict[str, Any]] = []
    seen: set[tuple[int, str]] = set()
    required = {"event_id", "aspect", "window_side", "window_nt", "signal", "n_codons"}
    missing = required - set(measurements.columns)
    if missing:
        raise ValueError(f"boundary measurements missing columns: {', '.join(sorted(missing))}")

    bd = measurements.filter(
        pl.col("aspect").is_in(["init", "term"])
        & pl.col("window_side").is_in(["upstream", "downstream"])
    )
    if not bd.is_empty():
        max_win = (
            bd.group_by(["event_id", "aspect", "window_nt"], maintain_order=True)
            .agg(pl.col("window_side").n_unique().alias("_n_sides"))
            .filter(pl.col("_n_sides") == 2)
            .group_by(["event_id", "aspect"], maintain_order=True)
            .agg(pl.col("window_nt").max().alias("window_nt"))
        )
        selected = bd.join(max_win, on=["event_id", "aspect", "window_nt"], how="semi")
        grouped: dict[tuple[int, str], tuple[int, dict[str, dict[str, Any]]]] = {}
        for row in selected.iter_rows(named=True):
            key = (int(row["event_id"]), str(row["aspect"]))
            w_nt = int(row["window_nt"])
            entry = grouped.get(key)
            if entry is None:
                grouped[key] = (w_nt, {str(row["window_side"]): row})
            else:
                entry[1][str(row["window_side"])] = row
        for (event_id, aspect), (window_nt, by_side) in grouped.items():
            body_side, outer_side = (
                ("downstream", "upstream") if aspect == "init" else ("upstream", "downstream")
            )
            body = by_side.get(body_side)
            outer = by_side.get(outer_side)
            if body is None or outer is None:
                continue
            signal_unit = str(body.get("signal_unit") or outer.get("signal_unit") or "")
            density = evaluate_density_change(
                body.get("signal", 0.0),
                outer.get("signal", 0.0),
                body.get("n_codons", 0),
                outer.get("n_codons", 0),
                test_alpha=test_alpha,
                body_sumsq=body.get("codon_signal_sumsq"),
                outer_sumsq=outer.get("codon_signal_sumsq"),
                signal_unit=signal_unit,
            )
            periodicity = evaluate_periodicity_change(
                body.get("frame_0", 0.0),
                body.get("signal", 0.0),
                outer.get("frame_0", 0.0),
                outer.get("signal", 0.0),
                test_alpha=test_alpha,
                signal_unit=signal_unit,
                stored_p_value=score_periodicity_p.get((event_id, aspect)),
            )
            rows.append(
                {
                    "event_id": event_id,
                    "aspect": aspect,
                    "test_window_nt": window_nt,
                    "signal_unit": signal_unit,
                    **density,
                    **periodicity,
                }
            )
            seen.add((event_id, aspect))
    if scores is not None and not scores.is_empty():
        for score in scores.filter(pl.col("aspect").is_in(["init", "term"])).iter_rows(named=True):
            key = (int(score["event_id"]), str(score["aspect"]))
            if key in seen:
                continue
            rows.append(
                {
                    "event_id": key[0],
                    "aspect": key[1],
                    "test_window_nt": None,
                    "signal_unit": "unknown",
                    "density_effect": None,
                    "density_p_value": None,
                    "density_test_status": "INCONCLUSIVE",
                    "density_test_method": "no_measurement",
                    "periodicity_effect": None,
                    "periodicity_p_value": None,
                    "periodicity_test_status": "INCONCLUSIVE",
                    "periodicity_test_method": "no_measurement",
                    "body_codons": 0,
                    "outer_codons": 0,
                    "body_signal": 0.0,
                    "outer_signal": 0.0,
                    "body_frame0": 0.0,
                    "outer_frame0": 0.0,
                    "body_total": 0.0,
                    "outer_total": 0.0,
                }
            )
    return pl.DataFrame(rows, schema=schema) if rows else pl.DataFrame(schema=schema)
