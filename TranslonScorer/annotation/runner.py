"""Small orchestration helpers for the top-level ``annotate`` command."""

from __future__ import annotations

from dataclasses import dataclass
from functools import partial
from pathlib import Path

import polars as pl

from .strategies import (
    StrategyResult,
    body_frame_dominance_strategy,
    body_frame_stop_dropoff_strategy,
    body_frame_uniformity_strategy,
    density_and_frame_strategy,
    density_and_periodicity_strategy,
    density_boundary_strategy,
    density_frame_stop_strategy,
    density_frame_uniformity_strategy,
    frame_and_periodicity_strategy,
    full_evidence_strategy,
    periodicity_boundary_strategy,
    policy_depth_calibrated_strategy,
    policy_global_cutoff_strategy,
    policy_locus_comparison_strategy,
    policy_v1_fixed_strategy,
    policy_v1_strategy,
    winner_with_margin_strategy,
)


@dataclass(frozen=True)
class StrategyRun:
    locus_decisions: pl.DataFrame
    candidate_decisions: pl.DataFrame
    metrics: pl.DataFrame


def make_strategy(
    name: str,
    *,
    threshold: float = 0.0,
    density_threshold: float = 0.0,
    periodicity_threshold: float = 0.0,
    frame_threshold: float = 0.0,
    body_reads_threshold: float = 0.0,
    uniformity_threshold: float = 0.0,
    stop_threshold: float = 0.0,
    score_column: str = "density_delta",
    margin: float = 0.0,
):
    """Return one configured strategy function from the public CLI names."""
    if name == "density":
        return partial(density_boundary_strategy, threshold=threshold)
    if name == "periodicity":
        return partial(periodicity_boundary_strategy, threshold=threshold)
    if name == "body-frame":
        return partial(body_frame_dominance_strategy, threshold=frame_threshold)
    if name == "body-frame-uniform":
        return partial(
            body_frame_uniformity_strategy,
            frame_threshold=frame_threshold,
            uniformity_threshold=uniformity_threshold,
        )
    if name == "body-frame-stop":
        return partial(
            body_frame_stop_dropoff_strategy,
            frame_threshold=frame_threshold,
            stop_threshold=stop_threshold,
        )
    if name == "density-frame":
        return partial(
            density_and_frame_strategy,
            density_threshold=density_threshold,
            frame_threshold=frame_threshold,
        )
    if name == "density-frame-uniform":
        return partial(
            density_frame_uniformity_strategy,
            density_threshold=density_threshold,
            frame_threshold=frame_threshold,
            uniformity_threshold=uniformity_threshold,
        )
    if name == "density-frame-stop":
        return partial(
            density_frame_stop_strategy,
            density_threshold=density_threshold,
            frame_threshold=frame_threshold,
            stop_threshold=stop_threshold,
        )
    if name == "frame-periodicity":
        return partial(
            frame_and_periodicity_strategy,
            frame_threshold=frame_threshold,
            periodicity_threshold=periodicity_threshold,
        )
    if name == "full-evidence":
        return partial(
            full_evidence_strategy,
            density_threshold=density_threshold,
            periodicity_threshold=periodicity_threshold,
            frame_threshold=frame_threshold,
            uniformity_threshold=uniformity_threshold,
            stop_threshold=stop_threshold,
        )
    if name == "policy-global":
        return partial(
            policy_global_cutoff_strategy,
            body_reads_threshold=body_reads_threshold,
            frame_threshold=frame_threshold,
            stop_threshold=stop_threshold,
        )
    if name == "policy-depth":
        return partial(
            policy_depth_calibrated_strategy,
            body_reads_threshold=body_reads_threshold,
            frame_threshold=frame_threshold,
            uniformity_threshold=uniformity_threshold,
            stop_threshold=stop_threshold,
        )
    if name == "policy-locus":
        return partial(
            policy_locus_comparison_strategy,
            density_threshold=density_threshold,
            frame_threshold=frame_threshold,
        )
    if name == "policy-v1":
        return partial(
            policy_v1_strategy,
            density_threshold=density_threshold,
            periodicity_threshold=periodicity_threshold,
            frame_threshold=frame_threshold,
            uniformity_threshold=uniformity_threshold,
            stop_threshold=stop_threshold,
        )
    if name == "policy-v1-fixed":
        return policy_v1_fixed_strategy
    if name == "density-periodicity":
        return partial(
            density_and_periodicity_strategy,
            density_threshold=density_threshold,
            periodicity_threshold=periodicity_threshold,
        )
    if name == "winner":
        return partial(
            winner_with_margin_strategy,
            score_column=score_column,
            threshold=threshold,
            margin=margin,
        )
    raise ValueError(f"unknown annotation strategy: {name}")


def run_strategy_tables(
    strategy,
    profile: pl.DataFrame,
    candidates: pl.DataFrame,
    metrics: pl.DataFrame | None = None,
) -> StrategyRun:
    """Apply one strategy independently to each candidate locus."""
    locus_rows: list[pl.DataFrame] = []
    candidate_rows: list[pl.DataFrame] = []
    metric_rows: list[pl.DataFrame] = []
    for locus_id in sorted(candidates["locus_id"].unique().to_list()):
        locus_candidates = candidates.filter(pl.col("locus_id") == locus_id)
        locus_profile = (
            profile.filter(pl.col("locus_id") == locus_id)
            if "locus_id" in profile.columns
            else profile
        )
        locus_metrics = (
            metrics.join(locus_candidates.select("candidate_id"), on="candidate_id", how="inner")
            if metrics is not None
            else None
        )
        result: StrategyResult = strategy(locus_profile, locus_candidates, locus_metrics)
        locus_rows.append(result.locus)
        candidate_rows.append(result.candidates)
        metric_rows.append(result.metrics)

    empty_loci = pl.DataFrame(
        schema={
            "locus_id": pl.Utf8,
            "state": pl.Utf8,
            "n_supported_starts": pl.Int64,
            "supported_starts": pl.List(pl.Utf8),
        }
    )
    empty_candidates = pl.DataFrame(
        schema={
            "locus_id": pl.Utf8,
            "candidate_id": pl.Utf8,
            "score": pl.Float64,
            "selected": pl.Boolean,
            "decision_reason": pl.Utf8,
        }
    )
    return StrategyRun(
        pl.concat(locus_rows, how="diagonal_relaxed") if locus_rows else empty_loci,
        pl.concat(candidate_rows, how="diagonal_relaxed") if candidate_rows else empty_candidates,
        pl.concat(metric_rows, how="diagonal_relaxed").unique()
        if metric_rows
        else pl.DataFrame(),
    )


def write_strategy_run(
    run: StrategyRun,
    out_dir: str | Path,
    *,
    event_tests: pl.DataFrame | None = None,
) -> None:
    """Write stable, narrow decision outputs for one annotation run."""
    destination = Path(out_dir)
    destination.mkdir(parents=True, exist_ok=True)
    run.locus_decisions.write_parquet(destination / "locus_decisions.parquet")
    run.candidate_decisions.write_parquet(destination / "candidate_decisions.parquet")
    if not run.metrics.is_empty():
        run.metrics.write_parquet(destination / "strategy_metrics.parquet")
    if event_tests is not None and not event_tests.is_empty():
        event_tests.write_parquet(destination / "event_tests.parquet")
