"""Small orchestration helpers for the top-level ``annotate`` command."""

from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass
from functools import partial
from pathlib import Path
from typing import Any

import polars as pl

from .policy import AnnotationPolicy
from .strategies import (
    BATCH_SAFE_STRATEGIES,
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
    multi_locus_mode,
    periodicity_boundary_strategy,
    policy_depth_calibrated_strategy,
    policy_global_cutoff_strategy,
    policy_locus_comparison_strategy,
    policy_v1_fixed_strategy,
    policy_v1_strategy,
    winner_with_margin_strategy,
)
from .testing import evaluate_boundary_measurements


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

    if not candidates.is_empty():
        base_fn = strategy.func if isinstance(strategy, partial) else strategy
        if base_fn in BATCH_SAFE_STRATEGIES:
            sorted_cands = candidates.sort("locus_id", maintain_order=True)
            with multi_locus_mode():
                batch_res: StrategyResult = strategy(profile, sorted_cands, metrics)
            return StrategyRun(
                batch_res.locus,
                batch_res.candidates,
                batch_res.metrics.unique() if not batch_res.metrics.is_empty() else pl.DataFrame(),
            )
        cand_parts = candidates.partition_by("locus_id", as_dict=True)
        has_prof_locus = "locus_id" in profile.columns
        prof_parts = profile.partition_by("locus_id", as_dict=True) if has_prof_locus else {}
        empty_profile = profile.clear()

        metrics_parts: dict[tuple[Any, ...], pl.DataFrame] = {}
        empty_metrics: pl.DataFrame | None = None
        if metrics is not None:
            empty_metrics = metrics.clear()
            if not metrics.is_empty():
                metrics_with_locus = metrics.join(
                    candidates.select(["locus_id", "candidate_id"]).unique(),
                    on="candidate_id",
                    how="inner",
                )
                if not metrics_with_locus.is_empty():
                    metrics_parts = {
                        k: df.drop("locus_id")
                        for k, df in metrics_with_locus.partition_by(
                            "locus_id", as_dict=True
                        ).items()
                    }

        keys = sorted(cand_parts, key=lambda k: str(k[0]))
        chunk_loci: list[pl.DataFrame] = []
        chunk_cands: list[pl.DataFrame] = []
        chunk_mets: list[pl.DataFrame] = []
        for idx, key in enumerate(keys, 1):
            locus_candidates = cand_parts.pop(key)
            locus_profile = prof_parts.pop(key, empty_profile) if has_prof_locus else profile
            locus_metrics = metrics_parts.pop(key, empty_metrics) if metrics is not None else None
            result: StrategyResult = strategy(locus_profile, locus_candidates, locus_metrics)
            chunk_loci.append(result.locus)
            chunk_cands.append(result.candidates)
            chunk_mets.append(result.metrics)
            if idx % 256 == 0:
                locus_rows.append(pl.concat(chunk_loci, how="diagonal_relaxed"))
                candidate_rows.append(pl.concat(chunk_cands, how="diagonal_relaxed"))
                metric_rows.append(pl.concat(chunk_mets, how="diagonal_relaxed"))
                chunk_loci.clear()
                chunk_cands.clear()
                chunk_mets.clear()
        if chunk_loci:
            locus_rows.append(pl.concat(chunk_loci, how="diagonal_relaxed"))
            candidate_rows.append(pl.concat(chunk_cands, how="diagonal_relaxed"))
            metric_rows.append(pl.concat(chunk_mets, how="diagonal_relaxed"))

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
        pl.concat(metric_rows, how="diagonal_relaxed").unique() if metric_rows else pl.DataFrame(),
    )


DERIVED_EVIDENCE_VERSION = "boundary_tests_v1"


def policy_strategy_defaults(policy: AnnotationPolicy) -> dict[str, Any]:
    """Extract optional CLI threshold defaults from a versioned policy bundle.

    This is a minimal bridge for ``translonscorer annotate --policy-dir``: it
    reads declared values from ``thresholds.yaml`` when present without
    embedding biological defaults or redesigning the policy schema.
    """
    defaults: dict[str, Any] = {}
    boundary = policy.thresholds.get("boundary")
    if isinstance(boundary, dict) and boundary.get("min_init_rise") is not None:
        defaults["density_threshold"] = float(boundary["min_init_rise"])
    competition = policy.thresholds.get("competition")
    if isinstance(competition, dict) and competition.get("start_margin_min") is not None:
        defaults["margin"] = float(competition["start_margin_min"])
    return defaults


def cached_boundary_event_tests(
    measurements: pl.DataFrame,
    scores: pl.DataFrame | None,
    *,
    cache_dir: str | Path | None,
    measurement_version: str,
    group: str,
    tier: str,
    test_alpha: float,
) -> tuple[pl.DataFrame, dict[str, Any]]:
    """Compute or reuse event-level boundary statistical tests.

    The cache key depends solely on measurement identity (``measurement_version``
    and observed ``run_id`` values) and evidence-derivation parameters
    (``DERIVED_EVIDENCE_VERSION``, ``group``, ``tier``, ``test_alpha``), keeping
    measurement, evidence derivation, and annotation policy independently versioned.
    """
    run_ids: set[str] = set()
    for frame in (scores, measurements):
        if frame is not None and not frame.is_empty() and "run_id" in frame.columns:
            run_ids.update(str(v) for v in frame["run_id"].drop_nulls().unique().to_list())
    key_payload = {
        "measurement_version": str(measurement_version),
        "measurement_run_ids": sorted(run_ids),
        "derivation_version": DERIVED_EVIDENCE_VERSION,
        "group": str(group),
        "tier": str(tier),
        "test_alpha": float(test_alpha),
    }
    cache_key = hashlib.sha256(
        json.dumps(key_payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()[:16]
    info: dict[str, Any] = {
        **key_payload,
        "cache_key": cache_key,
        "cache_hit": False,
        "cache_path": None,
    }
    if cache_dir is not None:
        entry_dir = Path(cache_dir).resolve() / cache_key
        parquet_path = entry_dir / "event_tests.parquet"
        meta_path = entry_dir / "derivation_meta.json"
        info["cache_path"] = str(parquet_path)
        if parquet_path.is_file() and meta_path.is_file():
            try:
                meta = json.loads(meta_path.read_text(encoding="utf-8"))
                if (
                    meta.get("cache_key") == cache_key
                    and meta.get("derivation_version") == DERIVED_EVIDENCE_VERSION
                ):
                    info["cache_hit"] = True
                    return pl.read_parquet(parquet_path), info
            except Exception:
                pass
        event_tests = evaluate_boundary_measurements(
            measurements, scores=scores, test_alpha=test_alpha
        )
        entry_dir.mkdir(parents=True, exist_ok=True)
        event_tests.write_parquet(parquet_path, compression="zstd", compression_level=6)
        meta_path.write_text(json.dumps(info, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        return event_tests, info

    event_tests = evaluate_boundary_measurements(measurements, scores=scores, test_alpha=test_alpha)
    return event_tests, info


def write_strategy_run(
    run: StrategyRun,
    out_dir: str | Path,
    *,
    event_tests: pl.DataFrame | None = None,
    provenance: dict[str, Any] | None = None,
) -> None:
    """Write stable, narrow decision outputs for one annotation run."""
    destination = Path(out_dir)
    destination.mkdir(parents=True, exist_ok=True)
    run.locus_decisions.write_parquet(
        destination / "locus_decisions.parquet", compression="zstd", compression_level=6
    )
    run.candidate_decisions.write_parquet(
        destination / "candidate_decisions.parquet", compression="zstd", compression_level=6
    )
    if not run.metrics.is_empty():
        run.metrics.write_parquet(
            destination / "strategy_metrics.parquet", compression="zstd", compression_level=6
        )
    if event_tests is not None and not event_tests.is_empty():
        event_tests.write_parquet(
            destination / "event_tests.parquet", compression="zstd", compression_level=6
        )
    if provenance is not None:
        (destination / "annotation_provenance.json").write_text(
            json.dumps(provenance, indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )
