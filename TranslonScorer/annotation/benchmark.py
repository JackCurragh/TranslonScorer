"""Standalone, manifest-driven benchmark for translon annotation strategies.

The benchmark has two deliberately separate sides.  ``profile_to_metrics``
only sees an observed per-position profile and candidate geometry.  Truth is
kept in the scenario rows and is consumed by ``run_benchmark`` after a
strategy has run.  The included profile generator is a small deterministic
smoke source.  CoverageSim exports can be supplied through the same profile
contract without changing the calibration or evaluation code.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

import polars as pl

from .runner import make_strategy
from .testing import evaluate_density_change, evaluate_periodicity_change

FDR_TARGETS = (0.05, 0.10, 0.20)
STRATEGIES = (
    "density",
    "periodicity",
    "density-periodicity",
    "winner",
    "body-frame",
    "body-frame-uniform",
    "body-frame-stop",
    "density-frame",
    "density-frame-uniform",
    "density-frame-stop",
    "frame-periodicity",
    "full-evidence",
    "policy-global",
    "policy-depth",
    "policy-locus",
    "policy-v1",
    "policy-v1-fixed",
)
FIXED_STRATEGY_PARAMS = {
    "policy-v1-fixed": {
        "body_reads_threshold": 20.0,
        "density_threshold": 0.50,
        "frame_threshold": 0.10,
        "uniformity_threshold": 0.50,
        "stop_threshold": 1.0,
    }
}
STRATEGY_GATES = {
    "density-periodicity": (
        ("density_delta", "density_threshold"),
        ("periodicity_delta", "periodicity_threshold"),
    ),
    "body-frame-uniform": (
        ("body_frame_dominance", "frame_threshold"),
        ("body_uniformity", "uniformity_threshold"),
    ),
    "body-frame-stop": (
        ("body_frame_dominance", "frame_threshold"),
        ("stop_dropoff", "stop_threshold"),
    ),
    "density-frame": (
        ("density_delta", "density_threshold"),
        ("body_frame_dominance", "frame_threshold"),
    ),
    "density-frame-uniform": (
        ("density_delta", "density_threshold"),
        ("body_frame_dominance", "frame_threshold"),
        ("body_uniformity", "uniformity_threshold"),
    ),
    "density-frame-stop": (
        ("density_delta", "density_threshold"),
        ("body_frame_dominance", "frame_threshold"),
        ("stop_dropoff", "stop_threshold"),
    ),
    "frame-periodicity": (
        ("body_frame_dominance", "frame_threshold"),
        ("periodicity_delta", "periodicity_threshold"),
    ),
    "full-evidence": (
        ("density_delta", "density_threshold"),
        ("periodicity_delta", "periodicity_threshold"),
        ("body_frame_dominance", "frame_threshold"),
        ("body_uniformity", "uniformity_threshold"),
        ("stop_dropoff", "stop_threshold"),
    ),
    "policy-global": (
        ("body_reads", "body_reads_threshold"),
        ("body_frame_dominance", "frame_threshold"),
        ("stop_dropoff", "stop_threshold"),
    ),
    "policy-depth": (
        ("body_reads", "body_reads_threshold"),
        ("body_frame_dominance", "frame_threshold"),
        ("body_uniformity", "uniformity_threshold"),
        ("stop_dropoff", "stop_threshold"),
    ),
    "policy-locus": (
        ("density_delta", "density_threshold"),
        ("body_frame_dominance", "frame_threshold"),
    ),
    "policy-v1": (
        ("density_delta", "density_threshold"),
        ("periodicity_delta", "periodicity_threshold"),
        ("body_frame_dominance", "frame_threshold"),
        ("body_uniformity", "uniformity_threshold"),
        ("stop_dropoff", "stop_threshold"),
    ),
}
FAILURE_GATES = {
    "density": (("density_delta", "threshold", "density", "density"),),
    "periodicity": (("periodicity_delta", "threshold", "periodicity", "periodicity"),),
    "winner": (("density_delta", "threshold", "density", "density"),),
    "body-frame": (("body_frame_dominance", "frame_threshold", "body_frame_dominance", "frame"),),
    "body-frame-uniform": (
        ("body_frame_dominance", "frame_threshold", "body_frame_dominance", "frame"),
        ("body_uniformity", "uniformity_threshold", "body_uniformity", "uniformity"),
    ),
    "body-frame-stop": (
        ("body_frame_dominance", "frame_threshold", "body_frame_dominance", "frame"),
        ("stop_dropoff", "stop_threshold", "stop_dropoff", "stop"),
    ),
    "density-periodicity": (
        ("density_delta", "density_threshold", "density", "density"),
        ("periodicity_delta", "periodicity_threshold", "periodicity", "periodicity"),
    ),
    "density-frame": (
        ("density_delta", "density_threshold", "density", "density"),
        ("body_frame_dominance", "frame_threshold", "body_frame_dominance", "frame"),
    ),
    "density-frame-uniform": (
        ("density_delta", "density_threshold", "density", "density"),
        ("body_frame_dominance", "frame_threshold", "body_frame_dominance", "frame"),
        ("body_uniformity", "uniformity_threshold", "body_uniformity", "uniformity"),
    ),
    "density-frame-stop": (
        ("density_delta", "density_threshold", "density", "density"),
        ("body_frame_dominance", "frame_threshold", "body_frame_dominance", "frame"),
        ("stop_dropoff", "stop_threshold", "stop_dropoff", "stop"),
    ),
    "frame-periodicity": (
        ("body_frame_dominance", "frame_threshold", "body_frame_dominance", "frame"),
        ("periodicity_delta", "periodicity_threshold", "periodicity", "periodicity"),
    ),
    "full-evidence": (
        ("density_delta", "density_threshold", "density", "density"),
        ("periodicity_delta", "periodicity_threshold", "periodicity", "periodicity"),
        ("body_frame_dominance", "frame_threshold", "body_frame_dominance", "frame"),
        ("body_uniformity", "uniformity_threshold", "body_uniformity", "uniformity"),
        ("stop_dropoff", "stop_threshold", "stop_dropoff", "stop"),
    ),
    "policy-global": (
        ("body_reads", "body_reads_threshold", None, "body_reads"),
        ("body_frame_dominance", "frame_threshold", "body_frame_dominance", "frame"),
        ("stop_dropoff", "stop_threshold", "stop_dropoff", "stop"),
    ),
    "policy-depth": (
        ("body_reads", "body_reads_threshold", None, "body_reads"),
        ("body_frame_dominance", "frame_threshold", "body_frame_dominance", "frame"),
        ("body_uniformity", "uniformity_threshold", "body_uniformity", "uniformity"),
        ("stop_dropoff", "stop_threshold", "stop_dropoff", "stop"),
    ),
    "policy-locus": (
        ("density_delta", "density_threshold", "density", "density"),
        ("body_frame_dominance", "frame_threshold", "body_frame_dominance", "frame"),
    ),
    "policy-v1": (
        ("density_delta", "density_threshold", "density", "density"),
        ("periodicity_delta", "periodicity_threshold", "periodicity", "periodicity"),
        ("body_frame_dominance", "frame_threshold", "body_frame_dominance", "frame"),
        ("body_uniformity", "uniformity_threshold", "body_uniformity", "uniformity"),
        ("stop_dropoff", "stop_threshold", "stop_dropoff", "stop"),
    ),
    "policy-v1-fixed": (
        ("body_reads", "body_reads_threshold", None, "body_reads"),
        ("density_delta", "density_threshold", "density", "density"),
        ("body_frame_dominance", "frame_threshold", "body_frame_dominance", "frame"),
        ("body_uniformity", "uniformity_threshold", "body_uniformity", "uniformity"),
        ("stop_dropoff", "stop_threshold", "stop_dropoff", "stop"),
    ),
}
REQUIRED_SCENARIO_FIELDS = {
    "scenario_id",
    "layout",
    "n_loci",
    "candidates",
    "read_depths",
    "loadings",
    "seeds",
}


@dataclass(frozen=True)
class Scenario:
    """One manifest scenario with candidate geometry and truth."""

    scenario_id: str
    layout: str
    n_loci: int
    candidates: tuple[dict[str, Any], ...]
    read_depths: tuple[int, ...]
    loadings: tuple[float, ...]
    seeds: tuple[int, ...]
    frame_noise: float = 0.0
    frame_preference: float = 0.85
    background_rate: float = 0.15
    calibration: bool = True


def _as_tuple(value: Any, field: str) -> tuple[Any, ...]:
    if not isinstance(value, list) or not value:
        raise ValueError(f"scenario {field} must be a non-empty list")
    return tuple(value)


def load_manifest(path: str | Path) -> list[Scenario]:
    """Load and validate a versioned benchmark manifest."""
    source = Path(path)
    payload = json.loads(source.read_text(encoding="utf-8"))
    if not isinstance(payload, dict) or not isinstance(payload.get("scenarios"), list):
        raise ValueError("benchmark manifest must contain a scenarios list")
    scenarios: list[Scenario] = []
    for raw in payload["scenarios"]:
        if not isinstance(raw, dict):
            raise ValueError("each benchmark scenario must be an object")
        missing = REQUIRED_SCENARIO_FIELDS - set(raw)
        if missing:
            raise ValueError(f"scenario is missing fields: {', '.join(sorted(missing))}")
        candidates = _as_tuple(raw["candidates"], "candidates")
        for candidate in candidates:
            if not isinstance(candidate, dict) or not {
                "candidate_id",
                "start",
                "end",
                "frame",
                "active",
            } <= set(candidate):
                raise ValueError("each candidate needs candidate_id, start, end, frame, and active")
            if int(candidate["end"]) <= int(candidate["start"]):
                raise ValueError("candidate end must be greater than start")
        scenarios.append(
            Scenario(
                scenario_id=str(raw["scenario_id"]),
                layout=str(raw["layout"]),
                n_loci=int(raw["n_loci"]),
                candidates=tuple(dict(candidate) for candidate in candidates),
                read_depths=tuple(int(v) for v in _as_tuple(raw["read_depths"], "read_depths")),
                loadings=tuple(float(v) for v in _as_tuple(raw["loadings"], "loadings")),
                seeds=tuple(int(v) for v in _as_tuple(raw["seeds"], "seeds")),
                frame_noise=float(raw.get("frame_noise", 0.0)),
                frame_preference=float(raw.get("frame_preference", 0.85)),
                background_rate=float(raw.get("background_rate", 0.15)),
                calibration=bool(raw.get("calibration", True)),
            )
        )
    if not scenarios:
        raise ValueError("benchmark manifest has no scenarios")
    return scenarios


def _normalise_profile(profile: pl.DataFrame) -> pl.DataFrame:
    required = {"locus_id", "position", "count"}
    missing = required - set(profile.columns)
    if missing:
        raise ValueError(f"profile is missing columns: {', '.join(sorted(missing))}")
    result = profile
    if "frame" not in result.columns:
        result = result.with_columns((pl.col("position") % 3).cast(pl.Int64).alias("frame"))
    return result.with_columns(
        pl.col("locus_id").cast(pl.Utf8),
        pl.col("position").cast(pl.Int64),
        pl.col("count").cast(pl.Float64),
        pl.col("frame").cast(pl.Int64),
    )


def profile_to_metrics(
    profile: pl.DataFrame, candidates: pl.DataFrame, *, test_alpha: float = 0.05
) -> pl.DataFrame:
    """Derive density and frame-periodicity metrics from observed profiles.

    Candidate truth columns are intentionally rejected. Candidate-specific
    positions are retained as a separate attribution scope.  The primary
    body, density, periodicity, frame, and uniformity measurements use the
    complete candidate span, because shared signal is still valid evidence
    that the locus is translated.  Unique positions are used only for the
    optional start-attribution measurements and never make the locus metric
    unavailable.
    """
    profile = _normalise_profile(profile)
    required = {"locus_id", "candidate_id", "start", "end", "frame"}
    missing = required - set(candidates.columns)
    if missing:
        raise ValueError(f"candidates are missing columns: {', '.join(sorted(missing))}")
    forbidden = {"active", "truth_active", "truth"} & set(candidates.columns)
    if forbidden:
        raise ValueError("truth columns must stay outside strategy inputs")
    rows: list[dict[str, Any]] = []
    for candidate in candidates.iter_rows(named=True):
        locus_id = str(candidate["locus_id"])
        start, end = int(candidate["start"]), int(candidate["end"])
        competitors = candidates.filter(pl.col("locus_id") == locus_id)
        covered_by_other = (
            (pl.col("start") < end)
            & (pl.col("end") > start)
            & (pl.col("candidate_id") != candidate["candidate_id"])
        )
        overlapping = competitors.filter(covered_by_other)
        locus_profile = profile.filter(pl.col("locus_id") == locus_id)
        in_span = locus_profile.filter((pl.col("position") >= start) & (pl.col("position") < end))
        if overlapping.is_empty():
            specific = in_span
        else:
            other_intervals = [
                (int(row["start"]), int(row["end"])) for row in overlapping.iter_rows(named=True)
            ]
            specific = in_span.filter(
                ~pl.any_horizontal(
                    [
                        (pl.col("position") >= other_start) & (pl.col("position") < other_end)
                        for other_start, other_end in other_intervals
                    ]
                )
            )
        outer = locus_profile.filter(
            ((pl.col("position") >= start - 30) & (pl.col("position") < start))
            | ((pl.col("position") >= end) & (pl.col("position") < end + 30))
        )
        body_count = float(in_span["count"].sum() or 0.0)
        unique_body_count = float(specific["count"].sum() or 0.0)
        outer_count = float(outer["count"].sum() or 0.0)
        body_frame = float(
            in_span.filter(pl.col("frame") == int(candidate["frame"]))["count"].sum() or 0.0
        )
        outer_frame = float(
            outer.filter(pl.col("frame") == int(candidate["frame"]))["count"].sum() or 0.0
        )

        def body_shape_metrics(measured: pl.DataFrame, measured_count: float) -> dict[str, Any]:
            """Calculate frame dominance and uniformity for one scope."""
            frame = float(
                measured.filter(pl.col("frame") == int(candidate["frame"]))["count"].sum() or 0.0
            )
            counts = [
                float(measured.filter(pl.col("frame") == frame_id)["count"].sum() or 0.0)
                for frame_id in range(3)
            ]
            dominance = None
            uniformity = None
            status = "INCONCLUSIVE"
            uniformity_status = "INCONCLUSIVE"
            if measured.height >= 3 and measured_count >= 5:
                share = frame / measured_count
                other_share = (
                    max(
                        value
                        for frame_id, value in enumerate(counts)
                        if frame_id != int(candidate["frame"])
                    )
                    / measured_count
                )
                dominance = share - other_share
                status = "DETECTED"
                values = [float(value) for value in measured["count"].to_list()]
                mean = sum(values) / len(values)
                variance = sum((value - mean) ** 2 for value in values) / len(values)
                coefficient_of_variation = variance**0.5 / (mean + 0.5)
                uniformity = 1.0 / (1.0 + coefficient_of_variation)
                uniformity_status = "DETECTED"
            return {
                "frame": frame,
                "dominance": dominance,
                "dominance_status": status,
                "uniformity": uniformity,
                "uniformity_status": uniformity_status,
            }

        locus_shape = body_shape_metrics(in_span, body_count)
        attribution_shape = body_shape_metrics(specific, unique_body_count)
        stop_before = locus_profile.filter(
            (pl.col("position") >= end - 30) & (pl.col("position") < end)
        )
        stop_after = locus_profile.filter(
            (pl.col("position") >= end) & (pl.col("position") < end + 30)
        )
        stop = evaluate_density_change(
            float(stop_before["count"].sum() or 0.0),
            float(stop_after["count"].sum() or 0.0),
            stop_before.height,
            stop_after.height,
            test_alpha=test_alpha,
            signal_unit="raw_count",
        )
        density = evaluate_density_change(
            body_count,
            outer_count,
            in_span.height,
            outer.height,
            test_alpha=test_alpha,
            signal_unit="raw_count",
        )
        attribution_density = evaluate_density_change(
            unique_body_count,
            outer_count,
            specific.height,
            outer.height,
            test_alpha=test_alpha,
            signal_unit="raw_count",
        )
        periodicity = evaluate_periodicity_change(
            body_frame,
            body_count,
            outer_frame,
            outer_count,
            test_alpha=test_alpha,
            signal_unit="raw_count",
        )
        if not overlapping.is_empty() and specific.height == 0:
            attribution_status = "SHARED_ONLY"
        elif specific.height < 3 or unique_body_count < 5:
            attribution_status = "LOW_INFORMATION"
        else:
            attribution_status = "OBSERVABLE"
        shared_body_count = max(body_count - unique_body_count, 0.0)
        rows.append(
            {
                "locus_id": locus_id,
                "candidate_id": str(candidate["candidate_id"]),
                "density_delta": density["density_effect"],
                "density_test_p": density["density_p_value"],
                "density_test_status": density["density_test_status"],
                "periodicity_delta": periodicity["periodicity_effect"],
                "periodicity_test_p": periodicity["periodicity_p_value"],
                "periodicity_test_status": periodicity["periodicity_test_status"],
                "body_frame_dominance": locus_shape["dominance"],
                "body_frame_dominance_test_status": locus_shape["dominance_status"],
                "body_uniformity": locus_shape["uniformity"],
                "body_uniformity_test_status": locus_shape["uniformity_status"],
                "locus_density_delta": density["density_effect"],
                "locus_density_test_status": density["density_test_status"],
                "locus_periodicity_delta": periodicity["periodicity_effect"],
                "locus_periodicity_test_status": periodicity["periodicity_test_status"],
                "locus_body_frame_dominance": locus_shape["dominance"],
                "locus_body_uniformity": locus_shape["uniformity"],
                "attribution_density_delta": attribution_density["density_effect"],
                "attribution_density_test_status": attribution_density["density_test_status"],
                "attribution_frame_dominance": attribution_shape["dominance"],
                "attribution_uniformity": attribution_shape["uniformity"],
                "attribution_frame_dominance_test_status": attribution_shape["dominance_status"],
                "attribution_uniformity_test_status": attribution_shape["uniformity_status"],
                "attribution_status": attribution_status,
                "attribution_observable": attribution_status == "OBSERVABLE",
                "body_scope": "locus",
                "unique_body_reads": unique_body_count,
                "unique_body_positions": specific.height,
                "shared_body_reads": shared_body_count,
                "shared_body_fraction": shared_body_count / body_count if body_count else None,
                "stop_dropoff": stop["density_effect"],
                "stop_dropoff_test_p": stop["density_p_value"],
                "stop_dropoff_test_status": stop["density_test_status"],
                "body_reads": body_count,
                "outer_reads": outer_count,
                "body_positions": in_span.height,
                "outer_positions": outer.height,
                "stop_before_reads": stop["body_signal"],
                "stop_after_reads": stop["outer_signal"],
            }
        )
    return pl.DataFrame(rows)


def load_coverage_sim_inputs(
    profile_path: str | Path,
    candidate_layout_path: str | Path,
    truth_labels_path: str | Path | None = None,
) -> tuple[pl.DataFrame, pl.DataFrame, pl.DataFrame | None]:
    """Normalize the profile export from ``run_coverageSim_shared_stop.R``.

    The returned candidate table is truth-free and can be passed directly to
    ``profile_to_metrics`` and the strategies.  Truth labels are returned as a
    separate table for the evaluator when a labels path is provided.
    """
    raw_profile = pl.read_csv(profile_path, separator="\t")
    profile = raw_profile.rename(
        {"tx_position": "position", "observed_count": "count", "observed_frame": "frame"}
    )
    if "sample_id" in profile.columns:
        profile = profile.with_columns(
            pl.concat_str([pl.col("transcript_id"), pl.col("sample_id")], separator=":").alias(
                "locus_id"
            )
        )
    else:
        profile = profile.with_columns(pl.col("transcript_id").alias("locus_id"))
    profile = profile.select("locus_id", "position", "count", "frame")
    layout = pl.read_csv(candidate_layout_path, separator="\t").rename(
        {
            "candidate_start_tx_1based": "start",
            "candidate_end_tx_1based": "end",
            "candidate_frame": "frame",
        }
    )
    if "sample_id" in raw_profile.columns:
        sample_map = raw_profile.select("transcript_id", "sample_id").unique()
        layout = layout.join(sample_map, on="transcript_id", how="inner").with_columns(
            pl.concat_str([pl.col("transcript_id"), pl.col("sample_id")], separator=":").alias(
                "locus_id"
            )
        )
    else:
        layout = layout.with_columns(pl.col("transcript_id").alias("locus_id"))
    layout = layout.select("locus_id", "candidate_id", "start", "end", "frame")
    truth = (
        pl.read_csv(truth_labels_path, separator="\t") if truth_labels_path is not None else None
    )
    return profile, layout, truth


def build_external_cases(
    profile: pl.DataFrame,
    candidates: pl.DataFrame,
    truth: pl.DataFrame,
    *,
    scenario_id: str = "coverage_sim",
    layout: str = "external",
) -> list[dict[str, Any]]:
    """Build deterministic calibration/held-out cases from exported profiles."""
    required = {"candidate_id", "truth_active"}
    missing = required - set(truth.columns)
    if missing:
        raise ValueError(f"truth labels are missing columns: {', '.join(sorted(missing))}")
    metrics = profile_to_metrics(profile, candidates)
    truth_by_candidate = {
        row["candidate_id"]: bool(row["truth_active"])
        for row in truth.select("candidate_id", "truth_active").unique().iter_rows(named=True)
    }
    truth_by_locus_candidate: dict[tuple[str, str], bool] = {}
    if "locus_id" in truth.columns:
        truth_by_locus_candidate = {
            (str(row["locus_id"]), row["candidate_id"]): bool(row["truth_active"])
            for row in truth.select("locus_id", "candidate_id", "truth_active")
            .unique()
            .iter_rows(named=True)
        }
    cases: list[dict[str, Any]] = []
    for locus_id in sorted(candidates["locus_id"].unique().to_list()):
        digest = hashlib.sha256(str(locus_id).encode("utf-8")).hexdigest()
        split = "heldout" if int(digest[:8], 16) % 5 == 0 else "calibration"
        locus_candidates = candidates.filter(pl.col("locus_id") == locus_id)
        truth_values = [
            truth_by_locus_candidate.get(
                (locus_id, row["candidate_id"]),
                truth_by_candidate.get(row["candidate_id"], False),
            )
            for row in locus_candidates.iter_rows(named=True)
        ]
        locus_truth = locus_candidates.select("locus_id", "candidate_id").with_columns(
            pl.Series("active", truth_values)
        )
        cases.append(
            {
                "scenario_id": scenario_id,
                "layout": layout,
                "split": split,
                "read_depth": None,
                "loading": None,
                "profile": profile.filter(pl.col("locus_id") == locus_id),
                "candidates": locus_candidates,
                "truth": locus_truth,
                "metrics": metrics.filter(pl.col("locus_id") == locus_id),
            }
        )
    if not any(case["split"] == "calibration" for case in cases) or not any(
        case["split"] == "heldout" for case in cases
    ):
        raise ValueError("external profile split must contain both calibration and held-out loci")
    return cases


def evaluate_external_cases(
    cases: list[Mapping[str, Any]],
    *,
    fdr_targets: Iterable[float] = FDR_TARGETS,
    strategies: Iterable[str] = STRATEGIES,
) -> tuple[pl.DataFrame, pl.DataFrame]:
    """Calibrate and evaluate callers on externally supplied profile cases."""
    summaries: list[dict[str, Any]] = []
    decisions: list[dict[str, Any]] = []
    calibration = [case for case in cases if case["split"] == "calibration"]
    heldout = [case for case in cases if case["split"] == "heldout"]
    for target in fdr_targets:
        for strategy_name in strategies:
            params = calibrate_strategy(strategy_name, calibration, float(target))
            rows: list[dict[str, Any]] = []
            for case in heldout:
                case_rows, _ = _decision_rows(strategy_name, [case], params)
                rows.extend(case_rows)
            rows = [{**row, "target_fdr": float(target)} for row in rows]
            summaries.append(
                {
                    **_summary(rows, strategy_name, float(target), "heldout"),
                    **{f"calibrated_{key}": value for key, value in params.items()},
                }
            )
            decisions.extend(rows)
    return pl.DataFrame(summaries), pl.DataFrame(decisions)


def _poisson(rng: Any, mean: float) -> int:
    return int(rng.poisson(max(float(mean), 0.0)))


def generate_smoke_case(
    scenario: Scenario, *, seed: int, read_depth: int, loading: float, split: str
) -> tuple[pl.DataFrame, pl.DataFrame, pl.DataFrame]:
    """Generate a compact count profile for a manifest scenario.

    This smoke source preserves the same observed profile contract expected of
    CoverageSim exports.  It is intended to exercise the benchmark plumbing,
    not to substitute for the R simulator's biological model.
    """
    import numpy as np

    rng = np.random.default_rng(seed)
    profile_rows: list[dict[str, Any]] = []
    candidate_rows: list[dict[str, Any]] = []
    truth_rows: list[dict[str, Any]] = []
    max_end = max(int(candidate["end"]) for candidate in scenario.candidates)
    for locus_index in range(scenario.n_loci):
        locus_id = f"{scenario.scenario_id}:{split}:{locus_index:04d}"
        locus_candidates: list[tuple[dict[str, Any], bool]] = []
        for raw in scenario.candidates:
            candidate_id = f"{locus_id}:{raw['candidate_id']}"
            row: dict[str, Any] = {
                "locus_id": locus_id,
                "candidate_id": candidate_id,
                "start": int(raw["start"]),
                "end": int(raw["end"]),
                "frame": int(raw["frame"]),
            }
            candidate_rows.append(row)
            truth_rows.append(
                {
                    "locus_id": locus_id,
                    "candidate_id": candidate_id,
                    "active": bool(raw["active"]),
                    "scenario_id": scenario.scenario_id,
                    "layout": scenario.layout,
                    "read_depth": read_depth,
                    "loading": loading,
                    "split": split,
                }
            )
            locus_candidates.append((row, bool(raw["active"])))
        total_span = max_end + 60
        active_signal = sum(loading for _, active in locus_candidates if active)
        for position in range(-30, total_span + 30):
            background = read_depth * scenario.background_rate / max(total_span + 60, 1)
            mean = background
            for candidate, active in locus_candidates:
                if not active or not (candidate["start"] <= position < candidate["end"]):
                    continue
                mean += (
                    read_depth
                    * loading
                    / max(active_signal, 1e-9)
                    * 1.4
                    / max(candidate["end"] - candidate["start"], 1)
                )
            active_here = [
                candidate
                for candidate, active in locus_candidates
                if active and candidate["start"] <= position < candidate["end"]
            ]
            if (
                active_here
                and rng.random() < scenario.frame_preference
                and rng.random() >= scenario.frame_noise
            ):
                weights = np.asarray([loading for _ in active_here], dtype=float)
                weights = weights / weights.sum()
                genomic_frame = int(
                    rng.choice([candidate["frame"] for candidate in active_here], p=weights)
                )
            else:
                genomic_frame = int(rng.integers(0, 3))
            profile_rows.append(
                {
                    "locus_id": locus_id,
                    "position": position,
                    "count": _poisson(rng, mean),
                    "frame": genomic_frame,
                }
            )
    return pl.DataFrame(profile_rows), pl.DataFrame(candidate_rows), pl.DataFrame(truth_rows)


def _selected(result: Any) -> set[str]:
    values = result.locus.get_column("supported_starts").to_list()[0]
    return set(values) if isinstance(values, list) else set(values or [])


def _decision_rows(
    strategy_name: str, cases: Iterable[Mapping[str, Any]], params: Mapping[str, float]
) -> tuple[list[dict[str, Any]], list[Any]]:
    strategy = make_strategy(strategy_name, **params)  # type: ignore[arg-type]
    rows: list[dict[str, Any]] = []
    results = []
    for case in cases:
        for locus_id in case["candidates"]["locus_id"].unique().to_list():
            locus_candidates = case["candidates"].filter(pl.col("locus_id") == locus_id)
            locus_profile = case["profile"].filter(pl.col("locus_id") == locus_id)
            locus_metrics = case["metrics"].filter(pl.col("locus_id") == locus_id)
            locus_truth = case["truth"].filter(pl.col("locus_id") == locus_id)
            result = strategy(locus_profile, locus_candidates, locus_metrics)
            selected = _selected(result)
            truth = {
                row["candidate_id"] for row in locus_truth.iter_rows(named=True) if row["active"]
            }
            metric_by_candidate = {
                row["candidate_id"]: row for row in locus_metrics.iter_rows(named=True)
            }
            candidate_by_id = {
                row["candidate_id"]: row for row in locus_candidates.iter_rows(named=True)
            }
            for row in result.candidates.iter_rows(named=True):
                candidate_id = row["candidate_id"]
                reason = str(row["decision_reason"])
                candidate_geometry = candidate_by_id.get(candidate_id, {})
                candidate_metrics = metric_by_candidate.get(candidate_id, {})
                rows.append(
                    {
                        "scenario_id": case["scenario_id"],
                        "layout": case["layout"],
                        "locus_id": row["locus_id"],
                        "candidate_id": candidate_id,
                        "strategy": strategy_name,
                        "selected": candidate_id in selected,
                        "truth_active": candidate_id in truth,
                        "unresolved": "inconclusive" in reason or "unavailable" in reason,
                        "decision_reason": reason,
                        "split": case["split"],
                        "read_depth": case["read_depth"],
                        "loading": case["loading"],
                        "candidate_start": candidate_geometry.get("start"),
                        "candidate_end": candidate_geometry.get("end"),
                        "candidate_frame": candidate_geometry.get("frame"),
                        "density_delta": candidate_metrics.get("density_delta"),
                        "density_test_status": candidate_metrics.get("density_test_status"),
                        "periodicity_delta": candidate_metrics.get("periodicity_delta"),
                        "periodicity_test_status": candidate_metrics.get("periodicity_test_status"),
                        "body_frame_dominance": candidate_metrics.get("body_frame_dominance"),
                        "body_frame_dominance_test_status": candidate_metrics.get(
                            "body_frame_dominance_test_status"
                        ),
                        "body_uniformity": candidate_metrics.get("body_uniformity"),
                        "body_uniformity_test_status": candidate_metrics.get(
                            "body_uniformity_test_status"
                        ),
                        "stop_dropoff": candidate_metrics.get("stop_dropoff"),
                        "stop_dropoff_test_status": candidate_metrics.get(
                            "stop_dropoff_test_status"
                        ),
                        "body_reads": candidate_metrics.get("body_reads"),
                        "body_positions": candidate_metrics.get("body_positions"),
                        "unique_body_reads": candidate_metrics.get("unique_body_reads"),
                        "unique_body_positions": candidate_metrics.get("unique_body_positions"),
                        "shared_body_fraction": candidate_metrics.get("shared_body_fraction"),
                        "attribution_status": candidate_metrics.get("attribution_status"),
                        "attribution_observable": candidate_metrics.get("attribution_observable"),
                        "locus_support": row.get("locus_support"),
                        "start_attribution": row.get("start_attribution"),
                        "release_category": row.get("release_category"),
                        "evidence_tested": ";".join(row.get("evidence_tested") or []),
                        "stop_before_reads": candidate_metrics.get("stop_before_reads"),
                        "stop_after_reads": candidate_metrics.get("stop_after_reads"),
                        **{f"parameter_{key}": value for key, value in params.items()},
                    }
                )
            results.append(result)
    return rows, results


def _summary(
    rows: list[dict[str, Any]], strategy: str, target: float, split: str
) -> dict[str, Any]:
    selected = [row for row in rows if row["selected"]]
    resolved = [
        row for row in selected if row.get("release_category") == "translated_locus_model_resolved"
    ]
    tp = sum(row["truth_active"] for row in selected)
    fp = len(selected) - tp
    resolved_tp = sum(row["truth_active"] for row in resolved)
    resolved_fp = len(resolved) - resolved_tp
    active = sum(row["truth_active"] for row in rows)
    unresolved_active = sum(row["truth_active"] and row["unresolved"] for row in rows)
    unresolved_inactive = sum((not row["truth_active"]) and row["unresolved"] for row in rows)
    release_unresolved_active = sum(
        row["truth_active"] and row.get("release_category") != "translated_locus_model_resolved"
        for row in rows
    )
    by_locus: dict[str, list[dict[str, Any]]] = {}
    for row in rows:
        by_locus.setdefault(str(row.get("locus_id")), []).append(row)
    active_loci = [
        group for group in by_locus.values() if any(row["truth_active"] for row in group)
    ]
    observed_loci = [
        group
        for group in by_locus.values()
        if any(row.get("locus_support") == "OBSERVED" for row in group)
    ]
    observed_active_loci = sum(any(row["truth_active"] for row in group) for group in observed_loci)
    observed_inactive_loci = sum(
        not any(row["truth_active"] for row in group) for group in observed_loci
    )
    return {
        "strategy": strategy,
        "target_fdr": target,
        "split": split,
        "candidate_rows": len(rows),
        "calls": len(selected),
        "true_positive": tp,
        "false_positive": fp,
        "precision": tp / len(selected) if selected else None,
        "recall": tp / active if active else None,
        "empirical_fdr": fp / len(selected) if selected else None,
        "unresolved_active_rate": unresolved_active / active if active else None,
        "unresolved_inactive_rate": (
            unresolved_inactive / (len(rows) - active) if len(rows) > active else None
        ),
        "resolved_calls": len(resolved),
        "resolved_true_positive": resolved_tp,
        "resolved_false_positive": resolved_fp,
        "resolved_precision": resolved_tp / len(resolved) if resolved else None,
        "resolved_recall": resolved_tp / active if active else None,
        "resolved_fdr": resolved_fp / len(resolved) if resolved else None,
        "release_unresolved_active_rate": release_unresolved_active / active if active else None,
        "observed_loci": len(observed_loci),
        "observed_active_loci": observed_active_loci,
        "observed_inactive_loci": observed_inactive_loci,
        "observed_locus_recall": observed_active_loci / len(active_loci) if active_loci else None,
        "observed_locus_fdr": (
            observed_inactive_loci / len(observed_loci) if observed_loci else None
        ),
    }


def build_failure_attribution(decisions: pl.DataFrame) -> pl.DataFrame:
    """Explain every held-out false negative by its first blocking evidence."""
    required = {"strategy", "selected", "truth_active", "decision_reason"}
    missing = required - set(decisions.columns)
    if missing:
        raise ValueError(f"decisions are missing columns: {', '.join(sorted(missing))}")
    failures: list[dict[str, Any]] = []
    for row in decisions.iter_rows(named=True):
        if row["selected"] or not row["truth_active"]:
            continue
        strategy = str(row["strategy"])
        blockers: list[str] = []
        for column, parameter, event_prefix, label in FAILURE_GATES.get(strategy, ()):
            value = row.get(column)
            if value is None:
                if (
                    row.get("unique_body_positions") is not None
                    and row["unique_body_positions"] < 3
                    and label in {"attribution", "start"}
                ):
                    blockers.append("too_few_body_positions")
                elif row.get("body_reads") is not None and row["body_reads"] < 5:
                    blockers.append("too_few_body_reads")
                else:
                    blockers.append(f"missing_{label}")
                continue
            status = row.get(f"{event_prefix}_test_status") if event_prefix else None
            if status == "INCONCLUSIVE":
                if label == "stop" and (
                    (row.get("stop_before_reads") or 0) < 5
                    or (row.get("stop_after_reads") or 0) < 2
                ):
                    blockers.append("low_information_stop")
                elif row.get("body_reads") is not None and row["body_reads"] < 5:
                    blockers.append("too_few_body_reads")
                else:
                    blockers.append(f"inconclusive_{label}")
            elif status == "CONTRADICTED":
                blockers.append(f"contradicted_{label}")
            threshold = row.get(f"parameter_{parameter}")
            if threshold is not None and float(value) < float(threshold):
                blockers.append(f"below_threshold_{label}")
        if row.get("attribution_status") == "SHARED_ONLY":
            blockers.append("start_attribution_shared")
        reason = str(row["decision_reason"])
        if not blockers and "winner_not_separated" in reason:
            blockers.append("winner_not_separated")
        if not blockers:
            blockers.append("unselected_after_policy")
        priority = (
            "shared_body_no_unique_body",
            "too_few_body_positions",
            "too_few_body_reads",
            "low_information_stop",
            "missing_",
            "inconclusive_",
            "contradicted_",
            "below_threshold_",
            "winner_not_separated",
            "start_attribution_shared",
            "unselected_after_policy",
        )
        primary = next(
            blocker
            for prefix in priority
            for blocker in blockers
            if blocker.startswith(prefix) or blocker == prefix
        )
        if primary in {"shared_body_no_unique_body", "start_attribution_shared"}:
            failure_class = "structural_shared_body"
        elif primary.startswith(("too_few_", "low_information_")):
            failure_class = "low_information"
        else:
            failure_class = primary.split("_", 1)[0]
        failures.append(
            {
                **row,
                "failure_class": failure_class,
                "primary_blocker": primary,
                "all_blockers": ";".join(dict.fromkeys(blockers)),
            }
        )
    if not failures:
        return pl.DataFrame(
            schema={"strategy": pl.Utf8, "failure_class": pl.Utf8, "primary_blocker": pl.Utf8}
        )
    return pl.DataFrame(failures)


def summarize_failure_attribution(failures: pl.DataFrame) -> pl.DataFrame:
    """Aggregate false-negative blockers by strategy, target, and scenario."""
    if failures.is_empty():
        return pl.DataFrame(
            schema={
                "strategy": pl.Utf8,
                "target_fdr": pl.Float64,
                "scenario_id": pl.Utf8,
                "layout": pl.Utf8,
                "failure_class": pl.Utf8,
                "primary_blocker": pl.Utf8,
                "false_negatives": pl.Int64,
            }
        )
    group_columns = [
        column
        for column in (
            "strategy",
            "target_fdr",
            "scenario_id",
            "layout",
            "failure_class",
            "primary_blocker",
        )
        if column in failures.columns
    ]
    return (
        failures.group_by(group_columns, maintain_order=True)
        .len()
        .rename({"len": "false_negatives"})
    )


def _calibration_rows(calibration_cases: Sequence[Mapping[str, Any]]) -> list[dict[str, Any]]:
    rows = []
    for case in calibration_cases:
        truth = {
            row["candidate_id"] for row in case["truth"].iter_rows(named=True) if row["active"]
        }
        for row in case["metrics"].iter_rows(named=True):
            rows.append({**row, "truth_active": row["candidate_id"] in truth})
    return rows


def _gate_candidates(rows: list[dict[str, Any]], column: str) -> list[float]:
    values = sorted(
        {float(row[column]) for row in rows if row[column] is not None and float(row[column]) > 0},
        reverse=True,
    )
    return [0.0, *values[:32], float("inf")]


def _gate_selection(
    rows: list[dict[str, Any]], gates: tuple[tuple[str, str], ...], params: Mapping[str, float]
) -> list[dict[str, Any]]:
    return [
        row
        for row in rows
        if all(
            row[column] is not None and float(row[column]) >= float(params[key])
            for column, key in gates
        )
    ]


def _calibrate_gates(
    rows: list[dict[str, Any]],
    gates: tuple[tuple[str, str], ...],
    target_fdr: float,
) -> dict[str, float]:
    """Coordinate-search gate thresholds without exploding with gate count."""
    params = {key: 0.0 for _, key in gates}
    candidates = {key: _gate_candidates(rows, column) for column, key in gates}
    for _ in range(3):
        for column, key in gates:
            best_params = dict(params)
            best_tp = -1
            best_fdr = float("inf")
            for threshold in candidates[key]:
                trial = {**params, key: threshold}
                selected = _gate_selection(rows, gates, trial)
                tp = sum(row["truth_active"] for row in selected)
                fp = len(selected) - tp
                fdr = fp / len(selected) if selected else 0.0
                if fdr <= target_fdr and (tp > best_tp or (tp == best_tp and fdr < best_fdr)):
                    best_params = trial
                    best_tp = tp
                    best_fdr = fdr
            params = best_params
    return params


def calibrate_strategy(
    strategy: str, calibration_cases: Sequence[Mapping[str, Any]], target_fdr: float
) -> dict[str, float]:
    """Choose thresholds using calibration truth only, maximizing TP at target FDR."""
    if strategy in FIXED_STRATEGY_PARAMS:
        return dict(FIXED_STRATEGY_PARAMS[strategy])
    rows = _calibration_rows(calibration_cases)
    if strategy in {"density", "periodicity", "winner", "body-frame"}:
        column = {
            "density": "density_delta",
            "periodicity": "periodicity_delta",
            "winner": "density_delta",
            "body-frame": "body_frame_dominance",
        }[strategy]
        key = "frame_threshold" if strategy == "body-frame" else "threshold"
        return _calibrate_gates(rows, ((column, key),), target_fdr)
    gates = STRATEGY_GATES.get(strategy)
    if gates is None:
        raise ValueError(f"strategy has no calibration gates: {strategy}")
    return _calibrate_gates(rows, gates, target_fdr)


def run_benchmark(manifest_path: str | Path, out_dir: str | Path) -> dict[str, Any]:
    """Run calibration and held-out evaluation for every manifest scenario."""
    scenarios = load_manifest(manifest_path)
    destination = Path(out_dir)
    destination.mkdir(parents=True, exist_ok=True)
    all_cases: list[dict[str, Any]] = []
    profile_rows: list[pl.DataFrame] = []
    truth_rows: list[pl.DataFrame] = []
    event_rows: list[pl.DataFrame] = []
    for scenario in scenarios:
        for split, seed_offset in (("calibration", 0), ("heldout", 10000)):
            if split == "calibration" and not scenario.calibration:
                continue
            for seed in scenario.seeds:
                for read_depth in scenario.read_depths:
                    for loading in scenario.loadings:
                        profile, candidates, truth = generate_smoke_case(
                            scenario,
                            seed=seed + seed_offset,
                            read_depth=read_depth,
                            loading=loading,
                            split=split,
                        )
                        metrics = profile_to_metrics(profile, candidates)
                        all_cases.append(
                            {
                                "scenario_id": scenario.scenario_id,
                                "layout": scenario.layout,
                                "split": split,
                                "read_depth": read_depth,
                                "loading": loading,
                                "profile": profile,
                                "candidates": candidates,
                                "truth": truth,
                                "metrics": metrics,
                            }
                        )
                        profile_rows.append(
                            profile.with_columns(
                                pl.lit(scenario.scenario_id).alias("scenario_id"),
                                pl.lit(split).alias("split"),
                                pl.lit(read_depth).alias("read_depth"),
                                pl.lit(loading).alias("loading"),
                            )
                        )
                        truth_rows.append(truth)
                        event_rows.append(
                            metrics.with_columns(
                                pl.lit(scenario.scenario_id).alias("scenario_id"),
                                pl.lit(scenario.layout).alias("layout"),
                                pl.lit(split).alias("split"),
                                pl.lit(read_depth).alias("read_depth"),
                                pl.lit(loading).alias("loading"),
                            )
                        )
    summaries: list[dict[str, Any]] = []
    decision_rows: list[dict[str, Any]] = []
    for target in FDR_TARGETS:
        for strategy_name in STRATEGIES:
            calibration = [case for case in all_cases if case["split"] == "calibration"]
            params = calibrate_strategy(strategy_name, calibration, target)
            heldout = [case for case in all_cases if case["split"] == "heldout"]
            rows: list[dict[str, Any]] = []
            for case in heldout:
                case_rows, _ = _decision_rows(strategy_name, [case], params)
                rows.extend(case_rows)
            rows = [{**row, "target_fdr": target} for row in rows]
            summaries.append(
                {
                    **_summary(rows, strategy_name, target, "heldout"),
                    **{f"calibrated_{key}": value for key, value in params.items()},
                }
            )
            decision_rows.extend(rows)
    decisions_frame = pl.DataFrame(decision_rows)
    decisions_frame.write_csv(destination / "candidate_decisions.tsv", separator="\t")
    failures = build_failure_attribution(decisions_frame)
    failures.write_csv(destination / "failure_attribution.tsv", separator="\t")
    summarize_failure_attribution(failures).write_csv(
        destination / "failure_summary.tsv", separator="\t"
    )
    pl.DataFrame(summaries).write_csv(destination / "operating_points.tsv", separator="\t")
    if profile_rows:
        pl.concat(profile_rows, how="diagonal_relaxed").write_csv(
            destination / "profiles.tsv", separator="\t"
        )
    if truth_rows:
        pl.concat(truth_rows, how="diagonal_relaxed").write_csv(
            destination / "truth.tsv", separator="\t"
        )
    if event_rows:
        event_frame = pl.concat(event_rows, how="diagonal_relaxed")
        event_frame.write_csv(destination / "event_metrics.tsv", separator="\t")
        event_summary_rows: list[dict[str, Any]] = []
        event_metrics = {
            "density_delta": "density_test_status",
            "periodicity_delta": "periodicity_test_status",
            "body_frame_dominance": "body_frame_dominance_test_status",
            "body_uniformity": "body_uniformity_test_status",
            "stop_dropoff": "stop_dropoff_test_status",
        }
        for keys, group in event_frame.group_by(
            ["scenario_id", "layout", "split"], maintain_order=True
        ):
            for metric, status_column in event_metrics.items():
                values = group[metric].drop_nulls()
                statuses = group[status_column]
                mean_val = values.mean() if values.len() else None
                median_val = values.median() if values.len() else None
                event_summary_rows.append(
                    {
                        "scenario_id": keys[0],
                        "layout": keys[1],
                        "split": keys[2],
                        "metric": metric,
                        "candidate_events": group.height,
                        "measured_events": values.len(),
                        "inconclusive_events": int((statuses == "INCONCLUSIVE").sum()),
                        "detected_events": int((statuses == "DETECTED").sum()),
                        "contradicted_events": int((statuses == "CONTRADICTED").sum()),
                        "mean_effect": (
                            float(mean_val) if isinstance(mean_val, (int, float)) else None
                        ),
                        "median_effect": (
                            float(median_val) if isinstance(median_val, (int, float)) else None
                        ),
                    }
                )
        pl.DataFrame(event_summary_rows).write_csv(
            destination / "event_summary.tsv", separator="\t"
        )
        if "attribution_status" in event_frame.columns:
            event_frame.group_by(
                ["scenario_id", "layout", "split", "attribution_status"], maintain_order=True
            ).len().rename({"len": "candidate_events"}).write_csv(
                destination / "attribution_summary.tsv", separator="\t"
            )
    decision_frame = pl.DataFrame(decision_rows)
    locus_rows: list[dict[str, Any]] = []
    if not decision_frame.is_empty():
        for keys, group in decision_frame.group_by(
            ["strategy", "target_fdr", "split", "scenario_id", "layout", "locus_id"],
            maintain_order=True,
        ):
            selected = group.filter(pl.col("selected"))
            active = group.filter(pl.col("truth_active"))
            locus_rows.append(
                {
                    "strategy": keys[0],
                    "target_fdr": keys[1],
                    "split": keys[2],
                    "scenario_id": keys[3],
                    "layout": keys[4],
                    "locus_id": keys[5],
                    "n_calls": selected.height,
                    "n_active": active.height,
                    "n_true_positive": selected.filter(pl.col("truth_active")).height,
                    "n_false_positive": selected.filter(~pl.col("truth_active")).height,
                    "n_unresolved_active": active.filter(pl.col("unresolved")).height,
                    "exact_active_set": set(selected["candidate_id"].to_list())
                    == set(active["candidate_id"].to_list()),
                }
            )
    pl.DataFrame(locus_rows).write_csv(destination / "locus_decisions.tsv", separator="\t")
    manifest = {
        "benchmark": "standalone_translon_annotation_smoke",
        "manifest": str(Path(manifest_path).resolve()),
        "fdr_targets": list(FDR_TARGETS),
        "strategies": list(STRATEGIES),
        "scenarios": [asdict(scenario) for scenario in scenarios],
        "profile_source": "deterministic Python smoke generator; replace with CoverageSim profile export using the same contract",
        "outputs": [
            "profiles.tsv",
            "truth.tsv",
            "event_metrics.tsv",
            "event_summary.tsv",
            "attribution_summary.tsv",
            "candidate_decisions.tsv",
            "failure_attribution.tsv",
            "failure_summary.tsv",
            "locus_decisions.tsv",
            "operating_points.tsv",
        ],
    }
    (destination / "run_manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return {
        "out_dir": str(destination),
        "operating_points": pl.DataFrame(summaries),
        "candidate_decisions": pl.DataFrame(decision_rows),
    }
