"""Small, pure annotation strategies for simulation experiments.

The public strategy shape is deliberately direct::

    result = strategy(profile, candidates, metrics)

``profile`` is the raw profile DataFrame for one locus. ``candidates`` is the
candidate table for that locus. ``metrics`` is an optional shared, wide metric
table keyed by ``candidate_id``. A strategy may derive additional metrics from
the profile and returns them in :class:`StrategyResult`; it does not read files,
use simulator truth, or own calibration.
"""

from __future__ import annotations

from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import dataclass
from typing import Callable, Iterator, Optional

import polars as pl

_MULTI_LOCUS_MODE: ContextVar[bool] = ContextVar("_MULTI_LOCUS_MODE", default=False)


@contextmanager
def multi_locus_mode() -> Iterator[None]:
    """Allow `_score_table` to evaluate all loci in one whole-table pass."""
    token = _MULTI_LOCUS_MODE.set(True)
    try:
        yield
    finally:
        _MULTI_LOCUS_MODE.reset(token)


CandidateScore = Callable[[dict], Optional[float]]
CandidateDecision = Callable[[dict, Optional[float]], tuple[bool, str]]
EvidenceGate = tuple[str, float, Optional[str], str]


@dataclass(frozen=True)
class StrategyResult:
    """Outputs from one strategy invocation on one locus."""

    locus: pl.DataFrame
    candidates: pl.DataFrame
    metrics: pl.DataFrame


def _inputs(
    profile: pl.DataFrame,
    candidates: pl.DataFrame,
    metrics: pl.DataFrame | None,
) -> tuple[str, pl.DataFrame, pl.DataFrame]:
    del profile
    if "candidate_id" not in candidates.columns:
        raise ValueError("candidates must contain candidate_id")
    if "locus_id" not in candidates.columns:
        raise ValueError("candidates must contain locus_id")
    if candidates.height == 0:
        raise ValueError("candidates must contain at least one row")
    locus_ids = candidates["locus_id"].unique().to_list()
    if len(locus_ids) != 1:
        raise ValueError("one strategy call must receive candidates for exactly one locus")
    if metrics is None:
        metrics = candidates.select("candidate_id")
    elif "candidate_id" not in metrics.columns:
        raise ValueError("metrics must contain candidate_id")
    joined = candidates.join(metrics, on="candidate_id", how="left", suffix="_metric")
    return str(locus_ids[0]), joined, metrics


def _score_table(
    profile: pl.DataFrame,
    candidates: pl.DataFrame,
    metrics: pl.DataFrame | None,
    score: CandidateScore,
    *,
    threshold: float,
    reason: str,
    decision: CandidateDecision | None = None,
    evidence_tested: tuple[str, ...] = (),
) -> StrategyResult:
    if _MULTI_LOCUS_MODE.get():
        if candidates.height == 0:
            raise ValueError("candidates must contain at least one row")
        if metrics is None:
            metric_table = candidates.select("candidate_id")
        elif "candidate_id" not in metrics.columns:
            raise ValueError("metrics must contain candidate_id")
        else:
            metric_table = metrics
        joined = candidates.join(metric_table, on="candidate_id", how="left", suffix="_metric")
        ev_list = list(evidence_tested)
        scored = []
        locus_stats: dict[str, tuple[list[str], int, bool, bool]] = {}
        for row in joined.iter_rows(named=True):
            value = score(row)
            if decision is None:
                selected = value is not None and value >= threshold
                decision_reason = reason if value is not None else "metric_unavailable"
            else:
                selected, decision_reason = decision(row, value)
            locus_support = _locus_support(row)
            attribution_status = str(row.get("attribution_status") or "UNASSESSED")
            if locus_support == "INCONCLUSIVE":
                release_category = "residual_low_observability"
            elif selected and attribution_status == "OBSERVABLE":
                release_category = "translated_locus_model_resolved"
            else:
                release_category = "observed_signal_chain_unresolved"
            lid = str(row["locus_id"])
            cid = str(row["candidate_id"])
            scored.append(
                {
                    "locus_id": row["locus_id"],
                    "candidate_id": row["candidate_id"],
                    "score": value,
                    "selected": selected,
                    "decision_reason": decision_reason,
                    "evidence_tested": ev_list,
                    "locus_support": locus_support,
                    "start_attribution": attribution_status,
                    "release_category": release_category,
                }
            )
            st = locus_stats.get(lid)
            is_inc = ("inconclusive" in decision_reason) or ("no_measurement" in decision_reason)
            has_res = release_category == "translated_locus_model_resolved"
            has_unres = release_category == "observed_signal_chain_unresolved"
            if st is None:
                locus_stats[lid] = (
                    [cid] if selected else [],
                    1 if is_inc else 0,
                    has_res,
                    has_unres,
                )
            else:
                sel_ids, inc_n, prev_res, prev_unres = st
                if selected:
                    sel_ids.append(cid)
                locus_stats[lid] = (
                    sel_ids,
                    inc_n + (1 if is_inc else 0),
                    prev_res or has_res,
                    prev_unres or has_unres,
                )
        candidate_decisions = pl.DataFrame(scored)
        l_ids: list[str] = []
        l_states: list[str] = []
        l_counts: list[int] = []
        l_starts: list[list[str]] = []
        l_cats: list[str] = []
        for lid in sorted(locus_stats):
            sel_ids, inc_n, has_res, has_unres = locus_stats[lid]
            if not sel_ids:
                state = "unresolved" if inc_n else "no_supported_start"
            elif len(sel_ids) == 1:
                state = "one_supported_start"
            else:
                state = "multiple_supported_starts"
            rcat = (
                "translated_locus_model_resolved"
                if has_res
                else (
                    "observed_signal_chain_unresolved"
                    if has_unres
                    else "residual_low_observability"
                )
            )
            l_ids.append(lid)
            l_states.append(state)
            l_counts.append(len(sel_ids))
            l_starts.append(sel_ids)
            l_cats.append(rcat)
        locus_decision = pl.DataFrame(
            {
                "locus_id": l_ids,
                "state": l_states,
                "n_supported_starts": l_counts,
                "supported_starts": l_starts,
                "release_category": l_cats,
            }
        )
        return StrategyResult(locus_decision, candidate_decisions, metric_table)

    locus_id, joined, metric_table = _inputs(profile, candidates, metrics)
    scored = []
    for row in joined.iter_rows(named=True):
        value = score(row)
        if decision is None:
            selected = value is not None and value >= threshold
            decision_reason = reason if value is not None else "metric_unavailable"
        else:
            selected, decision_reason = decision(row, value)
        locus_support = _locus_support(row)
        attribution_status = str(row.get("attribution_status") or "UNASSESSED")
        if locus_support == "INCONCLUSIVE":
            release_category = "residual_low_observability"
        elif selected and attribution_status == "OBSERVABLE":
            release_category = "translated_locus_model_resolved"
        else:
            release_category = "observed_signal_chain_unresolved"
        scored.append(
            {
                "locus_id": row["locus_id"],
                "candidate_id": row["candidate_id"],
                "score": value,
                "selected": selected,
                "decision_reason": decision_reason,
                "evidence_tested": list(evidence_tested),
                "locus_support": locus_support,
                "start_attribution": attribution_status,
                "release_category": release_category,
            }
        )
    candidate_decisions = pl.DataFrame(scored)
    selected_ids: list[str] = candidate_decisions.filter(pl.col("selected"))[
        "candidate_id"
    ].to_list()
    inconclusive = candidate_decisions.filter(
        pl.col("decision_reason").str.contains("inconclusive|no_measurement")
    ).height
    if not selected_ids:
        state = "unresolved" if inconclusive else "no_supported_start"
    elif len(selected_ids) == 1:
        state = "one_supported_start"
    else:
        state = "multiple_supported_starts"
    locus_decision = pl.DataFrame(
        {
            "locus_id": [locus_id],
            "state": [state],
            "n_supported_starts": [len(selected_ids)],
            "supported_starts": [selected_ids],
            "release_category": [
                (
                    "translated_locus_model_resolved"
                    if any(
                        value == "translated_locus_model_resolved"
                        for value in candidate_decisions["release_category"].to_list()
                    )
                    else (
                        "observed_signal_chain_unresolved"
                        if any(
                            value == "observed_signal_chain_unresolved"
                            for value in candidate_decisions["release_category"].to_list()
                        )
                        else "residual_low_observability"
                    )
                )
            ],
        }
    )
    return StrategyResult(locus_decision, candidate_decisions, metric_table)


def _locus_support(row: dict) -> str:
    """Classify locus evidence without making start attribution a prerequisite."""
    body_positions = row.get("body_positions")
    if body_positions is not None and int(body_positions or 0) <= 0:
        return "INCONCLUSIVE"
    body_reads = row.get("body_reads")
    if body_reads is not None and float(body_reads or 0.0) > 0:
        return "OBSERVED"
    for column in (
        "density_delta",
        "periodicity_delta",
        "body_frame_dominance",
        "body_uniformity",
        "stop_dropoff",
    ):
        if row.get(column) is not None:
            return "OBSERVED"
    return "INCONCLUSIVE"


def _test_decision(
    row: dict,
    value: Optional[float],
    *,
    threshold: float,
    metric_prefix: str,
    reason: str,
) -> tuple[bool, str]:
    """Apply a score threshold, then an optional context-aware event test."""
    if value is None:
        return False, "metric_unavailable"
    if value < threshold:
        return False, reason
    status = row.get(f"{metric_prefix}_test_status")
    if status is None or status == "DETECTED":
        return True, reason
    if status == "CONTRADICTED":
        return False, f"{metric_prefix}_test_contradicted"
    return False, f"{metric_prefix}_test_inconclusive"


def density_boundary_strategy(
    profile: pl.DataFrame,
    candidates: pl.DataFrame,
    metrics: pl.DataFrame | None = None,
    *,
    threshold: float = 0.0,
) -> StrategyResult:
    """Retain every candidate with a positive density transition."""
    return apply_evidence_policy(
        profile,
        candidates,
        metrics,
        gates=(("density_delta", threshold, "density", "density_boundary"),),
        reason="density_boundary",
    )


def periodicity_boundary_strategy(
    profile: pl.DataFrame,
    candidates: pl.DataFrame,
    metrics: pl.DataFrame | None = None,
    *,
    threshold: float = 0.0,
) -> StrategyResult:
    """Retain every candidate with a positive frame/periodicity transition."""
    return apply_evidence_policy(
        profile,
        candidates,
        metrics,
        gates=(("periodicity_delta", threshold, "periodicity", "periodicity_boundary"),),
        reason="periodicity_boundary",
    )


def body_frame_dominance_strategy(
    profile: pl.DataFrame,
    candidates: pl.DataFrame,
    metrics: pl.DataFrame | None = None,
    *,
    threshold: float = 0.0,
) -> StrategyResult:
    """Call candidates whose body frame dominates the other frames."""
    return apply_evidence_policy(
        profile,
        candidates,
        metrics,
        gates=(
            ("body_frame_dominance", threshold, "body_frame_dominance", "body_frame_dominance"),
        ),
        reason="body_frame_dominance",
    )


def body_frame_uniformity_strategy(
    profile: pl.DataFrame,
    candidates: pl.DataFrame,
    metrics: pl.DataFrame | None = None,
    *,
    frame_threshold: float = 0.0,
    uniformity_threshold: float = 0.0,
) -> StrategyResult:
    """Require body frame dominance and sufficiently uniform body signal."""
    return apply_evidence_policy(
        profile,
        candidates,
        metrics,
        gates=(
            (
                "body_frame_dominance",
                frame_threshold,
                "body_frame_dominance",
                "body_frame_dominance",
            ),
            ("body_uniformity", uniformity_threshold, "body_uniformity", "body_uniformity"),
        ),
        reason="body_frame_dominance_and_uniformity",
    )


def body_frame_stop_dropoff_strategy(
    profile: pl.DataFrame,
    candidates: pl.DataFrame,
    metrics: pl.DataFrame | None = None,
    *,
    frame_threshold: float = 0.0,
    stop_threshold: float = 0.0,
) -> StrategyResult:
    """Require body frame dominance and a supported terminal drop-off."""
    return apply_evidence_policy(
        profile,
        candidates,
        metrics,
        gates=(
            (
                "body_frame_dominance",
                frame_threshold,
                "body_frame_dominance",
                "body_frame_dominance",
            ),
            ("stop_dropoff", stop_threshold, "stop_dropoff", "stop_dropoff"),
        ),
        reason="body_frame_dominance_and_stop_dropoff",
    )


def apply_evidence_policy(
    profile: pl.DataFrame,
    candidates: pl.DataFrame,
    metrics: pl.DataFrame | None,
    *,
    gates: tuple[EvidenceGate, ...],
    reason: str,
) -> StrategyResult:
    """Apply a named AND policy while retaining every failed candidate.

    Each gate is ``(metric_column, threshold, event_prefix, label)``.  A
    missing metric remains unavailable.  When an event prefix is supplied,
    its context-aware test status is also required to be usable.
    """

    def score(row: dict) -> float | None:
        values = [row.get(column) for column, _, _, _ in gates]
        if any(value is None for value in values):
            return None
        return float(sum(float(value) for value in values if value is not None))

    def decision(row: dict, value: Optional[float]) -> tuple[bool, str]:
        if value is None:
            return False, "metric_unavailable"
        for column, threshold, event_prefix, label in gates:
            metric = row.get(column)
            if metric is None:
                return False, "metric_unavailable"
            if float(metric) < threshold:
                return False, f"{label}_below_threshold"
            if event_prefix is not None:
                passed, event_reason = _test_decision(
                    row,
                    float(metric),
                    threshold=float("-inf"),
                    metric_prefix=event_prefix,
                    reason=label,
                )
                if not passed:
                    return False, event_reason
        return True, reason

    return _score_table(
        profile,
        candidates,
        metrics,
        score,
        threshold=float("-inf"),
        reason=reason,
        decision=decision,
        evidence_tested=tuple(label for _, _, _, label in gates),
    )


def _evidence_gate_strategy(
    profile: pl.DataFrame,
    candidates: pl.DataFrame,
    metrics: pl.DataFrame | None,
    *,
    gates: tuple[EvidenceGate, ...],
    reason: str,
) -> StrategyResult:
    """Backward-compatible private alias for the canonical policy engine."""
    return apply_evidence_policy(
        profile,
        candidates,
        metrics,
        gates=gates,
        reason=reason,
    )


def density_and_frame_strategy(
    profile: pl.DataFrame,
    candidates: pl.DataFrame,
    metrics: pl.DataFrame | None = None,
    *,
    density_threshold: float = 0.0,
    frame_threshold: float = 0.0,
) -> StrategyResult:
    """Require a density transition and candidate-frame dominance."""
    return _evidence_gate_strategy(
        profile,
        candidates,
        metrics,
        gates=(
            ("density_delta", density_threshold, "density", "density_boundary"),
            (
                "body_frame_dominance",
                frame_threshold,
                "body_frame_dominance",
                "body_frame_dominance",
            ),
        ),
        reason="density_and_body_frame",
    )


def density_frame_uniformity_strategy(
    profile: pl.DataFrame,
    candidates: pl.DataFrame,
    metrics: pl.DataFrame | None = None,
    *,
    density_threshold: float = 0.0,
    frame_threshold: float = 0.0,
    uniformity_threshold: float = 0.0,
) -> StrategyResult:
    """Require density, frame dominance, and distributed body signal."""
    return _evidence_gate_strategy(
        profile,
        candidates,
        metrics,
        gates=(
            ("density_delta", density_threshold, "density", "density_boundary"),
            (
                "body_frame_dominance",
                frame_threshold,
                "body_frame_dominance",
                "body_frame_dominance",
            ),
            ("body_uniformity", uniformity_threshold, "body_uniformity", "body_uniformity"),
        ),
        reason="density_body_frame_and_uniformity",
    )


def density_frame_stop_strategy(
    profile: pl.DataFrame,
    candidates: pl.DataFrame,
    metrics: pl.DataFrame | None = None,
    *,
    density_threshold: float = 0.0,
    frame_threshold: float = 0.0,
    stop_threshold: float = 0.0,
) -> StrategyResult:
    """Require density, frame dominance, and terminal stop drop-off."""
    return _evidence_gate_strategy(
        profile,
        candidates,
        metrics,
        gates=(
            ("density_delta", density_threshold, "density", "density_boundary"),
            (
                "body_frame_dominance",
                frame_threshold,
                "body_frame_dominance",
                "body_frame_dominance",
            ),
            ("stop_dropoff", stop_threshold, "stop_dropoff", "stop_dropoff"),
        ),
        reason="density_body_frame_and_stop_dropoff",
    )


def frame_and_periodicity_strategy(
    profile: pl.DataFrame,
    candidates: pl.DataFrame,
    metrics: pl.DataFrame | None = None,
    *,
    frame_threshold: float = 0.0,
    periodicity_threshold: float = 0.0,
) -> StrategyResult:
    """Require candidate-frame dominance and a periodicity transition."""
    return _evidence_gate_strategy(
        profile,
        candidates,
        metrics,
        gates=(
            (
                "body_frame_dominance",
                frame_threshold,
                "body_frame_dominance",
                "body_frame_dominance",
            ),
            ("periodicity_delta", periodicity_threshold, "periodicity", "periodicity_boundary"),
        ),
        reason="body_frame_and_periodicity",
    )


def full_evidence_strategy(
    profile: pl.DataFrame,
    candidates: pl.DataFrame,
    metrics: pl.DataFrame | None = None,
    *,
    density_threshold: float = 0.0,
    periodicity_threshold: float = 0.0,
    frame_threshold: float = 0.0,
    uniformity_threshold: float = 0.0,
    stop_threshold: float = 0.0,
) -> StrategyResult:
    """Require the full profile evidence bundle before selecting a candidate."""
    return _evidence_gate_strategy(
        profile,
        candidates,
        metrics,
        gates=(
            ("density_delta", density_threshold, "density", "density_boundary"),
            ("periodicity_delta", periodicity_threshold, "periodicity", "periodicity_boundary"),
            (
                "body_frame_dominance",
                frame_threshold,
                "body_frame_dominance",
                "body_frame_dominance",
            ),
            ("body_uniformity", uniformity_threshold, "body_uniformity", "body_uniformity"),
            ("stop_dropoff", stop_threshold, "stop_dropoff", "stop_dropoff"),
        ),
        reason="full_evidence_bundle",
    )


def policy_global_cutoff_strategy(
    profile: pl.DataFrame,
    candidates: pl.DataFrame,
    metrics: pl.DataFrame | None = None,
    *,
    body_reads_threshold: float = 0.0,
    frame_threshold: float = 0.0,
    stop_threshold: float = 0.0,
) -> StrategyResult:
    """Profile-contract proxy for the global count/frame/stop policy."""
    return _evidence_gate_strategy(
        profile,
        candidates,
        metrics,
        gates=(
            ("body_reads", body_reads_threshold, None, "body_reads"),
            (
                "body_frame_dominance",
                frame_threshold,
                "body_frame_dominance",
                "body_frame_dominance",
            ),
            ("stop_dropoff", stop_threshold, "stop_dropoff", "stop_dropoff"),
        ),
        reason="policy_global_cutoff",
    )


def policy_depth_calibrated_strategy(
    profile: pl.DataFrame,
    candidates: pl.DataFrame,
    metrics: pl.DataFrame | None = None,
    *,
    body_reads_threshold: float = 0.0,
    frame_threshold: float = 0.0,
    uniformity_threshold: float = 0.0,
    stop_threshold: float = 0.0,
) -> StrategyResult:
    """Profile-contract proxy for the depth-aware evidence policy."""
    return _evidence_gate_strategy(
        profile,
        candidates,
        metrics,
        gates=(
            ("body_reads", body_reads_threshold, None, "body_reads"),
            (
                "body_frame_dominance",
                frame_threshold,
                "body_frame_dominance",
                "body_frame_dominance",
            ),
            ("body_uniformity", uniformity_threshold, "body_uniformity", "body_uniformity"),
            ("stop_dropoff", stop_threshold, "stop_dropoff", "stop_dropoff"),
        ),
        reason="policy_depth_calibrated",
    )


def policy_locus_comparison_strategy(
    profile: pl.DataFrame,
    candidates: pl.DataFrame,
    metrics: pl.DataFrame | None = None,
    *,
    density_threshold: float = 0.0,
    frame_threshold: float = 0.0,
) -> StrategyResult:
    """Profile-contract proxy for independent candidate comparison."""
    return density_and_frame_strategy(
        profile,
        candidates,
        metrics,
        density_threshold=density_threshold,
        frame_threshold=frame_threshold,
    )


def policy_v1_strategy(
    profile: pl.DataFrame,
    candidates: pl.DataFrame,
    metrics: pl.DataFrame | None = None,
    *,
    density_threshold: float = 0.0,
    periodicity_threshold: float = 0.0,
    frame_threshold: float = 0.0,
    uniformity_threshold: float = 0.0,
    stop_threshold: float = 0.0,
) -> StrategyResult:
    """Profile-contract proxy for the relationship-aware v1 policy bundle."""
    return full_evidence_strategy(
        profile,
        candidates,
        metrics,
        density_threshold=density_threshold,
        periodicity_threshold=periodicity_threshold,
        frame_threshold=frame_threshold,
        uniformity_threshold=uniformity_threshold,
        stop_threshold=stop_threshold,
    )


def policy_v1_fixed_strategy(
    profile: pl.DataFrame,
    candidates: pl.DataFrame,
    metrics: pl.DataFrame | None = None,
    *,
    body_reads_threshold: float = 20.0,
    density_threshold: float = 0.50,
    frame_threshold: float = 0.10,
    uniformity_threshold: float = 0.50,
    stop_threshold: float = 1.0,
) -> StrategyResult:
    """Apply the provisional thresholds from the v1 policy bundle."""
    return _evidence_gate_strategy(
        profile,
        candidates,
        metrics,
        gates=(
            ("body_reads", body_reads_threshold, None, "body_reads"),
            ("density_delta", density_threshold, "density", "density_boundary"),
            (
                "body_frame_dominance",
                frame_threshold,
                "body_frame_dominance",
                "body_frame_dominance",
            ),
            ("body_uniformity", uniformity_threshold, "body_uniformity", "body_uniformity"),
            ("stop_dropoff", stop_threshold, "stop_dropoff", "stop_dropoff"),
        ),
        reason="policy_v1_fixed_thresholds",
    )


def density_and_periodicity_strategy(
    profile: pl.DataFrame,
    candidates: pl.DataFrame,
    metrics: pl.DataFrame | None = None,
    *,
    density_threshold: float = 0.0,
    periodicity_threshold: float = 0.0,
) -> StrategyResult:
    """Require both density and periodicity transitions for each candidate."""
    return apply_evidence_policy(
        profile,
        candidates,
        metrics,
        gates=(
            ("density_delta", density_threshold, "density", "density_boundary"),
            ("periodicity_delta", periodicity_threshold, "periodicity", "periodicity_boundary"),
        ),
        reason="density_and_periodicity_boundary",
    )


def winner_with_margin_strategy(
    profile: pl.DataFrame,
    candidates: pl.DataFrame,
    metrics: pl.DataFrame | None = None,
    *,
    score_column: str = "density_delta",
    threshold: float = 0.0,
    margin: float = 0.0,
) -> StrategyResult:
    """Select one winner only when it clears a score and separation margin."""
    locus_id, joined, metric_table = _inputs(profile, candidates, metrics)
    if score_column not in joined.columns:
        raise ValueError(f"metrics do not contain {score_column}")
    rows = [row for row in joined.iter_rows(named=True) if row[score_column] is not None]
    rows = [
        row
        for row in rows
        if row.get(f"{score_column.removesuffix('_delta')}_test_status") in (None, "DETECTED")
    ]
    ordered = sorted(rows, key=lambda row: (-row[score_column], row["candidate_id"]))
    selected_id = None
    reason = "winner_not_separated"
    if ordered:
        second = ordered[1][score_column] if len(ordered) > 1 else float("-inf")
        if ordered[0][score_column] >= threshold and ordered[0][score_column] - second >= margin:
            selected_id = ordered[0]["candidate_id"]
            reason = "winner_with_margin"
    candidate_decisions = pl.DataFrame(
        [
            {
                "locus_id": row["locus_id"],
                "candidate_id": row["candidate_id"],
                "score": row[score_column],
                "selected": row["candidate_id"] == selected_id,
                "decision_reason": (
                    reason
                    if row["candidate_id"] == selected_id
                    else (
                        "winner_not_separated"
                        if row[score_column] is not None
                        else "metric_unavailable"
                    )
                ),
            }
            for row in joined.iter_rows(named=True)
        ]
    )
    locus_decision = pl.DataFrame(
        {
            "locus_id": [locus_id],
            "state": ["one_supported_start" if selected_id else "unresolved"],
            "n_supported_starts": [1 if selected_id else 0],
            "supported_starts": [[selected_id] if selected_id else []],
        }
    )
    return StrategyResult(locus_decision, candidate_decisions, metric_table)


BATCH_SAFE_STRATEGIES = frozenset(
    {
        density_boundary_strategy,
        periodicity_boundary_strategy,
        body_frame_dominance_strategy,
        body_frame_uniformity_strategy,
        body_frame_stop_dropoff_strategy,
        density_and_frame_strategy,
        density_frame_uniformity_strategy,
        density_frame_stop_strategy,
        frame_and_periodicity_strategy,
        full_evidence_strategy,
        policy_global_cutoff_strategy,
        policy_depth_calibrated_strategy,
        policy_v1_fixed_strategy,
        density_and_periodicity_strategy,
    }
)
