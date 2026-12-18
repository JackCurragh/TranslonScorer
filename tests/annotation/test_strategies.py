import polars as pl

from TranslonScorer.annotation import (
    body_frame_dominance_strategy,
    body_frame_stop_dropoff_strategy,
    body_frame_uniformity_strategy,
    density_and_frame_strategy,
    density_and_periodicity_strategy,
    density_boundary_strategy,
    density_frame_stop_strategy,
    density_frame_uniformity_strategy,
    evaluate_strategy,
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


def inputs():
    profile = pl.DataFrame({"position": [10, 13, 16], "count": [4, 5, 6]})
    candidates = pl.DataFrame({"locus_id": ["L1", "L1"], "candidate_id": ["A", "B"]})
    metrics = pl.DataFrame(
        {
            "candidate_id": ["A", "B"],
            "density_delta": [1.2, 0.2],
            "periodicity_delta": [0.8, 0.1],
        }
    )
    return profile, candidates, metrics


def test_independent_strategies_can_retain_multiple_candidates():
    profile, candidates, metrics = inputs()
    density = density_boundary_strategy(profile, candidates, metrics)
    assert density.locus["supported_starts"][0].to_list() == ["A", "B"]
    combined = density_and_periodicity_strategy(
        profile, candidates, metrics, density_threshold=0.5, periodicity_threshold=0.5
    )
    assert combined.locus["supported_starts"][0].to_list() == ["A"]


def test_periodicity_is_a_boundary_metric():
    profile, candidates, metrics = inputs()
    decision = periodicity_boundary_strategy(profile, candidates, metrics, threshold=0.5)
    assert decision.locus["supported_starts"][0].to_list() == ["A"]
    assert set(decision.candidates["decision_reason"].unique().to_list()) == {
        "periodicity_boundary",
        "periodicity_boundary_below_threshold",
    }


def test_body_frame_callers_keep_distinct_event_requirements():
    profile, candidates, _ = inputs()
    metrics = pl.DataFrame(
        {
            "candidate_id": ["A", "B"],
            "body_frame_dominance": [0.7, 0.2],
            "body_frame_dominance_test_status": ["DETECTED", "DETECTED"],
            "body_uniformity": [0.8, 0.9],
            "body_uniformity_test_status": ["DETECTED", "DETECTED"],
            "stop_dropoff": [1.1, 0.1],
            "stop_dropoff_test_status": ["DETECTED", "DETECTED"],
        }
    )
    frame = body_frame_dominance_strategy(profile, candidates, metrics, threshold=0.5)
    assert frame.locus["supported_starts"][0].to_list() == ["A"]
    uniform = body_frame_uniformity_strategy(
        profile, candidates, metrics, frame_threshold=0.5, uniformity_threshold=0.85
    )
    assert uniform.locus["supported_starts"][0].to_list() == []
    stop = body_frame_stop_dropoff_strategy(
        profile, candidates, metrics, frame_threshold=0.5, stop_threshold=1.0
    )
    assert stop.locus["supported_starts"][0].to_list() == ["A"]


def test_metric_combinations_and_policy_proxies_are_explicit():
    profile, candidates, _ = inputs()
    metrics = pl.DataFrame(
        {
            "candidate_id": ["A", "B"],
            "density_delta": [0.8, 0.2],
            "density_test_status": ["DETECTED", "DETECTED"],
            "periodicity_delta": [0.7, 0.1],
            "periodicity_test_status": ["DETECTED", "DETECTED"],
            "body_frame_dominance": [0.7, 0.2],
            "body_frame_dominance_test_status": ["DETECTED", "DETECTED"],
            "body_uniformity": [0.8, 0.9],
            "body_uniformity_test_status": ["DETECTED", "DETECTED"],
            "stop_dropoff": [1.1, 0.1],
            "stop_dropoff_test_status": ["DETECTED", "DETECTED"],
            "body_reads": [20.0, 20.0],
        }
    )
    assert density_and_frame_strategy(
        profile, candidates, metrics, density_threshold=0.5, frame_threshold=0.5
    ).locus["supported_starts"][0].to_list() == ["A"]
    assert (
        density_frame_uniformity_strategy(
            profile,
            candidates,
            metrics,
            density_threshold=0.5,
            frame_threshold=0.5,
            uniformity_threshold=0.85,
        )
        .locus["supported_starts"][0]
        .to_list()
        == []
    )
    assert density_frame_stop_strategy(
        profile, candidates, metrics, density_threshold=0.5, frame_threshold=0.5, stop_threshold=1.0
    ).locus["supported_starts"][0].to_list() == ["A"]
    assert frame_and_periodicity_strategy(
        profile, candidates, metrics, frame_threshold=0.5, periodicity_threshold=0.5
    ).locus["supported_starts"][0].to_list() == ["A"]
    assert full_evidence_strategy(
        profile,
        candidates,
        metrics,
        density_threshold=0.5,
        periodicity_threshold=0.5,
        frame_threshold=0.5,
        uniformity_threshold=0.75,
        stop_threshold=1.0,
    ).locus["supported_starts"][0].to_list() == ["A"]
    assert policy_global_cutoff_strategy(
        profile,
        candidates,
        metrics,
        body_reads_threshold=10.0,
        frame_threshold=0.5,
        stop_threshold=1.0,
    ).locus["supported_starts"][0].to_list() == ["A"]
    assert policy_depth_calibrated_strategy(
        profile,
        candidates,
        metrics,
        body_reads_threshold=10.0,
        frame_threshold=0.5,
        uniformity_threshold=0.75,
        stop_threshold=1.0,
    ).locus["supported_starts"][0].to_list() == ["A"]
    assert policy_locus_comparison_strategy(
        profile, candidates, metrics, density_threshold=0.5, frame_threshold=0.5
    ).locus["supported_starts"][0].to_list() == ["A"]
    assert policy_v1_strategy(
        profile,
        candidates,
        metrics,
        density_threshold=0.5,
        periodicity_threshold=0.5,
        frame_threshold=0.5,
        uniformity_threshold=0.75,
        stop_threshold=1.0,
    ).locus["supported_starts"][0].to_list() == ["A"]
    assert policy_v1_fixed_strategy(
        profile,
        candidates,
        metrics,
        body_reads_threshold=10.0,
        density_threshold=0.5,
        frame_threshold=0.5,
        uniformity_threshold=0.75,
        stop_threshold=1.0,
    ).locus["supported_starts"][0].to_list() == ["A"]


def test_winner_strategy_can_abstain_on_small_margin():
    profile, candidates, metrics = inputs()
    decision = winner_with_margin_strategy(
        profile, candidates, metrics, score_column="density_delta", margin=1.1
    )
    assert decision.locus["supported_starts"][0].to_list() == []
    assert decision.locus["state"][0] == "unresolved"


def test_evaluation_keeps_truth_outside_strategy():
    profile, candidates, metrics = inputs()
    result = evaluate_strategy(
        density_boundary_strategy,
        [
            {
                "profile": profile,
                "candidates": candidates,
                "metrics": metrics,
                "truth_supported_starts": {"A"},
            }
        ],
    )
    assert result["true_positive"] == 1
    assert result["false_positive"] == 1
    assert result["recall"] == 1.0
