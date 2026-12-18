import json
from pathlib import Path

import polars as pl
import pytest

from TranslonScorer.annotation import body_frame_dominance_strategy
from TranslonScorer.annotation.benchmark import (
    FDR_TARGETS,
    build_failure_attribution,
    load_coverage_sim_inputs,
    load_manifest,
    profile_to_metrics,
    run_benchmark,
)


def test_profile_adapter_rejects_truth_columns_and_preserves_inconclusive_events():
    profile = pl.DataFrame(
        {
            "locus_id": ["L1"] * 6,
            "position": list(range(6)),
            "count": [0, 0, 0, 0, 0, 0],
            "frame": [0, 1, 2, 0, 1, 2],
        }
    )
    candidates = pl.DataFrame(
        {"locus_id": ["L1"], "candidate_id": ["A"], "start": [1], "end": [5], "frame": [0]}
    )
    metrics = profile_to_metrics(profile, candidates)
    assert metrics.height == 1
    assert metrics["density_test_status"][0] == "INCONCLUSIVE"
    with pytest.raises(ValueError, match="truth columns"):
        profile_to_metrics(profile, candidates.with_columns(pl.lit(True).alias("active")))


def test_shared_body_keeps_locus_evidence_and_marks_attribution_unresolved():
    profile = pl.DataFrame(
        {"locus_id": ["L1"] * 10, "position": list(range(10)), "count": [3] * 10}
    )
    candidates = pl.DataFrame(
        {
            "locus_id": ["L1", "L1"],
            "candidate_id": ["upstream", "nested"],
            "start": [0, 3],
            "end": [10, 10],
            "frame": [0, 0],
        }
    )
    metrics = profile_to_metrics(profile, candidates)
    nested = metrics.filter(pl.col("candidate_id") == "nested")
    assert nested["body_positions"][0] == 7
    assert nested["unique_body_positions"][0] == 0
    assert nested["attribution_status"][0] == "SHARED_ONLY"
    assert nested["density_delta"][0] is not None
    assert nested["density_test_status"][0] == "INCONCLUSIVE"


def test_shared_body_policy_reports_observed_unresolved_instead_of_low_observability():
    profile = pl.DataFrame(
        {
            "locus_id": ["L1"] * 10,
            "position": list(range(10)),
            "count": [3] * 10,
            "frame": [0] * 10,
        }
    )
    candidates = pl.DataFrame(
        {
            "locus_id": ["L1", "L1"],
            "candidate_id": ["upstream", "nested"],
            "start": [0, 3],
            "end": [10, 10],
            "frame": [0, 0],
        }
    )
    metrics = profile_to_metrics(profile, candidates)
    result = body_frame_dominance_strategy(profile, candidates, metrics, threshold=0.1)
    nested = result.candidates.filter(pl.col("candidate_id") == "nested")
    assert nested["locus_support"][0] == "OBSERVED"
    assert nested["start_attribution"][0] == "SHARED_ONLY"
    assert nested["release_category"][0] == "observed_signal_chain_unresolved"


def test_benchmark_runs_all_layouts_and_fdr_targets(tmp_path):
    manifest = tmp_path / "manifest.json"
    manifest.write_text(
        json.dumps(
            {
                "version": 1,
                "scenarios": [
                    {
                        "scenario_id": "smoke",
                        "layout": "isolated",
                        "n_loci": 2,
                        "candidates": [
                            {
                                "candidate_id": "a",
                                "start": 3,
                                "end": 18,
                                "frame": 0,
                                "active": True,
                            },
                            {
                                "candidate_id": "b",
                                "start": 24,
                                "end": 36,
                                "frame": 1,
                                "active": False,
                            },
                        ],
                        "read_depths": [30],
                        "loadings": [0.5],
                        "seeds": [7],
                    }
                ],
            }
        )
    )
    output = run_benchmark(manifest, tmp_path / "out")
    assert set(output["operating_points"]["target_fdr"]) == set(FDR_TARGETS)
    assert set(output["operating_points"]["strategy"]) == {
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
    }
    assert (tmp_path / "out" / "candidate_decisions.tsv").is_file()
    assert (tmp_path / "out" / "event_metrics.tsv").is_file()
    assert (tmp_path / "out" / "event_summary.tsv").is_file()
    assert (tmp_path / "out" / "run_manifest.json").is_file()
    assert (tmp_path / "out" / "failure_attribution.tsv").is_file()
    assert (tmp_path / "out" / "failure_summary.tsv").is_file()
    assert (tmp_path / "out" / "attribution_summary.tsv").is_file()
    assert "observed_locus_recall" in output["operating_points"].columns


def test_failure_attribution_explains_missing_and_threshold_blockers():
    decisions = pl.DataFrame(
        {
            "strategy": ["full-evidence", "body-frame"],
            "selected": [False, False],
            "truth_active": [True, True],
            "decision_reason": ["metric_unavailable", "body_frame_dominance_below_threshold"],
            "body_frame_dominance": [None, 0.1],
            "body_frame_dominance_test_status": ["INCONCLUSIVE", "DETECTED"],
            "body_uniformity": [None, 0.8],
            "body_uniformity_test_status": ["INCONCLUSIVE", "DETECTED"],
            "density_delta": [0.8, 0.8],
            "density_test_status": ["DETECTED", "DETECTED"],
            "periodicity_delta": [0.8, 0.8],
            "periodicity_test_status": ["DETECTED", "DETECTED"],
            "stop_dropoff": [1.0, 1.0],
            "stop_dropoff_test_status": ["DETECTED", "DETECTED"],
            "parameter_frame_threshold": [0.2, 0.5],
            "parameter_uniformity_threshold": [0.5, 0.5],
            "parameter_density_threshold": [0.0, 0.0],
            "parameter_periodicity_threshold": [0.0, 0.0],
            "parameter_stop_threshold": [0.0, 0.0],
        }
    )
    failures = build_failure_attribution(decisions)
    assert (
        failures.filter(pl.col("strategy") == "full-evidence")["primary_blocker"][0]
        == "missing_frame"
    )
    assert (
        failures.filter(pl.col("strategy") == "body-frame")["primary_blocker"][0]
        == "below_threshold_frame"
    )


def test_repository_manifest_loads():
    manifest = Path(
        "/Users/jackt/projects/all-RiboSeq/annotation_policy_pilot/coverage_benchmark_manifest.json"
    )
    if not manifest.is_file():
        pytest.skip("external annotation_policy_pilot manifest not present in this checkout")
    scenarios = load_manifest(manifest)
    assert {scenario.layout for scenario in scenarios} == {
        "isolated",
        "same_frame_shared_stop",
        "different_frame_overlap",
    }


def test_coverage_sim_export_normalizes_to_truth_free_inputs(tmp_path):
    profile_path = tmp_path / "profile.tsv"
    layout_path = tmp_path / "layout.tsv"
    truth_path = tmp_path / "truth.tsv"
    profile_path.write_text(
        "transcript_id\ttx_position\tobserved_count\tobserved_frame\nTX1\t1\t2\t0\nTX1\t2\t0\t1\n"
    )
    layout_path.write_text(
        "transcript_id\tcandidate_id\tcandidate_start_tx_1based\tcandidate_end_tx_1based\tcandidate_frame\nTX1\tA\t1\t3\t0\n"
    )
    truth_path.write_text("candidate_id\ttruth_active\nA\ttrue\n")
    profile, candidates, truth = load_coverage_sim_inputs(profile_path, layout_path, truth_path)
    assert set(profile.columns) == {"locus_id", "position", "count", "frame"}
    assert "truth_active" not in candidates.columns
    assert truth is not None and truth["truth_active"][0] is True


def test_coverage_sim_adapter_keeps_sample_loci_separate(tmp_path):
    profile_path = tmp_path / "profile.tsv"
    layout_path = tmp_path / "layout.tsv"
    profile_path.write_text(
        "transcript_id\tsample_id\ttx_position\tobserved_count\tobserved_frame\n"
        "TX1\tR1\t1\t2\t0\n"
        "TX1\tR2\t1\t4\t0\n"
    )
    layout_path.write_text(
        "transcript_id\tcandidate_id\tcandidate_start_tx_1based\tcandidate_end_tx_1based\tcandidate_frame\n"
        "TX1\tA\t1\t3\t0\n"
    )
    profile, candidates, _ = load_coverage_sim_inputs(profile_path, layout_path)
    assert set(profile["locus_id"]) == {"TX1:R1", "TX1:R2"}
    assert set(candidates["locus_id"]) == {"TX1:R1", "TX1:R2"}
