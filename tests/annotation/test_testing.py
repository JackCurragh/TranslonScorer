import polars as pl

from TranslonScorer.annotation.testing import (
    evaluate_boundary_measurements,
    evaluate_density_change,
    evaluate_periodicity_change,
)


def test_density_test_accounts_for_codon_exposure_and_returns_effect_and_p_value():
    result = evaluate_density_change(300, 30, 30, 30)
    assert result["density_effect"] > 0
    assert result["density_p_value"] < 0.001
    assert result["density_test_status"] == "DETECTED"


def test_short_sparse_density_event_is_inconclusive_not_negative():
    result = evaluate_density_change(1, 0, 3, 3)
    assert result["density_effect"] > 0
    assert result["density_test_status"] == "INCONCLUSIVE"


def test_periodicity_test_uses_frame_counts_not_wilcoxon_scores():
    result = evaluate_periodicity_change(90, 120, 10, 90)
    assert result["periodicity_effect"] > 0
    assert result["periodicity_p_value"] < 0.001
    assert result["periodicity_test_status"] == "DETECTED"


def test_continuous_signal_uses_codon_summary_variance():
    result = evaluate_density_change(
        300,
        30,
        30,
        30,
        body_sumsq=3000,
        outer_sumsq=60,
        signal_unit="track_units",
    )
    assert result["density_test_method"] == "welch_t_from_codon_summaries"
    assert result["density_p_value"] < 1e-10
    assert result["density_test_status"] == "DETECTED"


def test_boundary_tests_keep_event_context():
    measurements = pl.DataFrame(
        {
            "event_id": [1, 1, 1, 1],
            "aspect": ["init"] * 4,
            "window_side": ["upstream", "downstream"] * 2,
            "window_nt": [9, 9, 18, 18],
            "signal": [30.0, 300.0, 60.0, 600.0],
            "n_codons": [3, 3, 6, 6],
            "frame_0": [10.0, 240.0, 20.0, 480.0],
            "signal_unit": ["raw_count"] * 4,
        }
    )
    out = evaluate_boundary_measurements(measurements)
    assert out.height == 1
    assert out["test_window_nt"][0] == 18
    assert out["density_test_status"][0] == "DETECTED"
    assert out["body_codons"][0] == 6
