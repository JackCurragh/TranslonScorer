"""New significance lenses from docs/significance_testing_plan.md that don't
fit naturally alongside the boundary-axes tests (elongation, CIF,
attribution). Termination dropoff significance/continuity lives in
test_boundary_axes.py instead, next to the periodicity test it reuses.
"""

from __future__ import annotations

import numpy as np
import polars as pl
import pytest

from TranslonScorer.model import MeasurementParams
from TranslonScorer.scoring import derived
from TranslonScorer.scoring.aspects import _elong_body_uniformity, score_elongation_event
from TranslonScorer.scoring.signature import cif_codon_contiguity, cif_codon_significance

_PARAMS = MeasurementParams()


# ---------------------------------------------------------------------------
# Directional frame test: the candidate frame against its best decoy
# ---------------------------------------------------------------------------


def _decoy_p(candidate, alt1, alt2, unit="raw_count"):
    rows = pl.DataFrame(
        {
            "candidate_frame_reads": [float(candidate)],
            "alt_frame_1_reads": [float(alt1)],
            "alt_frame_2_reads": [float(alt2)],
            "total_reads": [float(candidate + alt1 + alt2)],
            "signal_unit": [unit],
        }
    )
    return derived.frame_fractions(rows)["candidate_vs_best_decoy_p"][0]


def test_decoy_test_detects_a_dominant_candidate_frame():
    assert _decoy_p(300, 20, 15) < 1e-10


def test_decoy_test_is_directional():
    # the chi-square it replaces called this "significant": signal is uneven,
    # but it sits in an alternative frame, not the candidate's
    assert _decoy_p(34, 33, 100) > 0.99


def test_decoy_test_is_null_without_signal_or_on_track_units():
    assert _decoy_p(0, 0, 0) is None
    assert _decoy_p(300, 20, 15, unit="track_units") is None


def test_score_elongation_event_has_no_count_tests_on_track_units():
    coverage = {p: (10.0 if p % 3 == 0 else 1.0) for p in range(0, 300)}
    s = score_elongation_event(0, 300, 0, 1, coverage, params=_PARAMS, count_units=False)
    assert "frame_chisq_p" not in s
    assert s["cif_significance"] is None
    assert s["count_statistics_unavailable"] == "non_count_units"
    assert s["body_uniformity_p"] is not None  # rank-based: kept on any units


# ---------------------------------------------------------------------------
# CIF per-codon significance (significance_testing_plan §3)
# ---------------------------------------------------------------------------


def test_cif_codon_significance_none_for_wrong_length():
    assert cif_codon_significance(np.zeros(7)) is None


def test_cif_codon_significance_no_testable_codons_below_floor():
    # 30 codons, 5 reads each -- below the default min_reads=10 floor.
    signal = np.tile([3.0, 1.0, 1.0], 30)
    result = cif_codon_significance(signal, min_reads=10)
    assert result is not None
    assert result["n_testable"] == 0
    assert result["frac_significant"] is None
    assert result["n_codons"] == 30


def test_cif_codon_significance_detects_dominant_codons():
    # 20 codons, each with 30 reads, 27 of them frame-0 (90%) -- clearly
    # significant vs the 1/3 null at n=30.
    signal = np.tile([27.0, 2.0, 1.0], 20)
    result = cif_codon_significance(signal, min_reads=10, alpha=0.05)
    assert result["n_testable"] == 20
    assert result["frac_significant"] == pytest.approx(1.0)
    assert all(result["sig_mask"])


def test_cif_codon_significance_low_for_uniform_codons():
    # Depth clears the floor, but frame-0 share is exactly the chance rate.
    signal = np.tile([10.0, 10.0, 10.0], 20)
    result = cif_codon_significance(signal, min_reads=10, alpha=0.05)
    assert result["n_testable"] == 20
    assert result["frac_significant"] == pytest.approx(0.0)


def test_cif_codon_contiguity_none_with_no_significant_codons():
    assert cif_codon_contiguity([False] * 10) is None


def test_cif_codon_contiguity_clustered_vs_scattered():
    clustered = cif_codon_contiguity([False, True, True, True, True, False, False, False])
    scattered = cif_codon_contiguity([True, False, True, False, True, False, True, False])
    assert clustered["max_run_frac"] == pytest.approx(1.0)
    assert clustered["n_runs"] == 1
    assert scattered["max_run_frac"] == pytest.approx(0.25)
    assert scattered["n_runs"] == 4


# ---------------------------------------------------------------------------
# Elongation body-uniformity (significance_testing_plan §2, "Uniformity")
# ---------------------------------------------------------------------------


def test_elong_body_uniformity_none_below_codon_floor():
    vec = np.tile([9.0, 1.0, 1.0], 6)  # 6 codons total, 3 per half -- below floor
    assert _elong_body_uniformity(vec, min_codons=5) is None


def test_elong_body_uniformity_large_p_for_consistent_body():
    vec = np.tile([9.0, 1.0, 1.0], 40)  # same periodicity throughout
    p = _elong_body_uniformity(vec, min_codons=5)
    assert p is None or p > 0.05


def test_elong_body_uniformity_small_p_for_a_local_patch():
    # First half: strong frame-0 periodicity. Second half: flat/uniform.
    first = np.tile([27.0, 1.0, 1.0], 20)
    second = np.tile([9.0, 9.0, 9.0], 20)
    vec = np.concatenate([first, second])
    p = _elong_body_uniformity(vec, min_codons=5)
    assert p is not None
    assert p < 0.05


def test_score_elongation_event_carries_body_uniformity_p():
    coverage = {p: (10.0 if p % 3 == 0 else 1.0) for p in range(0, 300)}
    s = score_elongation_event(0, 300, 0, 1, coverage, params=_PARAMS)
    assert "body_uniformity_p" in s
