"""Regression tests for TranslonScorer Wave 2 correctness fixes."""

import numpy as np
import polars as pl

from TranslonScorer.coverage.psite_profile import size_factors
from TranslonScorer.frame.hmm import smooth_posteriors


def test_smooth_posteriors_bridges_uncovered_codons() -> None:
    """A single uncovered codon ([0, 0, 0]) must not zero out posteriors for the transcript."""
    S = np.array(
        [
            [10.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
        ],
        dtype=float,
    )
    P, path = smooth_posteriors(S, lambda_switch=2.0)
    assert np.allclose(P.sum(axis=1), 1.0)
    assert np.all(P[:, 0] > 0.8)
    assert path.tolist() == [0, 0, 0, 0, 0]


def test_size_factors_aligns_with_unsorted_sample_order() -> None:
    """size_factors must assign each factor to the right sample even when input is unsorted."""
    # Sample 'z_high' appears first in the DataFrame with 4x counts of 'a_low'
    rows = []
    for pos in range(20):
        rows.append({"sample_id": "z_high", "pos": pos, "count": 40.0})
        rows.append({"sample_id": "a_low", "pos": pos, "count": 10.0})
    df = pl.DataFrame(rows)

    sf = size_factors(df, sample_col="sample_id")
    assert sf["z_high"] > sf["a_low"]
    assert np.isclose(sf["z_high"] / sf["a_low"], 4.0)
