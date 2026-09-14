"""Evidence features derived from stored measurements (docs/evidence_architecture.md §6.3).

Count-derivable features are views: redefining one never needs rescoring. Each
function takes one measurement family's rows, as read by
``io.store.read_measurements``, and returns them with derived columns. The
definitions are listed per family in ``scoring/registry.py``.

Public API
----------
frame_fractions          — frame_composition → candidate / alternative-frame fractions, decoy margin
                           and its one-sided binomial p
codon_breadth            — frame_composition (whole) → codon breadth and top-codon share
boundary_density_change  — boundary_window → per-window log density and frame change
dropoff                  — dropoff_window → Chothani drop-off
"""

from __future__ import annotations

import numpy as np
import polars as pl

_KEYS = ["event_id", "group", "tier", "window_nt"]


def _ratio(num: pl.Expr, den: pl.Expr) -> pl.Expr:
    return pl.when(den > 0).then(num / den).otherwise(None)


def _beats_best_decoy_p(batch: pl.Series) -> pl.Series:
    from scipy.stats import binom

    parts = batch.struct.unnest()
    k = np.rint(parts["candidate"].to_numpy().astype(float))
    n = k + np.rint(parts["decoy"].to_numpy().astype(float))
    ok = parts["counts"].to_numpy().astype(bool) & (n > 0)
    out = np.full(len(k), np.nan)
    out[ok] = binom.sf(k[ok] - 1, n[ok], 0.5)
    return pl.Series(out).fill_nan(None)


def candidate_vs_best_decoy_p(candidate: pl.Expr, decoy: pl.Expr, counts: pl.Expr) -> pl.Expr:
    """One-sided binomial p that the candidate frame out-reads the stronger
    alternative frame: P(X >= candidate), X ~ Binomial(candidate + decoy, 1/2).
    Directional — frame signal split unevenly between the two alternative
    frames is not evidence for the candidate. Null where ``counts`` is false
    (non-count signal units, §7) or there is no signal in either frame."""
    return pl.struct(
        candidate.alias("candidate"), decoy.alias("decoy"), counts.alias("counts")
    ).map_batches(_beats_best_decoy_p, return_dtype=pl.Float64)


def _count_units(df: pl.DataFrame) -> pl.Expr:
    if "signal_unit" not in df.columns:
        return pl.lit(True)
    return (pl.col("signal_unit") == "raw_count").fill_null(False)


def frame_fractions(frame_composition: pl.DataFrame) -> pl.DataFrame:
    """Candidate and alternative-frame fractions per row, plus the frame-decoy
    comparison (§27): the two alternative frames scored on the same coverage
    are a matched null for frame assignment, not proof of translation."""
    total = pl.col("total_reads")
    best_decoy_reads = pl.max_horizontal("alt_frame_1_reads", "alt_frame_2_reads")
    return (
        frame_composition.with_columns(
            _ratio(pl.col("candidate_frame_reads"), total).alias("candidate_frame_fraction"),
            _ratio(pl.col("alt_frame_1_reads"), total).alias("alt_frame_1_fraction"),
            _ratio(pl.col("alt_frame_2_reads"), total).alias("alt_frame_2_fraction"),
        )
        .with_columns(
            pl.max_horizontal("alt_frame_1_fraction", "alt_frame_2_fraction").alias(
                "best_decoy_fraction"
            ),
        )
        .with_columns(
            (pl.col("candidate_frame_fraction") - pl.col("best_decoy_fraction")).alias(
                "candidate_minus_best_decoy"
            ),
            candidate_vs_best_decoy_p(
                pl.col("candidate_frame_reads"), best_decoy_reads, _count_units(frame_composition)
            ).alias("candidate_vs_best_decoy_p"),
        )
    )


def codon_breadth(frame_composition: pl.DataFrame) -> pl.DataFrame:
    """Codon breadth and concentration from the ``whole`` rows."""
    whole = frame_composition.filter(pl.col("window_side") == "whole")
    return whole.with_columns(
        _ratio(pl.col("n_codons_any"), pl.col("n_codons")).alias("codon_breadth_any"),
        _ratio(pl.col("n_codons_candidate_frame"), pl.col("n_codons")).alias(
            "codon_breadth_candidate_frame"
        ),
        _ratio(pl.col("top_codon_reads"), pl.col("total_reads")).alias("top_codon_fraction"),
    )


def boundary_density_change(boundary_window: pl.DataFrame, *, alpha: float = 1.0) -> pl.DataFrame:
    """One row per (event, group, tier, window size): the log2 change in robust
    density from upstream to downstream (pseudocount ``alpha``, in the rows'
    signal units) and the candidate-frame fraction on each side.

    For a start a rise is positive; for a stop a drop is negative (the stored
    ``term_drop`` score is minus this).
    """
    cols = ["median_codon_signal", "frame_0", "frame_1", "frame_2"]

    def side(name: str, tag: str) -> pl.DataFrame:
        return boundary_window.filter(pl.col("window_side") == name).select(
            _KEYS + [pl.col(c).alias(f"{tag}_{c}") for c in cols]
        )

    both = side("upstream", "up").join(side("downstream", "down"), on=_KEYS)

    def frac(tag: str) -> pl.Expr:
        total = pl.col(f"{tag}_frame_0") + pl.col(f"{tag}_frame_1") + pl.col(f"{tag}_frame_2")
        return _ratio(pl.col(f"{tag}_frame_0"), total)

    return (
        both.with_columns(
            (
                (pl.col("down_median_codon_signal") + alpha)
                / (pl.col("up_median_codon_signal") + alpha)
            )
            .log(2)
            .alias("log_density_change"),
            frac("up").alias("candidate_frame_fraction_upstream"),
            frac("down").alias("candidate_frame_fraction_downstream"),
        )
        .with_columns(
            (
                pl.col("candidate_frame_fraction_downstream")
                - pl.col("candidate_frame_fraction_upstream")
            ).alias("candidate_frame_change")
        )
        .sort(_KEYS)
    )


def dropoff(dropoff_window: pl.DataFrame) -> pl.DataFrame:
    """Chothani et al. (2022) drop-off: in-frame signal before the stop over
    before + after. Null with no signal either side."""
    return dropoff_window.with_columns(
        _ratio(
            pl.col("before_in_frame"), pl.col("before_in_frame") + pl.col("after_in_frame")
        ).alias("dropoff")
    )
