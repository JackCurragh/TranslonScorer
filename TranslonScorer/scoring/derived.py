"""Evidence features derived from stored measurements (docs/evidence_architecture.md §6.3).

Count-derivable features are views: redefining one never needs rescoring. Each
function takes one measurement family's rows, as read by
``io.store.read_measurements``, and returns them with derived columns. The
definitions are listed per family in ``scoring/registry.py``.

Public API
----------
frame_fractions          — frame_composition → candidate / alternative-frame fractions, decoy margin
                           and its one-sided binomial p
codon_breadth            — frame_composition (whole) → codon breadth, concentration, long gaps
bleed_baseline           — frame_composition (whole) → per-group alternative-frame bleed baseline
group_consistency        — frame_composition (whole) → per-event agreement across profile groups
local_frame_stability    — frame_windows → candidate-frame dominance along a block
boundary_profile         — boundary_window → frame composition, entropy, decoy test, profile shape
boundary_density_change  — boundary_window → per-window log density and frame change
readthrough              — boundary_window (stops) → candidate-frame signal persisting past the stop
dropoff                  — dropoff_window → Chothani drop-off
site_peak_enrichment     — site_peak → candidate-codon enrichment over the local background
initiation_group_consistency — site_peak → per start and assay, agreement across profile groups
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


def expected_codon_breadth_expr(n_codons: pl.Expr, n_reads: pl.Expr) -> pl.Expr:
    """Expected occupied-codon fraction under uniform occupancy: 1 - (1 - 1/L)^N.

    Uses ``1 - exp(N * log1p(-1/L))`` for L > 1 (numerically stable across all
    depths and ORF lengths), 1.0 for L == 1 with N > 0, and null when L <= 0 or
    N <= 0.
    """
    L = n_codons.cast(pl.Float64)
    N = n_reads.cast(pl.Float64)
    return (
        pl.when((L > 1.0) & (N > 0.0))
        .then(1.0 - (N * (-1.0 / L).log1p()).exp())
        .when((L == 1.0) & (N > 0.0))
        .then(pl.lit(1.0))
        .otherwise(None)
    )


def codon_breadth(frame_composition: pl.DataFrame) -> pl.DataFrame:
    """Codon breadth, expected-breadth calibration, concentration and gap
    structure from the ``whole`` rows (§17.3–§17.5)."""
    whole = frame_composition.filter(pl.col("window_side") == "whole")
    total = pl.col("total_reads")
    extra = []
    if "top5pct_codon_reads" in whole.columns:
        extra.append(
            _ratio(pl.col("top5pct_codon_reads"), total).alias("top_5_percent_codons_fraction")
        )
    if "n_codons_in_long_zero_gaps" in whole.columns:
        extra.append(
            _ratio(pl.col("n_codons_in_long_zero_gaps"), pl.col("n_codons")).alias(
                "fraction_body_in_long_gaps"
            )
        )
    obs = _ratio(pl.col("n_codons_candidate_frame"), pl.col("n_codons"))
    exp = expected_codon_breadth_expr(pl.col("n_codons"), pl.col("candidate_frame_reads"))
    return whole.with_columns(
        _ratio(pl.col("n_codons_any"), pl.col("n_codons")).alias("codon_breadth_any"),
        obs.alias("codon_breadth_candidate_frame"),
        exp.alias("expected_codon_breadth"),
        _ratio(obs, exp).alias("obs_exp_breadth_ratio"),
        _ratio(pl.col("top_codon_reads"), total).alias("top_codon_fraction"),
        _ratio(pl.col("top3_codon_reads"), total).alias("top3_codon_fraction"),
        *extra,
    )


def bleed_baseline(
    frame_composition: pl.DataFrame, *, min_reads: float = 50.0, top_fraction: float = 0.1
) -> pl.DataFrame:
    """Per profile group, how much signal leaks into each alternative frame
    when the candidate frame is plainly the translated one (§17.7): among
    ``whole`` blocks with at least ``min_reads``, the ``top_fraction`` with the
    highest candidate-frame fraction, and the median alternative-frame
    fractions over them. Self-consistent — no reference set. Expected bleed
    from *accepted* features is a resolution-layer quantity, not this."""
    whole = frame_fractions(
        frame_composition.filter(
            (pl.col("window_side") == "whole") & (pl.col("total_reads") >= min_reads)
        )
    )
    keys = [c for c in ("group", "tier", "signal_unit") if c in whole.columns]
    if whole.is_empty():
        return pl.DataFrame(schema={k: pl.Utf8 for k in keys})
    cut = pl.col("candidate_frame_fraction").quantile(1 - top_fraction).over(keys)
    return (
        whole.filter(pl.col("candidate_frame_fraction") >= cut)
        .group_by(keys)
        .agg(
            pl.len().alias("n_blocks"),
            pl.col("candidate_frame_fraction").min().alias("min_candidate_frame_fraction"),
            pl.col("candidate_frame_fraction").median().alias("median_candidate_frame_fraction"),
            pl.col("alt_frame_1_fraction").median().alias("alt_frame_1_bleed"),
            pl.col("alt_frame_2_fraction").median().alias("alt_frame_2_bleed"),
        )
        .sort(keys)
    )


def bleed_adjusted_signal(
    frame_composition: pl.DataFrame,
    *,
    baseline: pl.DataFrame | None = None,
    min_reads: float = 50.0,
    top_fraction: float = 0.1,
) -> pl.DataFrame:
    """Estimate empirical +1/+2 bleed into candidate frame-0 in contended spans
    and compute bleed-adjusted in-frame reads and PIF per elongation event.

    In transcript orientation:
    - A competitor in ``alt_frame_1`` (+1 relative to candidate) bleeds into
      candidate frame-0 via its own +2 bleed (``alt_frame_2_bleed / f0_base``).
    - A competitor in ``alt_frame_2`` (+2 relative to candidate) bleeds into
      candidate frame-0 via its own +1 bleed (``alt_frame_1_bleed / f0_base``).

    Returns one row per ``(event_id[, group, tier, signal_unit])`` with
    ``expected_bleed_reads``, ``bleed_adjusted_in_frame_reads``, and
    ``bleed_adjusted_pif``.
    """
    keys = [c for c in ("group", "tier", "signal_unit") if c in frame_composition.columns]
    ev_keys = ["event_id"] + keys

    whole = frame_composition.filter(pl.col("window_side") == "whole").select(
        ev_keys
        + [
            pl.col("candidate_frame_reads").alias("whole_f0"),
            pl.col("total_reads").alias("whole_total"),
        ]
    )
    clean = frame_composition.filter(pl.col("window_side") == "clean").select(
        ev_keys
        + [
            pl.col("candidate_frame_reads").alias("clean_f0"),
            pl.col("total_reads").alias("clean_total"),
        ]
    )
    cont_cols = [
        pl.col("candidate_frame_reads").alias("cont_f0"),
        pl.col("alt_frame_1_reads").alias("cont_a1"),
        pl.col("alt_frame_2_reads").alias("cont_a2"),
        pl.col("total_reads").alias("cont_total"),
    ]
    if "competitors_in_alt_frame_1" in frame_composition.columns:
        cont_cols.append(pl.col("competitors_in_alt_frame_1").fill_null(0).alias("comp_a1"))
    else:
        cont_cols.append(pl.lit(0).alias("comp_a1"))
    if "competitors_in_alt_frame_2" in frame_composition.columns:
        cont_cols.append(pl.col("competitors_in_alt_frame_2").fill_null(0).alias("comp_a2"))
    else:
        cont_cols.append(pl.lit(0).alias("comp_a2"))

    contended = frame_composition.filter(pl.col("window_side") == "contended").select(
        [*ev_keys, *cont_cols]
    )

    joined = whole.join(clean, on=ev_keys, how="left").join(contended, on=ev_keys, how="left")
    joined = joined.with_columns(
        pl.col("clean_f0").fill_null(pl.col("whole_f0")),
        pl.col("clean_total").fill_null(pl.col("whole_total")),
        pl.col("cont_f0").fill_null(0.0),
        pl.col("cont_a1").fill_null(0.0),
        pl.col("cont_a2").fill_null(0.0),
        pl.col("cont_total").fill_null(0.0),
        pl.col("comp_a1").fill_null(0),
        pl.col("comp_a2").fill_null(0),
    )

    base = (
        baseline
        if baseline is not None
        else bleed_baseline(frame_composition, min_reads=min_reads, top_fraction=top_fraction)
    )
    if base.is_empty():
        joined = joined.with_columns(
            pl.lit(0.0).alias("_rate_from_a1"),
            pl.lit(0.0).alias("_rate_from_a2"),
        )
    else:
        if "median_candidate_frame_fraction" in base.columns:
            f0_base = pl.col("median_candidate_frame_fraction")
        else:
            f0_base = (1.0 - pl.col("alt_frame_1_bleed") - pl.col("alt_frame_2_bleed")).clip(
                lower_bound=1e-6
            )
        rates = base.with_columns(
            _ratio(pl.col("alt_frame_2_bleed"), f0_base).fill_null(0.0).alias("_rate_from_a1"),
            _ratio(pl.col("alt_frame_1_bleed"), f0_base).fill_null(0.0).alias("_rate_from_a2"),
        ).select(keys + ["_rate_from_a1", "_rate_from_a2"])
        if keys:
            joined = joined.join(rates, on=keys, how="left").with_columns(
                pl.col("_rate_from_a1").fill_null(0.0),
                pl.col("_rate_from_a2").fill_null(0.0),
            )
        else:
            r1 = float(rates["_rate_from_a1"][0])
            r2 = float(rates["_rate_from_a2"][0])
            joined = joined.with_columns(
                pl.lit(r1).alias("_rate_from_a1"),
                pl.lit(r2).alias("_rate_from_a2"),
            )

    exp_bleed = pl.when(pl.col("comp_a1") > 0).then(
        pl.col("cont_a1") * pl.col("_rate_from_a1")
    ).otherwise(0.0) + pl.when(pl.col("comp_a2") > 0).then(
        pl.col("cont_a2") * pl.col("_rate_from_a2")
    ).otherwise(
        0.0
    )
    return (
        joined.with_columns(exp_bleed.alias("expected_bleed_reads"))
        .with_columns(
            (
                pl.col("clean_f0")
                + (pl.col("cont_f0") - pl.col("expected_bleed_reads")).clip(lower_bound=0.0)
            ).alias("bleed_adjusted_in_frame_reads"),
            pl.min_horizontal("expected_bleed_reads", "cont_f0").alias("_removed_bleed"),
        )
        .with_columns(
            _ratio(
                pl.col("bleed_adjusted_in_frame_reads"),
                (pl.col("whole_total") - pl.col("_removed_bleed")).clip(lower_bound=0.0),
            ).alias("bleed_adjusted_pif")
        )
        .select(
            ev_keys
            + [
                "clean_f0",
                "clean_total",
                "cont_f0",
                "cont_total",
                "expected_bleed_reads",
                "bleed_adjusted_in_frame_reads",
                "bleed_adjusted_pif",
            ]
        )
    )


def group_consistency(
    frame_composition: pl.DataFrame, *, min_reads: float = 20.0, tier: str | None = "cluster"
) -> pl.DataFrame:
    """Per elongation event, across profile groups (§17.8): how many groups
    measured it, how many had at least ``min_reads``, in how many the candidate
    frame out-read both alternatives, and the median and spread of the
    candidate-frame fraction over the informative ones. ``tier`` restricts the
    groups (default: cluster groups; None for all)."""
    whole = frame_composition.filter(pl.col("window_side") == "whole")
    if tier is not None and "tier" in whole.columns:
        whole = whole.filter(pl.col("tier") == tier)
    rows = frame_fractions(whole).with_columns(
        (pl.col("total_reads") >= min_reads).alias("_informative")
    )
    dominant = pl.col("_informative") & (
        pl.col("candidate_frame_reads")
        > pl.max_horizontal("alt_frame_1_reads", "alt_frame_2_reads")
    )
    frac = pl.col("candidate_frame_fraction").filter(pl.col("_informative"))
    return (
        rows.group_by("event_id")
        .agg(
            pl.col("group").n_unique().alias("n_groups"),
            pl.col("_informative").sum().alias("n_informative_groups"),
            dominant.sum().alias("n_candidate_dominant_groups"),
            frac.median().alias("median_candidate_frame_fraction"),
            (frac.quantile(0.75) - frac.quantile(0.25)).alias("candidate_frame_fraction_iqr"),
        )
        .sort("event_id")
    )


_WINDOW_LISTS = [
    "window_n_codons",
    "window_candidate_frame_reads",
    "window_alt_frame_1_reads",
    "window_alt_frame_2_reads",
]


def local_frame_stability(
    frame_windows: pl.DataFrame, *, min_window_reads: float = 10.0
) -> pl.DataFrame:
    """Candidate-frame dominance along each block (§17.6), from the stored
    per-window frame counts: windows with at least ``min_window_reads`` are
    informative; ``fraction_candidate_dominant`` is the share of informative
    windows where the candidate frame out-reads both alternatives, with the
    mean and variance of the candidate-frame fraction across them. A block
    whose evidence comes from one stretch has a low dominant fraction."""
    keys: list[str] = [
        c for c in ("event_id", "group", "tier", "assay") if c in frame_windows.columns
    ]
    cand, a1, a2 = (
        pl.col("window_candidate_frame_reads"),
        pl.col("window_alt_frame_1_reads"),
        pl.col("window_alt_frame_2_reads"),
    )
    exploded = (
        frame_windows.select(keys + _WINDOW_LISTS)
        .with_row_index("_row")
        .explode(_WINDOW_LISTS)
        .with_columns((cand + a1 + a2).alias("_total"))
        .with_columns((pl.col("_total") >= min_window_reads).fill_null(False).alias("_informative"))
    )
    frac = (cand / pl.col("_total")).filter(pl.col("_informative"))
    stats = exploded.group_by("_row").agg(
        cand.is_not_null().sum().alias("n_windows"),
        pl.col("_informative").sum().alias("n_informative_windows"),
        (pl.col("_informative") & (cand > pl.max_horizontal(a1, a2))).sum().alias("_dominant"),
        frac.mean().alias("candidate_fraction_mean"),
        frac.var(ddof=0).alias("candidate_fraction_variance"),
    )
    return (
        frame_windows.select(keys)
        .with_row_index("_row")
        .join(stats, on="_row")
        .with_columns(
            _ratio(pl.col("_dominant"), pl.col("n_informative_windows")).alias(
                "fraction_candidate_dominant"
            )
        )
        .drop("_row", "_dominant")
    )


def boundary_profile(boundary_window: pl.DataFrame) -> pl.DataFrame:
    """Per boundary window (§16.2–§16.4, §18.2): frame composition relative to
    the candidate — candidate-frame fraction, frame entropy in bits, the best
    decoy and the directional decoy test — and profile shape: codon breadth,
    top-codon shares and dispersion of codon signal (variance over mean)."""
    f0, f1, f2 = pl.col("frame_0"), pl.col("frame_1"), pl.col("frame_2")
    total = f0 + f1 + f2
    shares = [_ratio(f, total) for f in (f0, f1, f2)]
    entropy = pl.sum_horizontal([pl.when(p > 0).then(-p * p.log(2)).otherwise(0.0) for p in shares])
    mean = _ratio(pl.col("signal"), pl.col("n_codons"))
    return boundary_window.with_columns(
        shares[0].alias("candidate_frame_fraction"),
        _ratio(pl.max_horizontal(f1, f2), total).alias("best_decoy_fraction"),
        pl.when(total > 0).then(entropy).otherwise(None).alias("frame_entropy_bits"),
        candidate_vs_best_decoy_p(
            f0, pl.max_horizontal(f1, f2), _count_units(boundary_window)
        ).alias("candidate_vs_best_decoy_p"),
        _ratio(pl.col("n_codons_candidate_frame"), pl.col("n_codons")).alias(
            "codon_breadth_candidate_frame"
        ),
        _ratio(pl.col("n_codons_candidate_frame"), pl.col("n_codons_observable")).alias(
            "codon_breadth_candidate_frame_observable"
        ),
        _ratio(pl.col("top_codon_signal"), pl.col("signal")).alias("top_codon_fraction"),
        _ratio(pl.col("top3_codon_signal"), pl.col("signal")).alias("top3_codon_fraction"),
        _ratio(_ratio(pl.col("codon_signal_sumsq"), pl.col("n_codons")) - mean.pow(2), mean).alias(
            "codon_dispersion"
        ),
    )


def prior_adjusted_frame_composition(
    boundary_window: pl.DataFrame,
    prior: tuple[float, float, float],
    *,
    pseudocount: float = 1e-6,
) -> pl.DataFrame:
    """Add transparent frame-composition comparisons against a declared prior.

    ``prior`` is expected to be in candidate-relative frame order. This does
    not make a call: it reports the observed composition, prior-relative
    enrichment, and Jensen-Shannon distance so aggregate/CDS and locus priors
    can be compared without hiding either one in a composite score.
    """
    if len(prior) != 3 or any(x < 0 for x in prior) or sum(prior) <= 0:
        raise ValueError("prior must contain three non-negative values with positive sum")
    p = np.asarray(prior, dtype=float)
    p = p / p.sum()
    total = pl.col("frame_0") + pl.col("frame_1") + pl.col("frame_2")
    # Keep the scalar prior visible in the output for provenance/debugging.
    out = boundary_profile(boundary_window).with_columns(
        _ratio(pl.col("frame_0"), total).alias("observed_frame0_fraction"),
        _ratio(pl.col("frame_1"), total).alias("observed_frame1_fraction"),
        _ratio(pl.col("frame_2"), total).alias("observed_frame2_fraction"),
        pl.lit(float(p[0])).alias("prior_frame0_fraction"),
        pl.lit(float(p[1])).alias("prior_frame1_fraction"),
        pl.lit(float(p[2])).alias("prior_frame2_fraction"),
    )

    # JS distance is easiest and clearest in a small row-wise function; this is
    # a derived review view, not the high-volume scoring loop.
    def js(row: dict) -> float | None:
        vals = np.asarray([row.get("frame_0"), row.get("frame_1"), row.get("frame_2")], dtype=float)
        if not np.isfinite(vals).all() or vals.sum() <= 0:
            return None
        q = vals / vals.sum()
        m = 0.5 * (q + p)
        return float(
            0.5 * np.sum(np.where(q > 0, q * np.log2(q / m), 0.0))
            + 0.5 * np.sum(p * np.log2(p / m))
        )

    return out.with_columns(
        pl.struct(["frame_0", "frame_1", "frame_2"])
        .map_elements(js, return_dtype=pl.Float64)
        .alias("frame_composition_js_distance"),
        (pl.col("observed_frame0_fraction") / (p[0] + pseudocount))
        .log(2)
        .alias("frame0_log2_enrichment_vs_prior"),
    )


def boundary_density_change(boundary_window: pl.DataFrame, *, alpha: float = 1.0) -> pl.DataFrame:
    """One row per (event, group, tier, window size): the log2 change in robust
    density from upstream to downstream (pseudocount ``alpha``, in the rows'
    signal units) and the candidate-frame fraction on each side.

    For a start a rise is positive; for a stop a drop is negative (the stored
    ``term_drop`` score is minus this).
    """
    cols = [
        "median_codon_signal",
        "frame_0",
        "frame_1",
        "frame_2",
        "n_codons",
        "n_codons_observable",
    ]

    def side(name: str, tag: str) -> pl.DataFrame:
        return boundary_window.filter(pl.col("window_side") == name).select(
            _KEYS + [pl.col(c).alias(f"{tag}_{c}") for c in cols]
        )

    both = side("upstream", "up").join(side("downstream", "down"), on=_KEYS)

    def frac(tag: str) -> pl.Expr:
        total = pl.col(f"{tag}_frame_0") + pl.col(f"{tag}_frame_1") + pl.col(f"{tag}_frame_2")
        return _ratio(pl.col(f"{tag}_frame_0"), total)

    def cand_density(tag: str) -> pl.Expr:
        return _ratio(pl.col(f"{tag}_frame_0"), pl.col(f"{tag}_n_codons")).fill_null(0.0)

    def cand_density_observable(tag: str) -> pl.Expr:
        return _ratio(pl.col(f"{tag}_frame_0"), pl.col(f"{tag}_n_codons_observable")).fill_null(0.0)

    return (
        both.with_columns(
            (
                (pl.col("down_median_codon_signal") + alpha)
                / (pl.col("up_median_codon_signal") + alpha)
            )
            .log(2)
            .alias("log_density_change"),
            # The same change restricted to the candidate's frame: does density
            # rise (start) or fall (stop) in this frame, not merely in total.
            ((cand_density("down") + alpha) / (cand_density("up") + alpha))
            .log(2)
            .alias("log_candidate_frame_density_change"),
            ((cand_density_observable("down") + alpha) / (cand_density_observable("up") + alpha))
            .log(2)
            .alias("log_candidate_frame_density_change_observable"),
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


def readthrough(boundary_window: pl.DataFrame) -> pl.DataFrame:
    """Candidate-frame signal persisting past each stop (§18.3), per window
    size: candidate-frame density (codon-position-1 signal per codon) upstream
    and downstream, ``candidate_frame_persistence`` = downstream / upstream,
    and the downstream candidate-frame fraction and codon breadth. Possible
    readthrough, a downstream ORF or no termination — recorded, not judged."""
    stops = (
        boundary_window.filter(pl.col("aspect") == "term")
        if "aspect" in boundary_window.columns
        else boundary_window
    )
    cols = ["frame_0", "frame_1", "frame_2", "n_codons", "n_codons_candidate_frame"]

    def side(name: str, tag: str) -> pl.DataFrame:
        return stops.filter(pl.col("window_side") == name).select(
            _KEYS + [pl.col(c).alias(f"{tag}_{c}") for c in cols]
        )

    both = side("upstream", "up").join(side("downstream", "down"), on=_KEYS)
    up = _ratio(pl.col("up_frame_0"), pl.col("up_n_codons"))
    down = _ratio(pl.col("down_frame_0"), pl.col("down_n_codons"))
    down_total = pl.col("down_frame_0") + pl.col("down_frame_1") + pl.col("down_frame_2")
    return both.select(
        _KEYS
        + [
            up.alias("candidate_frame_density_upstream"),
            down.alias("candidate_frame_density_downstream"),
            _ratio(down, up).alias("candidate_frame_persistence"),
            _ratio(pl.col("down_frame_0"), down_total).alias("downstream_candidate_frame_fraction"),
            _ratio(pl.col("down_n_codons_candidate_frame"), pl.col("down_n_codons")).alias(
                "downstream_codon_breadth_candidate_frame"
            ),
        ]
    ).sort(_KEYS)


def site_peak_enrichment(site_peak: pl.DataFrame, *, alpha: float = 1.0) -> pl.DataFrame:
    """Candidate-codon signal over the local background (pseudocount
    ``alpha``, in the rows' signal units), whether the candidate is the
    window's highest codon, and its codon-position-1 share."""
    cand = pl.col("candidate_codon_signal")
    f0, f1, f2 = (
        pl.col("candidate_frame_0"),
        pl.col("candidate_frame_1"),
        pl.col("candidate_frame_2"),
    )
    return site_peak.with_columns(
        ((cand + alpha) / (pl.col("background_median_codon_signal") + alpha))
        .log(2)
        .alias("log2_enrichment_over_median"),
        ((cand + alpha) / (pl.col("background_mean_codon_signal") + alpha))
        .log(2)
        .alias("log2_enrichment_over_mean"),
        (pl.col("candidate_rank") == 1).alias("candidate_is_window_max"),
        _ratio(f0, f0 + f1 + f2).alias("candidate_codon_frame_0_fraction"),
    )


def dropoff(dropoff_window: pl.DataFrame) -> pl.DataFrame:
    """Chothani et al. (2022) drop-off: in-frame signal before the stop over
    before + after. Null with no signal either side."""
    return dropoff_window.with_columns(
        _ratio(
            pl.col("before_in_frame"), pl.col("before_in_frame") + pl.col("after_in_frame")
        ).alias("dropoff")
    )


def initiation_group_consistency(
    site_peak: pl.DataFrame, *, window_nt: int = 30, min_window_signal: float = 5.0
) -> pl.DataFrame:
    """Per start and assay, across profile groups (§16.6): how many groups
    measured it at ``window_nt``, how many had at least ``min_window_signal``
    in the window, in how many the start codon is the window's highest codon,
    and the median log2 enrichment over the local median. Assays stay apart:
    one row per (event, assay), never a pooled initiation score."""
    rows = site_peak_enrichment(
        site_peak.filter((pl.col("aspect") == "init") & (pl.col("window_nt") == window_nt))
    )
    window_signal = pl.col("candidate_codon_signal") + pl.col(
        "background_mean_codon_signal"
    ) * pl.col("n_background_codons")
    informative = window_signal >= min_window_signal
    return (
        rows.with_columns(informative.alias("_informative"))
        .group_by(["event_id", "assay"])
        .agg(
            pl.col("group").n_unique().alias("n_groups"),
            pl.col("_informative").sum().alias("n_informative_groups"),
            (
                pl.col("_informative")
                & pl.col("candidate_is_window_max")
                & (pl.col("candidate_codon_signal") > 0)
            )
            .sum()
            .alias("n_groups_with_candidate_peak"),
            pl.col("log2_enrichment_over_median")
            .filter(pl.col("_informative"))
            .median()
            .alias("median_log2_enrichment"),
        )
        .sort(["event_id", "assay"])
    )
