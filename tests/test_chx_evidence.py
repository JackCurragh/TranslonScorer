"""Elongating (CHX) evidence families and their views on known synthetic
profiles (docs/evidence_architecture.md §16–§18, §38): candidate-frame-only
and off-frame signal, frame transitions across a start, local patches along a
block, gaps and concentration, bleed from an overlapping candidate,
readthrough past a stop, and peaks on the candidate codon."""

from __future__ import annotations

import polars as pl
import pytest

from TranslonScorer.scoring import derived
from TranslonScorer.scoring.run import score_events

_SCHEMA = {
    "event_id": pl.UInt64,
    "type": pl.Utf8,
    "start": pl.Int64,
    "end": pl.Int64,
    "strand": pl.Int64,
    "phase": pl.Int64,
}


def _measure(events, cov, **kw):
    sink: list = []
    score_events(
        pl.DataFrame(events, schema=_SCHEMA, orient="row"),
        pl.DataFrame({"pos": list(cov), "count": [float(v) for v in cov.values()]}),
        measurement_sink=sink,
        **kw,
    )
    return pl.from_dicts(sink, infer_schema_length=None)


def _family(rows, name):
    return rows.filter(pl.col("feature_family") == name)


# ---------------------------------------------------------------------------
# Initiation: frame transition, not just density (§16.2)
# ---------------------------------------------------------------------------


def test_a_frame_transition_is_seen_where_total_density_is_flat():
    """Equal density either side of the start, but only downstream is it in the
    candidate's frame: the frame-blind step is ~0, the candidate-frame change
    is large."""
    start = 3000
    cov = {p: 9.0 for p in range(start - 60, start) if (p - start) % 3 == 1}  # off-frame leader
    cov.update({p: 9.0 for p in range(start, start + 60) if (p - start) % 3 == 0})
    rows = _measure([(1, "init", start, start + 1, 1, None)], cov)
    change = derived.boundary_density_change(_family(rows, "boundary_window"))
    assert change["log_density_change"].abs().max() < 1e-9
    assert (change["log_candidate_frame_density_change"] > 2).all()
    profile = derived.boundary_profile(_family(rows, "boundary_window"))
    down = profile.filter(pl.col("window_side") == "downstream")
    assert (down["candidate_frame_fraction"] == 1.0).all()
    assert (down["frame_entropy_bits"] == 0.0).all()
    assert (down["candidate_vs_best_decoy_p"] < 0.01).all()
    up = profile.filter(pl.col("window_side") == "upstream")
    assert (up["candidate_vs_best_decoy_p"] == 1.0).all()  # directional: off-frame is not support


def test_window_profile_shape_columns():
    start = 3000
    cov = {start + 3 * k: 6.0 for k in range(0, 20, 2)}  # every other downstream codon
    cov[start + 3] = 60.0  # one tall codon
    rows = _measure([(1, "init", start, start + 1, 1, None)], cov)
    w = derived.boundary_profile(_family(rows, "boundary_window")).filter(
        (pl.col("window_side") == "downstream") & (pl.col("window_nt") == 60)
    )
    row = w.row(0, named=True)
    assert row["n_codons_candidate_frame"] == 11
    assert row["codon_breadth_candidate_frame"] == pytest.approx(11 / 20)
    assert row["top_codon_fraction"] == pytest.approx(60 / 120)
    assert row["longest_zero_signal_gap_codons"] == 1
    assert row["codon_dispersion"] > 1  # concentrated, not Poisson-like


def test_observable_codon_breadth_is_reported_separately():
    start = 3000
    cov = {start + 3 * k: 6.0 for k in range(0, 20, 2)}
    rows = _measure([(1, "init", start, start + 1, 1, None)], cov)
    w = (
        derived.boundary_profile(_family(rows, "boundary_window"))
        .filter((pl.col("window_side") == "downstream") & (pl.col("window_nt") == 60))
        .row(0, named=True)
    )
    assert w["n_codons"] == 20
    assert w["n_codons_observable"] == 10
    assert w["codon_breadth_candidate_frame"] == pytest.approx(10 / 20)
    assert w["codon_breadth_candidate_frame_observable"] == pytest.approx(1.0)


def test_prior_adjusted_frame_composition_is_not_a_call():
    start = 3000
    cov = {}
    for k in range(20):
        base = start + 3 * k
        cov.update({base: 6.0, base + 1: 3.0, base + 2: 1.0})
    rows = _measure([(1, "init", start, start + 1, 1, None)], cov)
    w = _family(rows, "boundary_window").filter(
        (pl.col("window_side") == "downstream") & (pl.col("window_nt") == 60)
    )
    out = derived.prior_adjusted_frame_composition(w, (0.6, 0.3, 0.1))
    row = out.row(0, named=True)
    assert row["observed_frame0_fraction"] == pytest.approx(0.6)
    assert row["frame0_log2_enrichment_vs_prior"] == pytest.approx(0.0, abs=1e-5)
    assert row["frame_composition_js_distance"] == pytest.approx(0.0, abs=1e-5)


# ---------------------------------------------------------------------------
# Elongation: local frame stability, concentration, gaps (§17.4–§17.6)
# ---------------------------------------------------------------------------


def _block(cov):
    return _measure([(2, "elongation", 3000, 3600, 1, 0)], cov)  # 200 codons


def test_a_local_patch_in_another_frame_lowers_local_dominance():
    """A-site coverage: P-site signal at p lands at p + 3, same frame."""
    in_frame = {p: 5.0 for p in range(2997, 3597, 3)}
    patch = {p: 5.0 for p in range(2997, 3297, 3)}
    patch.update({p + 1: 5.0 for p in range(3297, 3597, 3)})  # second half off-frame
    steady = derived.local_frame_stability(_family(_block(in_frame), "frame_windows"))
    patchy = derived.local_frame_stability(_family(_block(patch), "frame_windows"))
    assert steady["n_windows"][0] == 10
    assert steady["fraction_candidate_dominant"][0] == 1.0
    assert steady["candidate_fraction_variance"][0] == 0.0
    assert patchy["fraction_candidate_dominant"][0] == pytest.approx(0.5)
    assert patchy["candidate_fraction_variance"][0] > 0.2


def test_concentration_and_long_gaps():
    cov = {p: 1.0 for p in range(2997, 3297, 3)}  # first 100 codons only
    cov[3100] = 400.0
    whole = derived.codon_breadth(_family(_block(cov), "frame_composition"))
    row = whole.row(0, named=True)
    assert row["fraction_body_in_long_gaps"] == pytest.approx(100 / 200)
    # 10 codons (5% of 200): the tall codon (400 + its 1-read position) and nine 1-read ones
    assert row["top_5_percent_codons_fraction"] == pytest.approx((401 + 9) / 500)


# ---------------------------------------------------------------------------
# Attribution: bleed inputs and baseline (§17.7), groups (§17.8)
# ---------------------------------------------------------------------------


def test_contended_rows_count_competitors_per_alternative_frame():
    events = [
        (10, "elongation", 3000, 3600, 1, 0),  # candidate frame residue 0
        (11, "elongation", 3300, 3900, 1, 1),  # a competitor in another frame
    ]
    overlaps = pl.DataFrame(
        {
            "event_id": pl.Series([10, 11], dtype=pl.UInt64),
            "other_event_id": pl.Series([11, 10], dtype=pl.UInt64),
            "overlap_start": [3300, 3300],
            "overlap_end": [3600, 3600],
            "comp_phase": [1, 0],
        }
    )
    rows = _measure(events, {p: 3.0 for p in range(3000, 3900)}, overlaps_df=overlaps)
    contended = _family(rows, "frame_composition").filter(
        (pl.col("window_side") == "contended") & (pl.col("event_id") == 10)
    )
    row = contended.row(0, named=True)
    assert row["n_competitors"] == 1
    # phase 1 on + is genomic frame 2, which is two nucleotides 3' of residue 0
    assert (row["competitors_in_alt_frame_1"], row["competitors_in_alt_frame_2"]) == (0, 1)


def _whole(rows):
    return pl.DataFrame(
        rows,
        schema={
            "event_id": pl.UInt64,
            "group": pl.Utf8,
            "tier": pl.Utf8,
            "candidate_frame_reads": pl.Float64,
            "alt_frame_1_reads": pl.Float64,
            "alt_frame_2_reads": pl.Float64,
        },
        orient="row",
    ).with_columns(
        pl.lit("whole").alias("window_side"),
        (
            pl.col("candidate_frame_reads")
            + pl.col("alt_frame_1_reads")
            + pl.col("alt_frame_2_reads")
        ).alias("total_reads"),
        pl.lit("raw_count").alias("signal_unit"),
    )


def test_bleed_baseline_comes_from_the_most_dominant_blocks():
    rows = [(i, "aggregate", "aggregate", 80.0, 12.0, 8.0) for i in range(9)]
    rows.append((9, "aggregate", "aggregate", 40.0, 30.0, 30.0))  # a mixed block
    base = derived.bleed_baseline(_whole(rows), top_fraction=0.5).row(0, named=True)
    assert base["alt_frame_1_bleed"] == pytest.approx(0.12)
    assert base["alt_frame_2_bleed"] == pytest.approx(0.08)
    assert base["n_blocks"] == 9


def test_group_consistency_tells_one_cluster_from_all():
    rows = [
        (1, "cluster:L:0", "cluster", 90.0, 5.0, 5.0),
        (1, "cluster:L:1", "cluster", 10.0, 50.0, 40.0),
        (1, "cluster:L:2", "cluster", 2.0, 1.0, 1.0),  # too thin to count
    ]
    out = derived.group_consistency(_whole(rows)).row(0, named=True)
    assert (out["n_groups"], out["n_informative_groups"], out["n_candidate_dominant_groups"]) == (
        3,
        2,
        1,
    )


# ---------------------------------------------------------------------------
# Termination: readthrough and the stop-codon peak (§18.3, §18.4)
# ---------------------------------------------------------------------------


def _stop(cov):
    # stop codon at 3297-3299; P-site coverage, so the A-site is 3 nt 3'
    return _measure([(3, "term", 3299, 3300, 1, None)], cov)


def test_readthrough_is_persistence_of_the_candidate_frame_past_the_stop():
    body = {p: 6.0 for p in range(3000, 3297, 3)}
    clean = derived.readthrough(_family(_stop(body), "boundary_window"))
    through = derived.readthrough(
        _family(_stop({**body, **{p: 6.0 for p in range(3297, 3400, 3)}}), "boundary_window")
    )
    assert (clean["candidate_frame_persistence"] == 0.0).all()
    assert ((through["candidate_frame_persistence"] - 1.0).abs() <= 0.12).all()
    assert (through["downstream_candidate_frame_fraction"] == 1.0).all()


def test_the_stop_codon_peak_ranks_first_with_no_displacement():
    cov = {p: 4.0 for p in range(3000, 3300, 3)}
    cov[3294] = 80.0  # P-site on the last sense codon: the A-site is on the stop codon
    peak = derived.site_peak_enrichment(_family(_stop(cov), "site_peak"))
    assert peak["window_nt"].to_list() == [6, 9, 18, 30, 60]
    assert peak["candidate_is_window_max"].all()
    assert (peak["max_codon_offset"] == 0).all() and (peak["peak_width_codons"] == 1).all()
    assert (peak["candidate_codon_frame_0_fraction"] == 1.0).all()
    assert (peak["log2_enrichment_over_median"] > 3).all()


def test_a_peak_one_codon_away_is_displaced_not_on_the_candidate():
    start = 3000
    cov = {start + 3 * k: 4.0 for k in range(-20, 20)}
    cov[start + 3] = 80.0  # the second codon, not the start codon
    peak = _family(_measure([(1, "init", start, start + 1, 1, None)], cov), "site_peak")
    assert (peak["max_codon_offset"] == 1).all()
    assert (peak["candidate_rank"] == 2).all()
