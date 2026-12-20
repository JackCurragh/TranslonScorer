"""Unit tests for enriched report.parquet metrics, active-span tightness,
expected-breadth calibration, cross-exon consistency, empirical bleed-through
adjustment, and vectorised mappability annotation."""

from __future__ import annotations

import numpy as np
import polars as pl
import pytest

from TranslonScorer.io.store import persist_measurements, persist_scores
from TranslonScorer.policy import AspectCallPolicy, apply_aspect_calls
from TranslonScorer.relationships import compute_feature_contention
from TranslonScorer.report import compose_report
from TranslonScorer.scoring import derived
from TranslonScorer.scoring.aspects import codon_profile
from TranslonScorer.scoring.run import score_events
from TranslonScorer.workflows import _map_track_for_chrom, report_workflow

# ---------------------------------------------------------------------------
# 1. Expected codon breadth & obs/exp ratio
# ---------------------------------------------------------------------------


def test_expected_breadth_sparse_uniform_vs_spike_and_edge_cases():
    # L=500, N=100 uniform in-frame reads -> E[breadth] = 1 - (1 - 1/500)^100 ≈ 0.1814
    exp_500_100 = 1.0 - (1.0 - 1.0 / 500.0) ** 100
    fc = pl.DataFrame(
        {
            "event_id": pl.Series([1, 2, 3, 4], dtype=pl.UInt64),
            "window_side": ["whole", "whole", "whole", "whole"],
            "n_codons": [500, 500, 1, 100],
            "n_codons_any": [91, 5, 1, 0],
            "n_codons_candidate_frame": [91, 5, 1, 0],
            "candidate_frame_reads": [100.0, 100.0, 15.0, 0.0],
            "alt_frame_1_reads": [0.0, 0.0, 0.0, 0.0],
            "alt_frame_2_reads": [0.0, 0.0, 0.0, 0.0],
            "total_reads": [100.0, 100.0, 15.0, 0.0],
            "top_codon_reads": [2.0, 50.0, 15.0, 0.0],
            "top3_codon_reads": [6.0, 90.0, 15.0, 0.0],
        }
    )
    out = derived.codon_breadth(fc)
    # Sparse uniform: obs ≈ 0.182, exp ≈ 0.1814 -> ratio ≈ 1.0
    assert out["expected_codon_breadth"][0] == pytest.approx(exp_500_100, rel=1e-6)
    assert out["obs_exp_breadth_ratio"][0] == pytest.approx((91 / 500) / exp_500_100, rel=1e-6)
    assert out["obs_exp_breadth_ratio"][0] > 0.95

    # Spike in 5 codons: ratio << 0.1
    assert out["obs_exp_breadth_ratio"][1] < 0.06

    # Very short 1-codon ORF with N > 0: expected = 1.0, ratio = 1.0
    assert out["expected_codon_breadth"][2] == pytest.approx(1.0)
    assert out["obs_exp_breadth_ratio"][2] == pytest.approx(1.0)

    # Zero-read ORF: expected and ratio are null (not NaN/inf)
    assert out["expected_codon_breadth"][3] is None
    assert out["obs_exp_breadth_ratio"][3] is None


# ---------------------------------------------------------------------------
# 2. Active-span tightness (single-exon exact & multi-exon transcript-order)
# ---------------------------------------------------------------------------


def test_active_span_single_exon_uniform_vs_false_nterm_extension_vs_zero():
    # Uniform 100-codon ORF
    vec_uniform = np.zeros(300, dtype=float)
    vec_uniform[::3] = 10.0
    prof_u = codon_profile(vec_uniform)
    assert prof_u["active_span_start_frac"] == pytest.approx(0.04, abs=0.02)
    assert prof_u["active_span_end_frac"] == pytest.approx(0.95, abs=0.02)
    assert prof_u["active_span_p05_p95_frac"] == pytest.approx(0.91, abs=0.03)

    # False N-terminal extension: first 50 codons empty, last 50 codons translated
    vec_ext = np.zeros(300, dtype=float)
    vec_ext[150::3] = 10.0
    prof_e = codon_profile(vec_ext)
    assert prof_e["active_span_start_frac"] >= 0.50
    assert prof_e["active_span_end_frac"] >= 0.95
    assert prof_e["active_span_p05_p95_frac"] <= 0.48

    # Zero-read ORF and empty ORF -> None
    prof_z = codon_profile(np.zeros(90, dtype=float))
    assert prof_z["active_span_p05_p95_frac"] is None
    prof_empty = codon_profile(np.zeros(0, dtype=float))
    assert prof_empty["active_span_p05_p95_frac"] is None


def test_active_span_and_exon_consistency_multi_exon_false_extension():
    # Two-exon ORF on + strand: exon 1 (100 codons, empty), exon 2 (100 codons, uniform 10 reads/codon)
    events = pl.DataFrame(
        {
            "event_id": pl.Series([10, 11], dtype=pl.UInt64),
            "type": ["elongation", "elongation"],
            "chrom": ["chr1", "chr1"],
            "strand": [1, 1],
            "start": [1000, 2000],
            "end": [1300, 2300],
            "phase": [0, 0],
        }
    )
    fe = pl.DataFrame(
        {
            "feature_id": ["false_ext_me", "false_ext_me"],
            "event_id": pl.Series([10, 11], dtype=pl.UInt64),
            "role": ["elongation", "elongation"],
            "rank": [0, 1],
        }
    )
    # phase=0 on + strand expects genomic pos % 3 == 0 (2001, 2004, ..., 2298)
    cov = pl.DataFrame({"pos": list(range(2001, 2300, 3)), "count": [10.0] * 100})
    sink: list = []
    scores = score_events(events, cov, measurement_sink=sink)
    meas = pl.from_dicts(sink, infer_schema_length=None)
    fc = meas.filter(pl.col("feature_family") == "frame_composition")
    fw = meas.filter(pl.col("feature_family") == "frame_windows")

    rep = compose_report(
        apply_aspect_calls(scores, AspectCallPolicy()),
        fe,
        frame_composition=fc,
        frame_windows=fw,
    )
    row = rep.row(0, named=True)
    # Exon 1 has 0 reads, exon 2 has 1000 reads -> active span starts past 0.50 and width ≈ 0.45
    assert row["elongation_active_span_start_frac"] == pytest.approx(0.525, abs=0.03)
    assert row["elongation_active_span_end_frac"] == pytest.approx(0.975, abs=0.03)
    assert row["elongation_active_span_p05_p95_frac"] == pytest.approx(0.45, abs=0.04)
    # Cross-exon density: exon1=0, exon2=10 -> mean=5, std=5 -> CV=1.0; min/median = 0.0
    assert row["elongation_exon_density_cv"] == pytest.approx(1.0, abs=1e-6)
    assert row["elongation_exon_density_min_median_ratio"] == pytest.approx(0.0, abs=1e-6)
    assert row["elongation_exon_min_periodicity"] == pytest.approx(1.0, abs=1e-6)


# ---------------------------------------------------------------------------
# 3. Empirical +1/+2 bleed-through subtraction & overlapping_frame_unresolved
# ---------------------------------------------------------------------------


def test_heavy_canonical_bleed_flags_overlapping_frame_unresolved():
    # Canonical CDS (event 1, phase 0 -> frame 0): 100 codons, 90% frame 0, 5% +1, 5% +2
    # Plus 2 clean canonical blocks (events 3, 4) to anchor bleed_baseline (~5% alt1, ~5% alt2)
    # Alt-frame decoy (event 2, phase 2 -> frame 1 on + strand, fully overlapping event 1)
    # Alt-frame true ORF (event 5, phase 2 -> frame 1, overlaps event 1 on [1000,1150) + clean [1150,1450))
    events = pl.DataFrame(
        {
            "event_id": pl.Series([1, 2, 3, 4, 5], dtype=pl.UInt64),
            "type": ["elongation"] * 5,
            "chrom": ["chr1"] * 5,
            "strand": [1] * 5,
            "start": [1000, 1000, 3000, 5000, 1000],
            "end": [1300, 1300, 3300, 5300, 1600],
            "phase": [0, 2, 0, 0, 2],  # on + strand: abs_frame = (-phase)%3 -> 0, 1, 0, 0, 1
        }
    )
    fe = pl.DataFrame(
        {
            "feature_id": [
                "canon_cds",
                "bleed_decoy",
                "canon_ref1",
                "canon_ref2",
                "true_alt_with_clean",
            ],
            "event_id": pl.Series([1, 2, 3, 4, 5], dtype=pl.UInt64),
            "role": ["elongation"] * 5,
            "rank": [0] * 5,
        }
    )
    # Build coverage:
    # [1000, 1300): canonical frame 0 = 90/codon, frame 1 = 5/codon, frame 2 = 5/codon
    # [1300, 1600): true alt frame 1 = 40/codon, frame 0 = 2/codon, frame 2 = 2/codon
    # [3000, 3300) and [5000, 5300): clean canonical frame 0 = 90, frame 1 = 5, frame 2 = 5
    pos, cnt = [], []
    for base in (1000, 3000, 5000):
        for p in range(base, base + 300):
            r = p % 3
            pos.append(p)
            cnt.append(90.0 if r == 0 else 5.0)
    for p in range(1300, 1600):
        r = p % 3
        pos.append(p)
        cnt.append(40.0 if r == 1 else 2.0)
    cov = pl.DataFrame({"pos": pos, "count": cnt})

    # Contention overlaps (different-frame pairs, bidirectional)
    overlaps = pl.DataFrame(
        {
            "event_id": pl.Series([1, 2, 1, 5], dtype=pl.UInt64),
            "other_event_id": pl.Series([2, 1, 5, 1], dtype=pl.UInt64),
            "overlap_start": [1000, 1000, 1000, 1000],
            "overlap_end": [1300, 1300, 1300, 1300],
            "comp_phase": [2, 0, 2, 0],
        }
    )

    sink: list = []
    scores = score_events(events, cov, overlaps_df=overlaps, measurement_sink=sink)
    meas = pl.from_dicts(sink, infer_schema_length=None)
    fc = meas.filter(pl.col("feature_family") == "frame_composition")
    fw = meas.filter(pl.col("feature_family") == "frame_windows")
    contention = compute_feature_contention(events, fe)

    rep = compose_report(
        apply_aspect_calls(scores, AspectCallPolicy()),
        fe,
        frame_composition=fc,
        frame_windows=fw,
        feature_contention=contention,
    )
    by_id = {r["feature_id"]: r for r in rep.iter_rows(named=True)}

    # bleed_decoy: 100% contended in another frame; all 500 candidate-frame reads are canonical +1 bleed
    decoy = by_id["bleed_decoy"]
    assert decoy["contention_fully_contended_other_frame"] is True
    assert decoy["elongation_expected_bleed_reads"] == pytest.approx(500.0, rel=0.05)
    assert decoy["elongation_bleed_adjusted_in_frame_reads"] == pytest.approx(0.0, abs=10.0)
    assert decoy["elongation_bleed_adjusted_pif"] < 0.05
    assert decoy["overlapping_frame_unresolved"] is True

    # true_alt_with_clean: has clean exclusive region [1300, 1600) with strong frame-1 PIF (>0.85)
    true_alt = by_id["true_alt_with_clean"]
    assert true_alt["contention_unique_segment_present"] is True
    assert true_alt["elongation_clean_reads"] > 4000.0
    assert true_alt["elongation_clean_in_frame"] > 0.85
    assert true_alt["overlapping_frame_unresolved"] is False

    # canon_cds: dominant frame 0 (90% PIF) -> bleed_adjusted_pif stays > 0.85, NOT unresolved
    canon = by_id["canon_cds"]
    assert canon["elongation_bleed_adjusted_pif"] > 0.85
    assert canon["overlapping_frame_unresolved"] is False


# ---------------------------------------------------------------------------
# 4. Vectorised _map_track_for_chrom equivalence & edge cases
# ---------------------------------------------------------------------------


def test_vectorised_map_track_for_chrom_handles_known_zeros_and_gaps():
    class _FakeMapProvider:
        def coverage(self, regions, include_zero=True):
            # Positions 100..109 have mappability 1.0; 110..119 have explicit 0.0; >=500 is gap
            return pl.DataFrame(
                {
                    "pos": list(range(100, 110)) + list(range(110, 120)),
                    "count": [1.0] * 10 + [0.0] * 10,
                }
            )

    ev = pl.DataFrame(
        {
            "event_id": pl.Series([1, 2], dtype=pl.UInt64),
            "chrom": ["chr1", "chr1"],
            "start": [105, 1000],
            "end": [115, 1010],
        }
    )
    res = _map_track_for_chrom(_FakeMapProvider(), ev)
    # Event 1 window overlaps all 20 known positions (10 at 1.0, 10 at 0.0) -> mean 0.5
    assert res[1]["map_track_mean"] == pytest.approx(0.5)
    # Event 2 window has no known mappability values -> None (unknown, not 0.0)
    assert res[2]["map_track_mean"] is None


# ---------------------------------------------------------------------------
# 5. End-to-end report_workflow wires all 0.5.1 families into report.parquet
# ---------------------------------------------------------------------------


def test_report_workflow_surfaces_all_enriched_columns(tmp_path):
    from TranslonScorer.workflows import extract_events_workflow

    events_dir = tmp_path / "events"
    store_dir = tmp_path / "store"
    out_path = tmp_path / "report.parquet"
    bed12 = tmp_path / "cand.bed12"
    # Two-exon ORF on chr1 + strand: [1002, 1302) and [2001, 2301) (both 300 nt, phase 0, pos%3==0)
    bed12.write_text("chr1\t1002\t2301\ttx1\t0\t+\t1002\t2301\t0\t2\t300,300\t0,999\n")
    extract_events_workflow(str(events_dir), bed12_path=str(bed12))

    ev = pl.read_parquet(events_dir / "events" / "chr1.parquet")
    pos = list(range(1002, 1302, 3)) + list(range(2001, 2301, 3))
    cnt = [25.0] * len(pos)
    cov = pl.DataFrame({"pos": pos, "count": cnt})

    sink: list = []
    scores = score_events(ev, cov, measurement_sink=sink, junctions_measurable=False)
    persist_scores(scores, str(store_dir), data_version="v1", run_id="r1")
    persist_measurements(store_dir, data_version="v1", run_id="r1", rows=sink)

    rep = report_workflow(str(store_dir), str(events_dir), str(out_path), data_version="v1")
    assert out_path.exists()
    expected_cols = {
        "elongation_obs_breadth",
        "elongation_expected_breadth",
        "elongation_obs_exp_breadth_ratio",
        "elongation_active_span_start_frac",
        "elongation_active_span_end_frac",
        "elongation_active_span_p05_p95_frac",
        "elongation_exon_density_cv",
        "elongation_exon_density_min_median_ratio",
        "elongation_exon_min_periodicity",
        "elongation_clean_reads",
        "elongation_clean_in_frame",
        "elongation_expected_bleed_reads",
        "elongation_bleed_adjusted_in_frame_reads",
        "elongation_bleed_adjusted_pif",
        "elongation_local_frame_dominant_frac",
        "init_site_peak_enrichment_log2",
        "init_rise_9nt",
        "init_rise_30nt",
        "init_upstream_frame0_frac",
        "init_downstream_frame0_frac",
        "term_drop_9nt",
        "term_drop_30nt",
        "term_dropoff",
        "term_readthrough_persistence",
        "contention_unique_frac",
        "contention_other_frame_frac",
        "overlapping_frame_unresolved",
    }
    missing = expected_cols - set(rep.columns)
    assert not missing, f"Missing enriched columns in report.parquet: {sorted(missing)}"
    row = rep.row(0, named=True)
    assert row["elongation_obs_exp_breadth_ratio"] == pytest.approx(1.0, abs=0.05)
    assert row["elongation_active_span_p05_p95_frac"] == pytest.approx(0.90, abs=0.05)
    assert row["elongation_exon_density_cv"] == pytest.approx(0.0, abs=1e-6)
    assert row["overlapping_frame_unresolved"] is False
