"""End-to-end recovery of codon breadth and the stop-codon register on the
bundled synthetic dataset (tests/synthetic_riboseq.py), through the same
provider → registration → scoring → store → report path real inputs take.

The GAPDH golden fixture cannot see either fix: its three events are densely
covered in every frame. These tests use inputs where the old definitions give
a different answer from the truth the data was generated from.
"""

from __future__ import annotations

import polars as pl
import pytest

from tests.synthetic_riboseq import _write_track
from TranslonScorer.io.store import read_measurements
from TranslonScorer.model import OffsetParams
from TranslonScorer.scoring import derived
from TranslonScorer.workflows import (
    extract_events_workflow,
    report_workflow,
    score_bams_workflow,
    score_bigwigs_workflow,
)


@pytest.fixture(scope="module")
def events_dir(synthetic_dataset, tmp_path_factory):
    out = tmp_path_factory.mktemp("recovery_events")
    extract_events_workflow(str(out), gtf_path=str(synthetic_dataset.gtf))
    return out


@pytest.fixture(scope="module")
def thin_precise_store(synthetic_dataset, events_dir, tmp_path_factory):
    """Precise P-sites on every other codon: each CDS codon ``k`` (even) keeps
    its true codon-position-1 count and nothing else survives, so covered
    positions / span is about 1/6 while half the codons carry in-frame signal."""
    ds = synthetic_dataset
    root = tmp_path_factory.mktemp("thin_precise")
    kept = {1: {}, -1: {}}
    for tx in ds.transcripts:
        for k in range(0, tx.n_codons, 2):
            pos = tx.to_genome(tx.cds_tstart + 3 * k)
            n = ds.psite_truth[tx.strand].get(pos, 0)
            if n:
                kept[tx.strand][pos] = n
    fwd, rev = root / "thin.fwd.bw", root / "thin.rev.bw"
    _write_track(fwd, kept[1])
    _write_track(rev, kept[-1])
    store = root / "store"
    score_bigwigs_workflow(
        str(events_dir),
        [{"forward": str(fwd), "reverse": str(rev)}],
        str(store),
        data_version="thin",
        stranded=True,
        calibration_gtf=str(ds.gtf),
    )
    return store


def test_codon_breadth_passes_blocks_that_nucleotide_breadth_rejected(
    thin_precise_store, events_dir, tmp_path
):
    whole = derived.codon_breadth(
        read_measurements(str(thin_precise_store), data_version="thin", family="frame_composition")
    )
    nt_breadth = whole["n_positions_covered"] / whole["window_nt"]
    assert (nt_breadth < 0.2).all()  # every block failed the old 0.2 gate
    breadth = whole["codon_breadth_candidate_frame"]
    assert breadth.min() >= 0.3 and breadth.median() == pytest.approx(0.5, abs=0.05)
    report = report_workflow(str(thin_precise_store), str(events_dir), str(tmp_path / "r.parquet"))
    assert (report["elongation_call"] == "SUPPORTED").all()


def _candidate_fraction(store, data_version, aspect, side, window_nt=None):
    rows = read_measurements(str(store), data_version=data_version, family="boundary_window")
    rows = rows.filter((pl.col("aspect") == aspect) & (pl.col("window_side") == side))
    if window_nt is not None:
        rows = rows.filter(pl.col("window_nt") == window_nt)
    return rows.select(
        pl.col("frame_0").sum() / (pl.col("frame_0") + pl.col("frame_1") + pl.col("frame_2")).sum()
    ).item()


def test_stop_windows_read_codon_position_1_on_a_precise_track(thin_precise_store):
    # Before the fix the stop windows started on codon position 3: 0.0 here.
    assert _candidate_fraction(thin_precise_store, "thin", "term", "upstream") == 1.0
    assert _candidate_fraction(thin_precise_store, "thin", "init", "downstream") == 1.0


def test_bam_path_recovers_the_simulated_frame_precision_at_both_boundaries(
    synthetic_dataset, events_dir, tmp_path
):
    """80% of simulated P-sites sit on codon position 1 (FRAME_PRECISION)."""
    ds = synthetic_dataset
    store = tmp_path / "store"
    score_bams_workflow(
        str(events_dir),
        [str(b) for b in ds.bams],
        str(store),
        data_version="bam",
        offsets=OffsetParams(method="metagene"),
        calibration_gtf=str(ds.gtf),
    )
    for aspect, side in (("term", "upstream"), ("init", "downstream")):
        frac = _candidate_fraction(store, "bam", aspect, side, window_nt=60)
        assert frac == pytest.approx(0.8, abs=0.05), (aspect, frac)
