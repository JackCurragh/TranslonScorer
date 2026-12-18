"""Each aspect reads its own ribosomal site (docs/evidence_architecture.md §39,
Phase 3): initiation at the P-site, elongation and termination at the A-site,
one codon 3' along the transcript."""

from __future__ import annotations

import json

import polars as pl
import pytest

from TranslonScorer.scoring.run import score_events

_SCHEMA = {
    "event_id": pl.UInt64,
    "type": pl.Utf8,
    "start": pl.Int64,
    "end": pl.Int64,
    "strand": pl.Int64,
    "phase": pl.Int64,
}


def _events(strand: int) -> pl.DataFrame:
    """A start codon and the block [3000, 3300) behind it."""
    start = 3000 if strand > 0 else 3299  # start codon's first base, transcript order
    return pl.DataFrame(
        [(1, "init", start, start + 1, strand, None), (2, "elongation", 3000, 3300, strand, 0)],
        schema=_SCHEMA,
        orient="row",
    )


def _measure(strand, cov, **kw):
    sink: list = []
    score_events(
        _events(strand),
        pl.DataFrame({"pos": list(cov), "count": list(cov.values())}),
        measurement_sink=sink,
        **kw,
    )
    whole = next(r for r in sink if r["window_side"] == "whole")
    init = {
        r["window_side"]: r["signal"]
        for r in sink
        if r["feature_family"] == "boundary_window" and r["window_nt"] == 9
    }
    return whole["total_reads"], init


@pytest.mark.parametrize(
    "strand,leader_codon,last_codon", [(1, 2997, 3297), (-1, 3302, 3002)], ids=["plus", "minus"]
)
def test_elongation_reads_the_a_site_and_initiation_the_p_site(strand, leader_codon, last_codon):
    # A ribosome with its P-site on the last leader codon has its A-site on the
    # first codon of the block: elongation evidence, but upstream of the start.
    elong, init = _measure(strand, {leader_codon: 10.0})
    assert elong == 10.0
    assert init == {"upstream": 10.0, "downstream": 0.0}
    # One with its P-site on the block's last codon has its A-site past it.
    elong, _ = _measure(strand, {last_codon: 10.0})
    assert elong == 0.0


def test_an_a_site_input_is_moved_back_for_initiation():
    elong, init = _measure(1, {3000: 10.0}, coverage_site="A")
    assert elong == 10.0  # A-site on the block's first codon
    assert init == {"upstream": 10.0, "downstream": 0.0}  # its P-site is the codon before


def test_the_stop_codon_carries_the_terminating_ribosome():
    """P-site on the last sense codon → A-site on the stop codon, which is the
    last codon upstream of the stop boundary."""
    events = pl.DataFrame([(3, "term", 3299, 3300, 1, None)], schema=_SCHEMA, orient="row")
    sink: list = []
    scores = score_events(
        events, pl.DataFrame({"pos": [3294], "count": [10.0]}), measurement_sink=sink
    )
    up = next(r for r in sink if r["window_side"] == "upstream" and r["window_nt"] == 9)
    assert up["frame_0"] == 10.0 and up["site"] == "A"
    drop = next(r for r in sink if r["feature_family"] == "dropoff_window")
    assert drop["before_in_frame"] == 10.0
    assert json.loads(scores["evidence"][0])["dropoff"] == 1.0


def test_an_unknown_site_is_refused():
    with pytest.raises(ValueError, match="coverage_site"):
        score_events(_events(1), pl.DataFrame({"pos": [1], "count": [1.0]}), coverage_site="E")


def test_a_track_declares_its_site_and_the_run_records_it(synthetic_dataset, tmp_path):
    from TranslonScorer.io.store import read_measurements, read_scores
    from TranslonScorer.workflows import extract_events_workflow, score_bigwigs_workflow

    ds = synthetic_dataset
    events = tmp_path / "events"
    extract_events_workflow(str(events), gtf_path=str(ds.gtf))
    store = tmp_path / "store"
    track = [{k: str(v) for k, v in ds.bigwigs["correct"].items()}]
    score_bigwigs_workflow(
        str(events), track, str(store), data_version="v", stranded=True, track_site="A"
    )
    run_id = read_scores(str(store))["run_id"][0]
    manifest = json.loads(
        (store / "data_version=v" / "provenance" / f"run-{run_id}.json").read_text()
    )
    assert manifest["key"]["site"] == "A"
    rows = read_measurements(str(store), data_version="v", family="boundary_window")
    assert set(zip(rows["aspect"], rows["site"])) == {("init", "P"), ("term", "A")}
