"""Measurement rows, their derived views, codon breadth and the stop-codon
register (scoring/registry.py, scoring/derived.py; docs/evidence_architecture.md
§6-§8)."""

from __future__ import annotations

import json
import random
from pathlib import Path

import polars as pl
import pytest

from TranslonScorer.model import MeasurementParams
from TranslonScorer.policy import decide
from TranslonScorer.scoring import derived
from TranslonScorer.scoring.aspects import score_elongation_event, score_termination_event
from TranslonScorer.scoring.registry import FAMILIES, render_markdown
from TranslonScorer.scoring.run import score_events

THR = MeasurementParams()
REPO = Path(__file__).resolve().parents[1]


def _frame0_share(axes):
    return axes["periodicity_body"]


# ---------------------------------------------------------------------------
# Stop-codon register (the termination defect)
# ---------------------------------------------------------------------------


def test_stop_windows_read_codon_position_1_on_the_plus_strand():
    t = 1199  # last base of the stop codon (t-2..t); codon position 1 ≡ t+1 (mod 3)
    cov = {p: (30.0 if (p - (t + 1)) % 3 == 0 else 5.0) for p in range(t - 200, t + 1)}
    cov.update({p: 1.0 for p in range(t + 1, t + 200)})
    s = score_termination_event(t, 1, cov, params=THR)
    for axes in s["boundary_axes_by_flank"].values():
        assert _frame0_share(axes) == pytest.approx(0.75)  # was 0.125 (codon position 3)
    up = [m for m in s["measurements"] if m.get("window_side") == "upstream"]
    assert all(m["frame_0"] / (m["frame_0"] + m["frame_1"] + m["frame_2"]) == 0.75 for m in up)


def test_stop_windows_read_codon_position_1_on_the_minus_strand():
    t = 5000  # lowest coordinate of the stop codon (t..t+2); codon position 1 is t+2
    cov = {p: (30.0 if (p - (t + 2)) % 3 == 0 else 5.0) for p in range(t, t + 201)}
    cov.update({p: 1.0 for p in range(t - 200, t)})
    s = score_termination_event(t, -1, cov, params=THR)
    for axes in s["boundary_axes_by_flank"].values():
        assert _frame0_share(axes) == pytest.approx(0.75)


# ---------------------------------------------------------------------------
# Codon breadth
# ---------------------------------------------------------------------------


def test_precise_periodic_signal_is_supported_by_codon_breadth():
    start, end, phase = 3000, 3900, 0  # 300 codons, frame-0 residue 0
    random.seed(4)
    cov = {c: 6.0 for c in range(start, end, 3) if random.random() < 0.55}
    r = score_elongation_event(start, end, phase, 1, cov, params=THR)
    assert r["metric"] == 1.0
    assert r["covered_nt_fraction"] < 0.2  # the old nucleotide breadth: rejected
    assert r["breadth"] == pytest.approx(len(cov) / 300)
    assert decide("elongation", r)["call"] == "SUPPORTED"


def test_single_codon_spike_still_fails_breadth():
    cov = {3000: 500.0}
    r = score_elongation_event(3000, 3900, 0, 1, cov, params=THR)
    assert r["breadth"] == pytest.approx(1 / 300)
    assert decide("elongation", r)["call_reason"] == "low_breadth"


# ---------------------------------------------------------------------------
# score_events → measurement rows, and derived views reproduce the scores
# ---------------------------------------------------------------------------


def _events():
    rows = [
        (1, "init", "chr1", 1, 3000, 3001, None),
        (2, "elongation", "chr1", 1, 3000, 3600, 0),
        (3, "term", "chr1", 1, 3599, 3600, None),
        (4, "junction", "chr1", 1, 3600, 4000, None),
    ]
    return pl.DataFrame(
        rows,
        schema={
            "event_id": pl.UInt64,
            "type": pl.Utf8,
            "chrom": pl.Utf8,
            "strand": pl.Int64,
            "start": pl.Int64,
            "end": pl.Int64,
            "phase": pl.Int64,
        },
        orient="row",
    )


def _coverage():
    pos, cnt = [], []
    for p in range(2800, 3000):  # leader: sparse, unperiodic
        pos.append(p)
        cnt.append(1.0 if p % 7 == 0 else 0.0)
    for p in range(3000, 3600):  # body: in frame (residue 0)
        pos.append(p)
        cnt.append(20.0 if p % 3 == 0 else 3.0)
    for p in range(3600, 3800):  # UTR: sparse
        pos.append(p)
        cnt.append(1.0 if p % 11 == 0 else 0.0)
    return pl.DataFrame({"pos": pos, "count": cnt}).filter(pl.col("count") > 0)


def _scored():
    sink: list = []
    scores = score_events(
        _events(),
        _coverage(),
        junction_support={4: {"span_conf": 30.0, "span_short": 5.0, "unspliced": 2.0}},
        measurement_sink=sink,
    )
    return scores, pl.from_dicts(sink, infer_schema_length=None)


def test_every_event_yields_its_families():
    _, m = _scored()
    counts = {
        (r["aspect"], r["feature_family"]): r["len"]
        for r in m.group_by(["aspect", "feature_family"]).len().iter_rows(named=True)
    }
    assert counts == {
        ("init", "boundary_window"): 10,  # 5 window sizes x upstream/downstream
        ("init", "site_peak"): 5,  # one per window size
        ("term", "boundary_window"): 10,
        ("term", "dropoff_window"): 1,
        ("term", "site_peak"): 5,
        ("elongation", "cif_block_fragment"): 1,
        ("elongation", "frame_composition"): 3,  # whole, clean, contended
        ("elongation", "frame_windows"): 1,
        ("junction", "junction_reads"): 1,
    }
    versions = dict(zip(m["feature_family"], m["family_version"]))
    assert versions == {f: FAMILIES[f].version for f in versions}
    assert set(zip(m["aspect"], m["site"])) == {
        ("init", "P"),
        ("term", "A"),
        ("elongation", "A"),
        ("junction", None),
    }
    assert m["measurable"].all() and set(m["signal_unit"]) == {"raw_count"}
    assert set(m["feature_family"]) <= set(FAMILIES)


def _metric(scores, aspect):
    return scores.filter(pl.col("aspect") == aspect)["metric"][0]


def _evidence(scores, aspect):
    return json.loads(scores.filter(pl.col("aspect") == aspect)["evidence"][0])


def test_derived_views_reproduce_the_scores():
    scores, m = _scored()
    bw = derived.boundary_density_change(m.filter(pl.col("feature_family") == "boundary_window"))
    init = bw.filter(pl.col("event_id") == 1)["log_density_change"].median()
    term = bw.filter(pl.col("event_id") == 3)["log_density_change"].median()
    assert init == pytest.approx(_metric(scores, "init"))
    assert -term == pytest.approx(_metric(scores, "term"))

    fc = derived.frame_fractions(m.filter(pl.col("feature_family") == "frame_composition"))
    whole = fc.filter(pl.col("window_side") == "whole").row(0, named=True)
    assert whole["candidate_frame_fraction"] == pytest.approx(
        _evidence(scores, "elongation")["overall_in_frame"]
    )
    assert whole["candidate_minus_best_decoy"] > 0.5
    breadth = derived.codon_breadth(m.filter(pl.col("feature_family") == "frame_composition"))
    assert breadth["codon_breadth_candidate_frame"][0] == pytest.approx(
        _evidence(scores, "elongation")["breadth"]
    )
    drop = derived.dropoff(m.filter(pl.col("feature_family") == "dropoff_window"))
    assert drop["dropoff"][0] == pytest.approx(_evidence(scores, "term")["dropoff"])


def test_minus_strand_frames_are_relative_to_the_candidate():
    ev = pl.DataFrame(
        {
            "event_id": pl.Series([9], dtype=pl.UInt64),
            "type": ["elongation"],
            "chrom": ["chr1"],
            "strand": [-1],
            "start": [3000],
            "end": [3600],
            "phase": [0],  # frame-0 residue 0 on the minus strand
        }
    )
    # signal one nucleotide 3' of codon position 1 in transcript orientation:
    # genomic residue 2 on the minus strand
    cov = pl.DataFrame({"pos": list(range(3002, 3600, 3)), "count": [10.0] * 200})
    sink: list = []
    score_events(ev, cov, measurement_sink=sink)
    whole = next(r for r in sink if r["window_side"] == "whole")
    assert whole["candidate_frame_reads"] == 0.0
    assert whole["alt_frame_1_reads"] == whole["total_reads"] > 0


def test_unmeasurable_junctions_say_so():
    sink: list = []
    scores = score_events(_events(), _coverage(), measurement_sink=sink, junctions_measurable=False)
    row = next(r for r in sink if r["feature_family"] == "junction_reads")
    assert row["measurable"] is False and row["testability_reason"] == "provider_cannot_measure"
    assert scores.filter(pl.col("aspect") == "junction")["unavailable_reason"][0] == (
        "provider_cannot_measure"
    )


# ---------------------------------------------------------------------------
# Persistence and registry
# ---------------------------------------------------------------------------


def test_measurements_are_stored_per_family_with_the_run(synthetic_dataset, tmp_path):
    from TranslonScorer.io.store import read_measurements, read_scores
    from TranslonScorer.workflows import extract_events_workflow, score_bigwigs_workflow

    ds = synthetic_dataset
    events = tmp_path / "events"
    extract_events_workflow(str(events), gtf_path=str(ds.gtf))
    track = [{k: str(v) for k, v in ds.bigwigs["correct"].items()}]
    store = tmp_path / "store"
    score_bigwigs_workflow(str(events), track, str(store), data_version="v", stranded=True)
    run_id = read_scores(str(store))["run_id"].unique().to_list()
    for family in FAMILIES:
        rows = read_measurements(str(store), data_version="v", family=family)
        assert rows.height > 0, family
        assert rows["run_id"].unique().to_list() == run_id
        assert set(rows["signal_unit"].drop_nulls()) <= {"track_units"}
    junctions = read_measurements(str(store), data_version="v", family="junction_reads")
    assert not junctions["measurable"].any()  # a bigWig cannot count junction reads


def test_registry_document_is_current():
    doc = (REPO / "docs" / "evidence_features.md").read_text()
    assert doc == render_markdown(), "regenerate docs/evidence_features.md from the registry"
