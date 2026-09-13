"""Append-safe store, run identity, and the four-state per-translon report
(docs/evidence_architecture.md §32, §33)."""

from __future__ import annotations

import json
from pathlib import Path

import polars as pl
import pytest

from TranslonScorer.consequential import apply_policy
from TranslonScorer.io.store import (
    ScoreStoreConflict,
    list_data_versions,
    persist_scores,
    read_scores,
)
from TranslonScorer.model import ConsequentialityPolicy
from TranslonScorer.report import compose_report
from TranslonScorer.scoring.evidence import _RECORD_SCHEMA, unavailable_record
from TranslonScorer.workflows import report_workflow


def _rows(ids, *, tier="aggregate", group="aggregate"):
    return pl.from_dicts(
        [unavailable_record(i, "elongation", group, tier, "chromosome_not_found") for i in ids],
        schema=_RECORD_SCHEMA,
    )


# ---------------------------------------------------------------------------
# Store
# ---------------------------------------------------------------------------


def test_each_write_is_its_own_shard(tmp_path):
    persist_scores(_rows([1, 2]), str(tmp_path), data_version="v")
    persist_scores(_rows([3]), str(tmp_path), data_version="v")  # e.g. the next chromosome
    shards = list((tmp_path / "data_version=v" / "tier=aggregate").glob("*.parquet"))
    assert len(shards) == 2
    assert sorted(read_scores(str(tmp_path))["event_id"].to_list()) == [1, 2, 3]


def test_rescoring_an_event_under_the_same_version_is_refused(tmp_path):
    persist_scores(_rows([1, 2]), str(tmp_path), data_version="v")
    with pytest.raises(ScoreStoreConflict, match="append-only"):
        persist_scores(_rows([2, 3]), str(tmp_path), data_version="v")
    assert sorted(read_scores(str(tmp_path))["event_id"].to_list()) == [1, 2]  # untouched
    persist_scores(_rows([2, 3]), str(tmp_path), data_version="v2")  # a new version is fine
    assert list_data_versions(str(tmp_path)) == ["v", "v2"]


def test_the_same_event_in_another_group_or_tier_is_not_a_conflict(tmp_path):
    persist_scores(_rows([1]), str(tmp_path), data_version="v")
    persist_scores(
        _rows([1], group="cluster:L1:0", tier="cluster"), str(tmp_path), data_version="v"
    )
    assert read_scores(str(tmp_path)).height == 2


def test_rows_carry_their_run_id(tmp_path):
    persist_scores(_rows([1]), str(tmp_path), data_version="v", run_id="abc123")
    assert read_scores(str(tmp_path))["run_id"].to_list() == ["abc123"]


def _events_dir(tmp_path: Path, ids) -> str:
    fe = tmp_path / "events" / "feature_event"
    fe.mkdir(parents=True)
    pl.DataFrame(
        {
            "feature_id": [f"t{i}" for i in ids],
            "event_id": pl.Series(ids, dtype=pl.UInt64),
            "role": ["elongation"] * len(ids),
        }
    ).write_parquet(fe / "chr1.parquet")
    return str(tmp_path / "events")


def test_report_refuses_to_mix_data_versions(tmp_path):
    store = str(tmp_path / "store")
    persist_scores(_rows([1]), store, data_version="v1")
    persist_scores(_rows([1]), store, data_version="v2")
    events = _events_dir(tmp_path, [1])
    with pytest.raises(ValueError, match="never mixes versions"):
        report_workflow(store, events, str(tmp_path / "r.parquet"))
    rep = report_workflow(store, events, str(tmp_path / "r.parquet"), data_version="v2")
    assert rep.height == 1


def test_report_uses_the_aggregate_tier_when_several_exist(tmp_path):
    store = str(tmp_path / "store")
    persist_scores(_rows([1]), store, data_version="v")
    persist_scores(_rows([1], group="cluster:L1:0", tier="cluster"), store, data_version="v")
    rep = report_workflow(store, _events_dir(tmp_path, [1]), str(tmp_path / "r.parquet"))
    assert rep["elongation_n_events"].to_list() == [1]  # not double-counted


# ---------------------------------------------------------------------------
# Four-state report
# ---------------------------------------------------------------------------


def _scores(rows):
    return pl.DataFrame(
        rows,
        schema={
            "event_id": pl.UInt64,
            "aspect": pl.Utf8,
            "call": pl.Utf8,
            "eligibility": pl.Utf8,
            "n_reads": pl.Float64,
            "metric": pl.Float64,
            "unavailable_reason": pl.Utf8,
        },
        orient="row",
    )


def _fe(pairs):
    return pl.DataFrame(
        {
            "feature_id": [f for f, _ in pairs],
            "event_id": pl.Series([e for _, e in pairs], dtype=pl.UInt64),
        }
    )


def test_untestable_aspect_is_reported_untestable_with_its_reason():
    scores = _scores(
        [
            (1, "elongation", None, "INSUFFICIENT", 3.0, 0.4, None),
            (2, "junction", None, "INSUFFICIENT", 0.0, None, "provider_cannot_measure"),
            (3, "term", "SUPPORTED", "ELIGIBLE", 80.0, 2.0, None),
        ]
    )
    rep = compose_report(scores, _fe([("t", 1), ("t", 2), ("t", 3)])).row(0, named=True)
    assert rep["elongation_call"] == "UNTESTABLE"
    assert rep["elongation_untestable_reason"] == "insufficient_reads"
    assert rep["elongation_supported_frac"] is None
    assert rep["junction_call"] == "UNTESTABLE"
    assert rep["junction_untestable_reason"] == "provider_cannot_measure"
    assert rep["term_call"] == "SUPPORTED"


def test_fractions_are_over_testable_events_only():
    scores = _scores(
        [
            (1, "elongation", "SUPPORTED", "ELIGIBLE", 500.0, 0.8, None),
            (2, "elongation", None, "INSUFFICIENT", 2.0, 0.1, None),
            (3, "elongation", None, "INSUFFICIENT", 1.0, None, None),
        ]
    )
    rep = compose_report(scores, _fe([("t", 1), ("t", 2), ("t", 3)])).row(0, named=True)
    assert rep["elongation_call"] == "SUPPORTED"
    assert (rep["elongation_n_events"], rep["elongation_n_testable"]) == (3, 1)
    assert rep["elongation_supported_frac"] == 1.0


def test_ambiguous_is_its_own_state():
    scores = _scores(
        [
            (1, "init", "AMBIGUOUS", "ELIGIBLE", 50.0, 0.5, None),
            (2, "term", "SUPPORTED", "ELIGIBLE", 50.0, 2.0, None),
            (3, "term", "AMBIGUOUS", "ELIGIBLE", 50.0, 0.3, None),
            (4, "term", "UNSUPPORTED", "ELIGIBLE", 50.0, -1.0, None),
        ]
    )
    rep = compose_report(scores, _fe([("t", i) for i in (1, 2, 3, 4)])).row(0, named=True)
    assert rep["init_call"] == "AMBIGUOUS"
    assert rep["term_call"] == "AMBIGUOUS"  # 1/3 supported, 2/3 supported-or-ambiguous
    assert (rep["term_n_supported"], rep["term_n_ambiguous"], rep["term_n_unsupported"]) == (
        1,
        1,
        1,
    )


def test_events_without_a_score_row_are_counted():
    scores = _scores([(1, "elongation", "SUPPORTED", "ELIGIBLE", 100.0, 0.9, None)])
    rep = compose_report(scores, _fe([("t", 1), ("t", 2)])).row(0, named=True)
    assert rep["n_events"] == 2 and rep["n_events_unscored"] == 1


def test_confidence_ignores_events_without_one():
    scores = _scores(
        [
            (1, "elongation", "SUPPORTED", "ELIGIBLE", 100.0, 0.9, None),
            (2, "elongation", "SUPPORTED", "ELIGIBLE", 900.0, 0.9, None),
        ]
    ).with_columns(pl.Series("confidence", [0.8, None], dtype=pl.Float64))
    rep = compose_report(scores, _fe([("t", 1), ("t", 2)])).row(0, named=True)
    assert rep["elongation_confidence"] == pytest.approx(0.8)  # not diluted to 0.08


# ---------------------------------------------------------------------------
# Policy
# ---------------------------------------------------------------------------


def test_untestable_aspects_leave_the_confidence_denominator():
    scores = _scores(
        [
            (1, "init", None, "INSUFFICIENT", 0.0, None, None),
            (2, "elongation", "SUPPORTED", "ELIGIBLE", 500.0, 0.8, None),
            (3, "term", "SUPPORTED", "ELIGIBLE", 80.0, 2.0, None),
        ]
    )
    out = apply_policy(compose_report(scores, _fe([("t", 1), ("t", 2), ("t", 3)])))
    row = out.row(0, named=True)
    assert row["tier_confidence"] == 1.0  # 2/2 testable, not 2/3
    assert row["tier_n_testable"] == 2


def test_nothing_testable_is_never_consequential():
    scores = _scores(
        [
            (1, "init", None, "INSUFFICIENT", 0.0, None, None),
            (2, "elongation", None, "INSUFFICIENT", 4.0, 0.2, None),
            (3, "term", None, "INSUFFICIENT", 0.0, None, None),
        ]
    )
    out = apply_policy(
        compose_report(scores, _fe([("t", 1), ("t", 2), ("t", 3)])), ConsequentialityPolicy()
    )
    row = out.row(0, named=True)
    assert row["tier_n_testable"] == 0 and row["consequential"] is False


# ---------------------------------------------------------------------------
# Run provenance end to end
# ---------------------------------------------------------------------------


def test_scored_rows_lead_back_to_their_run_manifest(synthetic_dataset, tmp_path):
    from TranslonScorer.alignments.provenance import ScoreRunKey
    from TranslonScorer.workflows import extract_events_workflow, score_bigwigs_workflow

    ds = synthetic_dataset
    events = tmp_path / "events"
    extract_events_workflow(str(events), gtf_path=str(ds.gtf))
    track = [{k: str(v) for k, v in ds.bigwigs["correct"].items()}]
    store = tmp_path / "store"
    score_bigwigs_workflow(str(events), track, str(store), data_version="v", stranded=True)

    run_ids = read_scores(str(store))["run_id"].unique().to_list()
    assert len(run_ids) == 1
    manifest = json.loads(
        (store / "data_version=v" / "provenance" / f"run-{run_ids[0]}.json").read_text()
    )
    assert ScoreRunKey(**manifest["key"]).fingerprint() == run_ids[0]
    assert manifest["coverage_source"]["provider"] == "bigwig"
    assert manifest["thresholds"]["version"] == manifest["key"]["method_version"]
    with pytest.raises(ScoreStoreConflict):  # rescoring needs a new version
        score_bigwigs_workflow(str(events), track, str(store), data_version="v", stranded=True)
