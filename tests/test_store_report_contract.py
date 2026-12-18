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
    persist_measurements,
    persist_provenance,
    persist_scores,
    read_scores,
    validate_store,
)
from TranslonScorer.model import ConsequentialityPolicy, MeasurementParams
from TranslonScorer.report import compose_report
from TranslonScorer.scoring.evidence import _RECORD_SCHEMA, unavailable_record
from TranslonScorer.workflows import _competition_status, _run_manifest, report_workflow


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


def test_store_writes_publish_final_paths_without_temporary_files(tmp_path):
    persist_scores(_rows([1]), str(tmp_path), data_version="v")
    persist_provenance(str(tmp_path), data_version="v", name="run-test", payload={"ok": True})

    assert list((tmp_path / "data_version=v" / "tier=aggregate").glob(".tmp-*")) == []
    assert list((tmp_path / "data_version=v" / "provenance").glob(".tmp-*")) == []
    assert (tmp_path / "data_version=v" / "provenance" / "run-test.json").exists()


def _complete_events_dir(tmp_path: Path, ids=(1, 2)) -> str:
    root = tmp_path / "event-store"
    for subdir in ("events", "feature_event", "event_overlap"):
        (root / subdir).mkdir(parents=True, exist_ok=True)
    pl.DataFrame(
        {
            "event_id": pl.Series(ids, dtype=pl.UInt64),
            "type": ["elongation"] * len(ids),
            "chrom": ["chr1"] * len(ids),
            "strand": [1] * len(ids),
            "start": [100] * len(ids),
            "end": [130] * len(ids),
            "phase": [0] * len(ids),
        }
    ).write_parquet(root / "events" / "chr1.parquet")
    pl.DataFrame(
        {
            "feature_id": [f"t{i}" for i in ids],
            "event_id": pl.Series(ids, dtype=pl.UInt64),
            "role": ["elongation"] * len(ids),
        }
    ).write_parquet(root / "feature_event" / "chr1.parquet")
    pl.DataFrame(
        {
            "event_id": pl.Series([], dtype=pl.UInt64),
            "other_event_id": pl.Series([], dtype=pl.UInt64),
            "overlap_start": pl.Series([], dtype=pl.Int64),
            "overlap_end": pl.Series([], dtype=pl.Int64),
        }
    ).write_parquet(root / "event_overlap" / "chr1.parquet")
    return str(root)


def test_validate_store_accepts_complete_store_and_event_joins(tmp_path):
    store = str(tmp_path / "store")
    persist_scores(_rows([1, 2]), store, data_version="v", run_id="run1")
    persist_measurements(
        store,
        data_version="v",
        run_id="run1",
        rows=[
            {
                "event_id": 1,
                "group": "aggregate",
                "tier": "aggregate",
                "aspect": "elongation",
                "feature_family": "frame_counts",
                "family_version": "1",
                "assay": "riboseq",
                "window_side": "body",
                "window_nt": 0,
                "site": "P",
                "signal_unit": "read",
                "measurable": True,
                "testability_reason": None,
                "raw_count": 4.0,
            }
        ],
    )
    persist_provenance(store, data_version="v", name="run-run1", payload={"run_id": "run1"})
    result = validate_store(store, events_dir=_complete_events_dir(tmp_path))
    assert result["ok"] is True
    assert result["score_rows"] == 2 and result["measurement_rows"] == 1


def test_validate_store_reports_duplicate_and_dangling_rows(tmp_path):
    store = str(tmp_path / "store")
    persist_scores(_rows([1, 99]), store, data_version="v", check_conflicts=False)
    persist_scores(_rows([1]), store, data_version="v", check_conflicts=False)
    persist_provenance(store, data_version="v", name="run-x", payload={})
    result = validate_store(store, events_dir=_complete_events_dir(tmp_path, ids=(1, 2)))
    assert result["ok"] is False
    assert any("duplicate score key" in error for error in result["errors"])
    assert any("score event_id reference" in error for error in result["errors"])
    assert any("no score row" in error for error in result["errors"])


def test_validate_store_requires_shard_run_id_manifest_link(tmp_path):
    store = str(tmp_path / "store")
    persist_scores(_rows([1]), store, data_version="v", run_id="run1")
    persist_provenance(store, data_version="v", name="run-other", payload={"run_id": "other"})
    result = validate_store(store)
    assert result["ok"] is False
    assert any("without manifest: run1" in error for error in result["errors"])


def test_validate_store_checks_unavailable_score_rows(tmp_path):
    store = str(tmp_path / "store")
    persist_scores(_rows([1, 2]), store, data_version="v", run_id="run1")
    persist_provenance(store, data_version="v", name="run-run1", payload={})
    path = next((tmp_path / "store" / "data_version=v").glob("tier=*/*.parquet"))
    frame = pl.read_parquet(path).with_columns(
        pl.when(pl.col("event_id") == 1)
        .then(pl.lit(0.5))
        .otherwise(pl.col("metric"))
        .alias("metric"),
        pl.when(pl.col("event_id") == 2)
        .then(pl.lit("   "))
        .otherwise(pl.col("unavailable_reason"))
        .alias("unavailable_reason"),
    )
    frame.write_parquet(path)

    result = validate_store(store)
    assert result["ok"] is False
    assert any("with a metric" in error for error in result["errors"])
    assert any("without a reason" in error for error in result["errors"])


def test_validate_store_audits_relationship_references(tmp_path):
    store = str(tmp_path / "store")
    persist_scores(_rows([1, 2]), store, data_version="v", run_id="run1")
    persist_provenance(store, data_version="v", name="run-run1", payload={})
    events_dir = Path(_complete_events_dir(tmp_path))
    pl.DataFrame(
        {
            "event_id": pl.Series([1], dtype=pl.UInt64),
            "other_event_id": pl.Series([99], dtype=pl.UInt64),
            "overlap_start": [10],
            "overlap_end": [20],
        }
    ).write_parquet(events_dir / "event_overlap" / "chr1.parquet")
    (events_dir / "candidate_relationships").mkdir()
    pl.DataFrame(
        {
            "feature_id": ["t1"],
            "other_feature_id": ["missing"],
            "relation": ["nested_in"],
        }
    ).write_parquet(events_dir / "candidate_relationships" / "chr1.parquet")
    result = validate_store(store, events_dir=str(events_dir))
    assert result["ok"] is False
    assert any("event_overlap event_id reference" in error for error in result["errors"])
    assert any(
        "candidate_relationships feature_id reference" in error for error in result["errors"]
    )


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
    score_shards = list((store / "data_version=v").glob("tier=*/*.parquet"))
    assert score_shards and all(p.stem.startswith("chrom-") for p in score_shards)
    manifest = json.loads(
        (store / "data_version=v" / "provenance" / f"run-{run_ids[0]}.json").read_text()
    )
    assert ScoreRunKey(**manifest["key"]).fingerprint() == run_ids[0]
    assert manifest["coverage_source"]["provider"] == "bigwig"
    assert manifest["measurement_params"]["version"] == manifest["key"]["method_version"]
    assert manifest["competition"]["status"] in {"present", "empty_valid"}
    assert manifest["scientific_status"] == "complete"
    assert manifest["warnings"] == []
    with pytest.raises(ScoreStoreConflict):  # rescoring needs a new version
        score_bigwigs_workflow(str(events), track, str(store), data_version="v", stranded=True)


def test_competition_status_distinguishes_missing_empty_and_invalid(tmp_path):
    assert _competition_status(str(tmp_path))["status"] == "unavailable"
    overlap = tmp_path / "event_overlap"
    overlap.mkdir()
    pl.DataFrame(
        schema={
            "event_id": pl.UInt64,
            "other_event_id": pl.UInt64,
            "overlap_start": pl.Int64,
            "overlap_end": pl.Int64,
        }
    ).write_parquet(overlap / "chr1.parquet")
    assert _competition_status(str(tmp_path))["status"] == "empty_valid"
    pl.DataFrame({"event_id": [1]}).write_parquet(overlap / "bad.parquet")
    assert _competition_status(str(tmp_path))["status"] == "invalid"


def test_atomic_parquet_output_leaves_no_temporary_file(tmp_path):
    from TranslonScorer.utils.io import write_parquet_atomic

    path = tmp_path / "nested" / "result.parquet"
    write_parquet_atomic(pl.DataFrame({"value": [1, 2]}), str(path))
    assert path.exists()
    assert not list(path.parent.glob("result.parquet.tmp-*"))
    assert pl.read_parquet(path)["value"].to_list() == [1, 2]


def test_missing_competition_marks_scientific_status_with_warnings():
    class Provider:
        def describe(self):
            return {"provider": "test"}

    _, manifest = _run_manifest(
        Provider(),
        pl.DataFrame({"event_id": [1]}),
        site="P",
        params=MeasurementParams(),
        annotation_version="test",
        data_version="test",
        competition_status={"status": "unavailable", "reason": "event_overlap_missing"},
    )
    assert manifest["scientific_status"] == "complete_with_warnings"
    assert manifest["warnings"] == ["competition_unavailable"]
