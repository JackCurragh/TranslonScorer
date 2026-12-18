import polars as pl

from TranslonScorer.annotation import (
    build_evidence_ledger,
    build_partitioned_ledgers,
    validate_evidence_ledger,
)


def _sources():
    events = pl.DataFrame(
        {
            "event_id": [1, 2, 3],
            "type": ["term", "elongation", "init"],
            "chrom": ["chr1"] * 3,
            "strand": [1] * 3,
            "start": [90, 20, 10],
            "end": [91, 80, 11],
            "phase": [None, 0, None],
        }
    ).cast({"event_id": pl.UInt64, "phase": pl.Int64})
    links = pl.DataFrame(
        {
            "feature_id": ["A", "B", "A", "A"],
            "event_id": [1, 1, 2, 3],
            "role": ["term", "term", "elongation", "init"],
            "rank": [0, 0, 2, 0],
            "phase": [None, None, 0, None],
        }
    ).cast({"event_id": pl.UInt64, "rank": pl.Int64, "phase": pl.Int64})
    measurements = pl.DataFrame(
        {
            "event_id": [1, 2],
            "metric_name": ["term_drop", "elong_in_frame"],
            "metric": [0.8, 0.7],
            "n_reads": [12.0, 20.0],
            "signal_unit": ["track_units", "track_units"],
            "measurable": [True, False],
            "testability_reason": [None, "provider_cannot_measure"],
            "data_version": ["v1", "v1"],
            "run_id": ["r1", "r1"],
        }
    ).cast({"event_id": pl.UInt64})
    return links, events, measurements


def test_ledger_preserves_raw_units_and_shared_event_state():
    links, events, measurements = _sources()
    result = build_evidence_ledger(links, events, measurements)
    assert result.height == 4
    shared = result.filter(pl.col("event_id") == 1)
    assert shared["shared_event"].to_list() == [True, True]
    assert set(shared["attribution"].to_list()) == {"SHARED"}
    assert set(shared["signal_unit"].to_list()) == {"track_units"}
    assert result.filter(pl.col("event_id") == 2)["measurability"].item() == "UNMEASURABLE"


def test_ledger_does_not_call_zero_or_missing_signal_absent():
    links, events, measurements = _sources()
    result = build_evidence_ledger(links, events, measurements)
    missing = result.filter(pl.col("event_id") == 3)
    assert missing["observation"].item() == "UNKNOWN"
    assert missing["information"].item() == "MISSING"


def test_observation_uses_raw_signal_not_derived_metric():
    links, events, measurements = _sources()
    measurements = measurements.with_columns(
        pl.when(pl.col("event_id") == 1).then(10.0).otherwise(pl.col("n_reads")).alias("n_reads"),
        pl.when(pl.col("event_id") == 1).then(0.0).otherwise(pl.col("metric")).alias("metric"),
    )
    result = build_evidence_ledger(links, events, measurements)
    assert result.filter(pl.col("event_id") == 1)["observation"].unique().to_list() == ["PRESENT"]


def test_granular_payload_is_retained_without_inventing_summary_counts():
    links, events, _ = _sources()
    measurements = pl.DataFrame(
        {
            "event_id": [2],
            "aspect": ["elongation"],
            "feature_family": ["frame_composition"],
            "family_version": [3],
            "signal_unit": ["track_units"],
            "measurable": [True],
            "candidate_frame_reads": [12.0],
            "total_reads": [20.0],
        }
    ).cast({"event_id": pl.UInt64})
    result = build_evidence_ledger(links, events, measurements)
    row = result.filter(pl.col("event_id") == 2).row(0, named=True)
    assert row["feature_family"] == "frame_composition"
    assert row["metric"] is None
    assert "candidate_frame_reads" in row["raw_measurements"]


def test_ledger_source_keys_reconcile():
    links, events, measurements = _sources()
    ledger = build_evidence_ledger(links, events, measurements)
    assert validate_evidence_ledger(ledger, links, events) == ()


def test_partitioned_builder_writes_three_resumable_aspect_ledgers(tmp_path):
    links, events, measurements = _sources()
    fe_path = tmp_path / "feature_event" / "chr1.parquet"
    ev_path = tmp_path / "events" / "chr1.parquet"
    ms_path = tmp_path / "scores.parquet"
    fe_path.parent.mkdir()
    ev_path.parent.mkdir()
    links.write_parquet(fe_path)
    events.write_parquet(ev_path)
    measurements.write_parquet(ms_path)
    output = tmp_path / "ledger"

    counts = build_partitioned_ledgers([fe_path], [ev_path], [ms_path], output)
    assert counts["rows"] == 4
    assert all(
        (output / aspect / "links" / fe_path.name).is_file()
        for aspect in ("stop", "block", "start")
    )
    assert all(
        list((output / aspect / "evidence").glob("*.parquet"))
        for aspect in ("stop", "block", "start")
    )
    second = build_partitioned_ledgers([fe_path], [ev_path], [ms_path], output)
    assert second["rows"] == 0
