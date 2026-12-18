import io
import json

import pytest
from click.testing import CliRunner

from TranslonScorer.cli import _progress_callback, cli
from TranslonScorer.utils.progress import ProgressReporter


def test_human_progress_is_throttled_and_uses_supplied_stream():
    now = [0.0]
    stream = io.StringIO()
    reporter = ProgressReporter(stream=stream, heartbeat_seconds=60, clock=lambda: now[0])

    reporter.phase_started("score_evidence")
    reporter.progress("score_evidence", 1, 10, unit="chromosome")
    reporter.progress("score_evidence", 2, 10, unit="chromosome")
    now[0] = 60.0
    reporter.progress("score_evidence", 3, 10, unit="chromosome")

    lines = stream.getvalue().splitlines()
    assert lines == [
        "phase_started score_evidence",
        "progress score_evidence: 1/10 chromosome",
        "progress score_evidence: 3/10 chromosome",
    ]


def test_jsonl_progress_is_valid_and_creates_destination(tmp_path):
    path = tmp_path / "nested" / "progress.jsonl"
    with ProgressReporter("jsonl", progress_file=path, heartbeat_seconds=0) as reporter:
        reporter.phase_started("score_evidence")
        reporter.progress("score_evidence", 1, 2, unit="chromosome", force=True)
        reporter.warning("score_evidence", "UNTESTABLE", 4)

    records = [json.loads(line) for line in path.read_text().splitlines()]
    assert [record["event"] for record in records] == [
        "phase_started",
        "progress",
        "warning",
    ]
    assert all(record["schema_version"] == 1 for record in records)
    assert records[1]["completed"] == 1
    assert records[2]["count"] == 4


def test_progress_file_requires_jsonl():
    with pytest.raises(ValueError, match="requires --progress jsonl"):
        ProgressReporter("human", progress_file="progress.jsonl")


def test_off_mode_does_not_create_progress_file(tmp_path):
    path = tmp_path / "progress.jsonl"
    with ProgressReporter("off", progress_file=None) as reporter:
        reporter.phase_started("score_evidence")
    assert not path.exists()


def test_off_mode_omits_scoring_callback():
    reporter = ProgressReporter("off")
    assert _progress_callback(reporter) is None


def test_jsonl_reports_failed_phase_on_exception(tmp_path):
    path = tmp_path / "progress.jsonl"
    with pytest.raises(RuntimeError, match="boom"):
        with ProgressReporter("jsonl", progress_file=path, heartbeat_seconds=0) as reporter:
            reporter.phase_started("score_evidence")
            raise RuntimeError("boom")

    records = [json.loads(line) for line in path.read_text().splitlines()]
    assert records[-1]["event"] == "phase_failed"
    assert records[-1]["phase"] == "score_evidence"
    assert records[-1]["error"] == "boom"
    assert records[-1]["error_type"] == "RuntimeError"
    assert records[-1]["duration_s"] >= 0


def test_completed_phase_reports_elapsed_time_to_human_stream():
    now = [10.0]
    stream = io.StringIO()
    reporter = ProgressReporter(stream=stream, clock=lambda: now[0])
    reporter.phase_started("build_events")
    now[0] = 12.5
    reporter.phase_completed("build_events")
    assert "phase_completed build_events (2.5s)" in stream.getvalue()


def test_extract_events_progress_off_keeps_stdout_machine_clean(tmp_path):
    gtf = tmp_path / "minimal.gtf"
    gtf.write_text('chr1\ttest\tCDS\t101\t130\t.\t+\t0\tgene_id "G"; transcript_id "TX";\n')
    import inspect

    runner_kwargs = (
        {"mix_stderr": False}
        if "mix_stderr" in inspect.signature(CliRunner.__init__).parameters
        else {}
    )
    result = CliRunner(**runner_kwargs).invoke(
        cli,
        [
            "extract-events",
            "--gtf",
            str(gtf),
            "--out-dir",
            str(tmp_path / "events"),
            "--progress",
            "off",
        ],
    )
    assert result.exit_code == 0, result.output
    assert result.stdout == ""
    assert result.stderr == ""


def test_build_cache_reports_post_phase_shard_counts(tmp_path, monkeypatch):
    """Preparation progress stays phase-level; counters are emitted after work."""
    import TranslonScorer.alignments as alignments
    import TranslonScorer.counts as counts

    def fake_alignments(_partition, out_dir, *_args, **_kwargs):
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / "chr1.parquet").write_bytes(b"alignment")

    def fake_counts(_alignment, _partition, out_dir, *_args, **_kwargs):
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / "chr1.parquet").write_bytes(b"counts")

    monkeypatch.setattr(alignments, "build_alignments", fake_alignments)
    monkeypatch.setattr(counts, "build_counts", fake_counts)
    progress_file = tmp_path / "progress.jsonl"
    result = CliRunner().invoke(
        cli,
        [
            "build-cache",
            "--partition-dir",
            str(tmp_path / "partitions"),
            "--out-dir",
            str(tmp_path / "cache"),
            "--progress",
            "jsonl",
            "--progress-file",
            str(progress_file),
        ],
    )
    assert result.exit_code == 0, result.output
    records = [json.loads(line) for line in progress_file.read_text().splitlines()]
    counters = {
        (record["phase"], record["name"]): record["value"]
        for record in records
        if record["event"] == "counter"
    }
    assert counters == {
        ("build_alignments", "parquet_shards"): 1,
        ("build_counts", "parquet_shards"): 1,
    }
