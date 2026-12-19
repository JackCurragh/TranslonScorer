import polars as pl
from click.testing import CliRunner

from TranslonScorer.cli import cli


def test_annotate_cli_writes_results(tmp_path):
    profile = tmp_path / "profile.parquet"
    candidates = tmp_path / "candidates.parquet"
    metrics = tmp_path / "metrics.parquet"
    pl.DataFrame({"locus_id": ["L1", "L1"], "position": [10, 13], "count": [3, 4]}).write_parquet(
        profile
    )
    pl.DataFrame({"locus_id": ["L1", "L1"], "candidate_id": ["A", "B"]}).write_parquet(candidates)
    pl.DataFrame(
        {
            "candidate_id": ["A", "B"],
            "density_delta": [1.0, -0.2],
            "periodicity_delta": [0.4, 0.1],
        }
    ).write_parquet(metrics)

    result = CliRunner().invoke(
        cli,
        [
            "annotate",
            "run",
            "--profile",
            str(profile),
            "--candidates",
            str(candidates),
            "--metrics",
            str(metrics),
            "--strategy",
            "density",
            "--out-dir",
            str(tmp_path / "out"),
        ],
    )
    assert result.exit_code == 0, result.output
    out = pl.read_parquet(tmp_path / "out" / "locus_decisions.parquet")
    assert out["supported_starts"][0].to_list() == ["A"]


def test_annotate_cli_adapts_events_and_scores(tmp_path):
    events_dir = tmp_path / "events"
    (events_dir / "events").mkdir(parents=True)
    (events_dir / "feature_event").mkdir()
    pl.DataFrame(
        {
            "event_id": [1, 2, 3, 4],
            "type": ["init", "init", "term", "term"],
            "chrom": ["chr1"] * 4,
            "strand": [1] * 4,
            "start": [100, 110, 200, 210],
            "end": [101, 111, 201, 211],
            "phase": [None] * 4,
        }
    ).write_parquet(events_dir / "events" / "chr1.parquet")
    pl.DataFrame(
        {
            "feature_id": ["A", "B", "A", "B"],
            "event_id": [1, 2, 3, 4],
            "role": ["init", "init", "term", "term"],
            "rank": [0] * 4,
            "phase": [None] * 4,
        }
    ).write_parquet(events_dir / "feature_event" / "chr1.parquet")

    store_dir = tmp_path / "store" / "data_version=v1" / "tier=aggregate"
    store_dir.mkdir(parents=True)
    pl.DataFrame(
        {
            "event_id": [1, 2],
            "data_version": ["v1", "v1"],
            "aspect": ["init", "init"],
            "group": ["aggregate", "aggregate"],
            "tier": ["aggregate", "aggregate"],
            "metric": [1.0, -0.2],
            "n_reads": [20.0, 20.0],
            "evidence": [
                '{"boundary_axes_by_flank":{"18":{"periodicity_delta":0.8}}}',
                '{"boundary_axes_by_flank":{"18":{"periodicity_delta":0.1}}}',
            ],
        }
    ).write_parquet(store_dir / "chr1.parquet")

    result = CliRunner().invoke(
        cli,
        [
            "annotate",
            "run",
            "--events-dir",
            str(events_dir),
            "--store-dir",
            str(tmp_path / "store"),
            "--data-version",
            "v1",
            "--strategy",
            "density-periodicity",
            "--density-threshold",
            "0.5",
            "--periodicity-threshold",
            "0.5",
            "--out-dir",
            str(tmp_path / "out"),
        ],
    )
    assert result.exit_code == 0, result.output
    out = pl.read_parquet(tmp_path / "out" / "locus_decisions.parquet")
    assert out["supported_starts"][0].to_list() == ["A"]


def test_annotate_cli_policy_dir_and_derived_event_test_cache(tmp_path) -> None:
    import json
    from pathlib import Path

    events_dir = tmp_path / "events"
    (events_dir / "events").mkdir(parents=True)
    (events_dir / "feature_event").mkdir(parents=True)
    pl.DataFrame(
        {
            "event_id": pl.Series([1, 2], dtype=pl.UInt64),
            "type": ["init", "init"],
            "chrom": ["chr1", "chr1"],
            "strand": [1, 1],
            "start": [100, 112],
            "end": [103, 115],
            "phase": [0, 0],
        }
    ).write_parquet(events_dir / "events" / "chr1.parquet")
    pl.DataFrame(
        {
            "feature_id": ["A", "B"],
            "event_id": pl.Series([1, 2], dtype=pl.UInt64),
            "role": ["init", "init"],
            "rank": [0, 0],
            "phase": [0, 0],
        }
    ).write_parquet(events_dir / "feature_event" / "chr1.parquet")

    store_dir = tmp_path / "store" / "data_version=v1" / "tier=aggregate"
    store_dir.mkdir(parents=True)
    pl.DataFrame(
        {
            "event_id": pl.Series([1, 2], dtype=pl.UInt64),
            "data_version": ["v1", "v1"],
            "run_id": ["run1", "run1"],
            "aspect": ["init", "init"],
            "group": ["aggregate", "aggregate"],
            "tier": ["aggregate", "aggregate"],
            "metric": [1.0, 0.2],
            "n_reads": [20.0, 20.0],
            "evidence": [
                '{"boundary_axes_by_flank":{"18":{"periodicity_delta":0.8}}}',
                '{"boundary_axes_by_flank":{"18":{"periodicity_delta":0.1}}}',
            ],
        }
    ).write_parquet(store_dir / "chr1.parquet")

    policy_dir = (
        Path(__file__).resolve().parents[2]
        / "translon_annotation"
        / "policies"
        / "transcode_v45"
        / "v1"
    )
    cache_dir = tmp_path / "derived_cache"

    out1 = tmp_path / "out1"
    r1 = CliRunner().invoke(
        cli,
        [
            "annotate",
            "run",
            "--events-dir",
            str(events_dir),
            "--store-dir",
            str(tmp_path / "store"),
            "--data-version",
            "v1",
            "--strategy",
            "density-periodicity",
            "--policy-dir",
            str(policy_dir),
            "--derived-cache-dir",
            str(cache_dir),
            "--out-dir",
            str(out1),
        ],
    )
    assert r1.exit_code == 0, r1.output
    assert (out1 / "manifest.json").is_file()
    prov1 = json.loads((out1 / "annotation_provenance.json").read_text(encoding="utf-8"))
    assert prov1["measurement_version"] == "v1"
    assert prov1["policy"]["architecture_version"] == "v1"
    assert prov1["effective_parameters"]["density_threshold"] == 0.5
    assert prov1["derivation"]["cache_hit"] is False

    out2 = tmp_path / "out2"
    r2 = CliRunner().invoke(
        cli,
        [
            "annotate",
            "run",
            "--events-dir",
            str(events_dir),
            "--store-dir",
            str(tmp_path / "store"),
            "--data-version",
            "v1",
            "--strategy",
            "winner",
            "--policy-dir",
            str(policy_dir),
            "--derived-cache-dir",
            str(cache_dir),
            "--out-dir",
            str(out2),
        ],
    )
    assert r2.exit_code == 0, r2.output
    prov2 = json.loads((out2 / "annotation_provenance.json").read_text(encoding="utf-8"))
    assert prov2["derivation"]["cache_hit"] is True
    assert prov2["derivation"]["cache_key"] == prov1["derivation"]["cache_key"]
    assert prov2["effective_parameters"]["margin"] == 0.5
