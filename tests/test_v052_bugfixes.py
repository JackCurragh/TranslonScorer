"""Regression tests for v0.5.2 bug fixes:
1. Chunked --candidates-dir extraction supports --no-relationships while preserving
   chromosome-complete event_overlap and feature_contention (no duplicate overlap pass).
2. Vectorized from_bed12() handles plain and .bed12.gz inputs identically without
   Python list[dict] materialisation.
3. AspectCallPolicy routes null metric / null breadth on eligible reads to
   INSUFFICIENT (unavailable) rather than collapsing them to UNSUPPORTED/AMBIGUOUS.
4. Zero-signal init/term boundaries omit empty boundary_window/site_peak/dropoff_window
   measurement rows while preserving non-zero measurements and score rows.
"""

from __future__ import annotations

import gzip
from pathlib import Path

import polars as pl
import pytest
from click.testing import CliRunner

from TranslonScorer.candidates.events import extract_events_from_candidates
from TranslonScorer.cli import cli
from TranslonScorer.io import feature_sources as fs
from TranslonScorer.policy import apply_aspect_calls
from TranslonScorer.scoring.aspects import score_initiation_event, score_termination_event
from TranslonScorer.scoring.evidence import _RECORD_SCHEMA, event_record


def test_from_bed12_handles_gzip_comments_trailing_commas_and_strands(tmp_path: Path) -> None:
    lines = (
        "# comment header\n"
        "track name=test\n"
        "chr1\t100\t230\torfPlus\t0\t+\t100\t230\t0\t2\t30,30,\t0,100,\n"
        "chr1\t400\t530\torfMinus\t0\t-\t400\t530\t0\t2\t30,30\t0,100\n"
        "chr1\t600\t660\t\t0\t+\t600\t660\t0\t1\t60\t0\n"
    )
    plain = tmp_path / "sample.bed12"
    plain.write_text(lines, encoding="utf-8")
    gz = tmp_path / "sample.bed12.gz"
    with gzip.open(gz, "wt", encoding="utf-8") as fh:
        fh.write(lines)

    b_plain, t_plain = fs.from_bed12(str(plain))
    b_gz, t_gz = fs.from_bed12(str(gz))

    assert b_plain.equals(b_gz)
    assert t_plain.equals(t_gz)

    plus_b = b_gz.filter(pl.col("translon_id") == "orfPlus").sort("translation_block_rank")
    assert plus_b["bed_start"].to_list() == [100, 200]
    assert plus_b["bed_end"].to_list() == [130, 230]

    # Minus strand blocks must be in 5'->3' transcription order (high to low)
    minus_b = b_gz.filter(pl.col("translon_id") == "orfMinus").sort("translation_block_rank")
    assert minus_b["bed_start"].to_list() == [500, 400]
    assert minus_b["bed_end"].to_list() == [530, 430]

    # Empty name falls back to chrom:chromStart
    assert "chr1:600" in t_gz["translon_id"].to_list()


def test_from_bed12_gzip_rejects_short_lines(tmp_path: Path) -> None:
    gz = tmp_path / "bad.bed12.gz"
    with gzip.open(gz, "wt", encoding="utf-8") as fh:
        fh.write("chr1\t100\t230\tx\t0\t+\n")
    with pytest.raises(ValueError, match="Not a BED12 line"):
        fs.from_bed12(str(gz))


def test_chunked_candidates_no_relationships_preserves_contention_and_overlap(
    tmp_path: Path,
) -> None:
    parts_dir = tmp_path / "cand_store" / "candidates" / "candidate_parts" / "chrom=chr1"
    parts_dir.mkdir(parents=True)

    # Two overlapping cross-frame candidates split across two Parquet parts
    part0 = pl.DataFrame(
        {
            "candidate_id": ["cand_A"],
            "chrom": ["chr1"],
            "strand": [1],
            "chrom_start": [100],
            "chrom_end": [220],
            "block_starts": [[100]],
            "block_ends": [[220]],
        }
    )
    part1 = pl.DataFrame(
        {
            "candidate_id": ["cand_B"],
            "chrom": ["chr1"],
            "strand": [1],
            "chrom_start": [131],
            "chrom_end": [251],
            "block_starts": [[131]],
            "block_ends": [[251]],
        }
    )
    part0.write_parquet(parts_dir / "part-000000.parquet")
    part1.write_parquet(parts_dir / "part-000001.parquet")

    out_with = tmp_path / "events_with_rel"
    out_without = tmp_path / "events_no_rel"

    extract_events_from_candidates(
        tmp_path / "cand_store", out_with, include_overlap=True, include_relationships=True
    )
    runner = CliRunner()
    res = runner.invoke(
        cli,
        [
            "events",
            "extract",
            "--candidates-dir",
            str(tmp_path / "cand_store"),
            "--out-dir",
            str(out_without),
            "--no-relationships",
        ],
    )
    assert res.exit_code == 0, res.output

    assert (out_with / "candidate_relationships" / "chr1.parquet").is_file()
    assert not (out_without / "candidate_relationships").exists()

    ov_with = pl.read_parquet(out_with / "event_overlap" / "chr1.parquet").sort(
        ["event_id", "other_event_id"]
    )
    ov_without = pl.read_parquet(out_without / "event_overlap" / "chr1.parquet").sort(
        ["event_id", "other_event_id"]
    )
    assert ov_with.height == 2  # both directions of the cross-frame pair
    assert ov_with.equals(ov_without)

    fc_with = pl.read_parquet(out_with / "feature_contention" / "chr1.parquet").sort("feature_id")
    fc_without = pl.read_parquet(out_without / "feature_contention" / "chr1.parquet").sort(
        "feature_id"
    )
    assert fc_with.equals(fc_without)
    assert fc_without["other_frame_overlap_nt"].to_list() == [89, 89]


def test_policy_does_not_collapse_null_metric_or_breadth_to_negative_call() -> None:
    rows = [
        event_record(1, "init", "aggregate", "aggregate", {"n_reads": 50.0, "metric": None}),
        event_record(2, "term", "aggregate", "aggregate", {"n_reads": 50.0, "metric": None}),
        event_record(
            3,
            "elongation",
            "aggregate",
            "aggregate",
            {"n_reads": 50.0, "metric": None, "breadth": 0.5},
        ),
        event_record(
            4,
            "elongation",
            "aggregate",
            "aggregate",
            {"n_reads": 50.0, "metric": 0.9, "breadth": None},
        ),
    ]
    out = apply_aspect_calls(pl.from_dicts(rows, schema=_RECORD_SCHEMA))
    assert out["eligibility"].to_list() == ["INSUFFICIENT"] * 4
    assert out["call"].to_list() == [None] * 4
    assert out["call_reason"].to_list() == ["unavailable"] * 4


def test_zero_signal_boundaries_omit_empty_measurement_rows() -> None:
    empty_cov: dict[int, float] = {}
    init_res = score_initiation_event(1000, 1, empty_cov)
    term_res = score_termination_event(2000, 1, empty_cov)

    assert init_res["n_reads"] == 0.0
    assert init_res["measurements"] == []
    assert term_res["n_reads"] == 0.0
    assert term_res["measurements"] == []

    # Non-zero signal still emits full boundary_window, site_peak, and dropoff_window rows
    nz_init = score_initiation_event(1000, 1, {1000: 10.0, 1003: 10.0})
    nz_term = score_termination_event(2000, 1, {1995: 10.0, 1998: 10.0})
    assert {m["feature_family"] for m in nz_init["measurements"]} == {
        "boundary_window",
        "site_peak",
    }
    assert {m["feature_family"] for m in nz_term["measurements"]} == {
        "boundary_window",
        "dropoff_window",
        "site_peak",
    }


def test_event_record_compacts_zero_read_evidence_and_strips_sig_mask() -> None:
    zero_rec = event_record(
        1,
        "init",
        "aggregate",
        "aggregate",
        {"n_reads": 0.0, "metric": 0.0, "rise_by_flank": {9: 0.0, 30: 0.0}},
    )
    assert zero_rec["evidence"] == "{}"

    nz_rec = event_record(
        2,
        "elongation",
        "aggregate",
        "aggregate",
        {
            "n_reads": 100.0,
            "metric": 0.85,
            "breadth": 0.6,
            "cif_significance": {
                "frac_significant": 0.5,
                "n_testable": 10,
                "n_codons": 100,
                "sig_mask": [False] * 100,
            },
        },
    )
    assert "sig_mask" not in nz_rec["evidence"]
    assert ": " not in nz_rec["evidence"]  # compact separators
    assert '"frac_significant":0.5' in nz_rec["evidence"]
