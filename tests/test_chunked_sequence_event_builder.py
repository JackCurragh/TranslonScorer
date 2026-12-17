"""Regression tests for chromosome-complete competition in the mouse builder."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import polars as pl


def _builder_module():
    path = Path(__file__).parents[2] / "scripts" / "build_sequence_orf_events.py"
    spec = importlib.util.spec_from_file_location("build_sequence_orf_events", path)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_overlap_is_recomputed_after_chunk_merge(tmp_path):
    builder = _builder_module()
    chrom = "1"
    event_schema = {
        "event_id": pl.UInt64,
        "type": pl.Utf8,
        "chrom": pl.Utf8,
        "strand": pl.Int64,
        "start": pl.Int64,
        "end": pl.Int64,
        "phase": pl.Int64,
    }
    link_schema = {
        "feature_id": pl.Utf8,
        "event_id": pl.UInt64,
        "role": pl.Utf8,
        "rank": pl.Int64,
        "phase": pl.Int64,
    }
    event_parts = tmp_path / "event_parts" / f"chrom={chrom}"
    link_parts = tmp_path / "feature_event_parts" / f"chrom={chrom}"
    event_parts.mkdir(parents=True)
    link_parts.mkdir(parents=True)
    for i, (event, link) in enumerate(
        [
            ((1, "elongation", chrom, 1, 100, 300, 0), ("A", 1, "elongation", 1, 0)),
            ((2, "elongation", chrom, 1, 200, 400, 1), ("B", 2, "elongation", 1, 1)),
        ]
    ):
        pl.DataFrame([event], schema=event_schema, orient="row").write_parquet(
            event_parts / f"part-{i:06d}.parquet"
        )
        pl.DataFrame([link], schema=link_schema, orient="row").write_parquet(
            link_parts / f"part-{i:06d}.parquet"
        )

    summary = builder.finalise_chrom(tmp_path, chrom, include_overlap=True)

    assert summary["event_overlap"] == 1
    overlap = pl.read_parquet(tmp_path / "event_overlap" / f"{chrom}.parquet")
    assert overlap.select("overlap_start", "overlap_end", "same_frame").rows() == [
        (200, 300, False)
    ]
    relationships = pl.read_parquet(
        tmp_path / "candidate_relationships" / f"{chrom}.parquet"
    )
    assert set(relationships["relation"].to_list()) == {"overlapping_other_frame"}
