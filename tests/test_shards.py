"""Equivalence gates for independent event-store chromosome scoring."""

from __future__ import annotations

import re
from pathlib import Path

import polars as pl

from TranslonScorer.io.store import (
    read_candidate_relationships,
    read_event_overlap,
    read_feature_contention,
    read_measurements,
    read_scores,
)
from TranslonScorer.shards import assemble_score_stores, write_event_shard_view
from TranslonScorer.workflows import extract_events_workflow, score_bigwigs_workflow


def _canonical(frame: pl.DataFrame, *, drop_run_id: bool = False) -> list[dict]:
    if drop_run_id and "run_id" in frame.columns:
        frame = frame.drop("run_id")
    if frame.is_empty():
        return []
    columns = sorted(frame.columns)
    return frame.select(columns).sort(columns).to_dicts()


def _duplicate_gtf_on_second_chromosome(source: Path, target: Path) -> None:
    """Make a two-chromosome fixture without changing transcript geometry."""
    rows = []
    for line in source.read_text().splitlines():
        fields = line.split("\t")
        fields[0] = "2"
        fields[8] = re.sub(r'(gene_id ")([^"]+)', r"\1\2_chr2", fields[8])
        fields[8] = re.sub(r'(transcript_id ")([^"]+)', r"\1\2_chr2", fields[8])
        rows.append("\t".join(fields))
    target.write_text(source.read_text() + "\n".join(rows) + "\n")


def _write_two_chromosome_track(target: Path, positions: dict[int, int]) -> None:
    import pyBigWig

    bw = pyBigWig.open(str(target), "w")
    bw.addHeader([("chr1", 60_000), ("chr2", 60_000)])
    starts = sorted(positions)
    for chrom in ("chr1", "chr2"):
        if starts:
            bw.addEntries(
                [chrom] * len(starts),
                starts,
                ends=[position + 1 for position in starts],
                values=[float(positions[position]) for position in starts],
            )
    bw.close()


def _union(frames: list[pl.DataFrame]) -> pl.DataFrame:
    return pl.concat(frames, how="diagonal_relaxed") if frames else pl.DataFrame()


def test_independent_event_shard_matches_whole_store(synthetic_dataset, tmp_path: Path) -> None:
    two_chrom_gtf = tmp_path / "synthetic-two-chrom.gtf"
    _duplicate_gtf_on_second_chromosome(synthetic_dataset.gtf, two_chrom_gtf)
    forward = tmp_path / "psite.fwd.bw"
    reverse = tmp_path / "psite.rev.bw"
    _write_two_chromosome_track(forward, synthetic_dataset.psite_truth[1])
    _write_two_chromosome_track(reverse, synthetic_dataset.psite_truth[-1])

    events_dir = tmp_path / "events"
    extract_events_workflow(
        str(events_dir),
        gtf_path=str(two_chrom_gtf),
        annotation_version="shard-test",
    )
    track = [{"forward": str(forward), "reverse": str(reverse)}]

    whole_store = tmp_path / "whole"
    score_bigwigs_workflow(
        str(events_dir),
        track,
        str(whole_store),
        data_version="shard-test",
        stranded=True,
        registration="skip",
        context_gtf=str(two_chrom_gtf),
        calibration_gtf=str(two_chrom_gtf),
    )

    shard_stores = []
    views = []
    for partition in ("1", "2"):
        view = tmp_path / f"view-{partition}"
        write_event_shard_view(str(events_dir), partition, str(view))
        views.append(view)
        shard_store = tmp_path / f"shard-{partition}"
        score_bigwigs_workflow(
            str(view),
            track,
            str(shard_store),
            data_version="shard-test",
            stranded=True,
            registration="skip",
            context_gtf=str(two_chrom_gtf),
            calibration_gtf=str(two_chrom_gtf),
        )
        shard_stores.append(shard_store)
    assembled = tmp_path / "assembled"
    assemble_score_stores(
        shard_stores,
        assembled,
        data_version="shard-test",
        events_dir=events_dir,
    )

    assert _canonical(read_scores(str(whole_store)), drop_run_id=True) == _canonical(
        read_scores(str(assembled)), drop_run_id=True
    )
    families = sorted(
        path.name.removeprefix("family=")
        for path in (whole_store / "data_version=shard-test" / "measurements").glob("family=*")
    )
    assert families
    for family in families:
        assert _canonical(
            read_measurements(str(whole_store), data_version="shard-test", family=family),
            drop_run_id=True,
        ) == _canonical(
            read_measurements(str(assembled), data_version="shard-test", family=family),
            drop_run_id=True,
        )

    assert _canonical(read_event_overlap(str(events_dir))) == _canonical(
        _union([read_event_overlap(str(view)) for view in views])
    )
    assert _canonical(read_candidate_relationships(str(events_dir))) == _canonical(
        _union([read_candidate_relationships(str(view)) for view in views])
    )
    assert _canonical(read_feature_contention(str(events_dir))) == _canonical(
        _union([read_feature_contention(str(view)) for view in views])
    )
