"""Regression tests for batch-size and chromosome-sharding measurement invariance.

Covers:
1. Cross-batch overlap resolution: overlapping elongation events in different
   frames split across ``batch_rows`` boundaries must produce identical scores,
   evidence JSON, and measurement-family rows to unbatched and in-memory runs.
2. Chromosome sharding: ``shard-events`` -> per-partition ``score-bigwigs`` ->
   ``assemble-score-store`` must produce identical scores and measurements to
   unsharded scoring, while preserving ``chromosome_not_found``,
   ``provider_cannot_measure``, splice context, and candidate relationships.
"""

from __future__ import annotations

import json
from pathlib import Path

import polars as pl
import pytest

from TranslonScorer.io.store import read_measurements, read_scores, validate_store
from TranslonScorer.shards import (
    assemble_score_stores,
    event_partition_inventory,
    write_event_shard_view,
)
from TranslonScorer.workflows import extract_events_workflow, score_bigwigs_workflow

pyBigWig = pytest.importorskip("pyBigWig")

_FAMILIES = (
    "boundary_window",
    "cif_block_fragment",
    "dropoff_window",
    "frame_composition",
    "frame_windows",
    "junction_reads",
    "site_peak",
)


def _write_bw(
    path: Path, header: list[tuple[str, int]], entries: list[tuple[str, int, int, float]]
) -> str:
    bw = pyBigWig.open(str(path), "w")
    try:
        bw.addHeader(header)
        if entries:
            entries = sorted(entries, key=lambda e: (e[0], e[1], e[2]))
            chroms = [e[0] for e in entries]
            starts = [e[1] for e in entries]
            ends = [e[2] for e in entries]
            vals = [float(e[3]) for e in entries]
            bw.addEntries(chroms, starts, ends=ends, values=vals)
    finally:
        bw.close()
    return str(path)


def _canonical_scores(store_dir: Path, data_version: str) -> pl.DataFrame:
    df = read_scores(str(store_dir), data_version=data_version)
    drop = [c for c in ("run_id", "data_version") if c in df.columns]
    return df.drop(drop).sort(["event_id", "aspect", "group", "tier"])


def _canonical_measurements(store_dir: Path, data_version: str) -> dict[str, pl.DataFrame]:
    out: dict[str, pl.DataFrame] = {}
    for family in _FAMILIES:
        df = read_measurements(str(store_dir), data_version=data_version, family=family)
        if df.is_empty():
            continue
        drop = [c for c in ("run_id", "data_version") if c in df.columns]
        df = df.drop(drop)
        sort_cols = [
            c
            for c in (
                "event_id",
                "group",
                "tier",
                "aspect",
                "assay",
                "window_side",
                "window_nt",
                "site",
            )
            if c in df.columns
        ]
        out[family] = df.sort(sort_cols)
    return out


def _assert_stores_measurement_equal(
    store_a: Path, version_a: str, store_b: Path, version_b: str
) -> None:
    scores_a = _canonical_scores(store_a, version_a)
    scores_b = _canonical_scores(store_b, version_b)
    assert scores_a.columns == scores_b.columns
    assert scores_a.height == scores_b.height
    for col in scores_a.columns:
        if col == "evidence":
            ev_a = [json.loads(v) if v else None for v in scores_a[col].to_list()]
            ev_b = [json.loads(v) if v else None for v in scores_b[col].to_list()]
            assert ev_a == ev_b, f"evidence JSON mismatch between {version_a} and {version_b}"
        else:
            assert (
                scores_a[col].to_list() == scores_b[col].to_list()
            ), f"score column {col!r} mismatch between {version_a} and {version_b}"

    meas_a = _canonical_measurements(store_a, version_a)
    meas_b = _canonical_measurements(store_b, version_b)
    assert set(meas_a.keys()) == set(meas_b.keys())
    for family in sorted(meas_a.keys()):
        fa, fb = meas_a[family], meas_b[family]
        assert sorted(fa.columns) == sorted(fb.columns), f"{family} columns differ"
        fb = fb.select(fa.columns)
        assert fa.height == fb.height, f"{family} row count differs"
        for col in fa.columns:
            assert (
                fa[col].to_list() == fb[col].to_list()
            ), f"{family}.{col} mismatch between {version_a} and {version_b}"


def _build_fixture(tmp_path: Path) -> tuple[Path, str, str, str]:
    """Two-contig fixture with cross-frame overlaps, spliced exons, both strands, and a missing contig."""
    gtf = tmp_path / "annot.gtf"
    # chr1: two overlapping + strand CDSs in different frames (phases 0 and 1 -> frame shift),
    # one spliced + strand CDS (junction), and one - strand CDS with overlap.
    # chr2: one + strand CDS on a contig absent from the reverse track.
    # chrMissing: one + strand CDS absent from both tracks.
    gtf.write_text(
        "\n".join(
            [
                'chr1\tsrc\tCDS\t201\t320\t.\t+\t0\tgene_id "G1"; transcript_id "T1";',
                'chr1\tsrc\tCDS\t202\t321\t.\t+\t0\tgene_id "G1"; transcript_id "T2";',
                'chr1\tsrc\texon\t151\t320\t.\t+\t.\tgene_id "G1"; transcript_id "T1";',
                'chr1\tsrc\texon\t151\t321\t.\t+\t.\tgene_id "G1"; transcript_id "T2";',
                'chr1\tsrc\tCDS\t501\t560\t.\t+\t0\tgene_id "G2"; transcript_id "T3";',
                'chr1\tsrc\tCDS\t701\t760\t.\t+\t0\tgene_id "G2"; transcript_id "T3";',
                'chr1\tsrc\texon\t451\t560\t.\t+\t.\tgene_id "G2"; transcript_id "T3";',
                'chr1\tsrc\texon\t701\t820\t.\t+\t.\tgene_id "G2"; transcript_id "T3";',
                'chr1\tsrc\tCDS\t901\t1020\t.\t-\t0\tgene_id "G3"; transcript_id "T4";',
                'chr1\tsrc\tCDS\t902\t1021\t.\t-\t0\tgene_id "G3"; transcript_id "T5";',
                'chr1\tsrc\texon\t851\t1080\t.\t-\t.\tgene_id "G3"; transcript_id "T4";',
                'chr1\tsrc\texon\t851\t1080\t.\t-\t.\tgene_id "G3"; transcript_id "T5";',
                'chr2\tsrc\tCDS\t201\t290\t.\t+\t0\tgene_id "G4"; transcript_id "T6";',
                'chr2\tsrc\tCDS\t201\t290\t.\t-\t0\tgene_id "G5"; transcript_id "T7";',
                'chrMissing\tsrc\tCDS\t201\t290\t.\t+\t0\tgene_id "G6"; transcript_id "T8";',
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    events_dir = tmp_path / "events"
    extract_events_workflow(
        str(events_dir),
        gtf_path=str(gtf),
        annotation_version="inv_v1",
        context_gtf=str(gtf),
    )

    # Verify the fixture actually has overlaps on chr1.
    ov = pl.read_parquet(events_dir / "event_overlap" / "chr1.parquet")
    assert ov.height > 0

    fwd_entries = []
    # Periodic signal in T1's frame (pos % 3 == 200 % 3 == 2) plus some in T2's frame (pos % 3 == 0)
    for pos in range(200, 320, 3):
        fwd_entries.append(("chr1", pos, pos + 1, 12.0))
        fwd_entries.append(("chr1", pos + 1, pos + 2, 4.0))
    for pos in range(500, 560, 3):
        fwd_entries.append(("chr1", pos, pos + 1, 8.0))
    for pos in range(700, 760, 3):
        fwd_entries.append(("chr1", pos, pos + 1, 9.0))
    for pos in range(200, 290, 3):
        fwd_entries.append(("chr2", pos, pos + 1, 10.0))

    rev_entries = []
    for pos in range(900, 1020, 3):
        rev_entries.append(("chr1", pos + 2, pos + 3, 11.0))
        rev_entries.append(("chr1", pos + 1, pos + 2, 3.0))

    fwd_bw = _write_bw(tmp_path / "fwd.bw", [("chr1", 2000), ("chr2", 2000)], fwd_entries)
    rev_bw = _write_bw(tmp_path / "rev.bw", [("chr1", 2000)], rev_entries)
    return events_dir, fwd_bw, rev_bw, str(gtf)


def test_cross_batch_overlap_and_batch_size_invariance(tmp_path: Path) -> None:
    events_dir, fwd_bw, rev_bw, gtf = _build_fixture(tmp_path)
    bw_spec = [{"forward": fwd_bw, "reverse": rev_bw}]

    # Reference: conventional in-memory scoring (streaming=False)
    ref_store = tmp_path / "store_inmem"
    score_bigwigs_workflow(
        str(events_dir),
        bw_spec,
        str(ref_store),
        data_version="inmem",
        stranded=True,
        context_gtf=gtf,
        registration="skip",
        streaming=False,
    )
    assert validate_store(str(ref_store), data_version="inmem", events_dir=str(events_dir))["ok"]

    # Confirm overlaps actually affected elongation contended signal in the reference
    fc = read_measurements(str(ref_store), data_version="inmem", family="frame_composition")
    contended = fc.filter((pl.col("window_side") == "contended") & (pl.col("n_competitors") > 0))
    assert contended.height > 0

    # Compare unbatched streaming and multiple small batch sizes that split overlapping events
    for label, batch_rows in (
        ("stream_full", None),
        ("batch_1", 1),
        ("batch_2", 2),
        ("batch_3", 3),
    ):
        store = tmp_path / f"store_{label}"
        score_bigwigs_workflow(
            str(events_dir),
            bw_spec,
            str(store),
            data_version=label,
            stranded=True,
            context_gtf=gtf,
            registration="skip",
            streaming=True,
            batch_rows=batch_rows,
        )
        validation = validate_store(str(store), data_version=label, events_dir=str(events_dir))
        assert validation["ok"], f"{label} failed validation: {validation['errors']}"
        _assert_stores_measurement_equal(ref_store, "inmem", store, label)


def test_chromosome_sharding_invariance_with_missing_contigs_and_junctions(tmp_path: Path) -> None:
    events_dir, fwd_bw, rev_bw, gtf = _build_fixture(tmp_path)
    bw_spec = [{"forward": fwd_bw, "reverse": rev_bw}]

    unsharded = tmp_path / "store_unsharded"
    score_bigwigs_workflow(
        str(events_dir),
        bw_spec,
        str(unsharded),
        data_version="v_unsharded",
        stranded=True,
        context_gtf=gtf,
        registration="skip",
        streaming=True,
    )
    assert validate_store(str(unsharded), data_version="v_unsharded", events_dir=str(events_dir))[
        "ok"
    ]

    shard_stores: list[Path] = []
    for item in event_partition_inventory(events_dir):
        part = item["partition"]
        shard_view = tmp_path / "shard_views" / part
        write_event_shard_view(events_dir, part, shard_view)
        shard_store = tmp_path / "shard_stores" / part
        score_bigwigs_workflow(
            str(shard_view),
            bw_spec,
            str(shard_store),
            data_version="v_sharded",
            stranded=True,
            context_gtf=gtf,
            registration="skip",
            streaming=True,
            batch_rows=2,
        )
        shard_stores.append(shard_store)

    assembled = tmp_path / "store_assembled"
    result = assemble_score_stores(
        shard_stores,
        assembled,
        data_version="v_sharded",
        events_dir=events_dir,
    )
    assert result["validation"]["ok"]
    _assert_stores_measurement_equal(unsharded, "v_unsharded", assembled, "v_sharded")

    # Verify missingness & unavailable semantics are explicitly preserved
    scores = read_scores(str(assembled), data_version="v_sharded")
    reasons = set(scores["unavailable_reason"].drop_nulls().to_list())
    assert "chromosome_not_found" in reasons
    assert "provider_cannot_measure" in reasons
    assert scores.filter(pl.col("unavailable_reason").is_not_null())["metric"].null_count() == (
        scores.filter(pl.col("unavailable_reason").is_not_null()).height
    )
