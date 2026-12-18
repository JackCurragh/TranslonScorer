"""End-to-end recovery of codon breadth and the stop-codon register on the
bundled synthetic dataset (tests/synthetic_riboseq.py), through the same
provider → registration → scoring → store → report path real inputs take.

The GAPDH golden fixture cannot see either fix: its three events are densely
covered in every frame. These tests use inputs where the old definitions give
a different answer from the truth the data was generated from.
"""

from __future__ import annotations

import json

import polars as pl
import pytest

from tests.synthetic_riboseq import _write_track
from TranslonScorer.io.store import read_measurements, read_scores
from TranslonScorer.model import OffsetParams
from TranslonScorer.scoring import derived
from TranslonScorer.workflows import (
    extract_events_workflow,
    report_workflow,
    score_bams_workflow,
    score_bigwigs_workflow,
    score_matrix_workflow,
)


@pytest.fixture(scope="module")
def events_dir(synthetic_dataset, tmp_path_factory):
    out = tmp_path_factory.mktemp("recovery_events")
    extract_events_workflow(str(out), gtf_path=str(synthetic_dataset.gtf))
    return out


@pytest.fixture(scope="module")
def thin_precise_store(synthetic_dataset, events_dir, tmp_path_factory):
    """Precise P-sites on every other codon: each CDS codon ``k`` (even) keeps
    its true codon-position-1 count and nothing else survives, so covered
    positions / span is about 1/6 while half the codons carry in-frame signal."""
    ds = synthetic_dataset
    root = tmp_path_factory.mktemp("thin_precise")
    kept = {1: {}, -1: {}}
    for tx in ds.transcripts:
        for k in range(0, tx.n_codons, 2):
            pos = tx.to_genome(tx.cds_tstart + 3 * k)
            n = ds.psite_truth[tx.strand].get(pos, 0)
            if n:
                kept[tx.strand][pos] = n
    fwd, rev = root / "thin.fwd.bw", root / "thin.rev.bw"
    _write_track(fwd, kept[1])
    _write_track(rev, kept[-1])
    store = root / "store"
    score_bigwigs_workflow(
        str(events_dir),
        [{"forward": str(fwd), "reverse": str(rev)}],
        str(store),
        data_version="thin",
        stranded=True,
        calibration_gtf=str(ds.gtf),
    )
    return store


def test_codon_breadth_passes_blocks_that_nucleotide_breadth_rejected(
    thin_precise_store, events_dir, tmp_path
):
    whole = derived.codon_breadth(
        read_measurements(str(thin_precise_store), data_version="thin", family="frame_composition")
    )
    nt_breadth = whole["n_positions_covered"] / whole["window_nt"]
    assert (nt_breadth < 0.2).all()  # every block failed the old 0.2 gate
    breadth = whole["codon_breadth_candidate_frame"]
    assert breadth.min() >= 0.3 and breadth.median() == pytest.approx(0.5, abs=0.05)
    report = report_workflow(str(thin_precise_store), str(events_dir), str(tmp_path / "r.parquet"))
    assert (report["elongation_call"] == "SUPPORTED").all()


def _candidate_fraction(store, data_version, aspect, side, window_nt=None):
    rows = read_measurements(str(store), data_version=data_version, family="boundary_window")
    rows = rows.filter((pl.col("aspect") == aspect) & (pl.col("window_side") == side))
    if window_nt is not None:
        rows = rows.filter(pl.col("window_nt") == window_nt)
    return rows.select(
        pl.col("frame_0").sum() / (pl.col("frame_0") + pl.col("frame_1") + pl.col("frame_2")).sum()
    ).item()


def test_stop_windows_read_codon_position_1_on_a_precise_track(thin_precise_store):
    # Before the fix the stop windows started on codon position 3: 0.0 here.
    assert _candidate_fraction(thin_precise_store, "thin", "term", "upstream") == 1.0
    assert _candidate_fraction(thin_precise_store, "thin", "init", "downstream") == 1.0


def test_bigwig_row_batching_preserves_score_keys(synthetic_dataset, events_dir, tmp_path):
    """Splitting a chromosome into tiny batches must not change score rows."""
    ds = synthetic_dataset
    track = [{k: str(v) for k, v in ds.bigwigs["correct"].items()}]
    whole = tmp_path / "whole"
    batched = tmp_path / "batched"
    score_bigwigs_workflow(str(events_dir), track, str(whole), data_version="v", stranded=True)
    score_bigwigs_workflow(
        str(events_dir),
        track,
        str(batched),
        data_version="v",
        stranded=True,
        batch_rows=2,
    )
    key = ["event_id", "aspect", "group", "tier"]
    a = read_scores(str(whole)).sort(key)
    b = read_scores(str(batched)).sort(key)
    assert a.drop("run_id").to_dicts() == b.drop("run_id").to_dicts()


def test_streaming_shards_are_independently_readable_and_provenance_complete(
    synthetic_dataset, events_dir, tmp_path
):
    ds = synthetic_dataset
    store = tmp_path / "shard-contract"
    score_bigwigs_workflow(
        str(events_dir),
        [{k: str(v) for k, v in ds.bigwigs["correct"].items()}],
        str(store),
        data_version="v",
        sample_names=["sample_1"],
        stranded=True,
        registration="skip",
        batch_rows=2,
    )

    score_shards = sorted((store / "data_version=v" / "tier=aggregate").glob("*.parquet"))
    measurement_shards = sorted(
        (store / "data_version=v" / "measurements").glob("family=*/*.parquet")
    )
    assert score_shards and measurement_shards
    run_ids = set()
    for shard in score_shards + measurement_shards:
        frame = pl.read_parquet(shard)
        assert "run_id" in frame.columns
        run_ids.update(frame.get_column("run_id").drop_nulls().unique().to_list())
    assert len(run_ids) == 1
    assert not list((store / "data_version=v").rglob(".tmp-*"))


def test_initiation_bigwig_batching_preserves_scores_and_site_peak(
    synthetic_dataset, events_dir, tmp_path
):
    ds = synthetic_dataset
    track = [{k: str(v) for k, v in ds.bigwigs["correct"].items()}]
    whole = tmp_path / "whole-init"
    batched = tmp_path / "batched-init"
    kwargs = {"initiation_bigwigs": {"initiation_ltm": track}}
    score_bigwigs_workflow(
        str(events_dir), track, str(whole), data_version="v", stranded=True, **kwargs
    )
    score_bigwigs_workflow(
        str(events_dir),
        track,
        str(batched),
        data_version="v",
        stranded=True,
        batch_rows=2,
        **kwargs,
    )
    key = ["event_id", "aspect", "group", "tier"]
    whole_scores = read_scores(str(whole)).sort(key).drop("run_id")
    batched_scores = read_scores(str(batched)).sort(key).drop("run_id")
    assert batched_scores.to_dicts() == whole_scores.to_dicts()
    measurement_key = [
        "event_id",
        "group",
        "tier",
        "feature_family",
        "assay",
        "window_side",
        "window_nt",
    ]
    whole_peak = (
        read_measurements(str(whole), data_version="v", family="site_peak")
        .filter(pl.col("assay") == "initiation_ltm")
        .sort(measurement_key)
        .drop("run_id")
    )
    batched_peak = (
        read_measurements(str(batched), data_version="v", family="site_peak")
        .filter(pl.col("assay") == "initiation_ltm")
        .sort(measurement_key)
        .drop("run_id")
    )
    assert batched_peak.to_dicts() == whole_peak.to_dicts()


def test_bigwig_resume_skips_committed_batches_without_duplicates(
    synthetic_dataset, events_dir, tmp_path
):
    ds = synthetic_dataset
    store = tmp_path / "resumable"
    track = [{k: str(v) for k, v in ds.bigwigs["correct"].items()}]
    score_bigwigs_workflow(
        str(events_dir),
        track,
        str(store),
        data_version="v",
        stranded=True,
        batch_rows=2,
        resume=True,
    )
    first = read_scores(str(store)).sort(["event_id", "aspect", "group", "tier"])
    run_id = first["run_id"].unique().to_list()[0]
    checkpoint = store / "data_version=v" / "provenance" / f"checkpoint-{run_id}.json"
    assert checkpoint.exists()
    assert json.loads(checkpoint.read_text())["status"] == "complete"

    score_bigwigs_workflow(
        str(events_dir),
        track,
        str(store),
        data_version="v",
        stranded=True,
        batch_rows=2,
        resume=True,
    )
    second = read_scores(str(store)).sort(["event_id", "aspect", "group", "tier"])
    assert second.drop("run_id").to_dicts() == first.drop("run_id").to_dicts()


def test_bigwig_resume_rebuilds_checkpointed_shard_when_score_artifact_is_missing(
    synthetic_dataset, events_dir, tmp_path
):
    ds = synthetic_dataset
    store = tmp_path / "missing-committed-shard"
    track = [{k: str(v) for k, v in ds.bigwigs["correct"].items()}]
    score_bigwigs_workflow(
        str(events_dir),
        track,
        str(store),
        data_version="v",
        stranded=True,
        batch_rows=2,
        resume=True,
    )
    expected = read_scores(str(store), data_version="v").sort(
        ["event_id", "aspect", "group", "tier"]
    )
    shard = sorted((store / "data_version=v").glob("tier=*/*.parquet"))[0]
    shard.unlink()

    score_bigwigs_workflow(
        str(events_dir),
        track,
        str(store),
        data_version="v",
        stranded=True,
        batch_rows=2,
        resume=True,
    )
    recovered = read_scores(str(store), data_version="v").sort(
        ["event_id", "aspect", "group", "tier"]
    )
    assert recovered.drop("run_id").to_dicts() == expected.drop("run_id").to_dicts()


def test_bigwig_resume_rebuilds_checkpointed_shard_when_measurement_artifact_is_missing(
    synthetic_dataset, events_dir, tmp_path
):
    ds = synthetic_dataset
    store = tmp_path / "missing-measurement-shard"
    track = [{k: str(v) for k, v in ds.bigwigs["correct"].items()}]
    score_bigwigs_workflow(
        str(events_dir),
        track,
        str(store),
        data_version="v",
        stranded=True,
        batch_rows=2,
        resume=True,
    )
    expected = read_scores(str(store), data_version="v").sort(
        ["event_id", "aspect", "group", "tier"]
    )
    measurement = sorted((store / "data_version=v" / "measurements").glob("family=*/*.parquet"))[0]
    measurement.unlink()

    score_bigwigs_workflow(
        str(events_dir),
        track,
        str(store),
        data_version="v",
        stranded=True,
        batch_rows=2,
        resume=True,
    )
    recovered = read_scores(str(store), data_version="v").sort(
        ["event_id", "aspect", "group", "tier"]
    )
    assert recovered.drop("run_id").to_dicts() == expected.drop("run_id").to_dicts()


def test_bigwig_resume_recovers_after_checkpointed_interruption(
    synthetic_dataset, events_dir, tmp_path, monkeypatch
):
    ds = synthetic_dataset
    store = tmp_path / "interrupted"
    track = [{k: str(v) for k, v in ds.bigwigs["correct"].items()}]
    from TranslonScorer import workflows

    original = workflows.persist_provenance
    interrupted = {"value": False}

    def checkpoint_then_interrupt(*args, **kwargs):
        result = original(*args, **kwargs)
        payload = kwargs.get("payload", {})
        if (
            kwargs.get("name", "").startswith("checkpoint-")
            and payload.get("status") == "running"
            and not interrupted["value"]
        ):
            interrupted["value"] = True
            raise RuntimeError("simulated interruption")
        return result

    monkeypatch.setattr(workflows, "persist_provenance", checkpoint_then_interrupt)
    with pytest.raises(RuntimeError, match="simulated interruption"):
        score_bigwigs_workflow(
            str(events_dir),
            track,
            str(store),
            data_version="v",
            stranded=True,
            batch_rows=2,
            resume=True,
        )
    monkeypatch.undo()

    score_bigwigs_workflow(
        str(events_dir),
        track,
        str(store),
        data_version="v",
        stranded=True,
        batch_rows=2,
        resume=True,
    )
    scores = read_scores(str(store))
    assert scores.height == scores.select(["event_id", "group", "tier", "aspect"]).unique().height


def test_bigwig_streaming_rejects_existing_store_without_resume(
    synthetic_dataset, events_dir, tmp_path
):
    ds = synthetic_dataset
    store = tmp_path / "existing"
    track = [{k: str(v) for k, v in ds.bigwigs["correct"].items()}]
    score_bigwigs_workflow(
        str(events_dir), track, str(store), data_version="v", stranded=True, batch_rows=2
    )
    from TranslonScorer.io.store import ScoreStoreConflict

    with pytest.raises(ScoreStoreConflict, match="already contains score shards"):
        score_bigwigs_workflow(
            str(events_dir), track, str(store), data_version="v", stranded=True, batch_rows=2
        )


def test_bigwig_resume_rebuilds_a_partially_published_shard(
    synthetic_dataset, events_dir, tmp_path, monkeypatch
):
    ds = synthetic_dataset
    store = tmp_path / "partial"
    track = [{k: str(v) for k, v in ds.bigwigs["correct"].items()}]
    from TranslonScorer import workflows

    original = workflows.persist_scores
    interrupted = {"value": False}

    def publish_then_interrupt(*args, **kwargs):
        result = original(*args, **kwargs)
        if not interrupted["value"]:
            interrupted["value"] = True
            raise RuntimeError("simulated post-score interruption")
        return result

    monkeypatch.setattr(workflows, "persist_scores", publish_then_interrupt)
    with pytest.raises(RuntimeError, match="post-score interruption"):
        score_bigwigs_workflow(
            str(events_dir),
            track,
            str(store),
            data_version="v",
            stranded=True,
            batch_rows=2,
            resume=True,
        )
    monkeypatch.undo()

    score_bigwigs_workflow(
        str(events_dir),
        track,
        str(store),
        data_version="v",
        stranded=True,
        batch_rows=2,
        resume=True,
    )
    scores = read_scores(str(store), data_version="v")
    assert scores.height == scores.select(["event_id", "group", "tier", "aspect"]).unique().height


def test_bam_path_recovers_the_simulated_frame_precision_at_both_boundaries(
    synthetic_dataset, events_dir, tmp_path
):
    """80% of simulated P-sites sit on codon position 1 (FRAME_PRECISION)."""
    ds = synthetic_dataset
    store = tmp_path / "store"
    score_bams_workflow(
        str(events_dir),
        [str(b) for b in ds.bams],
        str(store),
        data_version="bam",
        offsets=OffsetParams(method="metagene"),
        calibration_gtf=str(ds.gtf),
    )
    for aspect, side in (("term", "upstream"), ("init", "downstream")):
        frac = _candidate_fraction(store, "bam", aspect, side, window_nt=60)
        assert frac == pytest.approx(0.8, abs=0.05), (aspect, frac)


def test_bam_row_batching_preserves_score_rows(synthetic_dataset, events_dir, tmp_path):
    ds = synthetic_dataset
    whole = tmp_path / "bam-whole"
    batched = tmp_path / "bam-batched"
    kwargs = {
        "offsets": OffsetParams(method="metagene"),
        "calibration_gtf": str(ds.gtf),
    }
    score_bams_workflow(
        str(events_dir), [str(b) for b in ds.bams], str(whole), data_version="v", **kwargs
    )
    score_bams_workflow(
        str(events_dir),
        [str(b) for b in ds.bams],
        str(batched),
        data_version="v",
        batch_rows=2,
        **kwargs,
    )
    key = ["event_id", "aspect", "group", "tier"]
    a = read_scores(str(whole)).sort(key)
    b = read_scores(str(batched)).sort(key)
    assert a.drop("run_id").fill_nan(None).to_dicts() == b.drop("run_id").fill_nan(None).to_dicts()


def test_matrix_workflow_row_batching_preserves_score_rows(events_dir, tmp_path, monkeypatch):
    class EmptyMatrixProvider:
        signal_unit = "raw_count"
        capabilities = frozenset({"coverage", "strand"})

        def __init__(self, *args, **kwargs):
            pass

        def describe(self):
            return {"provider": "test_matrix"}

        def chromosomes(self):
            return {"1", "chr1"}

        def coverage(self, regions, *, site="P", by_sample=False):
            schema = {"strand": pl.Int64, "pos": pl.Int64, "count": pl.Float64}
            if by_sample:
                schema["sample_id"] = pl.Utf8
            return pl.DataFrame(schema=schema)

    import TranslonScorer.matrix.provider as matrix_provider

    monkeypatch.setattr(matrix_provider, "MatrixProvider", EmptyMatrixProvider)
    whole = tmp_path / "matrix-whole"
    batched = tmp_path / "matrix-batched"
    score_matrix_workflow(
        str(events_dir), [], str(whole), data_version="v", psite_index_dir="unused"
    )
    score_matrix_workflow(
        str(events_dir),
        [],
        str(batched),
        data_version="v",
        psite_index_dir="unused",
        batch_rows=2,
    )
    key = ["event_id", "aspect", "group", "tier"]
    a = read_scores(str(whole)).sort(key).drop("run_id").fill_nan(None)
    b = read_scores(str(batched)).sort(key).drop("run_id").fill_nan(None)
    assert a.to_dicts() == b.to_dicts()


def test_matrix_workflow_uses_real_psite_index_and_preserves_batching(
    synthetic_dataset, events_dir, tmp_path
):
    """Exercise MatrixProvider's on-disk P-site query path, not a provider double."""
    ds = synthetic_dataset
    index = tmp_path / "psite-index"
    (index / "chrom=1").mkdir(parents=True)

    rows = []
    for strand, positions in ds.psite_truth.items():
        rows.extend(
            {
                "sample_id": 0,
                "p_site": position,
                "strand": strand > 0,
                "length": 28,
                "count": float(count),
            }
            for position, count in positions.items()
        )
    pl.DataFrame(rows).with_columns(
        pl.col("sample_id").cast(pl.UInt16),
        pl.col("p_site").cast(pl.Int32),
        pl.col("strand").cast(pl.Boolean),
        pl.col("length").cast(pl.UInt8),
        pl.col("count").cast(pl.Float32),
    ).write_parquet(index / "chrom=1" / "data.parquet")
    pl.DataFrame(
        {"sample_id": pl.Series([0], dtype=pl.UInt16), "sample_name": ["sample_1"]}
    ).write_parquet(index / "samples.parquet")

    whole = tmp_path / "matrix-whole-real"
    batched = tmp_path / "matrix-batched-real"
    progress = []
    score_matrix_workflow(
        str(events_dir),
        [],
        str(whole),
        data_version="v",
        psite_index_dir=str(index),
        registration="skip",
    )
    score_matrix_workflow(
        str(events_dir),
        [],
        str(batched),
        data_version="v",
        psite_index_dir=str(index),
        registration="skip",
        batch_rows=2,
        progress_callback=lambda completed, total: progress.append((completed, total)),
    )
    assert progress and progress[-1][0] == progress[-1][1]

    key = ["event_id", "aspect", "group", "tier"]
    a = read_scores(str(whole)).sort(key).drop("run_id").fill_nan(None)
    b = read_scores(str(batched)).sort(key).drop("run_id").fill_nan(None)
    assert a.to_dicts() == b.to_dicts()
