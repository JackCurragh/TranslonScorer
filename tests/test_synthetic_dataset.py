"""Real-data code paths exercised in CI on the bundled synthetic dataset.

Every test here asserts recovery of a quantity the dataset was generated from
(tests/synthetic_riboseq.py), so a failure means the code no longer recovers a
known truth, not that a snapshot drifted.
"""

from __future__ import annotations

import polars as pl
import pysam
import pytest

from tests.synthetic_riboseq import CHROM
from TranslonScorer.coverage.bam import BamSetProvider
from TranslonScorer.coverage.bigwig import BigwigSetProvider
from TranslonScorer.events import extract_events
from TranslonScorer.io import feature_sources as fs
from TranslonScorer.model import OffsetParams
from TranslonScorer.policy import apply_aspect_calls
from TranslonScorer.scoring.run import DEFAULT_PARAMS
from TranslonScorer.workflows import _score_events_over_provider, pipeline_workflow


@pytest.fixture(scope="module")
def events(synthetic_dataset):
    blocks, translons = fs.from_gtf(str(synthetic_dataset.gtf), feature_type="CDS")
    ev, _, _ = extract_events(blocks, translons)
    return ev


def _track(ds, name):
    return BigwigSetProvider([{k: str(v) for k, v in ds.bigwigs[name].items()}], stranded=True)


def test_dataset_structure(synthetic_dataset):
    ds = synthetic_dataset
    blocks, translons = fs.from_gtf(str(ds.gtf), feature_type="CDS")
    assert translons.height == len(ds.transcripts) == 16
    assert blocks.height == 48  # three CDS blocks per transcript
    assert {t.strand for t in ds.transcripts} == {1, -1}
    for bam in ds.bams:
        assert bam.with_suffix(".bam.bai").exists()
        assert int(pysam.idxstats(str(bam)).split("\t")[2]) > 5_000


def test_metagene_offsets_recover_the_simulated_offsets(synthetic_dataset):
    ds = synthetic_dataset
    starts = [(CHROM, t.start_codon, t.strand) for t in ds.transcripts]
    provider = BamSetProvider(
        [ds.bams[0]], offsets=OffsetParams(method="metagene"), start_codons=starts
    )
    table = provider._calibrate_offsets()[ds.bams[0]]
    assert {L: table[L] for L in ds.true_offsets} == ds.true_offsets


def test_junction_counts_match_the_simulated_reads(synthetic_dataset):
    """Antisense spliced reads and multimappers are in the BAMs; only sense,
    uniquely mapped spanning reads may count."""
    ds = synthetic_dataset
    junctions, keys = [], []
    for tx in ds.transcripts:
        for donor, acceptor in tx.introns:
            junctions.append((CHROM, donor, acceptor, tx.strand, len(junctions) + 1))
            keys.append((donor, acceptor, tx.strand))
    support = BamSetProvider(ds.bams, offsets=OffsetParams(method="global")).junction_support(
        junctions
    )
    got: dict = {}
    for r in support.iter_rows(named=True):
        got.setdefault(keys[r["junction_id"] - 1], {})[r["kind"]] = r["count"]
    assert set(got) == set(ds.junction_truth)
    for key, truth in ds.junction_truth.items():
        assert got[key].get("span_conf", 0) == truth["span_conf"], key
        assert got[key].get("span_short", 0) == truth["span_short"], key
        assert got[key].get("unspliced", 0) == 0, key


def test_ucsc_named_track_scores_ensembl_named_events(synthetic_dataset, events):
    out = _score_events_over_provider(
        events,
        _track(synthetic_dataset, "correct"),
        site="P",
        group="aggregate",
        tier="aggregate",
        params=DEFAULT_PARAMS,
    )
    assert out.height == events.height  # every event has a row
    elong = apply_aspect_calls(out).filter(pl.col("aspect") == "elongation")
    assert elong["metric"].median() > 0.7
    assert (elong["call"] == "SUPPORTED").all()
    junction = out.filter(pl.col("aspect") == "junction")
    assert (junction["unavailable_reason"] == "provider_cannot_measure").all()


def test_misregistered_track_moves_signal_out_of_frame(synthetic_dataset, events):
    """The failure the registration pre-flight exists to catch: a 1-nt shift
    leaves periodicity intact but puts it in the wrong frame."""
    out = _score_events_over_provider(
        events,
        _track(synthetic_dataset, "shifted"),
        site="P",
        group="aggregate",
        tier="aggregate",
        params=DEFAULT_PARAMS,
    )
    elong = apply_aspect_calls(out).filter(pl.col("aspect") == "elongation")
    assert elong["metric"].median() < 0.2
    assert not (elong["call"] == "SUPPORTED").any()


def test_bam_pipeline_end_to_end(synthetic_dataset, tmp_path):
    ds = synthetic_dataset
    paths = pipeline_workflow(
        str(tmp_path / "run"),
        bams=[str(b) for b in ds.bams],
        gtf_path=str(ds.gtf),
        offsets=OffsetParams(method="metagene"),
        data_version="synthetic",
    )
    report = pl.read_parquet(paths["report"])
    assert report.height == len(ds.transcripts)
    assert (report["elongation_call"] == "SUPPORTED").all()
    assert (report["junction_call"] == "SUPPORTED").all()
