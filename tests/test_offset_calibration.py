"""P-site offset calibration without silent flat fallbacks
(docs/evidence_architecture.md §4.8, §36), on the synthetic dataset's truth."""

from __future__ import annotations

import json

import numpy as np
import polars as pl
import pytest

from tests.synthetic_riboseq import CHROM
from TranslonScorer.coverage.bam import BamSetProvider
from TranslonScorer.coverage.registration import reference_blocks_from_gtf
from TranslonScorer.model import OffsetParams, Region
from TranslonScorer.offsets import frame_consistent_offsets, length_frame_qc


@pytest.fixture(scope="module")
def cds_blocks(synthetic_dataset):
    return reference_blocks_from_gtf(str(synthetic_dataset.gtf))


def _starts(ds):
    return [(CHROM, t.start_codon, t.strand) for t in ds.transcripts]


def _report(provider, bam):
    return provider.offset_report()["per_bam"][str(bam)]


def test_annotated_starts_recover_offsets_and_qc_drops_the_frameless_length(
    synthetic_dataset, cds_blocks
):
    ds = synthetic_dataset
    provider = BamSetProvider(
        [ds.bams[0]],
        offsets=OffsetParams(method="metagene"),
        start_codons=_starts(ds),
        calibration_blocks=cds_blocks,
    )
    assert provider._calibrate_offsets()[ds.bams[0]] == ds.true_offsets
    rep = _report(provider, ds.bams[0])
    assert rep["source"] == "metagene_start_codons"
    assert rep["absolute_register"] == "calibrated"
    qc = {row["read_length"]: row for row in rep["length_qc"]}
    assert not qc[ds.noisy_length]["kept"]
    assert qc[ds.noisy_length]["reason"] == "no_frame_signal"
    for length in ds.true_offsets:
        assert qc[length]["kept"] and qc[length]["frame_fraction"] > 0.7


def test_without_starts_frame_consistency_recovers_the_frame(synthetic_dataset, cds_blocks):
    ds = synthetic_dataset
    provider = BamSetProvider(
        [ds.bams[0]], offsets=OffsetParams(method="metagene"), calibration_blocks=cds_blocks
    )
    table = provider._calibrate_offsets()[ds.bams[0]]
    assert {L: table[L] % 3 for L in ds.true_offsets} == {
        L: o % 3 for L, o in ds.true_offsets.items()
    }
    assert ds.noisy_length not in table
    rep = _report(provider, ds.bams[0])
    assert rep["source"] == "frame_consistency"
    assert rep["absolute_register"] == "ambiguous_mod3"


def test_a_flat_offset_is_caught_per_read_length(synthetic_dataset, cds_blocks):
    """12 is right for 28/29 nt and one nucleotide off for 30/31 nt."""
    ds = synthetic_dataset
    provider = BamSetProvider(
        [ds.bams[0]],
        offsets=OffsetParams(method="global", global_offset=12),
        calibration_blocks=cds_blocks,
    )
    table = provider._calibrate_offsets()[ds.bams[0]]
    assert {L: table.get(L) for L in (28, 29, 30, 31)} == {28: 12, 29: 12, 30: None, 31: None}
    qc = {r["read_length"]: r for r in _report(provider, ds.bams[0])["length_qc"]}
    assert qc[30]["reason"] == qc[31]["reason"] == "no_frame_signal"
    # lengths with no reads cannot be judged: kept, and marked as unverified
    assert qc[25]["kept"] and qc[25]["reason"] == "not_judged_too_few_reads"
    assert _report(provider, ds.bams[0])["absolute_register"] == "assumed"


def test_reads_of_dropped_lengths_contribute_no_coverage(synthetic_dataset, cds_blocks):
    ds = synthetic_dataset
    kwargs = dict(offsets=OffsetParams(method="metagene"), start_codons=_starts(ds))
    whole = [Region(CHROM, 0, 60_000)]
    with_qc = BamSetProvider([ds.bams[0]], calibration_blocks=cds_blocks, **kwargs).coverage(whole)
    no_qc = BamSetProvider([ds.bams[0]], **kwargs).coverage(whole)
    assert with_qc["count"].sum() < no_qc["count"].sum()  # the 33-nt class is gone


def test_metagene_without_any_reference_is_an_error(synthetic_dataset):
    provider = BamSetProvider([synthetic_dataset.bams[0]], offsets=OffsetParams(method="metagene"))
    with pytest.raises(ValueError, match="calibration-gtf"):
        provider._calibrate_offsets()


def test_transcriptome_bams_need_explicit_offsets():
    exon_df = pl.DataFrame(
        schema={
            "tran_id": pl.Utf8,
            "chr": pl.Utf8,
            "strand": pl.Utf8,
            "start": pl.List(pl.Int64),
            "stop": pl.List(pl.Int64),
            "tran_start": pl.List(pl.Int64),
        }
    )
    provider = BamSetProvider(
        ["x.bam"], offsets=OffsetParams(method="metagene"), transcriptome=True, exon_df=exon_df
    )
    with pytest.raises(ValueError, match="transcriptome"):
        provider._calibrate_offsets()


def test_score_bams_records_offsets_as_provenance(synthetic_dataset, tmp_path):
    from TranslonScorer.workflows import extract_events_workflow, score_bams_workflow

    ds = synthetic_dataset
    events = tmp_path / "events"
    extract_events_workflow(str(events), gtf_path=str(ds.gtf))
    score_bams_workflow(
        str(events),
        [str(b) for b in ds.bams],
        str(tmp_path / "scores"),
        data_version="v",
        calibration_gtf=str(ds.gtf),
    )
    prov_dir = tmp_path / "scores" / "data_version=v" / "provenance"
    offsets = json.loads((prov_dir / "offsets.json").read_text())
    for bam in ds.bams:
        rep = offsets["per_bam"][str(bam)]
        assert rep["source"] == "metagene_start_codons"
        assert {int(k): v for k, v in rep["offsets"].items()} == ds.true_offsets
    assert json.loads((prov_dir / "registration.json").read_text())["status"] == "pass"


# ---------------------------------------------------------------------------
# Pure functions
# ---------------------------------------------------------------------------


def test_frame_consistency_takes_the_canonical_register_among_equivalents():
    p = OffsetParams(min_length_reads=10)
    hist = {
        (30, 10): (90.0, 100.0),
        (30, 13): (95.0, 100.0),
        (30, 16): (95.0, 100.0),
        (30, 12): (10.0, 100.0),
    }
    assert frame_consistent_offsets(hist, p) == {30: 13}


def test_frame_consistency_needs_reads():
    p = OffsetParams(min_length_reads=500)
    assert frame_consistent_offsets({(30, 13): (95.0, 100.0)}, p) == {}


def test_length_qc_reasons():
    p = OffsetParams(min_length_reads=50, min_length_frame_fraction=0.5)
    hist = {(29, 12): (80.0, 100.0), (33, 12): (35.0, 100.0), (27, 12): (5.0, 10.0)}
    rows = {r["read_length"]: r for r in length_frame_qc(hist, {29: 12, 33: 12, 27: 12, 30: 13}, p)}
    assert rows[29]["kept"] and rows[29]["reason"] is None
    assert rows[33]["reason"] == "no_frame_signal"
    assert rows[27]["kept"] and rows[27]["reason"] == "not_judged_too_few_reads"
    assert rows[30]["kept"] and rows[30]["reason"] == "not_judged_too_few_reads"  # no reads


def test_matrix_index_drops_reads_without_a_calibrated_offset():
    from TranslonScorer.matrix.psite_index import _calibrated_offsets

    offsets, keep = _calibrated_offsets(
        np.array([0, 0, 1]), np.array([29, 33, 29]), {(0, 29): 12, (1, 29): 13}
    )
    assert keep.tolist() == [True, False, True]
    assert offsets.tolist() == [12, 13]


# ---------------------------------------------------------------------------
# The codon register: tested per length, borrowed from neighbours when thin
# ---------------------------------------------------------------------------


def _start_hist(counts):
    return pl.DataFrame(
        [{"read_length": L, "rel_pos": o, "count": c} for (L, o), c in counts.items()],
        schema={"read_length": pl.Int64, "rel_pos": pl.Int64, "count": pl.Float64},
    )


def test_a_close_start_codon_peak_takes_the_register_of_its_neighbours():
    """The GAPDH cohort BAM: 29-nt reads put 33 P-sites on the second codon and
    28 on the start codon, while 28 and 30 nt peak clearly on the start codon."""
    from TranslonScorer.offsets import start_codon_offsets

    hist = _start_hist(
        {
            (28, 9): 6, (28, 12): 49, (28, 15): 3,
            (29, 9): 33, (29, 12): 28, (29, 15): 3,
            (30, 9): 5, (30, 12): 15, (30, 15): 3,
        }
    )  # fmt: skip
    table, detail = start_codon_offsets(hist, OffsetParams())
    assert table == {28: 12, 29: 12, 30: 12}
    by_len = {r["read_length"]: r for r in detail}
    assert by_len[28]["register"] == by_len[30]["register"] == "start_codon_peak"
    assert by_len[29]["register"] == "neighbouring_lengths"
    assert by_len[29]["start_codon_reads"] == {"9": 33.0, "12": 28.0, "15": 3.0, "18": 0.0}


def test_the_frame_comes_from_the_reference_blocks_when_given():
    """A stray start-codon maximum in the wrong frame cannot set the frame."""
    from TranslonScorer.offsets import start_codon_offsets

    hist = _start_hist({(31, 9): 5, (31, 13): 30, (30, 13): 40})
    frame = {(31, 13): (90.0, 100.0), (31, 9): (10.0, 100.0), (30, 13): (90.0, 100.0)}
    table, _ = start_codon_offsets(hist, OffsetParams(), frame_hist=frame)
    assert table[31] == 13


def test_with_no_clear_peak_anywhere_the_register_is_reported_unresolved():
    from TranslonScorer.offsets import start_codon_offsets

    table, detail = start_codon_offsets(_start_hist({(29, 9): 4, (29, 12): 3}), OffsetParams())
    assert table == {29: 9}
    assert detail[0]["register"] == "unresolved"


def test_the_offset_report_records_the_register(synthetic_dataset, cds_blocks):
    ds = synthetic_dataset
    provider = BamSetProvider(
        [ds.bams[0]],
        offsets=OffsetParams(method="metagene"),
        start_codons=_starts(ds),
        calibration_blocks=cds_blocks,
    )
    report = _report(provider, ds.bams[0])
    assert report["absolute_register"] == "calibrated"
    kept = {int(k) for k in report["offsets"]}
    assert {r["read_length"] for r in report["register"]} >= kept
    assert all(
        r["register"] == "start_codon_peak" for r in report["register"] if r["read_length"] in kept
    )
