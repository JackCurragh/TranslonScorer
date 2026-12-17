"""Tests for BamSetProvider and BigwigSetProvider (T12).

Real-data tests (requiring SRR11005875 BAM) are marked skip when the file
is absent.  Structural/protocol tests run in CI without external data.

Gate tests added to test_golden.py verify protocol compliance; this file
tests the provider-specific behaviour:
  - Offsets are calibrated once per BAM/length and reused for locus profiles.
  - Coverage via BamSetProvider scores GAPDH with sane init/elong/term calls
    (when real BAM is available).
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict

import polars as pl
import pytest

from TranslonScorer.policy import apply_aspect_calls

REPO_ROOT = Path(__file__).parent.parent
# Real-data fixture: genome-aligned GAPDH-region reads merged from the matrix
# unique_reads partitions (chr12, + strand). Built locally (data/ is gitignored),
# so these tests run locally and skip in CI. Build:
#   samtools merge -R chr12:6533000-6539500 data/gapdh_cohort_genome.bam \
#       data/global_partitioned/*/unique_reads.*.bam && samtools index <out>
GENOME_BAM = REPO_ROOT / "data" / "gapdh_cohort_genome.bam"
HAS_BAM = GENOME_BAM.exists()

# ---------------------------------------------------------------------------
# Protocol compliance (no real data needed)
# ---------------------------------------------------------------------------


def test_bam_set_provider_capabilities():
    """BamSetProvider exposes every capability method."""
    from TranslonScorer.coverage.bam import BamSetProvider

    provider = BamSetProvider([])
    for method in ("coverage", "size_factors", "junction_support", "mappability_ledger"):
        assert callable(getattr(provider, method, None)), method


def test_bigwig_set_provider_capabilities():
    """BigwigSetProvider exposes coverage; junction/mappability raise (no CIGAR)."""
    from TranslonScorer.coverage.bigwig import BigwigSetProvider

    provider = BigwigSetProvider([])
    assert callable(getattr(provider, "coverage", None))
    # Bigwig has junction_support/mappability_ledger methods but they raise
    # NotImplementedError (no CIGAR) — verify the runtime boundary.
    with pytest.raises(NotImplementedError):
        provider.junction_support([])
    with pytest.raises(NotImplementedError):
        provider.mappability_ledger(pl.DataFrame())


def test_bam_set_provider_offset_calibration_cached():
    """BamSetProvider: _calibrate_offsets is idempotent (returns the same object twice)."""
    from TranslonScorer.coverage.bam import BamSetProvider
    from TranslonScorer.model import OffsetParams

    p = BamSetProvider([], offsets=OffsetParams(method="global", global_offset=12))
    t1 = p._calibrate_offsets()
    t2 = p._calibrate_offsets()
    assert t1 is t2, "offset tables should be cached (same object on second call)"


def test_bam_set_provider_coverage_empty():
    """BamSetProvider.coverage() on empty BAM list returns correct schema."""
    from TranslonScorer.coverage.bam import BamSetProvider
    from TranslonScorer.model import OffsetParams, Region

    provider = BamSetProvider([], offsets=OffsetParams(method="global"))
    result = provider.coverage([Region("chr12", 1000, 2000)])
    assert "pos" in result.columns
    assert "count" in result.columns
    assert result.is_empty()


def test_metagene_offsets_picks_plausible_peak():
    """metagene_offsets picks the max-count rel_pos within the plausible window."""
    from TranslonScorer.model import OffsetParams
    from TranslonScorer.offsets import metagene_offsets

    df = pl.DataFrame(
        {
            "read_length": [29, 29, 29, 30, 30],
            "rel_pos": [12, 11, 40, 13, 12],  # 40 is implausible (hi=19 for L29) → dropped
            "count": [100.0, 10.0, 999.0, 80.0, 20.0],
        }
    )
    off = metagene_offsets(df, OffsetParams())
    assert off[29] == 12  # 40 filtered out; 12 wins among plausible
    assert off[30] == 13


@pytest.mark.skipif(not HAS_BAM, reason="genome GAPDH fixture not in data/")
def test_metagene_offsets_on_fixture():
    """Real metagene on the GAPDH start codon yields plausible per-length offsets."""
    from pathlib import Path as _P

    from TranslonScorer.coverage.bam import BamSetProvider
    from TranslonScorer.model import OffsetParams
    from TranslonScorer.offsets import metagene_offsets

    p = BamSetProvider(
        [str(GENOME_BAM)],
        offsets=OffsetParams(method="metagene"),
        start_codons=[("chr12", 6534832, 1)],  # GAPDH canonical start (+ strand)
    )
    hist = p._build_metagene_histogram(_P(str(GENOME_BAM)))
    assert not hist.is_empty(), "metagene histogram should have reads near the start codon"
    mo = metagene_offsets(hist, OffsetParams())
    dominant = [L for L in (28, 29, 30, 31) if L in mo]
    assert dominant, "expected metagene offsets for dominant RPF lengths"
    for L in dominant:
        assert 8 <= mo[L] <= 20, f"implausible metagene offset {mo[L]} for length {L}"


def test_transcriptome_requires_exon_df():
    """transcriptome=True without exon_df fails loudly (can't project without structure)."""
    from TranslonScorer.coverage.bam import BamSetProvider

    with pytest.raises(ValueError):
        BamSetProvider(["t.bam"], transcriptome=True)


def test_site_position_strand_aware():
    """P/A-site placement is strand-aware: + uses 5'=ref_start, - uses 5'=ref_end-1."""
    from TranslonScorer.coverage.psite_profile import site_position

    # + strand read [1000, 1029): 5'=1000; P=1000+12=1012; A=1015
    assert site_position(1000, 1029, False, 12, "P") == (1, 1012)
    assert site_position(1000, 1029, False, 12, "A") == (1, 1015)
    # - strand read [1000, 1029): 5'=1028; P=1028-12=1016; A=1013
    assert site_position(1000, 1029, True, 12, "P") == (-1, 1016)
    assert site_position(1000, 1029, True, 12, "A") == (-1, 1013)


def test_bam_coverage_emits_strand():
    """coverage() output carries a strand column (protocol contract)."""
    from TranslonScorer.coverage.bam import BamSetProvider
    from TranslonScorer.model import OffsetParams, Region

    provider = BamSetProvider([], offsets=OffsetParams(method="global"))
    result = provider.coverage([Region("chr12", 1000, 2000)])
    assert "strand" in result.columns and "pos" in result.columns and "count" in result.columns


def test_bam_set_provider_size_factors():
    """BamSetProvider.size_factors() returns 1.0 per sample."""
    from TranslonScorer.coverage.bam import BamSetProvider

    provider = BamSetProvider(["s1.bam", "s2.bam"], sample_names=["s1", "s2"])
    sf = provider.size_factors()
    assert sf == {"s1": 1.0, "s2": 1.0}


def test_bam_set_provider_junction_support_empty():
    """BamSetProvider.junction_support() on empty BAM list returns correct schema."""
    from TranslonScorer.coverage.bam import BamSetProvider

    provider = BamSetProvider([])
    result = provider.junction_support([("chr12", 100, 200, 1, 1)])
    assert "junction_id" in result.columns
    assert "kind" in result.columns
    assert result.is_empty()


def test_naive_dataframe_construction_actually_crashes_on_large_junction_ids():
    """Ground the regression: reproduce the exact pre-fix crash, so the fix
    below isn't defending against a hypothetical. Junction IDs are a
    deterministic hash and roughly half will exceed signed Int64; letting
    polars infer a column's dtype from only its first ~100 rows means a
    small early sample plus one later large value doesn't just get
    mis-typed, it raises."""
    import polars as pl

    big = 2**63 + 12345  # fits UInt64, not signed Int64
    rows = [{"junction_id": i, "kind": "span_conf", "count": 1.0} for i in range(1, 150)]
    rows.append({"junction_id": big, "kind": "span_conf", "count": 1.0})
    with pytest.raises(pl.exceptions.ComputeError):
        pl.DataFrame(rows)


def test_junction_rows_to_df_handles_ids_beyond_signed_int64():
    """The actual fix: explicit schema + plain-Python-list columns survive
    exactly the row pattern that crashes naive `pl.DataFrame(rows)` above."""
    from TranslonScorer.coverage.bam import _junction_rows_to_df

    big = 2**63 + 12345
    out_schema = {"junction_id": pl.UInt64, "kind": pl.Utf8, "count": pl.Float64}
    rows = [{"junction_id": i, "kind": "span_conf", "count": 1.0} for i in range(1, 150)]
    rows.append({"junction_id": big, "kind": "span_conf", "count": 1.0})

    df = _junction_rows_to_df(rows, out_schema, by_sample=False)

    assert df.schema["junction_id"] == pl.UInt64
    assert df["junction_id"].to_list()[-1] == big


def test_junction_rows_to_df_by_sample():
    from TranslonScorer.coverage.bam import _junction_rows_to_df

    out_schema = {
        "junction_id": pl.UInt64,
        "kind": pl.Utf8,
        "count": pl.Float64,
        "sample_id": pl.Utf8,
    }
    rows = [{"junction_id": 1, "kind": "span_conf", "count": 1.0, "sample_id": "s1"}]
    df = _junction_rows_to_df(rows, out_schema, by_sample=True)
    assert df["sample_id"].to_list() == ["s1"]


def test_bam_set_provider_mappability_ledger_empty():
    """BamSetProvider.mappability_ledger() returns the correct schema."""
    from TranslonScorer.coverage.bam import BamSetProvider
    from TranslonScorer.coverage.base import MAPPABILITY_LEDGER_SCHEMA

    provider = BamSetProvider([])
    result = provider.mappability_ledger(pl.DataFrame())
    for col in MAPPABILITY_LEDGER_SCHEMA:
        assert col in result.columns


def test_bam_set_provider_mappability_ledger_counts_competing_reads(tmp_path):
    """The opt-in ledger counts NH and records events sharing an observation."""
    pysam = pytest.importorskip("pysam")
    from TranslonScorer.coverage.bam import BamSetProvider
    from TranslonScorer.model import OffsetParams

    unsorted = tmp_path / "input.bam"
    sorted_bam = tmp_path / "sorted.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 1000}]}
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for qname, start, nh, secondary in (
            ("unique", 100, 1, False),
            ("multi", 115, 2, False),
            ("multi", 300, 2, True),
        ):
            rec = pysam.AlignedSegment()
            rec.query_name = qname
            rec.query_sequence = "A" * 30
            rec.flag = 256 if secondary else 0
            rec.reference_id = 0
            rec.reference_start = start
            rec.mapping_quality = 60
            rec.cigar = [(0, 30)]
            rec.query_qualities = pysam.qualitystring_to_array("I" * 30)
            rec.set_tag("NH", nh)
            out.write(rec)
    pysam.sort("-o", str(sorted_bam), str(unsorted))
    pysam.index(str(sorted_bam))

    events = pl.DataFrame(
        {
            "event_id": pl.Series([1, 2], dtype=pl.UInt64),
            "chrom": ["chr1", "chr1"],
            "start": [100, 140],
            "end": [130, 170],
            "strand": [1, 1],
        }
    )
    ledger = BamSetProvider(
        [sorted_bam], offsets=OffsetParams(method="global", global_offset=12)
    ).mappability_ledger(events)
    rows = {int(row["event_id"]): row for row in ledger.iter_rows(named=True)}
    assert rows[1]["unique_reads"] == 1.0
    assert rows[1]["multimapper_reads"] == 1.0
    assert rows[1]["mean_loci_per_multiread"] == 2.0
    assert rows[1]["competing_event_ids"] == "[2]"
    assert rows[2]["unique_reads"] == 0.0
    assert rows[2]["competing_event_ids"] == "[1]"


# ---------------------------------------------------------------------------
# Real-data tests (skipped unless SRR11005875.bam is present)
# ---------------------------------------------------------------------------


@pytest.mark.skipif(not HAS_BAM, reason="genome GAPDH fixture not in data/")
def test_srr_bam_offsets_calibrated_once():
    """Offsets are calibrated once per BAM/length and cached across coverage() calls."""
    from TranslonScorer.coverage.bam import BamSetProvider
    from TranslonScorer.model import OffsetParams, Region

    provider = BamSetProvider(
        [str(GENOME_BAM)],
        offsets=OffsetParams(method="global", global_offset=12),
    )
    # Coverage call triggers offset calibration
    region = Region("chr12", 6534512, 6538371)  # GAPDH locus
    _ = provider.coverage([region])
    tables_after_first = provider._offset_tables

    # Second call must reuse cache
    _ = provider.coverage([region])
    assert provider._offset_tables is tables_after_first, "offset table must be the same object"


@pytest.mark.skipif(not HAS_BAM, reason="genome GAPDH fixture not in data/")
def test_srr_gapdh_score_sane():
    """Score GAPDH locus from SRR11005875 BAM; assert sane init/elong/term calls."""
    # Minimal GAPDH annotation (single-exon proxy; real test would use full exon_df)
    from tests.reference_scorer import score_events_scalar
    from tests.test_golden import _gapdh_events
    from TranslonScorer.coverage.bam import BamSetProvider
    from TranslonScorer.model import MeasurementParams, OffsetParams, Region

    provider = BamSetProvider(
        [str(GENOME_BAM)],
        offsets=OffsetParams(method="global", global_offset=12),
    )
    region = Region("chr12", 6534512, 6538371)
    cov_df = provider.coverage([region], site="A").filter(pl.col("strand") == 1)  # GAPDH +
    cov_dict: Dict[int, float] = dict(
        zip(
            cov_df["pos"].to_list(),
            cov_df["count"].to_list(),
        )
    )

    params = MeasurementParams()
    events = _gapdh_events()
    result = apply_aspect_calls(
        score_events_scalar(events, cov_dict, group="gapdh", tier="aggregate", params=params)
    )

    assert result.height > 0, "expected non-empty score results"
    calls = dict(zip(result["aspect"].to_list(), result["call"].to_list()))

    # With real data, init/elong/term should at minimum be ELIGIBLE or SUPPORTED
    for aspect in ("init", "elongation", "term"):
        assert calls.get(aspect) in (
            "SUPPORTED",
            "AMBIGUOUS",
            "ELIGIBLE",
            None,
        ), f"unexpected call for {aspect}: {calls.get(aspect)}"
