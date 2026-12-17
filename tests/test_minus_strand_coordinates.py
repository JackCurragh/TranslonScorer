"""Regression tests for minus-strand coordinate and orientation fixes."""

from pathlib import Path

import numpy as np
import polars as pl
import pysam

from TranslonScorer.coverage.bam import BamSetProvider
from TranslonScorer.matrix.psite_index import (
    _assign_psite_to_features,
    query_genomic_coverage,
)
from TranslonScorer.model import OffsetParams


def _write_minimal_psite_index(index_dir: Path, rows: list[dict]) -> None:
    index_dir.mkdir(parents=True, exist_ok=True)
    pl.DataFrame({"sample_id": [0], "sample_name": ["s1"]}).with_columns(
        pl.col("sample_id").cast(pl.UInt16)
    ).write_parquet(index_dir / "samples.parquet")

    chrom_dir = index_dir / "chrom=chr1"
    chrom_dir.mkdir(parents=True, exist_ok=True)
    pl.DataFrame(rows).with_columns(
        pl.col("p_site").cast(pl.Int32),
        pl.col("strand").cast(pl.Boolean),
        pl.col("length").cast(pl.UInt8),
        pl.col("sample_id").cast(pl.UInt16),
        pl.col("count").cast(pl.Float32),
    ).write_parquet(chrom_dir / "data.parquet")


def test_query_genomic_coverage_a_site_minus_strand_shifts_downstream(tmp_path: Path) -> None:
    """Minus-strand A-site must be p_site - 3, not p_site + 3."""
    _write_minimal_psite_index(
        tmp_path,
        [
            {"p_site": 100, "strand": True, "length": 28, "sample_id": 0, "count": 5.0},
            {"p_site": 100, "strand": False, "length": 28, "sample_id": 0, "count": 7.0},
        ],
    )

    cov = query_genomic_coverage(tmp_path, [("chr1", 90, 110)], site="A")
    by_strand = {
        int(r["strand"]): (int(r["pos"]), float(r["count"])) for r in cov.iter_rows(named=True)
    }

    assert by_strand[1] == (103, 5.0)
    assert by_strand[-1] == (97, 7.0)


def test_assign_psite_to_features_minus_strand_intra_exon_order() -> None:
    """On '-' strand, tx_pos must increase as genomic coordinate decreases within an exon."""
    p_site_arr = np.array([109, 108, 100], dtype=np.int64)
    strand_arr = np.array([False, False, False], dtype=bool)
    sample_id_arr = np.array([0, 0, 0], dtype=np.uint16)
    length_arr = np.array([28, 28, 28], dtype=np.uint8)
    count_arr = np.array([1.0, 2.0, 3.0], dtype=np.float32)

    # Single minus-strand exon [100, 110) starting at tx_pos=0 (genomic 109 -> tx 0, 100 -> tx 9)
    features = [("f_minus", "-", 100, 110, 10, [(100, 110, 0)])]
    out = _assign_psite_to_features(
        p_site_arr, strand_arr, features, length_arr, sample_id_arr, count_arr
    )
    assert out["tx_pos"].to_list() == [0, 1, 9]


def test_bam_metagene_histogram_ignores_antisense_reads(tmp_path: Path) -> None:
    """_build_metagene_histogram must exclude reads aligned opposite to the start codon strand."""
    bam_path = tmp_path / "reads.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 1000}]}
    with pysam.AlignmentFile(str(bam_path), "wb", header=header) as out:
        # Sense '+' read upstream of start codon at 200 (5' = 188 -> rel = 12)
        sense = pysam.AlignedSegment()
        sense.query_name = "sense_read"
        sense.query_sequence = "A" * 28
        sense.flag = 0
        sense.reference_id = 0
        sense.reference_start = 188
        sense.mapping_quality = 60
        sense.cigartuples = [(0, 28)]
        sense.set_tag("NH", 1)
        out.write(sense)

        # Antisense '-' read overlapping same region (should be ignored for '+' start codon)
        anti = pysam.AlignedSegment()
        anti.query_name = "anti_read"
        anti.query_sequence = "T" * 28
        anti.flag = 16
        anti.reference_id = 0
        anti.reference_start = 190
        anti.mapping_quality = 60
        anti.cigartuples = [(0, 28)]
        anti.set_tag("NH", 1)
        out.write(anti)

    pysam.index(str(bam_path))

    provider = BamSetProvider.__new__(BamSetProvider)
    provider._offset_params = OffsetParams()
    provider._start_codons = [("chr1", 200, 1)]
    provider._multimap = "unique"

    hist = provider._build_metagene_histogram(bam_path)
    assert hist.height == 1
    assert hist["rel_pos"].to_list() == [12]
    assert hist["count"].to_list() == [1.0]
