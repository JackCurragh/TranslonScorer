"""Regression tests for minus-strand coordinate and orientation fixes."""

from pathlib import Path

import pysam

from TranslonScorer.coverage.bam import BamSetProvider
from TranslonScorer.model import OffsetParams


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
