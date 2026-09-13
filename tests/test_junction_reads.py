"""The shared junction-read classifier (TranslonScorer.io.junctions)."""

import pytest

from TranslonScorer.io.junctions import (
    JUNCTION_KINDS,
    JunctionReadPolicy,
    classify_blocks,
    junction_reads,
    read_counts,
)

DONOR, ACCEPTOR = 1000, 1500


class _Rec:
    """Minimal stand-in for pysam.AlignedSegment."""

    def __init__(
        self,
        blocks,
        *,
        reverse=False,
        nh=1,
        mapq=255,
        unmapped=False,
        secondary=False,
        supplementary=False,
    ):
        self._blocks = blocks
        self.is_reverse = reverse
        self.is_unmapped = unmapped
        self.is_secondary = secondary
        self.is_supplementary = supplementary
        self.mapping_quality = mapq
        self._nh = nh

    def get_blocks(self):
        return self._blocks

    def has_tag(self, tag):
        return tag == "NH" and self._nh is not None

    def get_tag(self, tag):
        return self._nh


class _Bam:
    def __init__(self, recs):
        self.recs = recs
        self.fetched = []

    def fetch(self, chrom, start, end):
        self.fetched.append((chrom, start, end))
        return iter(self.recs)


def _spliced(left, right):
    return [(DONOR - left, DONOR), (ACCEPTOR, ACCEPTOR + right)]


def test_kinds_are_the_reporting_vocabulary():
    assert JUNCTION_KINDS == ("span_conf", "span_short", "unspliced")


@pytest.mark.parametrize(
    "blocks, expected",
    [
        (_spliced(20, 10), "span_conf"),
        (_spliced(6, 6), "span_conf"),  # exactly the minimum on both sides
        (_spliced(5, 25), "span_short"),
        (_spliced(25, 5), "span_short"),
        ([(DONOR - 15, DONOR + 15)], "unspliced"),  # reads through the donor
        ([(DONOR - 20, DONOR), (ACCEPTOR + 3, ACCEPTOR + 30)], None),  # other acceptor
        ([(DONOR - 30, DONOR - 1)], None),  # stops short of the donor
    ],
)
def test_classify_blocks(blocks, expected):
    assert classify_blocks(blocks, DONOR, ACCEPTOR, min_overhang=6) == expected


def test_min_overhang_is_policy_not_constant():
    assert classify_blocks(_spliced(8, 8), DONOR, ACCEPTOR, min_overhang=10) == "span_short"


@pytest.mark.parametrize(
    "rec_kwargs, counts",
    [
        ({}, True),
        ({"unmapped": True}, False),
        ({"secondary": True}, False),
        ({"supplementary": True}, False),
        ({"reverse": True}, False),  # antisense to a + junction
        ({"nh": 3}, False),  # multimapper under "unique"
        ({"nh": None, "mapq": 255}, True),  # STAR unique MAPQ without NH
        ({"nh": None, "mapq": 3}, False),
    ],
)
def test_read_eligibility_under_default_policy(rec_kwargs, counts):
    rec = _Rec(_spliced(20, 20), **rec_kwargs)
    assert read_counts(rec, 1, JunctionReadPolicy()) is counts


def test_multimap_all_keeps_multimappers_but_not_secondaries():
    policy = JunctionReadPolicy(multimap="all")
    assert read_counts(_Rec(_spliced(20, 20), nh=4), 1, policy)
    assert not read_counts(_Rec(_spliced(20, 20), secondary=True), 1, policy)


def test_strand_accepts_int_or_symbol():
    rec = _Rec(_spliced(20, 20), reverse=True)
    assert read_counts(rec, -1, JunctionReadPolicy())
    assert read_counts(rec, "-", JunctionReadPolicy())
    assert not read_counts(rec, "+", JunctionReadPolicy())


def test_policy_rejects_unknown_multimap_mode():
    with pytest.raises(ValueError):
        JunctionReadPolicy(multimap="some")


def test_junction_reads_filters_classifies_and_fetches_the_donor_window():
    recs = [
        _Rec(_spliced(20, 20)),  # span_conf
        _Rec(_spliced(3, 20)),  # span_short
        _Rec([(DONOR - 15, DONOR + 15)]),  # unspliced
        _Rec(_spliced(20, 20), reverse=True),  # antisense — dropped
        _Rec([(DONOR - 30, DONOR - 1)]),  # not informative — dropped
    ]
    bam = _Bam(recs)
    kinds = [k for _, k in junction_reads(bam, "chr1", DONOR, ACCEPTOR, 1, JunctionReadPolicy())]
    assert kinds == ["span_conf", "span_short", "unspliced"]
    assert bam.fetched == [("chr1", DONOR - 1, DONOR + 1)]
