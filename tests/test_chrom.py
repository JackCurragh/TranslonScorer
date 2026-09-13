"""The shared chromosome-name resolver (TranslonScorer.utils.chrom)."""

import pytest

from TranslonScorer.utils.chrom import (
    ChromosomeNotFound,
    chrom_aliases,
    require_chrom,
    resolve_chrom,
)


def test_exact_name_resolves_to_itself():
    assert resolve_chrom("chr1", {"chr1", "chr2"}) == "chr1"
    assert resolve_chrom("1", {"1", "2"}) == "1"


def test_prefix_added_or_stripped():
    assert resolve_chrom("1", {"chr1"}) == "chr1"
    assert resolve_chrom("chr12", {"12"}) == "12"


def test_exact_name_wins_when_both_spellings_exist():
    assert resolve_chrom("1", {"1", "chr1"}) == "1"
    assert resolve_chrom("chr1", {"1", "chr1"}) == "chr1"


@pytest.mark.parametrize("asked", ["M", "MT", "chrM", "chrMT"])
@pytest.mark.parametrize("carried", ["M", "MT", "chrM", "chrMT"])
def test_mitochondrial_spellings_are_equivalent(asked, carried):
    assert resolve_chrom(asked, {carried, "chr1"}) == carried


def test_absent_chromosome_is_none_not_a_guess():
    assert resolve_chrom("chr3", {"chr1", "chr2"}) is None
    assert resolve_chrom("X", {"chrY"}) is None


def test_aliases_put_the_requested_name_first():
    assert chrom_aliases("1") == ("1", "chr1")
    assert chrom_aliases("chrX") == ("chrX", "X")
    assert chrom_aliases("chrM")[0] == "chrM"
    assert set(chrom_aliases("chrM")) == {"chrM", "M", "MT", "chrMT"}


def test_accepts_any_container_of_names():
    assert resolve_chrom("1", {"chr1": 248_956_422}) == "chr1"  # dict keys, e.g. bw.chroms()
    assert resolve_chrom("1", ["chr1"]) == "chr1"


def test_require_chrom_raises_naming_source_and_contigs():
    with pytest.raises(ChromosomeNotFound) as err:
        require_chrom("chr7", {"1", "2"}, source="sample.bam")
    msg = str(err.value)
    assert "chr7" in msg and "sample.bam" in msg and "2 contigs" in msg
    assert err.value.source == "sample.bam"
    assert require_chrom("7", {"chr7"}, source="x") == "chr7"
