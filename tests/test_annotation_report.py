import gzip
from pathlib import Path

import polars as pl

from TranslonScorer.annotation_report import _load_codon_map_gzip, _require_fasta_contigs


def _write_test_gtf(path: Path) -> pl.DataFrame:
    rows = [
        ("chr1", "test", "CDS", 1, 9, ".", "+", ".", 'gene_id "g1"; transcript_id "tx1";'),
        ("chr1", "test", "CDS", 20, 28, ".", "-", ".", 'gene_id "g2"; transcript_id "tx2";'),
    ]
    path.write_text("\n".join("\t".join(map(str, row)) for row in rows) + "\n")
    from TranslonScorer.io.annotation import build_cds_blocks

    return build_cds_blocks(str(path))


def test_gzip_codon_extraction_is_spliced_and_strand_aware(tmp_path):
    gtf = tmp_path / "test.gtf"
    cds = _write_test_gtf(gtf)
    fasta = tmp_path / "test.fa.gz"
    sequence = "ATGAAATAA" + "N" * 10 + "TTATTTCAT"
    with gzip.open(fasta, "wt") as handle:
        handle.write(f">chr1\n{sequence}\n")

    codons = _load_codon_map_gzip(cds, fasta)
    assert codons["tx1"] == ("ATG", "TAA")
    assert codons["tx2"] == ("ATG", "TAA")


def test_gzip_fasta_contig_validation(tmp_path):
    fasta = tmp_path / "test.fa.gz"
    with gzip.open(fasta, "wt") as handle:
        handle.write(">chr1\nATG\n")
    _require_fasta_contigs(fasta, ["chr1"])
    try:
        _require_fasta_contigs(fasta, ["chr2"])
    except ValueError as exc:
        assert "chr2" in str(exc)
    else:  # pragma: no cover
        raise AssertionError("missing FASTA contig was not rejected")
