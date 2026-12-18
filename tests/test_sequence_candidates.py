"""Unit and end-to-end tests for TranslonScorer.candidates (sequence-derived stores)."""

from __future__ import annotations

from pathlib import Path

import polars as pl
import pysam
import pytest
from click.testing import CliRunner

from TranslonScorer.candidates import (
    enumerate_model,
    load_splice_context_index,
    reference_coordinates,
)
from TranslonScorer.candidates.events import candidate_part_to_blocks_translons
from TranslonScorer.cli import cli
from TranslonScorer.events import build_splice_context, extract_events
from TranslonScorer.io.store import validate_store

pyBigWig = pytest.importorskip("pyBigWig")


def _write_indexed_fasta(path: Path, records: dict[str, str]) -> Path:
    with path.open("w", encoding="utf-8") as handle:
        for name, seq in records.items():
            handle.write(f">{name}\n{seq}\n")
    pysam.faidx(str(path))
    return path


def test_reference_coordinates_without_stop_codon_accounts_for_5utr() -> None:
    """Regression test: missing stop_codon features must add ref_start, not use CDS-relative coords."""
    # Transcript length = 30 nt: 9 nt 5'-UTR + 12 nt CDS (ATG AAA CCC GGG) + 3 nt TGA + 6 nt 3'-UTR
    exons = [(100, 130)]
    seq = "CCCCCCCCC" + "ATGAAACCCGGG" + "TGA" + "TTTTTT"
    model_excludes_stop = {
        "strand": 1,
        "exons": exons,
        "cds": [(109, 121)],
        "cds_phases": [((109, 121), 0)],
        "stop_codon": [],
    }
    assert reference_coordinates(model_excludes_stop, exons, sequence=seq) == (9, 21)

    # Alternative GTF convention where CDS includes the terminal stop codon
    model_includes_stop = {
        "strand": 1,
        "exons": exons,
        "cds": [(109, 124)],
        "cds_phases": [((109, 124), 0)],
        "stop_codon": [],
    }
    assert reference_coordinates(model_includes_stop, exons, sequence=seq) == (9, 21)

    # Incomplete 5' CDS (phase != 0) must remain unknown
    model_incomplete = {
        "strand": 1,
        "exons": exons,
        "cds": [(109, 121)],
        "cds_phases": [((109, 121), 1)],
        "stop_codon": [],
    }
    assert reference_coordinates(model_incomplete, exons, sequence=seq) == (None, None)


def test_spliced_plus_and_minus_strand_and_overlapping_exon_rejection(tmp_path: Path) -> None:
    # Build chr1 (200 nt):
    # Plus spliced transcript: exon1 [10, 22) + exon2 [50, 65)
    #   exon1: "CCCATGAAACCC" (len 12; ATG at tx 3..6)
    #   exon2: "GGGAAATAAFFFFFF" -> use ACGT only: "GGGAAATAACCCCCC" (len 15; TAA at tx 18..21)
    # Minus spliced transcript: exon2 [150, 162) + exon1 [110, 125)
    #   In 5'->3' (reverse complement of exon2 then exon1):
    #   wanted tx seq: "CCCATGAAACCC" (12) + "GGGAAATAACCCCCC" (15)
    #   revcomp("CCCATGAAACCC") = "GGGTTTCATGGG"
    #   revcomp("GGGAAATAACCCCCC") = "GGGGGGTTATTTCCC"
    seq = ["A"] * 200
    seq[10:22] = list("CCCATGAAACCC")
    seq[50:65] = list("GGGAAATAACCCCCC")
    seq[150:162] = list("GGGTTTCATGGG")
    seq[110:125] = list("GGGGGGTTATTTCCC")
    chrom_seq = "".join(seq)

    plus_model = {
        "exons": [(10, 22), (50, 65)],
        "cds": [(13, 22), (50, 56)],
        "cds_phases": [((13, 22), 0), ((50, 56), 0)],
        "start_codon": [(13, 16)],
        "stop_codon": [(56, 59)],
        "gene_id": "G_PLUS",
        "gene_name": "GP",
        "transcript_type": "protein_coding",
        "transcript_biotype": "protein_coding",
        "strand": 1,
    }
    plus_rows, status = enumerate_model(
        "chr1", "TX_PLUS", plus_model, None, ("ATG",), ("TAA", "TAG", "TGA"), "v1", chrom_seq
    )
    assert status == "ok"
    ref_plus = [r for r in plus_rows if r["reference_cds_membership"] == "yes"]
    assert len(ref_plus) == 1
    assert ref_plus[0]["candidate_class"] == "reference_cds"
    assert ref_plus[0]["spliced"] is True
    assert ref_plus[0]["blocks"] == [(13, 22), (50, 59)]

    minus_model = {
        "exons": [(110, 125), (150, 162)],
        "cds": [(119, 125), (150, 159)],
        "cds_phases": [((150, 159), 0), ((119, 125), 0)],
        "start_codon": [(156, 159)],
        "stop_codon": [(116, 119)],
        "gene_id": "G_MINUS",
        "gene_name": "GM",
        "transcript_type": "protein_coding",
        "transcript_biotype": "protein_coding",
        "strand": -1,
    }
    minus_rows, status = enumerate_model(
        "chr1", "TX_MINUS", minus_model, None, ("ATG",), ("TAA", "TAG", "TGA"), "v1", chrom_seq
    )
    assert status == "ok"
    ref_minus = [r for r in minus_rows if r["reference_cds_membership"] == "yes"]
    assert len(ref_minus) == 1
    assert ref_minus[0]["candidate_class"] == "reference_cds"
    assert ref_minus[0]["spliced"] is True
    assert ref_minus[0]["blocks"] == [(116, 125), (150, 159)]

    # Overlapping exons on one transcript must be rejected cleanly
    bad_model = {**plus_model, "exons": [(10, 30), (25, 45)]}
    bad_rows, bad_status = enumerate_model(
        "chr1", "TX_BAD", bad_model, None, ("ATG",), ("TAA",), "v1", chrom_seq
    )
    assert bad_rows == []
    assert bad_status == "overlapping_exons"


def test_chunked_candidate_event_extraction_matches_unchunked_and_cli_e2e(tmp_path: Path) -> None:
    # Two-chromosome fixture with non-contiguous GTF, overlapping cross-frame ORFs,
    # spliced transcript, and minus strand.
    seq1 = ["C"] * 400
    # TX1 (+) spliced: [50, 80) + [150, 180)
    # Put ATG at 53 (frame 2), CTG at 54 (frame 0) -> overlapping cross-frame ORFs!
    # Stop TAA at 167 (in-frame with 53: (80-53)=27 + (167-150)=17 -> wait make it multiple of 3:
    # 27 + 18 = 45 -> stop at 168..171) and TAG at 169..172 (in-frame with 54: 26 + 19 = 45)
    seq1[53:56] = list("ATG")
    seq1[57:60] = list("CTG")
    seq1[168:171] = list(
        "TAA"
    )  # tx offset for 53 is 3, for 168 is 30+18=48 -> 48-3=45 (mod 3 == 0)
    seq1[172:175] = list(
        "TAG"
    )  # tx offset for 57 is 7, for 172 is 30+22=52 -> 52-7=45 (mod 3 == 0)
    # TX2 (-) single exon [250, 310): revcomp("CCCATGAAACCCGGGAAATAA") = "TTATTTCCCGGGTTTCATGGG"
    rc = "TTATTTCCCGGGTTTCATGGG"
    seq1[260 : 260 + len(rc)] = list(rc)

    seq2 = ["C"] * 300
    seq2[100:103] = list("ATG")
    seq2[130:133] = list("TGA")

    fasta = _write_indexed_fasta(
        tmp_path / "genome.fa", {"chr1": "".join(seq1), "chr2": "".join(seq2)}
    )

    # Deliberately non-contiguous GTF (chr1, then chr2, then chr1) to test index_transcript_models
    gtf = tmp_path / "annot.gtf"
    gtf.write_text(
        "\n".join(
            [
                'chr1\tsrc\texon\t51\t80\t.\t+\t.\tgene_id "G1"; transcript_id "TX1";',
                'chr1\tsrc\texon\t151\t180\t.\t+\t.\tgene_id "G1"; transcript_id "TX1";',
                'chr1\tsrc\tCDS\t54\t80\t.\t+\t0\tgene_id "G1"; transcript_id "TX1";',
                'chr1\tsrc\tCDS\t151\t168\t.\t+\t0\tgene_id "G1"; transcript_id "TX1";',
                'chr2\tsrc\texon\t91\t150\t.\t+\t.\tgene_id "G2"; transcript_id "TX3";',
                'chr1\tsrc\texon\t251\t310\t.\t-\t.\tgene_id "G3"; transcript_id "TX2";',
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    runner = CliRunner()
    model_idx = tmp_path / "model_index"
    r_idx = runner.invoke(
        cli, ["events", "index-models", "--gtf", str(gtf), "--out-dir", str(model_idx)]
    )
    assert r_idx.exit_code == 0, r_idx.output

    splice_json = tmp_path / "splice_context.json"
    r_sc = runner.invoke(
        cli, ["events", "splice-context", "--gtf", str(gtf), "--out", str(splice_json)]
    )
    assert r_sc.exit_code == 0, r_sc.output
    assert load_splice_context_index(splice_json) == build_splice_context(str(gtf))

    # Generate candidates with tiny part_size=1 so overlapping chr1 ORFs split across Parquet parts!
    cand_dir = tmp_path / "candidates"
    r_cand = runner.invoke(
        cli,
        [
            "events",
            "candidates",
            "--gtf",
            str(gtf),
            "--model-index",
            str(model_idx),
            "--genome-fasta",
            str(fasta),
            "--out-dir",
            str(cand_dir),
            "--annotation-version",
            "seq_v1",
            "--start-codons",
            "ATG,CTG",
            "--part-size",
            "1",
            "--write-bed12",
        ],
    )
    assert r_cand.exit_code == 0, r_cand.output
    chr1_parts = sorted(
        (cand_dir / "candidates" / "candidate_parts" / "chrom=chr1").glob("*.parquet")
    )
    assert len(chr1_parts) >= 2

    # Build event store via CLI extract-events --candidates-dir
    events_dir = tmp_path / "events"
    r_ev = runner.invoke(
        cli,
        [
            "events",
            "extract",
            "--candidates-dir",
            str(cand_dir),
            "--splice-context-json",
            str(splice_json),
            "--annotation-version",
            "seq_v1",
            "--out-dir",
            str(events_dir),
            "--progress",
            "off",
        ],
    )
    assert r_ev.exit_code == 0, r_ev.output

    # Compare chunked chr1 events + overlaps directly against unchunked in-memory extract_events
    all_chr1_cands = pl.concat([pl.read_parquet(p) for p in chr1_parts])
    blocks, translons = candidate_part_to_blocks_translons(all_chr1_cands)
    ref_ev, ref_fe, ref_ov = extract_events(
        blocks,
        translons,
        annotation_version="seq_v1",
        splice_context=load_splice_context_index(splice_json),
        compute_overlap=True,
    )
    got_ev = pl.read_parquet(events_dir / "events" / "chr1.parquet")
    got_fe = pl.read_parquet(events_dir / "feature_event" / "chr1.parquet")
    got_ov = pl.read_parquet(events_dir / "event_overlap" / "chr1.parquet")
    assert sorted(got_ev["event_id"].to_list()) == sorted(ref_ev["event_id"].to_list())
    assert got_fe.height == ref_fe.height
    assert got_ov.height == ref_ov.height
    assert got_ov.height > 0

    # Score the candidate-derived event store end-to-end with score-bigwig + validate-store
    fwd_bw = tmp_path / "fwd.bw"
    rev_bw = tmp_path / "rev.bw"
    for p, entries in (
        (fwd_bw, [("chr1", i, i + 1, 10.0) for i in range(53, 80, 3)] + [("chr2", 100, 101, 5.0)]),
        (rev_bw, [("chr1", 270, 271, 6.0)]),
    ):
        bw = pyBigWig.open(str(p), "w")
        bw.addHeader([("chr1", 400), ("chr2", 300)])
        bw.addEntries(
            [e[0] for e in entries],
            [e[1] for e in entries],
            ends=[e[2] for e in entries],
            values=[float(e[3]) for e in entries],
        )
        bw.close()

    store_dir = tmp_path / "store"
    r_score = runner.invoke(
        cli,
        [
            "score",
            "--events-dir",
            str(events_dir),
            "--forward-bigwig",
            str(fwd_bw),
            "--reverse-bigwig",
            str(rev_bw),
            "--store-dir",
            str(store_dir),
            "--data-version",
            "seq_score_v1",
            "--registration",
            "skip",
            "--progress",
            "off",
        ],
    )
    assert r_score.exit_code == 0, r_score.output
    val = validate_store(str(store_dir), data_version="seq_score_v1", events_dir=str(events_dir))
    assert val["ok"], val["errors"]
