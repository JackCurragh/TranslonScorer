"""A small, self-contained, Ribo-seq-like dataset for CI.

Every real-data test in the suite skips in CI because cohort data is not in the
repository. This module generates, deterministically and in about a second, a
dataset that exercises the same code paths: per-read-length P-site offsets,
frame assignment, start and stop boundaries, splice junctions, multimappers,
strand, chromosome naming and more than one sample. The truth it was generated
from is returned alongside, so tests assert *recovery* of known quantities
rather than snapshot values.

What is simulated
-----------------
- One chromosome, 16 three-exon transcripts (8 per strand), each with a 5'UTR,
  a CDS split across all three exons and a 3'UTR. CDS rows in the GTF include
  the stop codon (the translon-catalogue convention, not Ensembl's).
- Two samples (the second at 60% depth). Footprints per codon are Poisson, with
  an 8x initiation peak on the start codon and a 4x peak on the stop codon.
- Read lengths 28-31 with known P-site offsets (``TRUE_OFFSETS``) and 80% of
  P-sites on codon position 1. A 10% class of 33-nt reads carries a random
  offset, so it has no usable frame signal (per-length QC should reject it).
- Sparse UTR background, 3% multimappers (NH=2 plus a secondary alignment
  elsewhere), and antisense spliced reads across a few introns.
- The BAMs and GTF use Ensembl chromosome naming (``1``); the bigWig tracks use
  UCSC naming (``chr1``), so every track test also exercises name resolution.
  ``bigwigs["shifted"]`` is the same P-site track moved 1 nt downstream on both
  strands: a registration error of the kind found in a real track.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

CHROM = "1"
TRACK_CHROM = "chr1"
CHROM_LEN = 60_000
TRUE_OFFSETS = {28: 12, 29: 12, 30: 13, 31: 13}
LENGTH_WEIGHTS = {28: 0.2, 29: 0.35, 30: 0.3, 31: 0.15}
NOISY_LENGTH = 33
NOISY_FRACTION = 0.10
FRAME_PRECISION = (0.8, 0.1, 0.1)
MULTIMAPPER_FRACTION = 0.03
UTR_READS_PER_NT = 0.05
SAMPLE_DEPTHS = (1.0, 0.6)
UTR5, UTR3 = 120, 150


@dataclass(frozen=True)
class Transcript:
    """One simulated transcript. Coordinates are 0-based; ``exons`` ascending."""

    tran_id: str
    gene_id: str
    strand: int
    exons: Tuple[Tuple[int, int], ...]
    cds_tstart: int  # transcript coordinate of the start codon's first base
    cds_tend: int  # transcript coordinate one past the stop codon

    @property
    def length(self) -> int:
        return sum(e - s for s, e in self.exons)

    @property
    def n_codons(self) -> int:
        return (self.cds_tend - self.cds_tstart) // 3

    def to_genome(self, t: int) -> int:
        """Genomic position of transcript coordinate ``t`` (0 = the 5' end)."""
        order = self.exons if self.strand > 0 else tuple(reversed(self.exons))
        for s, e in order:
            n = e - s
            if t < n:
                return s + t if self.strand > 0 else e - 1 - t
            t -= n
        raise ValueError(f"{t} is beyond {self.tran_id}")

    def blocks(self, t0: int, t1: int) -> List[Tuple[int, int]]:
        """Ascending half-open genomic blocks covering transcript ``[t0, t1)``."""
        pos = sorted(self.to_genome(t) for t in range(t0, t1))
        out = []
        start = prev = pos[0]
        for p in pos[1:]:
            if p != prev + 1:
                out.append((start, prev + 1))
                start = p
            prev = p
        out.append((start, prev + 1))
        return out

    @property
    def introns(self) -> List[Tuple[int, int]]:
        """(donor, acceptor): first intronic base, first base of the next exon."""
        return [(self.exons[i][1], self.exons[i + 1][0]) for i in range(len(self.exons) - 1)]

    @property
    def start_codon(self) -> int:
        """Genomic position of the start codon's first base, transcript order."""
        return self.to_genome(self.cds_tstart)


@dataclass
class SyntheticDataset:
    root: Path
    gtf: Path
    bams: List[Path]
    bigwigs: Dict[str, Dict[str, Path]]
    transcripts: List[Transcript]
    true_offsets: Dict[int, int]
    noisy_length: int
    # (donor, acceptor, strand) -> {"span_conf": n, "span_short": n}, both samples,
    # sense-strand, uniquely mapped primary reads only.
    junction_truth: Dict[Tuple[int, int, int], Dict[str, int]]
    # strand -> {genomic P-site position: count}, sample 0, unique primaries.
    psite_truth: Dict[int, Dict[int, int]]


def _layout(rng: np.random.Generator) -> List[Transcript]:
    transcripts = []
    cursor = 1_000
    for i in range(16):
        strand = 1 if i % 2 == 0 else -1
        n_codons = int(rng.integers(150, 251))
        cds_nt = 3 * n_codons
        part1 = int(rng.integers(60, 120))
        part3 = int(rng.integers(60, 120))
        part2 = cds_nt - part1 - part3
        exon_tx = [UTR5 + part1, part2, part3 + UTR3]  # 5'->3' transcript order
        introns = [int(rng.integers(300, 601)) for _ in range(2)]
        # genomic ascending layout: + strand keeps transcript order, - reverses it
        ex_len = exon_tx if strand > 0 else exon_tx[::-1]
        in_len = introns if strand > 0 else introns[::-1]
        exons, g = [], cursor
        for j, n in enumerate(ex_len):
            exons.append((g, g + n))
            g += n + (in_len[j] if j < 2 else 0)
        transcripts.append(
            Transcript(
                tran_id=f"SYNT{i:02d}",
                gene_id=f"SYNG{i:02d}",
                strand=strand,
                exons=tuple(exons),
                cds_tstart=UTR5,
                cds_tend=UTR5 + cds_nt,
            )
        )
        cursor = g + 1_500
    assert cursor < CHROM_LEN
    return transcripts


def _write_gtf(path: Path, transcripts: List[Transcript]) -> None:
    lines = []
    for tx in transcripts:
        s = "+" if tx.strand > 0 else "-"
        attrs = f'gene_id "{tx.gene_id}"; transcript_id "{tx.tran_id}";'
        lo, hi = tx.exons[0][0], tx.exons[-1][1]
        lines.append(f"{CHROM}\tsynthetic\ttranscript\t{lo + 1}\t{hi}\t.\t{s}\t.\t{attrs}")
        for es, ee in tx.exons:
            lines.append(f"{CHROM}\tsynthetic\texon\t{es + 1}\t{ee}\t.\t{s}\t.\t{attrs}")
        cds_blocks = tx.blocks(tx.cds_tstart, tx.cds_tend)
        if tx.strand < 0:
            cds_blocks = cds_blocks[::-1]  # transcript order, for phase
        done = 0
        for bs, be in cds_blocks:
            phase = (3 - done % 3) % 3
            lines.append(f"{CHROM}\tsynthetic\tCDS\t{bs + 1}\t{be}\t.\t{s}\t{phase}\t{attrs}")
            done += be - bs
    path.write_text("\n".join(lines) + "\n")


def _read_blocks_cigar(blocks: List[Tuple[int, int]]) -> List[Tuple[int, int]]:
    cigar = []
    for i, (bs, be) in enumerate(blocks):
        if i:
            cigar.append((3, bs - blocks[i - 1][1]))  # N
        cigar.append((0, be - bs))  # M
    return cigar


def _simulate_sample(rng, transcripts, depth, sample_idx):
    """Return a list of read dicts: blocks, reverse, length, psite, nh, sense."""
    lengths = np.array(list(LENGTH_WEIGHTS))
    weights = np.array(list(LENGTH_WEIGHTS.values()))
    reads = []

    def add(tx, tp, length, offset, *, sense=True):
        t5 = tp - offset
        if t5 < 0 or t5 + length > tx.length:
            return
        nh = 2 if rng.random() < MULTIMAPPER_FRACTION else 1
        reads.append(
            {
                "blocks": tx.blocks(t5, t5 + length),
                "reverse": (tx.strand < 0) == sense,
                "length": length,
                "psite": tx.to_genome(tp),
                "strand": tx.strand if sense else -tx.strand,
                "nh": nh,
                "sense": sense,
            }
        )

    for tx in transcripts:
        lam = float(rng.uniform(3.0, 8.0)) * depth
        for k in range(tx.n_codons):
            mult = 8.0 if k == 0 else (4.0 if k == tx.n_codons - 1 else 1.0)
            for _ in range(int(rng.poisson(lam * mult))):
                if rng.random() < NOISY_FRACTION:
                    length, offset = NOISY_LENGTH, int(rng.integers(9, 16))
                    j = int(rng.integers(0, 3))
                else:
                    length = int(rng.choice(lengths, p=weights))
                    offset = TRUE_OFFSETS[length]
                    j = int(rng.choice(3, p=FRAME_PRECISION))
                add(tx, tx.cds_tstart + 3 * k + j, length, offset)
        for lo, hi in ((0, tx.cds_tstart), (tx.cds_tend, tx.length)):
            for _ in range(int(rng.poisson(UTR_READS_PER_NT * (hi - lo)))):
                length = int(rng.choice(lengths, p=weights))
                add(tx, int(rng.integers(lo, hi)), length, TRUE_OFFSETS[length])
    # antisense spliced reads across the first intron of every other transcript
    for tx in transcripts[::2]:
        donor_t = next(t for t in range(tx.length) if tx.to_genome(t) in (tx.exons[0][1] - 1,))
        for _ in range(5):
            add(tx, donor_t, 30, 15, sense=False)
    return reads


def _write_bam(path: Path, reads, sample_idx: int, rng) -> None:
    import pysam

    header = {"HD": {"VN": "1.6", "SO": "unsorted"}, "SQ": [{"SN": CHROM, "LN": CHROM_LEN}]}
    unsorted = path.with_suffix(".unsorted.bam")
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for i, r in enumerate(reads):
            records = [(r["blocks"], False)]
            if r["nh"] > 1:  # the same read placed again, as a secondary alignment
                start = int(rng.integers(0, CHROM_LEN - 100))
                records.append(([(start, start + r["length"])], True))
            for blocks, secondary in records:
                a = pysam.AlignedSegment(out.header)
                a.query_name = f"s{sample_idx}_r{i}"
                a.query_sequence = "A" * r["length"]
                a.query_qualities = pysam.qualitystring_to_array("I" * r["length"])
                a.flag = (16 if r["reverse"] else 0) | (256 if secondary else 0)
                a.reference_id = 0
                a.reference_start = blocks[0][0]
                a.mapping_quality = 255 if r["nh"] == 1 else 3
                a.cigartuples = _read_blocks_cigar(blocks)
                a.set_tag("NH", r["nh"])
                out.write(a)
    pysam.sort("-o", str(path), str(unsorted))
    pysam.index(str(path))
    unsorted.unlink()


def _write_track(path: Path, positions: Dict[int, int], shift: int = 0) -> None:
    import pyBigWig

    bw = pyBigWig.open(str(path), "w")
    bw.addHeader([(TRACK_CHROM, CHROM_LEN)])
    items = sorted((p + shift, float(c)) for p, c in positions.items())
    if items:
        starts = [p for p, _ in items]
        bw.addEntries(
            [TRACK_CHROM] * len(items),
            starts,
            ends=[p + 1 for p in starts],
            values=[c for _, c in items],
        )
    bw.close()


def build_dataset(root: Path, seed: int = 20260913) -> SyntheticDataset:
    """Generate the dataset under ``root`` and return its paths and truth."""
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)
    transcripts = _layout(rng)
    gtf = root / "synthetic.gtf"
    _write_gtf(gtf, transcripts)

    bams: List[Path] = []
    junction_truth: Dict[Tuple[int, int, int], Dict[str, int]] = {}
    psite_truth: Dict[int, Dict[int, int]] = {1: {}, -1: {}}
    for si, depth in enumerate(SAMPLE_DEPTHS):
        reads = _simulate_sample(rng, transcripts, depth, si)
        bam = root / f"sample{si}.bam"
        _write_bam(bam, reads, si, rng)
        bams.append(bam)
        for r in reads:
            if r["nh"] != 1 or not r["sense"]:
                continue
            blocks = r["blocks"]
            for b0, b1 in zip(blocks, blocks[1:]):
                key = (b0[1], b1[0], r["strand"])
                kind = "span_conf" if min(b0[1] - b0[0], b1[1] - b1[0]) >= 6 else "span_short"
                junction_truth.setdefault(key, {"span_conf": 0, "span_short": 0})[kind] += 1
            if si == 0:
                bucket = psite_truth[r["strand"]]
                bucket[r["psite"]] = bucket.get(r["psite"], 0) + 1

    bigwigs: Dict[str, Dict[str, Path]] = {}
    for name, shift in (("correct", 0), ("shifted", 1)):
        fwd, rev = root / f"psite_{name}.fwd.bw", root / f"psite_{name}.rev.bw"
        _write_track(fwd, psite_truth[1], shift)
        _write_track(rev, psite_truth[-1], -shift)  # 1 nt downstream on - is -1 genomic
        bigwigs[name] = {"forward": fwd, "reverse": rev}

    return SyntheticDataset(
        root=root,
        gtf=gtf,
        bams=bams,
        bigwigs=bigwigs,
        transcripts=transcripts,
        true_offsets=dict(TRUE_OFFSETS),
        noisy_length=NOISY_LENGTH,
        junction_truth=junction_truth,
        psite_truth=psite_truth,
    )
