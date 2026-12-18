"""Transcriptome-derived sequence candidate enumeration.

Enumerates complete start-to-stop candidate ORFs across all valid transcript
isoforms from a GTF and indexed genome FASTA.  No Ribo-seq coverage, caller
nominations, or annotation thresholds are consulted.

Output is partitioned by chromosome as structured Parquet tables
(``candidates/candidate_parts/chrom=<c>/part-NNNNNN.parquet``) with optional
genomic BED12 export (``candidates/bed12/<c>.bed12.gz``).
"""

from __future__ import annotations

import bisect
import gzip
import hashlib
import json
import re
from collections import Counter
from pathlib import Path
from typing import Any, Dict, Iterator, List, Optional, Sequence, Tuple

import polars as pl

START_DEFAULT: Tuple[str, ...] = ("ATG", "CTG", "GTG", "TTG", "ACG")
STOP_DEFAULT: Tuple[str, ...] = ("TAA", "TAG", "TGA")

_ATTR_RE = re.compile(r'([A-Za-z_][A-Za-z0-9_]*)\s+"([^"]*)"')
_MODEL_FEATURES = {"exon", "CDS", "start_codon", "stop_codon"}
_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")

CANDIDATE_SCHEMA: Dict[str, Any] = {
    "candidate_id": pl.Utf8,
    "transcript_id": pl.Utf8,
    "gene_id": pl.Utf8,
    "gene_name": pl.Utf8,
    "transcript_type": pl.Utf8,
    "transcript_biotype": pl.Utf8,
    "chrom": pl.Utf8,
    "strand": pl.Int64,
    "start_tx": pl.Int64,
    "stop_tx": pl.Int64,
    "start_codon": pl.Utf8,
    "stop_codon": pl.Utf8,
    "frame": pl.Int64,
    "orf_nt": pl.Int64,
    "block_count": pl.Int64,
    "spliced": pl.Boolean,
    "model_scope": pl.Utf8,
    "reference_cds_membership": pl.Utf8,
    "candidate_class": pl.Utf8,
    "chrom_start": pl.Int64,
    "chrom_end": pl.Int64,
    "block_starts": pl.List(pl.Int64),
    "block_ends": pl.List(pl.Int64),
    "annotation_version": pl.Utf8,
}


def sha256_path(path: Path) -> str:
    """Compute SHA-256 of a file using bounded-memory streaming reads."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def parse_gtf_attributes(text: str) -> dict[str, str]:
    """Parse standard quoted GTF attributes into a key-value mapping."""
    return {key: value for key, value in _ATTR_RE.findall(text)}


def _empty_model() -> dict[str, Any]:
    return {
        "exons": [],
        "cds": [],
        "cds_phases": [],
        "start_codon": [],
        "stop_codon": [],
        "gene_id": "",
        "gene_name": "",
        "transcript_type": "",
        "transcript_biotype": "",
        "strand": None,
    }


def _open_text(path: Path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open("r", encoding="utf-8")


def build_transcript_model_index(
    gtf_path: str | Path,
    out_dir: str | Path,
) -> dict[str, Any]:
    """Build a reusable per-chromosome Parquet transcript-model index from a GTF.

    Chromosomes need not be contiguous in the input GTF; rows are flushed per
    chromosome and appended if a chromosome reappears later in the file.
    """
    gtf = Path(gtf_path)
    out = Path(out_dir)
    if not gtf.is_file():
        raise FileNotFoundError(f"GTF not found: {gtf}")
    out.mkdir(parents=True, exist_ok=True)

    current: Optional[str] = None
    rows: list[dict[str, Any]] = []
    chrom_parts: dict[str, list[Path]] = {}

    def flush() -> None:
        nonlocal rows
        if current is None or not rows:
            rows = []
            return
        parts = chrom_parts.setdefault(current, [])
        part_path = out / f".tmp-chrom={current}-part-{len(parts):04d}.parquet"
        pl.DataFrame(rows).write_parquet(part_path)
        parts.append(part_path)
        rows = []

    with _open_text(gtf) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] not in _MODEL_FEATURES:
                continue
            chrom, _source, feature, start, end, _score, strand, phase_text, text = fields
            if chrom != current:
                flush()
                current = chrom
            attrs = parse_gtf_attributes(text)
            tx = attrs.get("transcript_id")
            if not tx:
                continue
            phase = int(phase_text) if phase_text in {"0", "1", "2"} else -1
            rows.append(
                {
                    "transcript_id": tx,
                    "gene_id": attrs.get("gene_id", ""),
                    "gene_name": attrs.get("gene_name", ""),
                    "transcript_type": attrs.get("transcript_type", ""),
                    "transcript_biotype": attrs.get("transcript_biotype", ""),
                    "feature": feature,
                    "start": int(start) - 1,
                    "end": int(end),
                    "strand": 1 if strand == "+" else (-1 if strand == "-" else 0),
                    "phase": phase,
                }
            )
    flush()

    summary: dict[str, Any] = {
        "schema": "translonscorer.transcript_model_index.v1",
        "gtf": str(gtf.resolve()),
        "gtf_sha256": sha256_path(gtf),
        "chromosomes": {},
    }
    for chrom, parts in sorted(chrom_parts.items()):
        target = out / f"chrom={chrom}.parquet"
        if len(parts) == 1:
            n_rows = int(pl.scan_parquet(parts[0]).select(pl.len()).collect().item())
            parts[0].replace(target)
        else:
            combined = pl.concat([pl.read_parquet(p) for p in parts], how="vertical")
            n_rows = combined.height
            combined.write_parquet(target)
            for p in parts:
                p.unlink(missing_ok=True)
        summary["chromosomes"][chrom] = {"rows": n_rows, "path": str(target.resolve())}

    manifest_path = out / "manifest.json"
    tmp_manifest = out / ".manifest.json.tmp"
    tmp_manifest.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    tmp_manifest.replace(manifest_path)
    return summary


def iter_gtf_chrom_models(
    gtf_path: Path, wanted: Optional[set[str]] = None
) -> Iterator[Tuple[str, dict[str, dict[str, Any]]]]:
    """Yield ``(chrom, models)`` while retaining only one chromosome in memory."""
    current: Optional[str] = None
    models: dict[str, dict[str, Any]] = {}
    seen: set[str] = set()

    def emit() -> Iterator[Tuple[str, dict[str, dict[str, Any]]]]:
        nonlocal models
        if current is not None and (wanted is None or current in wanted):
            yield current, models
        models = {}

    with _open_text(gtf_path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            chrom, _source, feature, start, end, _score, strand, phase_text, attrs_text = fields
            if current != chrom:
                if chrom in seen:
                    raise ValueError(
                        f"GTF chromosome {chrom!r} is not contiguous; sort the GTF by chromosome "
                        "or pre-index with `translonscorer index-transcript-models`"
                    )
                yield from emit()
                current = chrom
                seen.add(chrom)
            if wanted is not None and chrom not in wanted:
                continue
            if feature not in _MODEL_FEATURES:
                continue
            attrs = parse_gtf_attributes(attrs_text)
            tx = attrs.get("transcript_id")
            if not tx:
                continue
            model = models.setdefault(tx, _empty_model())
            model["strand"] = 1 if strand == "+" else (-1 if strand == "-" else 0)
            model["gene_id"] = attrs.get("gene_id", model["gene_id"])
            model["gene_name"] = attrs.get("gene_name", model["gene_name"])
            model["transcript_type"] = attrs.get("transcript_type", model["transcript_type"])
            model["transcript_biotype"] = attrs.get(
                "transcript_biotype", model["transcript_biotype"]
            )
            interval = (int(start) - 1, int(end))
            key = {"exon": "exons", "CDS": "cds"}.get(feature, feature)
            model[key].append(interval)
            if feature == "CDS":
                phase = int(phase_text) if phase_text in {"0", "1", "2"} else -1
                model["cds_phases"].append((interval, phase))
    yield from emit()


def iter_index_chrom_models(
    index_dir: Path, wanted: Optional[set[str]] = None
) -> Iterator[Tuple[str, dict[str, dict[str, Any]]]]:
    """Yield ``(chrom, models)`` from a prebuilt transcript-model index."""
    for path in sorted(index_dir.glob("chrom=*.parquet")):
        chrom = path.name[len("chrom=") : -len(".parquet")]
        if wanted is not None and chrom not in wanted:
            continue
        models: dict[str, dict[str, Any]] = {}
        frame = pl.read_parquet(path)
        has_phase = "phase" in frame.columns
        for row in frame.iter_rows(named=True):
            tx = row["transcript_id"]
            model = models.setdefault(tx, _empty_model())
            model["strand"] = int(row["strand"])
            for key in ("gene_id", "gene_name", "transcript_type", "transcript_biotype"):
                model[key] = row[key] or model[key]
            feature = row["feature"]
            interval = (int(row["start"]), int(row["end"]))
            key = {"exon": "exons", "CDS": "cds"}.get(feature, feature)
            model[key].append(interval)
            if feature == "CDS":
                phase = int(row["phase"]) if has_phase and row["phase"] is not None else -1
                model["cds_phases"].append((interval, phase))
        yield chrom, models


def revcomp(sequence: str) -> str:
    """Reverse complement a DNA sequence."""
    return sequence.translate(_COMPLEMENT)[::-1]


def ordered_intervals(model: dict[str, Any], key: str) -> List[Tuple[int, int]]:
    """Deduplicate and order intervals 5'→3' in transcription direction."""
    intervals = sorted(set(model[key]))
    return intervals if model["strand"] == 1 else list(reversed(intervals))


def _has_overlapping_intervals(intervals: List[Tuple[int, int]]) -> bool:
    genomic = sorted(intervals)
    for idx in range(1, len(genomic)):
        if genomic[idx][0] < genomic[idx - 1][1]:
            return True
    return False


def transcript_sequence(
    genome,
    chrom: str,
    model: dict[str, Any],
    exons: List[Tuple[int, int]],
    reference_sequence: Optional[str] = None,
) -> str:
    """Extract the spliced 5'→3' transcript sequence."""
    pieces = [
        (
            reference_sequence[start:end]
            if reference_sequence is not None
            else genome.fetch(chrom, start, end)
        ).upper()
        for start, end in exons
    ]
    if model["strand"] == -1:
        pieces = [revcomp(piece) for piece in pieces]
    return "".join(pieces)


def tx_position_for_genomic_interval(
    interval: Tuple[int, int], exons: List[Tuple[int, int]], strand: int
) -> Optional[int]:
    """Return 0-based transcript offset of the 5'-most base of ``interval``."""
    start, end = interval
    offset = 0
    for exon_start, exon_end in exons:
        overlap_start = max(start, exon_start)
        overlap_end = min(end, exon_end)
        if overlap_end > overlap_start:
            if strand == 1:
                return offset + overlap_start - exon_start
            return offset + exon_end - overlap_end
        offset += exon_end - exon_start
    return None


def reference_coordinates(
    model: dict[str, Any],
    exons: List[Tuple[int, int]],
    *,
    sequence: Optional[str] = None,
    stops: Sequence[str] = STOP_DEFAULT,
) -> Tuple[Optional[int], Optional[int]]:
    """Return ``(ref_start_tx, ref_stop_tx)`` for a transcript's annotated CDS.

    When explicit ``stop_codon`` features exist in the GTF, ``ref_stop_tx`` is
    projected directly from them.  When ``stop_codon`` features are absent,
    ``ref_stop_tx`` is placed relative to ``ref_start_tx + cds_length`` (checking
    whether the CDS includes or excludes the terminal stop codon when ``sequence``
    is supplied, rather than using CDS-relative coordinates).  Incomplete 5' CDSs
    with non-zero GTF phase return ``(None, None)``.
    """
    cds = ordered_intervals(model, "cds")
    if not cds:
        return None, None

    # Check if the 5'-most CDS block carries a non-zero GTF phase (incomplete 5' CDS)
    first_cds = cds[0]
    phase_by_iv = dict(model.get("cds_phases", ()))
    first_phase = phase_by_iv.get(first_cds, 0)
    if first_phase in (1, 2):
        return None, None

    ref_start = tx_position_for_genomic_interval(first_cds, exons, model["strand"])
    if ref_start is None:
        return None, None

    stop_features = ordered_intervals(model, "stop_codon")
    if stop_features:
        ref_stop = tx_position_for_genomic_interval(stop_features[0], exons, model["strand"])
        return ref_start, ref_stop

    cds_length = sum(end - start for start, end in cds)
    cds_end_tx = ref_start + cds_length
    stop_set = set(stops)
    if sequence is not None:
        # Standard GENCODE/Ensembl GTF: CDS excludes the 3-nt stop codon
        if cds_end_tx + 3 <= len(sequence) and sequence[cds_end_tx : cds_end_tx + 3] in stop_set:
            return ref_start, cds_end_tx
        # Alternative GTF convention: CDS includes the 3-nt stop codon
        if cds_length >= 3 and sequence[cds_end_tx - 3 : cds_end_tx] in stop_set:
            return ref_start, cds_end_tx - 3
        return ref_start, None
    return ref_start, max(ref_start, cds_end_tx - 3)


def project_interval(
    start_tx: int, end_tx: int, exons: List[Tuple[int, int]], strand: int
) -> List[Tuple[int, int]]:
    """Project a 0-based half-open transcript interval back to genomic exon blocks."""
    blocks: List[Tuple[int, int]] = []
    offset = 0
    for exon_start, exon_end in exons:
        exon_len = exon_end - exon_start
        left = max(start_tx, offset)
        right = min(end_tx, offset + exon_len)
        if right > left:
            local_left = left - offset
            local_right = right - offset
            if strand == 1:
                blocks.append((exon_start + local_left, exon_start + local_right))
            else:
                blocks.append((exon_end - local_right, exon_end - local_left))
        offset += exon_len
    return blocks


def candidate_class(
    start_tx: int, stop_tx: int, ref_start: Optional[int], ref_stop: Optional[int]
) -> str:
    """Classify a candidate ORF relative to the host transcript's annotated CDS."""
    if ref_start is None or ref_stop is None:
        return "reference_membership_unknown"
    if start_tx == ref_start and stop_tx == ref_stop:
        return "reference_cds"
    if stop_tx == ref_stop:
        return "alternative_start_same_stop"
    if start_tx < ref_start:
        return "upstream_orf"
    if start_tx < ref_stop:
        return "internal_orf"
    return "downstream_orf"


def candidate_id(
    annotation_version: str,
    tx: str,
    chrom: str,
    strand: int,
    start_tx: int,
    stop_tx: int,
    start_codon: str,
    stop_codon: str,
    blocks: List[Tuple[int, int]],
) -> str:
    """Deterministic version-scoped candidate identifier."""
    key = "|".join(
        [
            annotation_version,
            tx,
            chrom,
            str(strand),
            str(start_tx),
            str(stop_tx),
            start_codon,
            stop_codon,
            ";".join(f"{a}-{b}" for a, b in blocks),
        ]
    )
    return "seqorf_" + hashlib.sha256(key.encode("utf-8")).hexdigest()[:24]


def enumerate_model(
    chrom: str,
    tx: str,
    model: dict[str, Any],
    genome,
    starts: Tuple[str, ...],
    stops: Tuple[str, ...],
    annotation_version: str,
    reference_sequence: Optional[str] = None,
) -> Tuple[List[dict[str, Any]], str]:
    """Enumerate all complete start-to-first-in-frame-stop candidates on one transcript."""
    exons = ordered_intervals(model, "exons")
    model_scope = "exon_transcript"
    if not exons:
        exons = ordered_intervals(model, "cds")
        model_scope = "cds_only_fallback"
    if not exons or model["strand"] not in (-1, 1):
        return [], "invalid_model"
    if _has_overlapping_intervals(exons):
        return [], "overlapping_exons"

    sequence = transcript_sequence(genome, chrom, model, exons, reference_sequence)
    if len(sequence) < 6:
        return [], "short_model"

    stop_by_mod: dict[int, list[int]] = {0: [], 1: [], 2: []}
    for stop in stops:
        cursor = sequence.find(stop)
        while cursor >= 0:
            stop_by_mod[cursor % 3].append(cursor)
            cursor = sequence.find(stop, cursor + 1)
    for positions in stop_by_mod.values():
        positions.sort()

    ref_start, ref_stop = reference_coordinates(model, exons, sequence=sequence, stops=stops)
    start_positions: list[tuple[int, str]] = []
    for start in starts:
        cursor = sequence.find(start)
        while cursor >= 0:
            start_positions.append((cursor, start))
            cursor = sequence.find(start, cursor + 1)
    start_positions.sort()

    out: List[dict[str, Any]] = []
    for start_tx, start_codon in start_positions:
        choices = stop_by_mod[start_tx % 3]
        idx = bisect.bisect_right(choices, start_tx)
        if idx >= len(choices):
            continue
        stop_tx = choices[idx]
        stop_codon = sequence[stop_tx : stop_tx + 3]
        blocks = project_interval(start_tx, stop_tx + 3, exons, model["strand"])
        if not blocks:
            continue
        cid = candidate_id(
            annotation_version,
            tx,
            chrom,
            model["strand"],
            start_tx,
            stop_tx,
            start_codon,
            stop_codon,
            blocks,
        )
        genomic_blocks = sorted(blocks)
        chrom_start = genomic_blocks[0][0]
        chrom_end = genomic_blocks[-1][1]
        out.append(
            {
                "candidate_id": cid,
                "transcript_id": tx,
                "gene_id": model["gene_id"],
                "gene_name": model["gene_name"],
                "transcript_type": model["transcript_type"],
                "transcript_biotype": model["transcript_biotype"],
                "chrom": chrom,
                "strand": model["strand"],
                "start_tx": start_tx,
                "stop_tx": stop_tx,
                "start_codon": start_codon,
                "stop_codon": stop_codon,
                "frame": start_tx % 3,
                "orf_nt": stop_tx + 3 - start_tx,
                "block_count": len(genomic_blocks),
                "spliced": len(genomic_blocks) > 1,
                "model_scope": model_scope,
                "reference_cds_membership": (
                    "yes"
                    if ref_start is not None
                    and ref_stop is not None
                    and start_tx == ref_start
                    and stop_tx == ref_stop
                    else "no" if ref_start is not None and ref_stop is not None else "unknown"
                ),
                "candidate_class": candidate_class(start_tx, stop_tx, ref_start, ref_stop),
                "chrom_start": chrom_start,
                "chrom_end": chrom_end,
                "blocks": genomic_blocks,
                "annotation_version": annotation_version,
            }
        )
    return out, "ok"


def bed12_line(row: dict[str, Any]) -> str:
    """Format one candidate dict as a genomic BED12 record."""
    blocks = row["blocks"]
    chrom_start = row["chrom_start"]
    sizes = ",".join(str(end - start) for start, end in blocks) + ","
    starts = ",".join(str(start - chrom_start) for start, _end in blocks) + ","
    return "\t".join(
        [
            row["chrom"],
            str(chrom_start),
            str(row["chrom_end"]),
            row["candidate_id"],
            "0",
            "+" if row["strand"] == 1 else "-",
            str(chrom_start),
            str(row["chrom_end"]),
            "0",
            str(len(blocks)),
            sizes,
            starts,
        ]
    )


def _write_candidate_part(rows: List[dict[str, Any]], path: Path) -> None:
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    serialised = []
    for row in rows:
        item = {key: value for key, value in row.items() if key != "blocks"}
        item["block_starts"] = [start for start, _end in row["blocks"]]
        item["block_ends"] = [end for _start, end in row["blocks"]]
        serialised.append(item)
    pl.from_dicts(serialised, schema=CANDIDATE_SCHEMA).write_parquet(path)


def generate_sequence_candidates(
    gtf_path: str | Path,
    genome_fasta: str | Path,
    out_dir: str | Path,
    *,
    annotation_version: str,
    model_index: Optional[str | Path] = None,
    start_codons: Sequence[str] = START_DEFAULT,
    stop_codons: Sequence[str] = STOP_DEFAULT,
    chroms: Optional[Sequence[str]] = None,
    part_size: int = 100_000,
    write_bed12: bool = False,
    summary_only: bool = False,
    gtf_sha256: Optional[str] = None,
    genome_fasta_sha256: Optional[str] = None,
) -> dict[str, Any]:
    """Generate a chromosome-partitioned sequence-derived candidate store.

    Requires an existing ``.fai`` index beside ``genome_fasta``; never creates
    index files beside the user's reference genome.
    """
    import pysam

    gtf = Path(gtf_path)
    fasta = Path(genome_fasta)
    out = Path(out_dir)
    index_path = Path(model_index) if model_index is not None else None
    if not gtf.is_file():
        raise FileNotFoundError(f"GTF not found: {gtf}")
    if not fasta.is_file():
        raise FileNotFoundError(f"Genome FASTA not found: {fasta}")
    if index_path is not None and not index_path.is_dir():
        raise FileNotFoundError(f"Transcript model index directory not found: {index_path}")
    if not Path(str(fasta) + ".fai").is_file():
        raise FileNotFoundError(
            f"missing FASTA index {fasta}.fai; create it in a staging/cache copy, "
            "not beside the reference"
        )
    if part_size <= 0:
        raise ValueError("part_size must be a positive integer")

    starts = tuple(x.strip().upper() for x in start_codons if x.strip())
    stops = tuple(x.strip().upper() for x in stop_codons if x.strip())
    wanted = set(chroms) if chroms else None

    if not summary_only:
        (out / "candidates" / "candidate_parts").mkdir(parents=True, exist_ok=True)
        if write_bed12:
            (out / "candidates" / "bed12").mkdir(parents=True, exist_ok=True)

    summary: dict[str, Any] = {
        "schema": "translonscorer.sequence_candidates.v1",
        "annotation_version": annotation_version,
        "gtf": str(gtf.resolve()),
        "genome_fasta": str(fasta.resolve()),
        "gtf_sha256": gtf_sha256 or sha256_path(gtf),
        "genome_fasta_sha256": genome_fasta_sha256 or sha256_path(fasta),
        "start_codons": list(starts),
        "stop_codons": list(stops),
        "no_length_cutoff": True,
        "stop_required": True,
        "write_bed12": bool(write_bed12),
        "chromosomes": {},
    }

    genome = pysam.FastaFile(str(fasta))
    try:
        refs = set(genome.references)
        model_iterator = (
            iter_index_chrom_models(index_path, wanted)
            if index_path is not None
            else iter_gtf_chrom_models(gtf, wanted)
        )
        for chrom, models in model_iterator:
            if chrom not in refs:
                summary["chromosomes"][chrom] = {
                    "status": "missing_genome_contig",
                    "models": len(models),
                }
                continue
            counts: Counter = Counter()
            rows: List[dict[str, Any]] = []
            part = 0
            reference_sequence = genome.fetch(chrom).upper()
            bed_handle = (
                gzip.open(out / "candidates" / "bed12" / f"{chrom}.bed12.gz", "wt")
                if (not summary_only and write_bed12)
                else None
            )
            try:
                for tx, model in models.items():
                    generated, status = enumerate_model(
                        chrom,
                        tx,
                        model,
                        genome,
                        starts,
                        stops,
                        annotation_version,
                        reference_sequence,
                    )
                    counts[status] += 1
                    for row in generated:
                        counts["candidates"] += 1
                        counts[f"start:{row['start_codon']}"] += 1
                        counts[f"class:{row['candidate_class']}"] += 1
                        counts["spliced" if row["spliced"] else "unspliced"] += 1
                        if summary_only:
                            continue
                        if bed_handle is not None:
                            bed_handle.write(bed12_line(row) + "\n")
                        rows.append(row)
                        if len(rows) >= part_size:
                            _write_candidate_part(
                                rows,
                                out
                                / "candidates"
                                / "candidate_parts"
                                / f"chrom={chrom}"
                                / f"part-{part:06d}.parquet",
                            )
                            part += 1
                            rows = []
                if not summary_only and rows:
                    _write_candidate_part(
                        rows,
                        out
                        / "candidates"
                        / "candidate_parts"
                        / f"chrom={chrom}"
                        / f"part-{part:06d}.parquet",
                    )
            finally:
                if bed_handle is not None:
                    bed_handle.close()
            summary["chromosomes"][chrom] = dict(counts)
    finally:
        genome.close()

    out.mkdir(parents=True, exist_ok=True)
    summary_path = out / "candidate_generation_summary.json"
    tmp_summary = out / ".candidate_generation_summary.json.tmp"
    tmp_summary.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    tmp_summary.replace(summary_path)
    return summary
