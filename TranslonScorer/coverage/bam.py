"""BamSetProvider — per-BAM/per-read-length offset calibration + P/A coverage.

Architecture contract (non-negotiable)
---------------------------------------
1. Offsets are calibrated ONCE per BAM per read-length from whole-sample
   evidence, before any locus profile is built.  `_calibrate_offsets` is
   called lazily and its result cached; downstream `coverage()` calls reuse
   the cached offset table without recomputing.
2. Profile generation is then pure: reads + offset table + site → positions.
   Offsets are applied per read by `coverage.psite_profile.site_position`;
   read lengths without a calibrated offset are skipped, never defaulted.
3. A-site = P-site + 3 nt by default unless the offset table specifies a
   distinct A-site column (future extension).
4. Unique mappers by default; multimappers recorded in mappability_ledger.

Dependencies
------------
pysam   — BAM reading (CIGAR, fetch)
oxbow   — optional faster reader (falls back to pysam when unavailable)
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple, Union

import numpy as np
import polars as pl

from TranslonScorer.coverage.base import (
    MAPPABILITY_LEDGER_SCHEMA,
    ProviderReadError,
    file_identity,
)
from TranslonScorer.coverage.psite_profile import site_position
from TranslonScorer.io.bam import cigar_blocks, is_unique
from TranslonScorer.io.junctions import JunctionReadPolicy, junction_reads
from TranslonScorer.model import OffsetParams, Region
from TranslonScorer.offsets import (
    frame_consistent_offsets,
    length_frame_qc,
    make_offset_table,
    plausible_offset_range,
    start_codon_offsets,
    usable_read_length,
)
from TranslonScorer.scoring.primitives import abs_frame
from TranslonScorer.utils.chrom import resolve_chrom
from TranslonScorer.utils.logging import log_warning
from TranslonScorer.utils.narrow import as_int

PathLike = Union[str, Path]

# How much of the absolute codon register each calibration source establishes.
_REGISTER = {
    "metagene_start_codons": "calibrated",
    "frame_consistency": "ambiguous_mod3",
    "file": "supplied",
    "global": "assumed",
}


class BamSetProvider:
    """Coverage provider backed by 1–N genome (or transcriptome→genome) BAMs.

    Per-BAM per-read-length P-site offsets are calibrated once from the whole
    sample before any locus profile is built.  The calibrated table is cached;
    all subsequent `coverage()` calls reuse it.

    Parameters
    ----------
    bams        : list of BAM paths (genome or transcriptome; see transcriptome param).
    exon_df     : exon annotation DataFrame required for transcriptome→genome
                  projection.  Required when transcriptome=True.
    offsets     : OffsetParams controlling how offsets are calibrated.
    multimap    : "unique" (default) — exclude multimappers from counts;
                  "all" — include all alignments (use with care).
    transcriptome : True if BAMs are transcriptome-mapped (reads projected to
                   genome coordinates via exon_df before profiling).
    sample_names  : optional list of sample names (one per BAM in order).
    start_codons  : (chrom, first-nt position, strand) of ANNOTATED start codons
                    for metagene calibration — never the candidates under test.
    calibration_blocks : reference blocks (chrom, start, end, strand, phase) of
                    known frame (annotated CDS, or the longest candidate
                    elongation events) for frame-consistency calibration and
                    per-read-length QC.
    """

    capabilities = frozenset({"coverage", "strand", "read_length", "junctions"})
    signal_unit = "raw_count"

    def __init__(
        self,
        bams: List[PathLike],
        *,
        exon_df: Optional[pl.DataFrame] = None,
        offsets: OffsetParams = OffsetParams(),
        multimap: str = "unique",
        transcriptome: bool = False,
        sample_names: Optional[List[str]] = None,
        start_codons: Optional[List[Tuple[str, int, int]]] = None,
        calibration_blocks: Optional[pl.DataFrame] = None,
    ) -> None:
        self._bams = [Path(b) for b in bams]
        self._exon_df = exon_df
        self._offset_params = offsets
        self._multimap = multimap
        self._transcriptome = transcriptome
        # (chrom, first-nt genomic pos, strand∈{1,-1}) of annotated start codons,
        # whole-sample evidence for metagene offset calibration. Required only
        # when offsets.method == "metagene".
        self._start_codons = start_codons or []
        self._calibration_blocks = calibration_blocks
        self._offset_report: Optional[dict] = None
        if transcriptome and exon_df is None:
            raise ValueError(
                "transcriptome=True requires exon_df (transcript→genome exon "
                "structure with columns tran_id, chr, strand, start, stop, tran_start)."
            )
        # Lazily-built {tran_id: ExonModel} for transcriptome→genome projection.
        self._exon_index: Optional[dict] = None
        self._sample_names = sample_names or [Path(b).stem for b in bams]
        if len(self._sample_names) != len(self._bams):
            raise ValueError(
                f"sample_names length ({len(self._sample_names)}) must match "
                f"bams length ({len(self._bams)})"
            )
        # Per-BAM offset tables: {bam_path: {read_length: p_offset}}
        # Populated lazily by _calibrate_offsets; NOT re-derived per locus.
        self._offset_tables: Optional[Dict[Path, Dict[int, int]]] = None

    # ------------------------------------------------------------------
    # Offset calibration (lazy, cached, whole-sample)
    # ------------------------------------------------------------------

    def _calibrate_offsets(self) -> Dict[Path, Dict[int, int]]:
        """Calibrate per-BAM per-read-length P-site offsets once, then QC them.

        ``metagene``: from the 5' ends of reads around ANNOTATED start codons
        (``start_codons``, from a calibration GTF) when given; otherwise the
        offset that puts the most reads in frame over ``calibration_blocks``
        (frame consistency — fixes the offset modulo 3, not the absolute codon
        register, and the report says so). ``file``: per-length CSV.
        ``global``: one flat offset for every usable length, logged, because a
        flat offset degrades frame-resolved evidence.

        Then, when ``calibration_blocks`` are available, a read length is kept
        only if its reads land in frame at its chosen offset (per-length QC).
        There is no silent fallback: a length without evidence is excluded, not
        given a flat offset, and no usable length at all is an error.

        Offsets come from whole-sample evidence, never from locus profiles or
        scoring regions. The outcome is recorded by :meth:`offset_report`.
        """
        if self._offset_tables is not None:
            return self._offset_tables

        p = self._offset_params
        tables: Dict[Path, Dict[int, int]] = {}
        per_bam: Dict[str, dict] = {}
        for bam_path in self._bams:
            hist = None
            register: Optional[List[Dict[str, object]]] = None
            if p.method == "metagene":
                if self._transcriptome:
                    raise ValueError(
                        "metagene offsets are calibrated from genome-aligned reads; for "
                        "transcriptome-aligned BAMs pass per-length offsets "
                        "(--offset-method file) or a flat offset (--offset-method global) "
                        "explicitly"
                    )
                if self._start_codons:
                    if self._calibration_blocks is not None:
                        hist = self._frame_histogram(bam_path, self._calibration_blocks)
                    table, register = start_codon_offsets(
                        self._build_metagene_histogram(bam_path), p, frame_hist=hist
                    )
                    source = "metagene_start_codons"
                elif self._calibration_blocks is not None:
                    hist = self._frame_histogram(bam_path, self._calibration_blocks)
                    table = frame_consistent_offsets(hist, p)
                    source = "frame_consistency"
                else:
                    raise ValueError(
                        "metagene offsets need annotated start codons (--calibration-gtf) "
                        "or reference blocks of known frame to calibrate against"
                    )
            else:
                if p.method == "global":
                    log_warning(
                        f"flat P-site offset {p.global_offset} for every read length of "
                        f"{bam_path.name}: frame-resolved evidence is only as good as that "
                        f"single offset"
                    )
                table = make_offset_table(p)
                source = p.method

            qc = None
            if self._calibration_blocks is not None and not self._transcriptome:
                if hist is None:
                    hist = self._frame_histogram(bam_path, self._calibration_blocks)
                qc = length_frame_qc(hist, table, p)
                table = {as_int(r["read_length"]): as_int(r["offset"]) for r in qc if r["kept"]}
            if not table:
                raise ValueError(
                    f"no usable read length for {bam_path}: calibration ({source}) found no "
                    f"length with an offset whose reads land in frame. Check the offset "
                    f"method, the calibration reference and the library."
                )
            tables[bam_path] = table
            absolute_register = _REGISTER[source]
            if register is not None:
                kinds = {str(r["register"]) for r in register if as_int(r["read_length"]) in table}
                if "unresolved" in kinds:
                    absolute_register = "unresolved"
                elif "neighbouring_lengths" in kinds:
                    absolute_register = "calibrated_with_neighbouring_lengths"
            per_bam[str(bam_path)] = {
                "source": source,
                "absolute_register": absolute_register,
                "offsets": {str(k): v for k, v in sorted(table.items())},
                "length_qc": qc,
                "register": register,
            }

        self._offset_tables = tables
        self._offset_report = {"method": p.method, "per_bam": per_bam}
        return self._offset_tables

    def offset_report(self) -> dict:
        """What calibration did, per BAM: its source, whether the absolute codon
        register was calibrated, the offset table and per-length QC. Calibrates
        first if needed; written to the store as provenance."""
        self._calibrate_offsets()
        return self._offset_report or {"method": self._offset_params.method, "per_bam": {}}

    def _frame_histogram(
        self, bam_path: Path, blocks: pl.DataFrame
    ) -> Dict[Tuple[int, int], Tuple[float, float]]:
        """Reads over reference blocks of known frame, per (read length,
        candidate offset): reads whose P-site lands in frame, and reads whose
        P-site lands inside the block. Unique, primary, sense-strand reads of
        usable lengths only, over the longest ``max_calibration_blocks`` blocks."""
        import pysam

        p = self._offset_params
        chosen = (
            blocks.with_columns((pl.col("end") - pl.col("start")).alias("_len"))
            .filter(pl.col("_len") >= 90)
            .sort("_len", descending=True)
            .head(p.max_calibration_blocks)
        )
        acc: Dict[Tuple[int, int], List[float]] = {}
        with pysam.AlignmentFile(str(bam_path), "rb") as bam:
            refs = set(bam.references)
            for chrom, start, end, strand, phase in chosen.select(
                ["chrom", "start", "end", "strand", "phase"]
            ).iter_rows():
                fc = resolve_chrom(str(chrom), refs)
                if fc is None:
                    continue
                expected = abs_frame(int(phase), int(strand))
                five: List[int] = []
                lengths: List[int] = []
                for rec in bam.fetch(fc, int(start), int(end)):
                    if rec.is_unmapped or rec.is_secondary or rec.is_supplementary:
                        continue
                    if self._multimap == "unique" and not is_unique(rec):
                        continue
                    if (-1 if rec.is_reverse else 1) != int(strand):
                        continue
                    length = rec.query_length or 0
                    if rec.reference_end is None or not usable_read_length(length, p):
                        continue
                    five.append(rec.reference_end - 1 if rec.is_reverse else rec.reference_start)
                    lengths.append(length)
                if not five:
                    continue
                five_arr = np.asarray(five, dtype=np.int64)
                len_arr = np.asarray(lengths, dtype=np.int64)
                for length in np.unique(len_arr):
                    ends5 = five_arr[len_arr == length]
                    lo, hi = plausible_offset_range(int(length), p)
                    for off in range(lo, hi + 1):
                        psite = ends5 + off if strand > 0 else ends5 - off
                        inside = (psite >= start) & (psite < end)
                        total = float(inside.sum())
                        if not total:
                            continue
                        in_frame = float((psite[inside] % 3 == expected).sum())
                        slot = acc.setdefault((int(length), off), [0.0, 0.0])
                        slot[0] += in_frame
                        slot[1] += total
        return {k: (v[0], v[1]) for k, v in acc.items()}

    def _build_metagene_histogram(self, bam_path: Path) -> pl.DataFrame:
        """Whole-BAM 5′-end metagene around annotated start codons.

        For each start codon, unique reads in a window contribute one count at
        (read_length, rel_pos) where rel_pos = candidate P-site offset = signed
        5′→3′ distance from the read's 5′ end to the start codon's first nt.
        Returns (read_length, rel_pos, count) — input to `metagene_offsets`.
        """
        import pysam

        counts: Dict[Tuple[int, int], float] = {}
        win = self._offset_params.offset_max + self._offset_params.max_read_len
        with pysam.AlignmentFile(str(bam_path), "rb") as bam:
            refs = set(bam.references)
            for chrom, spos, strand in self._start_codons:
                fc = resolve_chrom(chrom, refs)
                if fc is None:
                    continue
                for rec in bam.fetch(fc, max(0, spos - win), spos + win):
                    if rec.is_unmapped or rec.is_secondary or rec.is_supplementary:
                        continue
                    if self._multimap == "unique" and not is_unique(rec):
                        continue
                    if (-1 if rec.is_reverse else 1) != int(strand):
                        continue
                    length = rec.query_length or 0
                    if length == 0 or rec.reference_end is None:
                        continue
                    if strand > 0:
                        rel = spos - rec.reference_start  # 5′=ref_start
                    else:
                        rel = (rec.reference_end - 1) - spos  # 5′=ref_end-1
                    counts[(length, rel)] = counts.get((length, rel), 0.0) + 1.0
        if not counts:
            return pl.DataFrame(
                schema={"read_length": pl.Int64, "rel_pos": pl.Int64, "count": pl.Float64}
            )
        return pl.DataFrame(
            [{"read_length": L, "rel_pos": r, "count": c} for (L, r), c in counts.items()],
            schema={"read_length": pl.Int64, "rel_pos": pl.Int64, "count": pl.Float64},
        )

    # ------------------------------------------------------------------
    # CoverageProvider / SupportsSites
    # ------------------------------------------------------------------

    def coverage(
        self,
        regions: List[Region],
        *,
        site: str = "A",
        by_sample: bool = False,
    ) -> pl.DataFrame:
        """Return per-position P/A-site coverage over genomic regions.

        Offsets are calibrated (once, cached) before the first call.
        Reads are fetched per-region via pysam; the offset table maps each
        read length to its P-site position; A = P + 3 nt.

        Parameters
        ----------
        regions   : Region(chrom, start, end) list — genomic coordinates.
        site      : "A" (elongation/term, default) or "P" (initiation).
        by_sample : False → aggregate; True → per-sample rows.

        Returns
        -------
        DataFrame with columns pos, count[, sample_id].
        """
        if site not in {"P", "A"}:
            raise ValueError(f"site must be 'P' or 'A', got {site!r}")

        try:
            import pysam
        except ImportError as exc:
            raise ImportError(
                "pysam is required for BamSetProvider.coverage(). "
                "Install with: pip install pysam"
            ) from exc

        offset_tables = self._calibrate_offsets()
        rows: List[dict] = []

        for bam_path, sample_id in zip(self._bams, self._sample_names):
            table = offset_tables[bam_path]
            if self._transcriptome:
                rows.extend(
                    self._transcriptome_rows(pysam, bam_path, sample_id, table, regions, site)
                )
                continue
            bam_rows: List[dict] = []
            try:
                with pysam.AlignmentFile(str(bam_path), "rb") as bam:
                    refs = set(bam.references)
                    seen_alignments = set()
                    for region in regions:
                        chrom = resolve_chrom(region.chrom, refs)
                        if chrom is None:
                            continue
                        for rec in bam.fetch(chrom, region.start, region.end):
                            if rec.is_unmapped or rec.is_secondary or rec.is_supplementary:
                                continue
                            if self._multimap == "unique" and not is_unique(rec):
                                continue
                            # Padded event windows can overlap.  pysam returns
                            # an alignment once for every overlapping fetch, so
                            # the same read would otherwise be counted twice
                            # when event batches split those windows.  Include
                            # alignment coordinates/orientation rather than
                            # query name alone because paired reads share a
                            # name but are distinct observations.
                            alignment_key = (
                                rec.query_name,
                                rec.reference_start,
                                rec.reference_end,
                                bool(rec.is_reverse),
                                rec.flag,
                            )
                            if alignment_key in seen_alignments:
                                continue
                            seen_alignments.add(alignment_key)
                            length = rec.query_length or 0
                            if length == 0 or rec.reference_end is None:
                                continue
                            p_offset = table.get(length)
                            if p_offset is None:
                                continue  # length excluded by calibration or QC
                            strand, pos = site_position(
                                rec.reference_start,
                                rec.reference_end,
                                rec.is_reverse,
                                p_offset,
                                site,
                            )
                            bam_rows.append(
                                {"sample_id": sample_id, "strand": strand, "pos": pos, "count": 1.0}
                            )
            except (OSError, ValueError) as exc:
                raise ProviderReadError(f"failed reading BAM {bam_path}: {exc}") from exc

            rows.extend(bam_rows)

        if not rows:
            schema: Dict[str, type] = {"strand": pl.Int64, "pos": pl.Int64, "count": pl.Float64}
            if by_sample:
                schema["sample_id"] = pl.Utf8
            return pl.DataFrame(schema=schema)

        df = pl.DataFrame(
            rows,
            schema={"sample_id": pl.Utf8, "strand": pl.Int64, "pos": pl.Int64, "count": pl.Float64},
        )
        keys = ["sample_id", "strand", "pos"] if by_sample else ["strand", "pos"]
        return df.group_by(keys).agg(pl.col("count").sum()).sort(keys)

    def _transcriptome_rows(
        self,
        pysam,
        bam_path,
        sample_id,
        table,
        regions,
        site,
    ) -> List[dict]:
        """Project transcriptome-aligned reads to genome P/A-site rows.

        Each read's alignments (one per isoform hit) are projected to genomic
        coordinates; isoform multimappers that converge on a single genomic site
        (shared exon) count once, divergent ones are dropped under
        multimap="unique" or split fractionally under "all".
        """
        from collections import defaultdict

        from TranslonScorer.coverage.transcriptome import (
            build_exon_index,
            project_to_genome,
        )

        if self._exon_index is None:
            assert self._exon_df is not None  # guaranteed by __init__ guard
            self._exon_index = build_exon_index(self._exon_df)
        index = self._exon_index
        a_shift = 3 if site == "A" else 0

        # Collect per-read alignments: qname -> list of (tran_id, tran_start, length)
        per_read: Dict[str, list] = defaultdict(list)
        try:
            with pysam.AlignmentFile(str(bam_path), "rb") as bam:
                for rec in bam.fetch(until_eof=True):
                    if rec.is_unmapped or rec.is_secondary or rec.is_supplementary:
                        continue
                    tran_id = rec.reference_name
                    if tran_id not in index:
                        continue
                    length = rec.query_length or 0
                    if length == 0:
                        continue
                    per_read[rec.query_name].append((tran_id, int(rec.reference_start), length))
        except (OSError, ValueError) as exc:
            raise ProviderReadError(f"failed reading BAM {bam_path}: {exc}") from exc

        # Region membership test (genomic span, chrom-aware).
        def _in_regions(chrom: str, pos: int) -> bool:
            for r in regions:
                if r.chrom == chrom and r.start <= pos < r.end:
                    return True
            return False

        out: List[dict] = []
        for _qname, aligns in per_read.items():
            # Project EVERY alignment first; multimapper resolution must see all
            # genomic destinations, not just those inside the requested regions.
            sites: Dict[Tuple[str, int, int], None] = {}
            for tran_id, tstart, length in aligns:
                model = index[tran_id]
                p_offset = table.get(length)
                if p_offset is None:
                    continue  # length excluded by calibration or QC
                tc = tstart + p_offset + a_shift
                proj = project_to_genome(model, tc)
                if proj is None:
                    continue
                strand, gpos = proj
                sites[(model.chrom, strand, gpos)] = None
            if not sites:
                continue
            if len(sites) == 1:
                weight = 1.0
            elif self._multimap == "unique":
                continue  # genuine genomic multimapper
            else:
                weight = 1.0 / len(sites)
            for chrom, strand, gpos in sites:
                if _in_regions(chrom, gpos):
                    out.append(
                        {"sample_id": sample_id, "strand": strand, "pos": gpos, "count": weight}
                    )
        return out

    def chromosomes(self) -> Set[str]:
        """Genomic contigs this provider can report on.

        Genome BAMs: the union of their references. Transcriptome BAMs project
        onto the exon model, so its chromosomes are the ones reported.
        """
        if self._transcriptome:
            assert self._exon_df is not None  # guaranteed by __init__ guard
            return set(self._exon_df["chr"].cast(pl.Utf8).unique().to_list())
        import pysam

        names: Set[str] = set()
        for bam_path in self._bams:
            try:
                with pysam.AlignmentFile(str(bam_path), "rb") as bam:
                    names.update(bam.references)
            except (OSError, ValueError) as exc:
                raise ProviderReadError(f"failed reading BAM {bam_path}: {exc}") from exc
        return names

    def describe(self) -> dict:
        """Inputs and settings that identify this coverage source (run provenance)."""
        from dataclasses import asdict

        return {
            "provider": "bam",
            "files": [file_identity(b) for b in self._bams],
            "sample_names": list(self._sample_names),
            "multimap": self._multimap,
            "transcriptome": self._transcriptome,
            "offsets": asdict(self._offset_params),
        }

    def size_factors(self) -> Dict[str, float]:
        """Library-size normalisation factors (median-ratio; 1.0 per sample until computed)."""
        return {s: 1.0 for s in self._sample_names}

    # ------------------------------------------------------------------
    # SupportsJunctions
    # ------------------------------------------------------------------

    def junction_support(
        self,
        junctions: List[Tuple[str, int, int, int, int]],
        *,
        by_sample: bool = False,
    ) -> pl.DataFrame:
        """Count junction reads per event with the shared classifier.

        junctions: (chrom, donor_pos, acceptor_pos, strand_int, junction_id)
        Reads are classified as span_conf, span_short, or unspliced by
        ``io.junctions`` — the same rules the matrix path uses. Only reads on
        the junction's strand count, and multimappers follow this provider's
        ``multimap`` policy.
        """
        try:
            import pysam
        except ImportError as exc:
            raise ImportError(
                "pysam is required for BamSetProvider.junction_support(). "
                "Install with: pip install pysam"
            ) from exc

        out_schema = {"junction_id": pl.UInt64, "kind": pl.Utf8, "count": pl.Float64}
        if by_sample:
            out_schema["sample_id"] = pl.Utf8

        policy = JunctionReadPolicy(multimap=self._multimap)
        rows: List[dict] = []
        for bam_path, sample_id in zip(self._bams, self._sample_names):
            try:
                with pysam.AlignmentFile(str(bam_path), "rb") as bam:
                    refs = set(bam.references)
                    for chrom, donor, acceptor, strand, junc_id in junctions:
                        fc = resolve_chrom(chrom, refs)
                        if fc is None:
                            continue
                        for _rec, kind in junction_reads(bam, fc, donor, acceptor, strand, policy):
                            row = {"junction_id": int(junc_id), "kind": kind, "count": 1.0}
                            if by_sample:
                                row["sample_id"] = sample_id
                            rows.append(row)
            except (OSError, ValueError) as exc:
                raise ProviderReadError(f"failed reading BAM {bam_path}: {exc}") from exc

        if not rows:
            return pl.DataFrame(schema=out_schema)

        df = _junction_rows_to_df(rows, out_schema, by_sample)
        group_cols = ["junction_id", "kind"] + (["sample_id"] if by_sample else [])
        return df.group_by(group_cols).agg(pl.col("count").sum()).sort("junction_id")

    # ------------------------------------------------------------------
    # SupportsMappability
    # ------------------------------------------------------------------

    def mappability_ledger(self, events: pl.DataFrame) -> pl.DataFrame:
        """Count unique and multimapping read observations per event.

        This is an explicit diagnostic operation, not part of ``coverage()``
        or the scoring hot path. It makes one bounded coordinate sweep per BAM
        and chromosome span, assigns a read to every overlapping event, and
        records event pairs sharing a read in ``competing_event_ids``. NH is
        used when available; an alignment without NH that fails the provider's
        uniqueness test is conservatively treated as a two-locus read.
        """
        if events.is_empty() or not self._bams:
            return pl.DataFrame(schema=MAPPABILITY_LEDGER_SCHEMA)
        required = {"event_id", "chrom", "start", "end", "strand"}
        missing = required - set(events.columns)
        if missing:
            raise ValueError(f"mappability ledger requires columns: {', '.join(sorted(missing))}")
        if self._transcriptome:
            raise NotImplementedError(
                "mappability_ledger currently requires genome-aligned BAMs; "
                "transcriptome projection has no alignment-level loci ledger"
            )

        event_rows: list[dict[str, Any]] = [
            {
                "event_id": int(row["event_id"]),
                "chrom": str(row["chrom"]),
                "start": int(row["start"]),
                "end": int(row["end"]),
                "strand": int(row["strand"]),
            }
            for row in events.select(sorted(required)).iter_rows(named=True)
        ]
        reads_by_event: dict[int, dict[tuple[int, str], int]] = {
            row["event_id"]: {} for row in event_rows
        }

        import pysam

        for bam_index, bam_path in enumerate(self._bams):
            try:
                with pysam.AlignmentFile(str(bam_path), "rb") as bam:
                    refs = set(bam.references)
                    by_ref: dict[str, list[dict]] = {}
                    for row in event_rows:
                        ref = resolve_chrom(row["chrom"], refs)
                        if ref is not None:
                            by_ref.setdefault(ref, []).append(row)
                    for ref, ref_events in by_ref.items():
                        ref_events.sort(key=lambda row: (row["start"], row["end"], row["event_id"]))
                        query_start = min(row["start"] for row in ref_events)
                        query_end = max(row["end"] for row in ref_events)
                        event_cursor = 0
                        n_ref_events = len(ref_events)
                        for rec in bam.fetch(ref, query_start, query_end):
                            if rec.is_unmapped or rec.is_secondary or rec.is_supplementary:
                                continue
                            if (
                                rec.reference_end is None
                                or rec.reference_end <= rec.reference_start
                            ):
                                continue
                            while (
                                event_cursor < n_ref_events
                                and ref_events[event_cursor]["end"] <= rec.reference_start
                            ):
                                event_cursor += 1
                            if event_cursor >= n_ref_events:
                                break
                            rec_strand = -1 if rec.is_reverse else 1
                            blocks = cigar_blocks(rec.reference_start, rec.cigartuples or [])
                            if not blocks:
                                continue
                            try:
                                loci = (
                                    int(rec.get_tag("NH"))
                                    if rec.has_tag("NH")
                                    else (1 if is_unique(rec) else 2)
                                )
                            except (KeyError, TypeError, ValueError):
                                loci = 1 if is_unique(rec) else 2
                            observation = (bam_index, str(rec.query_name))
                            for idx in range(event_cursor, n_ref_events):
                                event = ref_events[idx]
                                if event["start"] >= rec.reference_end:
                                    break
                                if (
                                    event["end"] <= rec.reference_start
                                    or event["strand"] != rec_strand
                                ):
                                    continue
                                overlaps = any(
                                    block_start < event["end"] and event["start"] < block_end
                                    for block_start, block_end in blocks
                                )
                                if overlaps:
                                    previous = reads_by_event[event["event_id"]].get(observation, 0)
                                    reads_by_event[event["event_id"]][observation] = max(
                                        previous, loci
                                    )
            except (OSError, ValueError) as exc:
                raise ProviderReadError(f"failed reading BAM {bam_path}: {exc}") from exc

        observations_to_events: dict[tuple[int, str], set[int]] = {}
        for event_id, observations in reads_by_event.items():
            for observation in observations:
                observations_to_events.setdefault(observation, set()).add(event_id)
        rows: list[dict] = []
        for event in event_rows:
            observations = reads_by_event[event["event_id"]]
            multi = [loci for loci in observations.values() if loci > 1]
            competing = sorted(
                other
                for observation in observations
                for other in observations_to_events.get(observation, set())
                if other != event["event_id"]
            )
            rows.append(
                {
                    "event_id": event["event_id"],
                    "unique_reads": float(sum(loci <= 1 for loci in observations.values())),
                    "multimapper_reads": float(len(multi)),
                    "mean_loci_per_multiread": float(np.mean(multi)) if multi else 0.0,
                    "competing_event_ids": json.dumps(sorted(set(competing))),
                }
            )
        return pl.DataFrame(rows, schema=MAPPABILITY_LEDGER_SCHEMA).sort("event_id")


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------


def _junction_rows_to_df(rows: List[dict], out_schema: dict, by_sample: bool) -> pl.DataFrame:
    """Build the junction-support DataFrame from raw row dicts.

    Junction IDs are a deterministic hash (see events.py) and can exceed
    signed Int64 -- roughly half of them will, since the hash is
    ~uniform over the full 64-bit space. ``pl.DataFrame(rows)`` infers a
    column's dtype from only the first ``infer_schema_length`` rows
    (default 100); if those happen to be small, a later large ID doesn't
    just get mis-typed, it raises: building each column as a plain Python
    list first and passing ``schema=out_schema`` explicitly bypasses that
    row-sampling inference entirely, so the declared UInt64 dtype is used
    for the whole column regardless of which rows are large.
    """
    return pl.DataFrame(
        {
            "junction_id": [int(r["junction_id"]) for r in rows],
            "kind": [str(r["kind"]) for r in rows],
            "count": [float(r["count"]) for r in rows],
            **({"sample_id": [str(r["sample_id"]) for r in rows]} if by_sample else {}),
        },
        schema=out_schema,
    )
