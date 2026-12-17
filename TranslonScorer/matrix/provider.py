"""MatrixProvider — coverage from the sparse annotation-scale matrix.

Coverage comes from the P-site index built by `build-psite-index`, which
stores per-(sample, length) offset-corrected genomic P-site positions.
`site` selection shifts by one codon (A = P + 3).

This is the matrix half of the two coverage strategies: `MatrixProvider`
scans a pre-built index over thousands of samples, `BamSetProvider` /
`BigwigSetProvider` read a handful of files directly. They diverge only in
how per-locus coverage is obtained — the events, the scorer, the report and
the store below them are identical (see workflows._score_events_over_provider).

Capabilities (duck-typed; see coverage/base.py)
-----------------------------------------------
coverage(…, site="P"|"A", …)  — per-position P/A-site coverage
size_factors()                — per-sample depth factors
junction_support()            — spanning-read counts per junction
    mappability_ledger()      — sequence/alignment-level unique/multimapper accounting
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple, Union

import polars as pl

from TranslonScorer.coverage.base import MAPPABILITY_LEDGER_SCHEMA, file_identity
from TranslonScorer.model import Region

PathLike = Union[str, Path]


class MatrixProvider:
    """CoverageProvider backed by the sparse annotation-scale BAM matrix.

    Parameters
    ----------
    partition_dirs  : path(s) to partition directories produced by the matrix
                      pipeline (each directory contains a unique-read BAM and
                      count/manifest parquets). Required — used for
                      junction_support()/mappability_ledger(), which read the
                      partition BAMs rather than the index.
    psite_index_dir : directory produced by `build-psite-index` (Phase 2).
                      Required. coverage() reads per-(sample, length)
                      offset-corrected genomic P-site positions from it. A
                      single flat offset across read lengths smears the P-site
                      across frames and pins elong_in_frame to the ~0.33 random
                      floor, so no flat-offset alternative is offered.
                      See psite_index.query_genomic_coverage.
    sample_names    : optional list of sample names to include (None = all).
    n_workers       : worker processes for parallel partition scanning
                      (junction_support only — coverage reads pre-built
                      Parquet shards directly, no scanning).
    """

    capabilities = frozenset({"coverage", "strand", "read_length", "junctions"})
    signal_unit = "raw_count"

    def __init__(
        self,
        partition_dirs: Union[PathLike, List[PathLike]],
        *,
        psite_index_dir: PathLike,
        sample_names: Optional[List[str]] = None,
        n_workers: Optional[int] = None,
    ) -> None:
        if isinstance(partition_dirs, (str, Path)):
            self._dirs: List[Path] = [Path(partition_dirs)]
        else:
            self._dirs = [Path(d) for d in partition_dirs]
        if not psite_index_dir:
            raise ValueError(
                "MatrixProvider requires psite_index_dir (build it with "
                "`translonscorer build-psite-index`). Matrix coverage must use "
                "per-(sample, length) P-site offsets; a flat offset collapses "
                "elong_in_frame to the ~0.33 random floor."
            )
        self._psite_index_dir = Path(psite_index_dir)
        self._sample_names = sample_names
        self._n_workers = n_workers

    # ------------------------------------------------------------------
    # CoverageProvider
    # ------------------------------------------------------------------

    def coverage(
        self,
        regions: List[Region],
        *,
        site: str = "A",
        by_sample: bool = False,
    ) -> pl.DataFrame:
        """Return per-position coverage over genomic regions.

        Positions come from the P-site index already offset-corrected per
        (sample, length), so site="P" needs no shift and site="A" applies the
        +3 nt (one codon) shift.

        Parameters
        ----------
        regions    : list of Region(chrom, start, end) namedtuples.
        site       : "A" (elongation/termination) or "P" (initiation).
        by_sample  : False → aggregate across samples; True → per-sample rows.

        Returns
        -------
        DataFrame with columns pos, count, strand[, sample_name].
        """
        if site not in {"P", "A"}:
            raise ValueError(f"site must be 'P' or 'A', got {site!r}")

        from TranslonScorer.matrix.psite_index import query_genomic_coverage

        return query_genomic_coverage(
            self._psite_index_dir,
            [(r.chrom, r.start, r.end) for r in regions],
            site=site,
            sample_names=self._sample_names,
            group_level="sample" if by_sample else "aggregate",
        )

    def chromosomes(self) -> Set[str]:
        """Chromosomes with a shard in the P-site index."""
        from TranslonScorer.matrix.psite_index import available_chroms

        return set(available_chroms(self._psite_index_dir))

    def describe(self) -> dict:
        """Inputs and settings that identify this coverage source (run provenance)."""
        index = self._psite_index_dir
        return {
            "provider": "matrix",
            "psite_index": str(index),
            "index_files": [
                file_identity(index / "samples.parquet"),
                file_identity(index / "offsets_numeric.parquet"),
            ],
            "n_partitions": len(self._dirs),
            "sample_names": self._sample_names,
        }

    def size_factors(self) -> Dict[str, float]:
        """Return metadata-backed per-sample depth factors.

        ``build-psite-index`` records the matrix-wide ``total_reads`` value in
        ``qc_per_sample.parquet``.  Use the median library as the reference,
        matching the score normalisation contract.  Reading this small QC file
        is intentionally separate from coverage queries and does not scan the
        indexed shards.  Older indexes without QC metadata retain the explicit
        neutral factors rather than inventing totals from a partial index.
        """
        sample_names = self._sample_names
        qc_path = self._psite_index_dir / "qc_per_sample.parquet"
        if not qc_path.is_file():
            if sample_names:
                return {str(name): 1.0 for name in sample_names}
            return {}

        qc = pl.read_parquet(qc_path)
        if "sample_id" not in qc.columns or "total_reads" not in qc.columns:
            if sample_names:
                return {str(name): 1.0 for name in sample_names}
            return {}

        names_by_id: dict[str, str] = {}
        samples_path = self._psite_index_dir / "samples.parquet"
        if samples_path.is_file():
            samples = pl.read_parquet(samples_path)
            if {"sample_id", "sample_name"} <= set(samples.columns):
                names_by_id = {
                    str(row["sample_id"]): str(row["sample_name"])
                    for row in samples.select(["sample_id", "sample_name"]).iter_rows(named=True)
                }

        totals: dict[str, float] = {}
        for row in qc.select(["sample_id", "total_reads"]).iter_rows(named=True):
            raw_total: Any = row["total_reads"]
            total = float(str(raw_total)) if raw_total is not None else 0.0
            if total > 0:
                key = names_by_id.get(str(row["sample_id"]), str(row["sample_id"]))
                totals[key] = total
        if not totals:
            if sample_names:
                return {str(name): 1.0 for name in sample_names}
            return {}

        raw_reference: Any = pl.Series(list(totals.values())).median()
        reference = float(str(raw_reference)) if raw_reference is not None else 1.0
        if reference <= 0:
            reference = 1.0
        factors = {name: total / reference for name, total in totals.items()}
        if sample_names:
            missing = [str(name) for name in sample_names if str(name) not in factors]
            if missing:
                raise ValueError(
                    "P-site QC metadata has no positive total_reads for sample(s): "
                    + ", ".join(missing)
                )
            return {str(name): factors[str(name)] for name in sample_names}
        return factors

    # ------------------------------------------------------------------
    # SupportsJunctions
    # ------------------------------------------------------------------

    def junction_support(
        self,
        junctions: List[Tuple[str, int, int, int, int]],
        *,
        by_sample: bool = False,
    ) -> pl.DataFrame:
        """Count reads spanning each junction event.

        Parameters
        ----------
        junctions : list of (chrom, donor_pos, acceptor_pos, strand_int, junction_id).
        by_sample : True → per-sample rows; False → aggregate.

        Returns
        -------
        DataFrame with columns junction_id, kind, count[, group].
        """
        from TranslonScorer.matrix.rollup import tabulate_junctions

        group_level = "sample" if by_sample else "aggregate"
        return tabulate_junctions(
            self._dirs,
            junctions,
            group_level=group_level,
            sample_names=self._sample_names,
            n_workers=self._n_workers,
        )

    # ------------------------------------------------------------------
    # SupportsMappability
    # ------------------------------------------------------------------

    def mappability_ledger(self, events: pl.DataFrame) -> pl.DataFrame:
        """Return alignment-level mappability across all matrix partitions.

        Matrix count Parquets contain abundance by sample, while the provider
        contract's ledger has no sample/count dimension. The returned ledger
        therefore describes the sequence-collapsed ``unique_reads`` BAMs at
        alignment level, not abundance-weighted library support. This method is
        diagnostic and opt-in; normal matrix scoring never scans these BAMs.
        """
        if events.is_empty():
            return pl.DataFrame(schema=MAPPABILITY_LEDGER_SCHEMA)
        from TranslonScorer.io.matrix import _discover_bam

        bams: List[PathLike] = [
            bam for partition in self._dirs if (bam := _discover_bam(partition)) is not None
        ]
        if not bams:
            raise NotImplementedError(
                "Matrix mappability requires unique_reads.*.bam files in the "
                "partition directories; sparse count Parquets alone do not retain mapping loci"
            )
        from TranslonScorer.coverage.bam import BamSetProvider
        from TranslonScorer.model import OffsetParams

        return BamSetProvider(
            bams, offsets=OffsetParams(method="global")
        ).mappability_ledger(events)
