"""BigwigSetProvider — coverage from one or more bigwig files.

Bigwigs carry pre-computed coverage with no read-length information, so:
- Only `CoverageProvider` is satisfied (no P/A distinction, no junctions).
- `coverage(…, site=…)` accepts the parameter but IGNORES it, since the
  site-shift cannot be meaningfully applied without read offsets.
- `junction_support()` raises NotImplementedError — bigwigs have no CIGAR.
- `size_factors()` returns 1.0 per bigwig (caller normalises externally).

Strand convention: a stranded entry is a dict with 'forward'/'reverse' keys
pointing at two separate bigwig files, both holding POSITIVE values (the
convention used elsewhere in this codebase, e.g. STAR's
Signal.Unique.str1/str2.out.bw) — strand is inferred from which file a value
came from, not from its sign. If your bigwigs instead encode strand via
negative values in a single file, negate the reverse-strand file before
passing it in (or pre-split it) — this provider does not sign-flip.

Requires pyBigWig (pip install pyBigWig).
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, Iterable, List, Optional, Set, Tuple, Union

import numpy as np
import polars as pl

from TranslonScorer.coverage.base import ProviderReadError, file_identity
from TranslonScorer.model import Region
from TranslonScorer.utils.chrom import resolve_chrom

PathLike = Union[str, Path]


def _open_bigwig(pyBigWig, path: PathLike):
    """Open a bigwig or raise ProviderReadError — pyBigWig returns None or
    raises RuntimeError depending on the failure."""
    try:
        bw = pyBigWig.open(str(path))
    except RuntimeError as exc:
        raise ProviderReadError(f"cannot open bigwig {path}: {exc}") from exc
    if bw is None:
        raise ProviderReadError(f"cannot open bigwig {path}")
    return bw


def _entry_paths(entries: Iterable) -> List[PathLike]:
    """Every file path named by a list of path or {'forward','reverse'} entries."""
    paths: List[PathLike] = []
    for entry in entries:
        if isinstance(entry, dict):
            paths.extend(v for v in entry.values() if v is not None)
        elif entry is not None:
            paths.append(entry)
    return paths


class BigwigSetProvider:
    """CoverageProvider backed by one or more bigwig files.

    Bigwigs are sum-merged across files.  Coverage is reported at base-pair
    resolution over requested regions.

    Parameters
    ----------
    bigwigs     : paths to bigwig files (forward/plus strand), or a list of
                  dicts with keys 'forward'/'reverse' for strand-specific inputs.
    sample_names: optional sample labels (one per bigwig path/dict).
    stranded    : if True, every entry in `bigwigs` MUST be a
                  {'forward','reverse'} dict, and coverage() emits a `strand`
                  column (1 for forward, -1 for reverse) so
                  workflows._score_events_over_provider scores each strand
                  against its own coverage — required for correct Ribo-seq
                  scoring (see module docstring for the sign convention). If
                  False, entries are sum-merged regardless of shape (a
                  stranded dict's forward+reverse values are combined into
                  one unstranded pileup — only useful for coverage QC, not
                  strand-sensitive event scoring).
    """

    # Track values are whatever the file holds (often normalised), not read counts.
    signal_unit = "track_units"

    @property
    def capabilities(self) -> frozenset:
        """Per-base signal only; strand when given forward/reverse tracks."""
        return frozenset({"coverage", "strand"} if self._stranded else {"coverage"})

    def __init__(
        self,
        bigwigs: List[Union[PathLike, Dict[str, PathLike]]],
        *,
        sample_names: Optional[List[str]] = None,
        stranded: bool = False,
    ) -> None:
        self._bigwigs = bigwigs
        self._sample_names = sample_names or [
            (Path(b).stem if isinstance(b, (str, Path)) else f"sample_{i}")
            for i, b in enumerate(bigwigs)
        ]
        self._stranded = stranded
        self._chroms_cache: Optional[Set[str]] = None
        self._strand_chroms_cache: Dict[int, Set[str]] = {}

    # ------------------------------------------------------------------
    # CoverageProvider
    # ------------------------------------------------------------------

    def coverage(
        self,
        regions: List[Region],
        *,
        site: str = "A",
        by_sample: bool = False,
        include_zero: bool = False,
    ) -> pl.DataFrame:
        """Return per-position coverage summed across bigwig files.

        The `site` parameter is accepted but has no effect (bigwigs carry
        pre-computed positions; no offset shift is possible).

        Parameters
        ----------
        regions      : Region(chrom, start, end) list.
        site         : ignored (bigwigs have no read-length information).
        by_sample    : False → sum-merge across files; True → per-file rows.
        include_zero : False (default) → only positions with value > 0 are
                       returned, exactly as before; a position absent from the
                       result may mean "confirmed zero" or "no interval here
                       at all" and the caller cannot tell which. This is the
                       right default for read-density coverage, where the two
                       cases are the same thing (no reads).
                       True → positions with an explicit value of 0.0 are
                       also returned (distinguishable from a true gap, which
                       pyBigWig reports as NaN and which is never returned
                       either way). Needed by any caller — e.g. a mappability
                       track — where "confirmed 0" and "no data" are different
                       claims and must not collapse to the same default when
                       a position is absent from the result.

        Returns
        -------
        DataFrame with columns pos, count[, strand (if stranded), sample_id
        (if by_sample)].
        """
        try:
            import pyBigWig
        except ImportError as exc:
            raise ImportError(
                "pyBigWig is required for BigwigSetProvider.coverage(). "
                "Install with: pip install pyBigWig"
            ) from exc

        if site not in {"P", "A"}:
            raise ValueError(f"site must be 'P' or 'A', got {site!r}")

        schema: Dict[str, type] = {"pos": pl.Int64, "count": pl.Float64}
        if self._stranded:
            schema["strand"] = pl.Int64
        if by_sample:
            schema["sample_id"] = pl.Utf8

        # Fast check: when regions are sorted and disjoint for each chrom and
        # there is a single file per strand (or unstranded single file),
        # per-position rows from bw.intervals/values are already unique and sorted.
        single_source_per_strand = len(self._bigwigs) == 1 and (
            self._stranded
            or isinstance(self._bigwigs[0], (str, Path))
            or (
                isinstance(self._bigwigs[0], dict)
                and sum(1 for v in self._bigwigs[0].values() if v is not None) <= 1
            )
        )
        regions_disjoint_sorted = True
        prev_chrom: Optional[str] = None
        prev_end = -1
        seen_chroms: Set[str] = set()
        for region in regions:
            if region.chrom == prev_chrom:
                if region.start < prev_end:
                    regions_disjoint_sorted = False
                    break
            else:
                if region.chrom in seen_chroms:
                    regions_disjoint_sorted = False
                    break
                seen_chroms.add(region.chrom)
                prev_chrom = region.chrom
            prev_end = region.end

        frames: List[pl.DataFrame] = []
        for bw_entry, sample_id in zip(self._bigwigs, self._sample_names):
            # (path, strand_value) pairs to read for this entry. strand_value
            # is None when unstranded (no strand column emitted).
            if self._stranded:
                if not isinstance(bw_entry, dict) or not {"forward", "reverse"} <= bw_entry.keys():
                    raise ValueError(
                        "stranded=True requires every bigwig entry to be a dict with "
                        f"'forward'/'reverse' keys; got {bw_entry!r} for sample {sample_id!r}"
                    )
                sources: List[Tuple[Union[str, Path], Optional[int]]] = [
                    (bw_entry["forward"], 1),
                    (bw_entry["reverse"], -1),
                ]
            elif isinstance(bw_entry, (str, Path)):
                sources = [(bw_entry, None)]
            else:
                sources = [(v, None) for v in bw_entry.values() if v is not None]

            for path, strand_val in sources:
                if path is None:
                    continue
                bw = _open_bigwig(pyBigWig, path)
                pos_chunks: List[np.ndarray] = []
                cnt_chunks: List[np.ndarray] = []
                try:
                    chrom_lens = bw.chroms()
                    for region in regions:
                        # Clamp the (padded) window to the chromosome bounds: an
                        # event within _EVENT_FLANK_PAD of a contig end pushes
                        # region.end past the chrom length, and pyBigWig raises on
                        # out-of-bounds intervals — which would otherwise drop all
                        # coverage for the whole (merged) region. Skip chroms the
                        # bigwig doesn't carry.
                        src_chrom = resolve_chrom(region.chrom, chrom_lens)
                        if src_chrom is None:
                            continue
                        clen = chrom_lens[src_chrom]
                        rstart = max(0, region.start)
                        rend = min(region.end, int(clen))
                        if rstart >= rend:
                            continue
                        if not include_zero:
                            try:
                                ivs = bw.intervals(src_chrom, rstart, rend)
                            except RuntimeError as exc:
                                raise ProviderReadError(
                                    f"failed reading {src_chrom}:{rstart}-{rend} from bigwig "
                                    f"{path}: {exc}"
                                ) from exc
                            if not ivs:
                                continue
                            # Separate unit-length (most Ribo-seq tracks) from multi-bp runs
                            unit_pos: List[int] = []
                            unit_val: List[float] = []
                            has_runs = False
                            for s, e, val in ivs:
                                if val <= 0.0 or val != val:  # skip <=0 and NaN
                                    continue
                                cs = rstart if s < rstart else s
                                ce = rend if e > rend else e
                                if cs >= ce:
                                    continue
                                if ce - cs == 1:
                                    unit_pos.append(cs)
                                    unit_val.append(float(val))
                                else:
                                    has_runs = True
                                    break
                            if not has_runs:
                                if unit_pos:
                                    pos_chunks.append(np.asarray(unit_pos, dtype=np.int64))
                                    cnt_chunks.append(np.asarray(unit_val, dtype=np.float64))
                            else:
                                # Expand variable-width intervals cleanly preserving order
                                p_parts: List[np.ndarray] = []
                                c_parts: List[np.ndarray] = []
                                for s, e, val in ivs:
                                    if val <= 0.0 or val != val:
                                        continue
                                    cs = rstart if s < rstart else s
                                    ce = rend if e > rend else e
                                    if cs >= ce:
                                        continue
                                    ln = ce - cs
                                    p_parts.append(np.arange(cs, ce, dtype=np.int64))
                                    c_parts.append(np.full(ln, float(val), dtype=np.float64))
                                if p_parts:
                                    pos_chunks.append(
                                        np.concatenate(p_parts) if len(p_parts) > 1 else p_parts[0]
                                    )
                                    cnt_chunks.append(
                                        np.concatenate(c_parts) if len(c_parts) > 1 else c_parts[0]
                                    )
                        else:
                            try:
                                vals = bw.values(src_chrom, rstart, rend, numpy=True)
                            except RuntimeError as exc:
                                raise ProviderReadError(
                                    f"failed reading {src_chrom}:{rstart}-{rend} from bigwig "
                                    f"{path}: {exc}"
                                ) from exc
                            if vals is None or len(vals) == 0:
                                continue
                            arr = np.asarray(vals, dtype=np.float64)
                            mask = ~np.isnan(arr)
                            if not mask.any():
                                continue
                            hit_idx = np.flatnonzero(mask)
                            pos_chunks.append((hit_idx + rstart).astype(np.int64))
                            cnt_chunks.append(arr[hit_idx])
                finally:
                    bw.close()

                if pos_chunks:
                    pos_arr = np.concatenate(pos_chunks) if len(pos_chunks) > 1 else pos_chunks[0]
                    cnt_arr = np.concatenate(cnt_chunks) if len(cnt_chunks) > 1 else cnt_chunks[0]
                    cols: Dict[str, object] = {
                        "pos": pos_arr,
                        "count": cnt_arr,
                    }
                    if self._stranded:
                        cols["strand"] = np.full(len(pos_arr), strand_val, dtype=np.int64)
                    if by_sample:
                        cols["sample_id"] = [sample_id] * len(pos_arr)
                    frames.append(pl.DataFrame(cols, schema=schema))

        if not frames:
            return pl.DataFrame(schema=schema)

        df = pl.concat(frames) if len(frames) > 1 else frames[0]
        group_cols = (
            ["pos"] + (["strand"] if self._stranded else []) + (["sample_id"] if by_sample else [])
        )
        if single_source_per_strand and regions_disjoint_sorted and len(seen_chroms) <= 1:
            return df.sort(group_cols) if len(frames) > 1 else df
        return df.group_by(group_cols).agg(pl.col("count").sum()).sort(group_cols)

    def chromosomes(self) -> Set[str]:
        """Contig names carried by any of this provider's bigwig files."""
        if self._chroms_cache is not None:
            return set(self._chroms_cache)
        import pyBigWig

        names: Set[str] = set()
        for path in _entry_paths(self._bigwigs):
            bw = _open_bigwig(pyBigWig, path)
            try:
                names.update(bw.chroms())
            finally:
                bw.close()
        self._chroms_cache = names
        return set(names)

    def chromosomes_for_strand(self, strand: int) -> Set[str]:
        """Contigs carried by the track used for one genomic strand.

        ``chromosomes()`` intentionally reports the union for provider
        discovery, but a stranded pair can have asymmetric contig headers.
        Scoring must not turn a missing forward/reverse track into measured
        zero signal for only the affected strand.
        """
        if not self._stranded:
            return self.chromosomes()
        if strand not in (1, -1):
            raise ValueError(f"strand must be 1 or -1, got {strand!r}")
        if strand in self._strand_chroms_cache:
            return set(self._strand_chroms_cache[strand])
        key = "forward" if strand == 1 else "reverse"
        import pyBigWig

        names: Set[str] = set()
        for entry in self._bigwigs:
            if not isinstance(entry, dict) or key not in entry:
                raise ValueError(
                    "stranded=True requires every bigwig entry to contain " f"{key!r}: {entry!r}"
                )
            bw = _open_bigwig(pyBigWig, entry[key])
            try:
                names.update(bw.chroms())
            finally:
                bw.close()
        self._strand_chroms_cache[strand] = names
        return set(names)

    def describe(self) -> dict:
        """Inputs and settings that identify this coverage source (run provenance)."""
        return {
            "provider": "bigwig",
            "files": [file_identity(p) for p in _entry_paths(self._bigwigs)],
            "stranded": self._stranded,
            "sample_names": list(self._sample_names),
        }

    def size_factors(self) -> Dict[str, float]:
        """Return 1.0 per bigwig (external normalisation assumed)."""
        return {s: 1.0 for s in self._sample_names}

    def junction_support(self, *args, **kwargs):  # type: ignore[override]
        raise NotImplementedError(
            "BigwigSetProvider does not support junction_support(): "
            "bigwig files contain no read alignment structure (CIGAR)."
        )

    def mappability_ledger(self, events: pl.DataFrame) -> pl.DataFrame:
        raise NotImplementedError(
            "BigwigSetProvider does not support mappability_ledger(): "
            "bigwig files contain no unique/multimapper information."
        )
