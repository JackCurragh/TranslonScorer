"""P/A-site offset calibration: plausible-range guard, method dispatch, offset tables.

All functions are pure (no I/O side effects) except `file_offsets`, which reads a
single CSV file and is idempotent.  `metagene_offsets` is a stub — the per-BAM
5′-end histogram required for the real implementation is built by BamSetProvider
(T12) and passed in explicitly; it is never inferred inside a locus or profile.

Public API
----------
plausible_offset_range  — (read_length, OffsetParams) → (lo, hi)
usable_read_length      — (read_length, OffsetParams) → bool
psite_to_asite          — P-site offset → A-site offset (P + 3 nt)
metagene_offsets        — 5′-end histogram DataFrame + OffsetParams → {length: offset}  [stub]
start_codon_offsets     — as metagene_offsets, with the codon register tested per length
file_offsets            — CSV path + OffsetParams → {length: offset}
global_offsets          — OffsetParams [+ Series of lengths] → {length: offset}
make_offset_table       — dispatch by OffsetParams.method → {length: offset}

Contract (all functions)
- Return type is always Dict[int, int]: {read_length: p_site_offset}.
- Keys cover only usable read lengths (via usable_read_length).
- Offsets are clamped to plausible_offset_range.
- Inputs are OffsetParams + a data source; NEVER a locus, transcript, or profile matrix.
"""

from __future__ import annotations

from typing import Dict, List, Optional, Tuple

import polars as pl

from TranslonScorer.model import OffsetParams

# ---------------------------------------------------------------------------
# Plausibility guard
# ---------------------------------------------------------------------------


def plausible_offset_range(read_length: int, p: OffsetParams) -> Tuple[int, int]:
    """Physically plausible P-site offset window for `read_length`.

    A 25 nt read cannot have an 18 nt offset:
      hi = min(p.offset_max, floor(read_length × p.max_frac))
    """
    hi = min(p.offset_max, int(read_length * p.max_frac))
    return p.offset_min, hi


def usable_read_length(read_length: int, p: OffsetParams) -> bool:
    """True when `read_length` falls within the configured window."""
    return p.min_read_len <= read_length <= p.max_read_len


def psite_to_asite(offset_p: int) -> int:
    """A-site offset = P-site + 3 nt (next codon downstream)."""
    return offset_p + 3


# ---------------------------------------------------------------------------
# Offset methods
# ---------------------------------------------------------------------------


def metagene_offsets(
    five_prime_by_length: pl.DataFrame,
    p: OffsetParams,
    *,
    min_count: float = 0.0,
) -> Dict[int, int]:
    """P-site offsets from a whole-sample 5′-end metagene.

    Parameters
    ----------
    five_prime_by_length:
        DataFrame with columns read_length (int), rel_pos (int), count (float).
        ``rel_pos`` is the **candidate P-site offset** for each read: the signed
        5′→3′ distance from the read's 5′ end to the annotated start codon's
        first nt (so a read whose 5′ end is `o` nt upstream of the start has
        rel_pos = o). Must be built from UNIQUE reads across the whole BAM, not
        a single locus/transcript/profile.
    p:
        Offset parameters controlling the plausible window.
    min_count:
        Drop (length) where the winning bin has fewer reads than this.

    Returns
    -------
    {read_length: p_site_offset} — per length, the rel_pos with the most reads
    within that length's plausible window. Restricted to usable lengths.
    """
    result: Dict[int, int] = {}
    if five_prime_by_length.is_empty():
        return result
    for key, grp in five_prime_by_length.group_by(["read_length"]):
        length = int(key[0] if isinstance(key, tuple) else key)
        if not usable_read_length(length, p):
            continue
        lo, hi = plausible_offset_range(length, p)
        cand = (
            grp.filter((pl.col("rel_pos") >= lo) & (pl.col("rel_pos") <= hi))
            .group_by("rel_pos")
            .agg(pl.col("count").sum().alias("count"))
            .sort(["count", "rel_pos"], descending=[True, False])
        )
        if cand.is_empty():
            continue
        top = cand.row(0, named=True)
        if float(top["count"]) <= min_count:
            continue
        result[length] = int(top["rel_pos"])
    return result


def file_offsets(path: str, p: OffsetParams) -> Dict[int, int]:
    """Load per-length P-site offsets from a CSV file.

    Required columns: read_length (int), offset (int).
    Optional column:  site (str) — rows where site ∉ {'P', 'p'} are dropped
                      so that A-site files do not silently corrupt the table.

    Results are filtered to usable read lengths and clamped to
    plausible_offset_range for each length.
    """
    df = pl.read_csv(path)
    required = {"read_length", "offset"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Offsets file {path!r} missing columns {missing}; got {list(df.columns)}")
    if "site" in df.columns:
        df = df.filter(pl.col("site").is_in(["P", "p"]))
    result: Dict[int, int] = {}
    for row in df.select(["read_length", "offset"]).iter_rows():
        length, raw_offset = int(row[0]), int(row[1])
        if not usable_read_length(length, p):
            continue
        lo, hi = plausible_offset_range(length, p)
        result[length] = max(lo, min(hi, raw_offset))
    return result


def global_offsets(
    p: OffsetParams,
    read_lengths: Optional[pl.Series] = None,
) -> Dict[int, int]:
    """Return a flat {read_length: p.global_offset} table.

    If `read_lengths` is supplied (a Series of integer lengths observed in the
    data), the table covers exactly the usable subset of those lengths.
    If omitted, the table covers the full usable range
    [p.min_read_len, p.max_read_len].
    """
    if read_lengths is not None:
        lengths = sorted(
            int(l)
            for l in read_lengths.drop_nulls().unique().to_list()
            if usable_read_length(int(l), p)
        )
    else:
        lengths = list(range(p.min_read_len, p.max_read_len + 1))
    return {length: p.global_offset for length in lengths}


# ---------------------------------------------------------------------------
# Frame-consistency calibration and per-length QC
# ---------------------------------------------------------------------------

# (read_length, candidate_offset) -> (reads whose P-site lands in frame, reads
# whose P-site lands inside a reference block), over blocks of known frame.
FrameHistogram = Dict[Tuple[int, int], Tuple[float, float]]

# In-frame fractions within this of the best count as equally good offsets.
_FRAME_TIE = 0.02


def frame_consistent_offsets(hist: FrameHistogram, p: OffsetParams) -> Dict[int, int]:
    """Per read length, the offset that puts the most reads in frame over
    reference blocks of known frame — calibration without start codons.

    Frame agreement fixes an offset only modulo 3: ``o`` and ``o ± 3`` place a
    read in the same frame. Among offsets whose in-frame fraction is within
    ``_FRAME_TIE`` of the best, the one closest to ``p.global_offset`` is taken,
    so the absolute codon register is a convention, not a measurement — callers
    must record it as such. Lengths outside the usable window, or with fewer
    than ``p.min_length_reads`` reads in the blocks, get no offset.
    """
    by_len: Dict[int, list] = {}
    for (length, off), (in_frame, total) in hist.items():
        by_len.setdefault(length, []).append((off, in_frame, total))
    out: Dict[int, int] = {}
    for length, rows in by_len.items():
        if not usable_read_length(length, p):
            continue
        lo, hi = plausible_offset_range(length, p)
        cand = [
            (off, in_frame / total)
            for off, in_frame, total in rows
            if lo <= off <= hi and total >= p.min_length_reads
        ]
        if not cand:
            continue
        best = max(frac for _, frac in cand)
        near = [off for off, frac in cand if frac >= best - _FRAME_TIE]
        out[length] = min(near, key=lambda o: (abs(o - p.global_offset), o))
    return out


def _frame_residues(hist: FrameHistogram, p: OffsetParams) -> Dict[int, int]:
    """Per read length, the offset residue (mod 3) that puts the most reads in
    frame over the reference blocks — the frame, without the codon register."""
    return {length: off % 3 for length, off in frame_consistent_offsets(hist, p).items()}


def _one_sided_binomial_p(k: float, n: float) -> float:
    """P(X >= k) for X ~ Binomial(n, 1/2), on counts rounded to integers."""
    from scipy.stats import binom

    k_i, n_i = int(round(k)), int(round(n))
    if n_i <= 0:
        return 1.0
    return float(binom.sf(k_i - 1, n_i, 0.5))


def start_codon_offsets(
    five_prime_by_length: pl.DataFrame,
    p: OffsetParams,
    *,
    frame_hist: Optional[FrameHistogram] = None,
) -> Tuple[Dict[int, int], List[Dict[str, object]]]:
    """Per-length P-site offsets from reads around annotated start codons, with
    the codon register tested rather than taken from a bare maximum.

    The frame (offset modulo 3) and the codon register (which of ``o``,
    ``o ± 3``) are separate questions. The frame comes from ``frame_hist``
    (reads over reference blocks of known frame) when given, otherwise from
    the start-codon peak itself. The register comes from the start codon:
    among the plausible offsets in that frame, the one with the most reads
    whose P-site falls on the start codon. That choice is kept only when it
    beats the next candidate in the same frame by a one-sided binomial test at
    ``p.register_alpha``. On thin data the first and second codon can be close
    (on the GAPDH cohort BAM, 33 vs 28 reads put 29-nt reads a codon off while
    28 and 30 nt peaked clearly); such a length takes the in-frame offset
    closest to its nearest clearly resolved lengths, because footprints of
    adjacent lengths share their 5' register to within a nucleotide or two.
    With no resolved length at all, the bare maximum is kept and says so.

    Returns ``(table, detail)``: ``{read_length: offset}`` and one row per
    length with ``register`` (``start_codon_peak``, ``neighbouring_lengths``
    or ``unresolved``), ``register_p`` and ``start_codon_reads`` per candidate.
    """
    residues = _frame_residues(frame_hist, p) if frame_hist else {}
    per_length: Dict[int, Dict[int, float]] = {}
    for key, grp in five_prime_by_length.group_by(["read_length"]):
        length = int(key[0] if isinstance(key, tuple) else key)
        if not usable_read_length(length, p):
            continue
        lo, hi = plausible_offset_range(length, p)
        counts = {
            int(r): float(c)
            for r, c in zip(grp["rel_pos"].to_list(), grp["count"].to_list())
            if lo <= int(r) <= hi
        }
        if counts:
            per_length[length] = counts

    chosen: Dict[int, int] = {}
    detail: Dict[int, Dict[str, object]] = {}
    in_frame: Dict[int, List[int]] = {}
    for length, counts in sorted(per_length.items()):
        lo, hi = plausible_offset_range(length, p)
        if length in residues:
            residue = residues[length]
        else:
            top = max(counts.items(), key=lambda kv: (kv[1], -kv[0]))
            residue = top[0] % 3
        candidates = [o for o in range(lo, hi + 1) if o % 3 == residue]
        ranked = sorted(candidates, key=lambda o: (-counts.get(o, 0.0), o))
        best = ranked[0]
        n_best = counts.get(best, 0.0)
        n_next = counts.get(ranked[1], 0.0) if len(ranked) > 1 else 0.0
        if n_best <= 0:
            continue
        p_reg = _one_sided_binomial_p(n_best, n_best + n_next)
        chosen[length] = best
        in_frame[length] = candidates
        detail[length] = {
            "read_length": length,
            "offset": best,
            "register": "start_codon_peak" if p_reg < p.register_alpha else "unresolved",
            "register_p": p_reg,
            "start_codon_reads": {str(o): counts.get(o, 0.0) for o in candidates},
        }

    resolved = {L: chosen[L] for L, d in detail.items() if d["register"] == "start_codon_peak"}
    for length, d in detail.items():
        if d["register"] != "unresolved" or not resolved:
            continue
        below = [L for L in resolved if L < length]
        above = [L for L in resolved if L > length]
        anchors = ([resolved[max(below)]] if below else []) + (
            [resolved[min(above)]] if above else []
        )
        target = sum(anchors) / len(anchors)
        counts = per_length[length]
        best = min(in_frame[length], key=lambda o: (abs(o - target), -counts.get(o, 0.0), o))
        chosen[length] = best
        d["offset"] = best
        d["register"] = "neighbouring_lengths"
    return chosen, [detail[length] for length in sorted(detail)]


def length_frame_qc(
    hist: FrameHistogram, table: Dict[int, int], p: OffsetParams
) -> List[Dict[str, object]]:
    """Per read length in ``table``: how many of its reads land in frame at its
    chosen offset over the reference blocks, and whether it is kept.

    A length is dropped (``no_frame_signal``) when at least
    ``p.min_length_reads`` of its reads fall in the blocks and fewer than
    ``p.min_length_frame_fraction`` of them land in frame: a length that shows
    it is out of frame adds noise to every frame-resolved measurement
    (docs/evidence_architecture.md §4.8). With fewer reads it cannot be judged
    and is kept, marked ``not_judged_too_few_reads``: a missing verdict is not
    a failing one.
    """
    rows: List[Dict[str, object]] = []
    for length, off in sorted(table.items()):
        in_frame, total = hist.get((length, off), (0.0, 0.0))
        frac = (in_frame / total) if total else None
        if total < p.min_length_reads:
            kept, reason = True, "not_judged_too_few_reads"
        elif frac is None or frac < p.min_length_frame_fraction:
            kept, reason = False, "no_frame_signal"
        else:
            kept, reason = True, None
        rows.append(
            {
                "read_length": length,
                "offset": off,
                "n_reads": total,
                "frame_fraction": frac,
                "kept": kept,
                "reason": reason,
            }
        )
    return rows


# ---------------------------------------------------------------------------
# Dispatcher
# ---------------------------------------------------------------------------


def make_offset_table(
    p: OffsetParams,
    read_lengths: Optional[pl.Series] = None,
) -> Dict[int, int]:
    """Dispatch to the offset method named in `p.method`.

    "global"   → global_offsets   (real; uses p.global_offset)
    "file"     → file_offsets     (real; requires p.offsets_file)
    "metagene" → metagene_offsets (stub — caller must build the 5′-end
                                   histogram first and call it directly)

    Returns {read_length: p_site_offset}.
    """
    if p.method == "global":
        return global_offsets(p, read_lengths)
    if p.method == "file":
        if p.offsets_file is None:
            raise ValueError("OffsetParams.method='file' requires offsets_file to be set")
        return file_offsets(p.offsets_file, p)
    if p.method == "metagene":
        raise NotImplementedError(
            "metagene_offsets requires a 5′-end histogram DataFrame; "
            "call metagene_offsets() directly once the whole-BAM histogram "
            "is available from BamSetProvider."
        )
    raise ValueError(
        f"Unknown offset method {p.method!r}; expected 'metagene', 'file', or 'global'"
    )
