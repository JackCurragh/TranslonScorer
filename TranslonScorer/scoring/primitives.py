"""Measurement primitives shared by the scorers.

Frame assignment, frame-resolved range sums, codon projection and boundary-window
extraction — the operations every evidence feature is built from. They were
underscore-private helpers imported across modules (``coverage/psite_profile``,
``scoring/aspects``, ``scoring/signature``); this module is their documented,
public home. Pure functions: no I/O, no thresholds, no calls.

Conventions
-----------
- Positions are 0-based genomic coordinates.
- "Frame 0" of an event is the genomic residue ``pos % 3`` that carries
  codon-position-1 signal: :func:`abs_frame`.
- Transcript order: on the minus strand a codon's first base is its HIGHEST
  genomic coordinate, so windows and vectors are returned in transcript order
  (descending genomic) there.

Public API
----------
abs_frame          — phase × strand → genomic frame carrying in-frame signal
prefix_sums        — sparse coverage → prefix arrays for O(1) range queries
range_sums         — vectorised per-range total, per-frame and covered-count sums
orf_signal_vector  — per-nucleotide signal over a span, transcript order, codon-aligned
flank_positions    — flat genomic flank window, transcript order
project_flank      — flank window walked across annotated introns
codon_levels       — (median, max, total) codon-bin summary of a window
codon_bins         — per-codon total and first-position signal of a window
codon_signal_fragment — compact block summary sufficient for cross-block CIF
compose_cif_fragments  — exact CIF over ordered block fragments
orf_signal_fragment    — raw transcript-order block fragment plus frame offset
"""

from __future__ import annotations

import statistics
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from TranslonScorer.events import SpliceContext

# ---------------------------------------------------------------------------
# Frame assignment
# ---------------------------------------------------------------------------


def abs_frame(phase: int, strand: int) -> int:
    """Genomic frame (p % 3) carrying this event's in-frame (codon-0) signal."""
    return (-phase) % 3 if strand > 0 else phase % 3


# ---------------------------------------------------------------------------
# Frame-resolved range sums
# ---------------------------------------------------------------------------


def prefix_sums(
    cov_pos: np.ndarray,
    cov_cnt: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray, List]:
    """Build prefix-sum arrays for O(1) frame-aware range queries.

    Parameters
    ----------
    cov_pos : int64 array of positions with coverage (need not be sorted).
    cov_cnt : float64 array of counts at those positions.

    Returns
    -------
    (p, cum_all, cum_f)
    p       : positions sorted ascending (int64).
    cum_all : cumulative sum of all counts; length = n+1, cum_all[0] = 0.
    cum_f   : list of 3 cumulative-sum arrays, one per mod-3 frame.
              cum_f[k] is the cumulative sum of counts at positions where
              pos % 3 == k; same length convention as cum_all.
    """
    order = np.argsort(cov_pos, kind="stable")
    p = cov_pos[order].astype(np.int64)
    c = cov_cnt[order].astype(np.float64)
    fr = np.mod(p, 3)
    cum_all = np.concatenate([[0.0], np.cumsum(c)])
    cum_f = [np.concatenate([[0.0], np.cumsum(np.where(fr == f, c, 0.0))]) for f in range(3)]
    return p, cum_all, cum_f


def range_sums(
    p: np.ndarray,
    cum_all: np.ndarray,
    cum_f: List,
    starts: np.ndarray,
    ends: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Vectorised range-sum query over prefix arrays from :func:`prefix_sums`.

    Parameters
    ----------
    p       : sorted positions from prefix_sums.
    cum_all : cumulative-all from prefix_sums.
    cum_f   : list of 3 per-frame cumulative arrays from prefix_sums.
    starts  : int array of query range starts (inclusive).
    ends    : int array of query range ends (exclusive).

    Returns
    -------
    (total, frames, covered)
    total   : float array — total counts in each [start, end) range.
    frames  : float array of shape [n, 3] — per-frame counts in each range.
    covered : int array   — number of covered positions in each range.
    """
    lo = np.searchsorted(p, starts, side="left")
    hi = np.searchsorted(p, ends, side="left")
    total = cum_all[hi] - cum_all[lo]
    frames = np.stack([cum_f[f][hi] - cum_f[f][lo] for f in range(3)], axis=-1)
    covered = hi - lo
    return total, frames, covered


# ---------------------------------------------------------------------------
# Codon projection
# ---------------------------------------------------------------------------


def orf_signal_vector(
    pos_sorted: np.ndarray,
    cnt_sorted: np.ndarray,
    start: int,
    end: int,
    expected_frame: int,
    strand: int,
) -> np.ndarray:
    """Per-nucleotide signal over ``[start, end)`` in TRANSCRIPT order.

    Trimmed at the 5' end so index 0 is a codon's first base, and at the 3' end
    so the length is a whole number of codons.  That is what lets ``pif`` and
    ``cif`` stay strand-agnostic: they can assume ``0, 3, 6, …`` is frame 0.

    The strand handling is the part that is easy to get wrong.  A codon is
    three consecutive *transcript* positions, so on the minus strand its first
    base sits at the HIGHEST genomic coordinate of the three.  Grouping raw
    genomic triples the same way on both strands would put the codon boundary
    one or two bases off for every minus-strand ORF, and CIF would be measuring
    the wrong position's share.  Reversing first sidesteps that entirely.

    ``expected_frame`` is the genomic ``pos % 3`` residue of frame-0 bases —
    i.e. :func:`abs_frame` ``(phase, strand)``.

    Coverage is looked up from the sorted sparse arrays the batch scorer
    already holds; absent positions are 0.0.
    """
    n = end - start
    if n <= 0:
        return np.zeros(0, dtype=float)

    lo = int(np.searchsorted(pos_sorted, start, side="left"))
    hi = int(np.searchsorted(pos_sorted, end, side="left"))
    v = np.zeros(n, dtype=float)
    if hi > lo:
        v[pos_sorted[lo:hi] - start] = cnt_sorted[lo:hi]

    if strand < 0:
        v = v[::-1]
        # v[i] is genomic position end-1-i; frame 0 where (end-1-i) % 3 == e.
        offset = (end - 1 - expected_frame) % 3
    else:
        # v[i] is genomic position start+i; frame 0 where (start+i) % 3 == e.
        offset = (expected_frame - start) % 3

    v = v[offset:]
    return v[: len(v) - (len(v) % 3)]


# ---------------------------------------------------------------------------
# Boundary-window extraction
# ---------------------------------------------------------------------------

# id(intron list) -> (the list, donor->acceptor, acceptor->donor). The list is
# held so its id cannot be reused while cached; splice contexts are built once
# per run (events.build_splice_context) and never mutated.
_INTRON_LOOKUPS: Dict[int, Tuple[List[Tuple[int, int]], Dict[int, int], Dict[int, int]]] = {}


def _intron_lookups(introns: List[Tuple[int, int]]) -> Tuple[Dict[int, int], Dict[int, int]]:
    """Donor→acceptor and acceptor→donor maps for one (chrom, strand) intron
    list, built once per list instead of on every flank. Where two introns
    share a donor (alternative acceptor usage) the later one (by sorted order)
    wins — deterministic, not a resolved ambiguity."""
    hit = _INTRON_LOOKUPS.get(id(introns))
    if hit is not None and hit[0] is introns:
        return hit[1], hit[2]
    if len(_INTRON_LOOKUPS) >= 256:
        _INTRON_LOOKUPS.clear()
    donor_to_acceptor = dict(introns)
    acceptor_to_donor = {a: d for d, a in introns}
    _INTRON_LOOKUPS[id(introns)] = (introns, donor_to_acceptor, acceptor_to_donor)
    return donor_to_acceptor, acceptor_to_donor


def flank_positions(pos: int, strand: int, length: int, *, body_side: bool) -> List[int]:
    """Genomic positions for a flank of `length` nt on the body or outer side of
    `pos`, in transcript orientation. body_side=True → into the ORF.

    Flat genomic window — wrong whenever an intron falls inside the flank
    (the leader/UTR side is spliced). Used directly only when no splice
    context is available; see :func:`project_flank` for the splice-aware version.

    Minus-strand results are returned in DESCENDING genomic order, because
    that is transcript order there. This used to return ascending genomic on
    both strands, which made the fallback the exact reverse of the
    splice-aware path for every minus-strand flank. Nothing noticed: the only
    consumer was :func:`codon_levels`, which bins in 3s and takes
    median/max/total, and every flank length in use is a multiple of 3 — so the
    bin set, and hence every score, was identical either way. It became visible
    only with the first order-sensitive consumer (the drop-off window in
    ``scoring.aspects``, which is frame-locked to a specific index).
    """
    if strand > 0:
        rng = range(pos, pos + length) if body_side else range(pos - length, pos)
        return list(rng)
    rng = range(pos - length + 1, pos + 1) if body_side else range(pos + 1, pos + length + 1)
    return list(reversed(rng))


def project_flank(
    pos: int,
    strand: int,
    length: int,
    *,
    body_side: bool,
    chrom: Optional[str] = None,
    splice_context: Optional[SpliceContext] = None,
) -> Tuple[List[int], bool]:
    """`length` positions spanning a transcript-distance flank on the body or
    outer side of `pos`, jumping across any intron the flank would otherwise
    read straight through.

    Without this, a leader/UTR flank near a splice site reads raw genomic
    bases across the intron — mostly zero-coverage sequence a spliced read
    never touches — which spuriously inflates init_rise/term_drop (the
    leader/UTR looks emptier than it is). This walks in transcript order
    instead, using `splice_context[(chrom, strand)]` (the same genome-wide,
    strand-scoped intron list — sorted (donor, acceptor) genomic intervals —
    that `events._context_junction_events` already uses; it is not scoped to
    a single gene, so a nearby unrelated intron on the same strand can in
    principle be picked up, and where isoforms disagree on the immediate
    upstream/downstream exon this follows exactly one path — the design
    already defers isoform-of-origin attribution, see
    docs/reannotation_engine_design.md §6.3).

    Falls back to the flat genomic window (identical positions, in the same
    order) when no splice_context/chrom is given or no intron is nearby, so
    behaviour is unchanged unless a caller opts in.

    Returns (positions, spliced) — spliced=True iff at least one intron was
    crossed while building this flank.
    """
    if not splice_context or chrom is None:
        return list(flank_positions(pos, strand, length, body_side=body_side)), False

    introns = splice_context.get((chrom, "+" if strand > 0 else "-"))
    if not introns:
        return list(flank_positions(pos, strand, length, body_side=body_side)), False

    # donor = first intronic base, acceptor = first exonic base after the
    # intron (both ascending-genomic, per events.build_splice_context).
    donor_to_acceptor, acceptor_to_donor = _intron_lookups(introns)

    def step_up(p: int) -> int:
        a = donor_to_acceptor.get(p + 1)
        return a if a is not None else p + 1

    def step_down(p: int) -> int:
        d = acceptor_to_donor.get(p)
        return (d - 1) if d is not None else p - 1

    forward = step_up if strand > 0 else step_down  # transcript 5'->3'
    backward = step_down if strand > 0 else step_up

    spliced = False
    if body_side:
        out = [pos]
        p = pos
        for _ in range(length - 1):
            nxt = forward(p)
            spliced = spliced or abs(nxt - p) != 1
            p = nxt
            out.append(p)
        return out, spliced

    rev: List[int] = []
    p = pos
    for _ in range(length):
        nxt = backward(p)
        spliced = spliced or abs(nxt - p) != 1
        p = nxt
        rev.append(p)
    return list(reversed(rev)), spliced


def codon_levels(
    coverage: Dict[int, float],
    positions: Sequence[int],
) -> Tuple[float, float, float]:
    """(median codon-bin sum, max codon-bin sum, total) over a window.

    Median is robust to a single spike; codon bins fold in 3-nt periodicity.
    """
    pos = list(positions)
    bins = [
        sum(coverage.get(p, 0.0) for p in pos[i : i + 3]) for i in range(0, max(len(pos) - 2, 0), 3)
    ]
    total = sum(coverage.get(p, 0.0) for p in pos)
    if not bins:
        return total, total, total
    return statistics.median(bins), max(bins), total


def codon_bins(
    coverage: Dict[int, float],
    positions: Sequence[int],
) -> Tuple[np.ndarray, np.ndarray]:
    """(per-codon-bin total, per-codon-bin index-0-only) over a
    transcript-ordered position list, binned in threes from index 0.

    The second array holds the signal at index 0 of each bin, which is the
    codon's first (in-frame) base only when index 0 of ``positions`` is a
    codon's first base. That holds for initiation flanks, which are anchored at
    the start codon's first base with lengths that are multiples of 3.

    Termination flanks are anchored at the base after the stop codon for the
    same reason (scoring.aspects.score_termination_event).

    Trailing 1-2 positions that don't complete a bin are dropped, matching
    :func:`codon_levels`. Returns arrays of length ``len(positions) // 3``.
    """
    pos = list(positions)
    n_bins = len(pos) // 3
    total_bins = np.zeros(n_bins, dtype=float)
    frame0_bins = np.zeros(n_bins, dtype=float)
    for i in range(n_bins):
        triple = pos[i * 3 : i * 3 + 3]
        total_bins[i] = sum(coverage.get(p, 0.0) for p in triple)
        frame0_bins[i] = coverage.get(triple[0], 0.0)
    return total_bins, frame0_bins


def codon_signal_fragment(signal: Sequence[float] | np.ndarray) -> dict:
    """Summarise one transcript-ordered block for exact cross-block CIF.

    The fragment keeps only the first four and last two nucleotide values and, for
    each possible codon start offset, the number of complete codons and the
    number whose first base exceeds the literal 33.33% CIF threshold.  This
    is sufficient to concatenate fragments in transcript order while keeping
    memory bounded; the full nucleotide vector need not be persisted.

    The returned mapping is deliberately JSON/Parquet-friendly so it can be
    carried as a future measurement-family payload.  It is not used by the
    existing block-local CIF path yet.
    """
    values = np.asarray(signal, dtype=float)
    length = int(values.size)
    summaries: list[dict[str, int]] = []
    for offset in range(3):
        n_codons = max((length - offset) // 3, 0)
        if n_codons == 0:
            summaries.append({"n_codons": 0, "dominant_codons": 0})
            continue
        codons = values[offset : offset + 3 * n_codons].reshape(n_codons, 3)
        totals = codons.sum(axis=1)
        dominant = (totals > 0) & (codons[:, 0] / np.where(totals == 0, 1.0, totals) * 100 > 33.33)
        summaries.append({"n_codons": n_codons, "dominant_codons": int(np.count_nonzero(dominant))})
    return {
        "length_nt": length,
        # Four values are needed when the first block begins one or two bases
        # before its annotated codon phase and the first codon crosses a block
        # boundary.  The suffix remains two values because only a single
        # trailing partial codon can be carried forward.
        "prefix": values[:4].tolist(),
        "suffix": values[-2:].tolist(),
        "phase_summaries": summaries,
    }


def zero_signal_fragment(length_nt: int, frame_offset: int) -> dict:
    """Exact :func:`orf_signal_fragment` payload for a span with zero coverage."""
    n = max(int(length_nt), 0)
    if n == 0:
        return {
            "length_nt": 0,
            "prefix": [],
            "suffix": [],
            "phase_summaries": [{"n_codons": 0, "dominant_codons": 0} for _ in range(3)],
            "frame_offset": 0,
        }
    return {
        "length_nt": n,
        "prefix": [0.0] * min(n, 4),
        "suffix": [0.0] * min(n, 2),
        "phase_summaries": [
            {"n_codons": max((n - offset) // 3, 0), "dominant_codons": 0} for offset in range(3)
        ],
        "frame_offset": int(frame_offset),
    }


def orf_signal_vector_and_fragment(
    pos_sorted: np.ndarray,
    cnt_sorted: np.ndarray,
    start: int,
    end: int,
    expected_frame: int,
    strand: int,
    *,
    lo: Optional[int] = None,
    hi: Optional[int] = None,
) -> Tuple[np.ndarray, dict]:
    """Build both :func:`orf_signal_vector` and :func:`orf_signal_fragment` in one pass.

    Reuses precomputed ``lo``/``hi`` searchsorted bounds when supplied and avoids
    allocating dense zero arrays when the span has no coverage (``hi == lo``).
    """
    n = end - start
    if n <= 0:
        return np.zeros(0, dtype=float), zero_signal_fragment(0, 0)
    if lo is None:
        lo = int(np.searchsorted(pos_sorted, start, side="left"))
    if hi is None:
        hi = int(np.searchsorted(pos_sorted, end, side="left"))
    if strand < 0:
        frame_offset = (end - 1 - expected_frame) % 3
    else:
        frame_offset = (expected_frame - start) % 3
    if hi <= lo:
        vec_len = max(n - frame_offset, 0)
        vec_len -= vec_len % 3
        return np.zeros(vec_len, dtype=float), zero_signal_fragment(n, frame_offset)
    values = np.zeros(n, dtype=float)
    values[pos_sorted[lo:hi] - start] = cnt_sorted[lo:hi]
    if strand < 0:
        values = values[::-1]
    trimmed = values[frame_offset:]
    vec = trimmed[: len(trimmed) - (len(trimmed) % 3)]
    return vec, {**codon_signal_fragment(values), "frame_offset": int(frame_offset)}


def orf_signal_fragment(
    pos_sorted: np.ndarray,
    cnt_sorted: np.ndarray,
    start: int,
    end: int,
    expected_frame: int,
    strand: int,
) -> dict:
    """Build a compact raw block fragment in transcript orientation.

    Unlike :func:`orf_signal_vector`, this retains the one- or two-nucleotide
    edge pieces that can complete a codon across the next block.  The
    ``frame_offset`` records the initial codon boundary for the block's
    annotation; report composition uses it only for the first block of a
    feature and then carries boundaries between ranked blocks.
    """
    n = end - start
    if n <= 0:
        return {**codon_signal_fragment([]), "frame_offset": 0}
    lo = int(np.searchsorted(pos_sorted, start, side="left"))
    hi = int(np.searchsorted(pos_sorted, end, side="left"))
    values = np.zeros(n, dtype=float)
    if hi > lo:
        values[pos_sorted[lo:hi] - start] = cnt_sorted[lo:hi]
    if strand < 0:
        values = values[::-1]
        frame_offset = (end - 1 - expected_frame) % 3
    else:
        frame_offset = (expected_frame - start) % 3
    return {**codon_signal_fragment(values), "frame_offset": int(frame_offset)}


def compose_cif_fragments(
    fragments: Sequence[dict], *, initial_offset: Optional[int] = None
) -> Optional[float]:
    """Return exact CIF for ordered :func:`codon_signal_fragment` mappings.

    At most two nucleotide values are carried between adjacent blocks.  A
    block's phase summary is selected after the carry is closed, so codons
    crossing an exon/block boundary are counted once rather than discarded.
    ``initial_offset`` discards leading bases in the first fragment before
    composition. When omitted, the first fragment's ``frame_offset`` is used
    when present. ``None`` is returned when the concatenated sequence contains
    no complete codon.
    """
    carry: list[float] = []
    dominant_total = 0
    codon_total = 0
    for fragment_index, fragment in enumerate(fragments):
        length = int(fragment["length_nt"])
        prefix = [float(value) for value in fragment.get("prefix", [])]
        suffix = [float(value) for value in fragment.get("suffix", [])]
        summaries = fragment["phase_summaries"]
        if fragment_index == 0:
            offset = int(
                fragment.get("frame_offset", 0) if initial_offset is None else initial_offset
            )
            if offset not in (0, 1, 2):
                raise ValueError("initial_offset must be 0, 1, or 2")
            if offset > length:
                return None
            length -= offset
            prefix = prefix[offset:]
            summaries = summaries[offset:]
        if not carry:
            summary = summaries[0]
            codon_total += int(summary["n_codons"])
            dominant_total += int(summary["dominant_codons"])
            tail_length = length % 3
            carry = suffix[-tail_length:] if tail_length else []
            continue

        needed = 3 - len(carry)
        if length < needed:
            carry.extend(prefix[:length])
            continue

        joined = carry + prefix[:needed]
        joined_total = sum(joined)
        if joined_total > 0 and joined[0] / joined_total * 100 > 33.33:
            dominant_total += 1
        codon_total += 1

        summary = summaries[needed]
        codon_total += int(summary["n_codons"])
        dominant_total += int(summary["dominant_codons"])
        tail_length = (length - needed) % 3
        carry = suffix[-tail_length:] if tail_length else []

    if codon_total == 0:
        return None
    return dominant_total / codon_total
