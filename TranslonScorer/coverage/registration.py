"""Frame-registration pre-flight for coverage sources.

Every frame-resolved number TranslonScorer produces assumes the input's P-site
positions are registered to codons: that in-frame signal over a translated block
lands on the genomic residue ``abs_frame(phase, strand)``. Nothing in the
coverage asserts this, and a real track once arrived shifted by one nucleotide,
strand-dependently: every high-depth event was periodic and every one was out of
frame. This check runs before scoring (docs/evidence_architecture.md §4.7).

Method: over a reference set of long blocks, take each block's dominant genomic
frame and compare it with the frame the annotation predicts. With correct
registration, shift 0 dominates; a systematic slip of 1 or 2 nt shows up as a
different best shift. Judged per strand, because the real error was
strand-dependent.

Reference (docs/evidence_architecture.md §36): annotated CDS, used as instrument
calibration input only — never as scoring context — when supplied; otherwise
the longest candidate elongation events, which works when the catalogue is
mostly in frame. The result records which reference was used.

Public API
----------
RegistrationParams            — thresholds for the check (all explicit)
RegistrationError             — raised by callers that enforce a failed check
reference_blocks_from_gtf     — annotated CDS blocks as reference
reference_blocks_from_events  — candidate elongation events as reference
check_registration            — provider + reference blocks → result dict
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Dict, List, Tuple

import numpy as np
import polars as pl

from TranslonScorer.model import Region
from TranslonScorer.scoring.primitives import abs_frame, prefix_sums, range_sums
from TranslonScorer.utils.chrom import resolve_chrom

_BLOCK_COLS = ["chrom", "start", "end", "strand", "phase"]


@dataclass(frozen=True)
class RegistrationParams:
    """Thresholds for the registration check.

    min_block_nt    : reference blocks shorter than this are ignored.
    max_blocks      : at most this many (longest) blocks are queried.
    min_reads       : a block needs this much signal to name a dominant frame.
    min_informative : informative blocks needed on a strand to judge it.
    min_margin      : agreement at shift 0 must beat the best other shift by
                      this fraction of informative blocks.
    """

    min_block_nt: int = 90
    max_blocks: int = 2000
    min_reads: float = 100.0
    min_informative: int = 10
    min_margin: float = 0.2


class RegistrationError(RuntimeError):
    """Coverage is periodic in a frame the reference does not predict."""


def reference_blocks_from_events(events: pl.DataFrame) -> pl.DataFrame:
    """Candidate elongation events as reference blocks (the fallback)."""
    return events.filter(pl.col("type") == "elongation").select(_BLOCK_COLS)


def reference_blocks_from_gtf(gtf_path: str) -> pl.DataFrame:
    """Annotated CDS blocks, with phase computed exactly as for scored events."""
    from TranslonScorer.events import extract_events
    from TranslonScorer.io import feature_sources as fs

    blocks, translons = fs.from_gtf(gtf_path, feature_type="CDS")
    events, _, _ = extract_events(blocks, translons)
    return reference_blocks_from_events(events)


def _select(blocks: pl.DataFrame, params: RegistrationParams) -> pl.DataFrame:
    return (
        blocks.with_columns((pl.col("end") - pl.col("start")).alias("_len"))
        .filter(pl.col("_len") >= params.min_block_nt)
        .sort(["_len", "chrom", "start"], descending=[True, False, False])
        .head(params.max_blocks)
        .drop("_len")
    )


def _merged(chrom: str, starts: List[int], ends: List[int]) -> List[Region]:
    """Merge overlapping blocks so no read is fetched twice (the BAM provider
    counts a read once per region it overlaps)."""
    merged: List[Region] = []
    for s, e in sorted(zip(starts, ends)):
        if merged and s <= merged[-1].end:
            merged[-1] = Region(chrom, merged[-1].start, max(merged[-1].end, e))
        else:
            merged.append(Region(chrom, s, e))
    return merged


def _strand_verdict(rows: List[Tuple[int, int, float]], params: RegistrationParams) -> dict:
    n = len(rows)
    if n == 0:
        return {"n_informative": 0, "status": "inconclusive"}
    by_shift = [sum(1 for dom, exp, _ in rows if dom == (exp + s) % 3) / n for s in range(3)]
    best = int(np.argmax(by_shift))
    margin = by_shift[0] - max(by_shift[1], by_shift[2])
    if n < params.min_informative:
        status = "inconclusive"
    elif best == 0 and margin >= params.min_margin:
        status = "pass"
    else:
        status = "fail"
    return {
        "n_informative": n,
        "agreement_by_shift": by_shift,
        "best_shift": best,
        "margin": margin,
        "mean_expected_frame_share": float(np.mean([share for _, _, share in rows])),
        "status": status,
    }


def check_registration(
    provider,
    blocks: pl.DataFrame,
    *,
    site: str = "A",
    params: RegistrationParams = RegistrationParams(),
    reference: str = "annotated_cds",
) -> dict:
    """Judge whether ``provider``'s coverage is registered to ``blocks``' frames.

    Returns a JSON-serialisable dict: overall ``status`` (``pass`` | ``fail`` |
    ``inconclusive``), the ``reference`` used, and per-strand detail —
    informative block count, the fraction of blocks whose dominant frame sits
    at each shift from the predicted one, the best shift, the margin, and the
    mean share of signal in the predicted frame. A strand fails when some
    shift other than 0 wins or shift 0 does not win by ``min_margin``.
    """
    chosen = _select(blocks, params)
    chrom_fn = getattr(provider, "chromosomes", None)
    available = set(chrom_fn()) if callable(chrom_fn) else None
    rows: Dict[int, List[Tuple[int, int, float]]] = {1: [], -1: []}
    for chrom in sorted(chosen["chrom"].unique().to_list()):
        if available is not None and resolve_chrom(str(chrom), available) is None:
            continue
        bl = chosen.filter(pl.col("chrom") == chrom)
        cov = provider.coverage(
            _merged(str(chrom), bl["start"].to_list(), bl["end"].to_list()), site=site
        )
        if cov.is_empty():
            continue
        stranded = "strand" in cov.columns
        for strand in (1, -1):
            b = bl.filter(pl.col("strand") == strand)
            c = cov.filter(pl.col("strand") == strand) if stranded else cov
            if b.is_empty() or c.is_empty():
                continue
            c = c.group_by("pos").agg(pl.col("count").sum())
            p, cum, cum_f = prefix_sums(
                c["pos"].to_numpy().astype(np.int64), c["count"].to_numpy().astype(float)
            )
            total, frames, _ = range_sums(
                p,
                cum,
                cum_f,
                b["start"].to_numpy().astype(np.int64),
                b["end"].to_numpy().astype(np.int64),
            )
            for tot, fr, phase in zip(total, frames, b["phase"].to_list()):
                if tot < params.min_reads:
                    continue
                expected = abs_frame(int(phase), strand)
                rows[strand].append((int(np.argmax(fr)), expected, float(fr[expected] / tot)))

    strands = {"+": _strand_verdict(rows[1], params), "-": _strand_verdict(rows[-1], params)}
    statuses = {v["status"] for v in strands.values()}
    overall = "fail" if "fail" in statuses else ("pass" if "pass" in statuses else "inconclusive")
    return {
        "status": overall,
        "reference": reference,
        "site": site,
        "n_reference_blocks": chosen.height,
        "params": asdict(params),
        "strands": strands,
    }
