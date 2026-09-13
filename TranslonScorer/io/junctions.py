"""One definition of junction support, shared by every read-level provider.

Before this module the BAM provider and the matrix partition scanner each
carried their own copy of the read classification, and the two had drifted:
only one applied a multimapper policy, neither checked strand, and they fetched
different windows. Junction evidence must mean the same thing whichever
provider produced it, so the rules live here once:

- **Which reads count.** Unmapped, secondary and supplementary alignments never
  do. Reads must be on the junction's strand (Ribo-seq is stranded; an
  antisense spliced read is not footprint support for a sense junction).
  Multimappers are excluded under ``multimap="unique"``.
- **How a read is classified at a junction.**
  ``span_conf``  — has an intron from exactly ``donor`` to ``acceptor`` with at
                   least ``min_overhang`` aligned bases on both sides;
  ``span_short`` — the same intron, but a shorter overhang on either side
                   (the mapping of a short overhang is ambiguous);
  ``unspliced``  — aligned straight through the donor (reads intron sequence).
  A read that is none of these (e.g. spliced to a different acceptor) is not
  counted for this junction.

Coordinates are 0-based: ``donor`` is the first intronic base (the upstream
block's exclusive end), ``acceptor`` the first base of the downstream block —
the convention ``events.extract_events`` uses for junction events.

Public API
----------
JunctionReadPolicy  — which reads count (overhang, multimapper, strand)
JUNCTION_KINDS      — the three read categories, in reporting order
classify_blocks     — aligned blocks → junction category or None
read_counts         — whether one alignment is eligible under a policy
junction_reads      — iterate (alignment, category) at one junction
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING, Iterator, Optional, Sequence, Tuple, Union

from TranslonScorer.io.bam import is_unique

if TYPE_CHECKING:
    from pysam import AlignedSegment, AlignmentFile

JUNCTION_KINDS = ("span_conf", "span_short", "unspliced")


@dataclass(frozen=True)
class JunctionReadPolicy:
    """Which alignments count as junction evidence.

    min_overhang : aligned bases required on BOTH sides of the intron for a
                   spanning read to count as ``span_conf``.
    multimap     : ``"unique"`` excludes multimappers (see ``io.bam.is_unique``);
                   ``"all"`` keeps them. Each provider passes the same policy its
                   coverage uses: the BAM provider its ``multimap`` setting, the
                   matrix path ``"all"`` (its coverage keeps multimappers).
    require_strand : count only reads on the junction's strand.
    """

    min_overhang: int = 6
    multimap: str = "unique"
    require_strand: bool = True

    def __post_init__(self) -> None:
        if self.multimap not in {"unique", "all"}:
            raise ValueError(f"multimap must be 'unique' or 'all', got {self.multimap!r}")
        if self.min_overhang < 1:
            raise ValueError("min_overhang must be >= 1")


def _strand_int(strand: Union[int, str]) -> int:
    if strand in (1, "+", "1"):
        return 1
    if strand in (-1, "-", "-1"):
        return -1
    raise ValueError(f"unrecognised strand {strand!r}")


def classify_blocks(
    blocks: Sequence[Tuple[int, int]],
    donor: int,
    acceptor: int,
    *,
    min_overhang: int,
) -> Optional[str]:
    """Junction category of one alignment from its aligned reference blocks.

    ``blocks`` are ascending, half-open ``(start, end)`` reference intervals
    (``pysam.AlignedSegment.get_blocks()``).
    """
    for i in range(len(blocks) - 1):
        if blocks[i][1] == donor and blocks[i + 1][0] == acceptor:
            overhang = min(blocks[i][1] - blocks[i][0], blocks[i + 1][1] - blocks[i + 1][0])
            return "span_conf" if overhang >= min_overhang else "span_short"
    for start, end in blocks:
        if start <= donor - 1 and end >= donor + 1:
            return "unspliced"
    return None


def read_counts(rec: AlignedSegment, strand: Union[int, str], policy: JunctionReadPolicy) -> bool:
    """Whether alignment ``rec`` is eligible as junction evidence at all."""
    if rec.is_unmapped or rec.is_secondary or rec.is_supplementary:
        return False
    if policy.multimap == "unique" and not is_unique(rec):
        return False
    if policy.require_strand and (-1 if rec.is_reverse else 1) != _strand_int(strand):
        return False
    return True


def junction_reads(
    bam: AlignmentFile,
    chrom: str,
    donor: int,
    acceptor: int,
    strand: Union[int, str],
    policy: JunctionReadPolicy,
) -> Iterator[Tuple[AlignedSegment, str]]:
    """Yield ``(alignment, category)`` for every eligible read at one junction.

    ``bam`` is an open ``pysam.AlignmentFile``; ``chrom`` must already be the
    BAM's own spelling (resolve it with ``utils.chrom.resolve_chrom``). The fetch
    window ``[donor-1, donor+1)`` contains every read that can be classified:
    a matching spliced read has a block ending at ``donor`` and an unspliced one
    covers ``donor-1`` and ``donor``.
    """
    for rec in bam.fetch(chrom, max(0, donor - 1), donor + 1):
        if not read_counts(rec, strand, policy):
            continue
        kind = classify_blocks(rec.get_blocks(), donor, acceptor, min_overhang=policy.min_overhang)
        if kind is not None:
            yield rec, kind
