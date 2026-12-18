"""Coverage-provider capability convention (duck-typed, no Protocol hierarchy).

The three provider implementations (BamSetProvider, BigwigSetProvider,
MatrixProvider) have genuinely different capabilities. Rather than a set of
runtime-checkable Protocols, capability is expressed by which methods a provider
exposes and honoured by duck typing at the single call site that needs it:

- ``coverage(regions, *, site="A", by_sample=False) -> DataFrame(pos, count[, ...])``
    every provider — the minimal contract (``site`` is ignored by bigwig).
- ``size_factors() -> {sample_id: float}``
    every provider.
- ``junction_support(junctions, *, by_sample=False) -> DataFrame(junction_id, count)``
    BAM/matrix only. BigwigSetProvider defines it to raise NotImplementedError
    (no CIGAR), so callers gate on ``hasattr(provider, "junction_support")`` AND
    catch NotImplementedError (see workflows._junction_support_for_chrom).
- ``mappability_ledger(events) -> DataFrame(MAPPABILITY_LEDGER_SCHEMA)``
    BAM/matrix only.
- ``chromosomes() -> set[str]``
    the contig names the source carries, so the caller can record events on a
    contig the source lacks as ``chromosome_not_found`` instead of losing them.
- ``capabilities``
    a subset of ``CAPABILITIES`` naming what the source can measure; drives
    which evidence is recorded as ``provider_cannot_measure``.

Both ``chromosomes()`` and ``capabilities`` are optional for duck-typed
providers (test doubles): without them the caller falls back to method checks.

Read failures raise :class:`ProviderReadError`. They are never swallowed: an
unreadable file that silently yields no coverage is indistinguishable, further
down, from a locus with no ribosomes.
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, Union

import polars as pl

# What a provider can measure. "coverage" is per-position signal; "strand"
# separates +/- signal; "read_length" means per-read lengths were available
# (so offsets could be applied); "junctions" means CIGAR-level splice support.
CAPABILITIES = frozenset({"coverage", "strand", "read_length", "junctions"})


def file_identity(path: Union[str, Path]) -> dict:
    """Path, size and modification time: enough to tell a changed input apart
    in run provenance without hashing multi-GB files."""
    p = Path(path)
    try:
        st = p.stat()
    except OSError:
        return {"path": str(p), "size": None, "mtime": None}
    return {"path": str(p), "size": st.st_size, "mtime": int(st.st_mtime)}


class ProviderReadError(RuntimeError):
    """A coverage source could not be read (missing, corrupt or unreadable)."""


# ---------------------------------------------------------------------------
# Mappability ledger schema
# ---------------------------------------------------------------------------

MAPPABILITY_LEDGER_SCHEMA: Dict[str, type] = {
    "event_id": pl.UInt64,
    "unique_reads": pl.Float64,
    "multimapper_reads": pl.Float64,
    "mean_loci_per_multiread": pl.Float64,
    "competing_event_ids": pl.Utf8,
}
