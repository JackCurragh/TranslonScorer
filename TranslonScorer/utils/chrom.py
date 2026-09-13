"""One chromosome-name resolver for every coverage source and feature source.

Annotations, alignments and coverage tracks disagree about naming: Ensembl and
GENCODE use ``1`` / ``MT``, UCSC uses ``chr1`` / ``chrM``. Every place that
matches a requested chromosome against the names a source actually carries goes
through :func:`resolve_chrom`, so the equivalences are defined once and a miss is
always an explicit ``None`` (or :class:`ChromosomeNotFound`) that the caller has
to handle — never a silently empty result.

Public API
----------
chrom_aliases       — equivalent spellings of one chromosome, exact name first
resolve_chrom       — the spelling a source uses for a chromosome, or None
require_chrom       — as resolve_chrom, but raise ChromosomeNotFound on a miss
ChromosomeNotFound  — raised by require_chrom; names the source and its contigs
"""

from __future__ import annotations

from typing import Collection, Optional, Tuple

# Mitochondrial genome spellings across Ensembl (MT), UCSC (chrM) and the odd
# hybrid; all four name the same contig.
_MITO = ("M", "MT", "chrM", "chrMT")


def chrom_aliases(name: str) -> Tuple[str, ...]:
    """Equivalent spellings of ``name``, in preference order (``name`` first).

    ``1`` ↔ ``chr1``, and the mitochondrial spellings ``M``/``MT``/``chrM``/
    ``chrMT`` are all mutually equivalent.
    """
    has_prefix = name.startswith("chr")
    bare = name[3:] if has_prefix else name
    out = [name, bare if has_prefix else f"chr{name}"]
    if bare in ("M", "MT"):
        out.extend(_MITO)
    return tuple(dict.fromkeys(out))


def resolve_chrom(name: str, available: Collection[str]) -> Optional[str]:
    """The spelling ``available`` uses for chromosome ``name``, or None.

    The exact name wins when present, so a source that carries both ``1`` and
    ``chr1`` (unusual, but it happens with merged references) resolves to the
    name that was asked for.
    """
    for candidate in chrom_aliases(name):
        if candidate in available:
            return candidate
    return None


class ChromosomeNotFound(LookupError):
    """A requested chromosome has no equivalent in a source's contigs."""

    def __init__(self, name: str, source: str, available: Collection[str]) -> None:
        shown = sorted(available)
        preview = ", ".join(shown[:8]) + (", …" if len(shown) > 8 else "")
        super().__init__(
            f"chromosome {name!r} not found in {source} (tried "
            f"{', '.join(chrom_aliases(name))}; source has {len(shown)} contigs: {preview})"
        )
        self.name = name
        self.source = source


def require_chrom(name: str, available: Collection[str], *, source: str) -> str:
    """As :func:`resolve_chrom`, but raise :class:`ChromosomeNotFound` on a miss."""
    resolved = resolve_chrom(name, available)
    if resolved is None:
        raise ChromosomeNotFound(name, source, available)
    return resolved
