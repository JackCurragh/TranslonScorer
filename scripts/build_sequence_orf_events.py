"""Compatibility entry point for finalising chunked sequence event stores.

The chunked builder now lives in :mod:`TranslonScorer.candidates.events`.
This module preserves the historical script import used by downstream
regression tests and notebooks.
"""

from TranslonScorer.candidates.events import _finalise_chrom_events


def finalise_chrom(out, chrom, *, include_overlap=True):
    """Merge one chromosome's staged event parts and derive relationships."""
    return _finalise_chrom_events(out, chrom, include_overlap=include_overlap)
