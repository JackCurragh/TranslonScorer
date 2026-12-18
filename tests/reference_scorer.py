"""Scalar reference scorer — test-only independent implementation.

This is the straightforward "loop over events, score each one" scorer. It used
to ship in ``TranslonScorer/scoring/run.py`` alongside the vectorised scorer,
with a docstring asking the two to be kept in sync by hand. Two implementations
of the same decision logic in product code is a standing drift risk, so the
scalar one lives here instead: it exists purely to be compared against the
shipped ``scoring.run.score_events``.

Keeping it (rather than deleting it) is deliberate. Elongation in the product
scorer is a prefix-sum kernel whose arithmetic is not obvious by inspection;
an independent, obviously-correct implementation to diff against is worth more
than the lines it costs. Like the product scorer it makes no calls; compare
calls by passing both outputs through ``policy.apply_aspect_calls``. It must never be imported by product code.
"""

from __future__ import annotations

from typing import Dict, List, Optional

import polars as pl

from TranslonScorer.events import SpliceContext
from TranslonScorer.model import MeasurementParams
from TranslonScorer.scoring.aspects import (
    score_elongation_event,
    score_initiation_event,
    score_junction_event,
    score_termination_event,
)
from TranslonScorer.scoring.evidence import _RECORD_SCHEMA, event_record
from TranslonScorer.scoring.run import DEFAULT_PARAMS

# A-site = P-site one codon 3' along the transcript: +3 genomic on the plus
# strand, -3 on the minus strand. Written out here, not imported, so the
# product's site handling is checked rather than reused.
_SHIFT = {("P", "A"): 3, ("A", "P"): -3}
_ASPECT_SITE = {"init": "P", "term": "A", "elongation": "A"}


def _at_site(coverage: Dict[int, float], coverage_site: str, site: str, strand: int):
    nt = _SHIFT.get((coverage_site, site), 0) * (1 if strand > 0 else -1)
    return {p + nt: c for p, c in coverage.items()} if nt else coverage


def score_events_scalar(
    events: pl.DataFrame,
    coverage: Dict[int, float],
    *,
    overlaps: Optional[Dict[int, list]] = None,
    junction_support: Optional[Dict[int, dict]] = None,
    group: str = "aggregate",
    tier: str = "aggregate",
    params: MeasurementParams = DEFAULT_PARAMS,
    splice_context: Optional[SpliceContext] = None,
    map_track: Optional[Dict[int, dict]] = None,
    coverage_site: str = "P",
) -> pl.DataFrame:
    """Score every event one at a time → the same long-form table as the product.

    Takes coverage as a plain ``{pos: count}`` dict rather than the product's
    ``cov_df``; otherwise the signature and output mirror
    ``scoring.run.score_events`` exactly.
    """
    overlaps = overlaps or {}
    junction_support = junction_support or {}
    map_track = map_track or {}
    rows: List[dict] = []
    for r in events.iter_rows(named=True):
        t, eid = r["type"], r["event_id"]
        cov = _at_site(coverage, coverage_site, _ASPECT_SITE.get(t, coverage_site), r["strand"])
        if t == "init":
            raw = score_initiation_event(
                r["start"],
                r["strand"],
                cov,
                params=params,
                chrom=r.get("chrom"),
                splice_context=splice_context,
            )
        elif t == "term":
            raw = score_termination_event(
                r["start"],
                r["strand"],
                cov,
                params=params,
                chrom=r.get("chrom"),
                splice_context=splice_context,
            )
        elif t == "elongation":
            raw = score_elongation_event(
                r["start"],
                r["end"],
                r["phase"],
                r["strand"],
                cov,
                overlaps.get(eid),
                params=params,
            )
        elif t == "junction":
            raw = score_junction_event(junction_support.get(eid, {}))
        else:
            continue
        if eid in map_track:
            raw = {**raw, **map_track[eid]}
        rows.append(event_record(eid, t, group, tier, raw, params.version))
    return (
        pl.from_dicts(rows, schema=_RECORD_SCHEMA) if rows else pl.DataFrame(schema=_RECORD_SCHEMA)
    )
