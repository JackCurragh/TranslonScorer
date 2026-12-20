"""Geometric relationships between candidate translons.

Which candidates could explain the same observations (docs/evidence_architecture.md
§13, §20): elongation blocks overlapping in the same or another reading frame,
spans nested inside one another, starts or stops close enough to share a boundary
window. Geometry only — no candidate is treated as trusted context; belief is an
output of locus resolution (§12), not an input here.

Relations that are simply "the same event" — shares_start, shares_stop,
shares_elongation_block — are already recorded in ``feature_event`` and are
derived on demand by :func:`shared_event_relationships` instead of being stored
pairwise: a stop shared by k candidates would otherwise cost k² rows.

Public API
----------
RELATIONS                   — stored relation vocabulary
candidate_relationships     — events + feature_event → (relationships, feature_contention)
shared_event_relationships  — feature_event → shares_* pairs (a view, not stored)
"""

from __future__ import annotations

from typing import Dict, List, Optional, Sequence, Tuple

import polars as pl

from TranslonScorer.events import event_overlaps

RELATIONS = (
    "overlapping_same_frame",
    "overlapping_other_frame",
    "nested_in",
    "contains",
    "nearby_start",
    "nearby_stop",
)

ATTRIBUTION_STATES = (
    "UNIQUE_EVENT_SUPPORT",
    "SHARED_EVENT_SUPPORT",
    "COMPETING_MODELS",
    "ATTRIBUTION_UNRESOLVED",
    "NO_COMPETITOR_IDENTIFIED",
    "ATTRIBUTION_UNTESTABLE",
)

RELATIONSHIP_SCHEMA = {
    "feature_id": pl.Utf8,
    "other_feature_id": pl.Utf8,
    "relation": pl.Utf8,
    "chrom": pl.Utf8,
    "strand": pl.Int64,
    # overlap interval (overlaps), the inner span (nested), or the two
    # boundary positions (nearby_*), genomic 0-based half-open
    "region_start": pl.Int64,
    "region_end": pl.Int64,
    "overlap_nt": pl.Int64,  # overlaps and nesting; null for nearby_*
    "distance_nt": pl.Int64,  # nearby_* only
}

CONTENTION_SCHEMA = {
    "feature_id": pl.Utf8,
    "elongation_nt": pl.Int64,
    "shared_nt": pl.Int64,  # in blocks another candidate claims identically
    "same_frame_overlap_nt": pl.Int64,
    "other_frame_overlap_nt": pl.Int64,
    "unique_nt": pl.Int64,  # claimed by no other candidate, in any frame
    "unique_segment_present": pl.Boolean,
    "fully_contended_other_frame": pl.Boolean,
}

_SHARED_RELATION = {
    "init": "shares_start",
    "term": "shares_stop",
    "elongation": "shares_elongation_block",
}


def _empty(schema: dict) -> pl.DataFrame:
    return pl.DataFrame(schema=schema)


def _elongation(events: pl.DataFrame, feature_event: pl.DataFrame):
    elong = events.filter(pl.col("type") == "elongation").select(
        pl.col("event_id").cast(pl.UInt64), "chrom", "strand", "start", "end", "phase"
    )
    fe = (
        feature_event.filter(pl.col("role") == "elongation")
        .select("feature_id", pl.col("event_id").cast(pl.UInt64))
        .unique()
    )
    return elong, fe


def _overlap_relationships(elong, fe, overlaps) -> pl.DataFrame:
    if overlaps.is_empty():
        return _empty(RELATIONSHIP_SCHEMA)
    located = overlaps.join(elong.select("event_id", "chrom", "strand"), on="event_id")
    pairs = located.join(fe.rename({"feature_id": "f1"}), on="event_id").join(
        fe.rename({"feature_id": "f2", "event_id": "other_event_id"}), on="other_event_id"
    )
    pairs = pairs.filter(pl.col("f1") != pl.col("f2"))
    both = pl.concat(
        [
            pairs.select(
                pl.col("f1").alias("feature_id"),
                pl.col("f2").alias("other_feature_id"),
                pl.exclude("f1", "f2"),
            ),
            pairs.select(
                pl.col("f2").alias("feature_id"),
                pl.col("f1").alias("other_feature_id"),
                pl.exclude("f1", "f2"),
            ),
        ]
    )
    return (
        both.group_by(["feature_id", "other_feature_id", "same_frame"])
        .agg(
            pl.col("chrom").first(),
            pl.col("strand").first(),
            pl.col("overlap_start").min().alias("region_start"),
            pl.col("overlap_end").max().alias("region_end"),
            (pl.col("overlap_end") - pl.col("overlap_start")).sum().alias("overlap_nt"),
        )
        .with_columns(
            pl.when(pl.col("same_frame"))
            .then(pl.lit("overlapping_same_frame"))
            .otherwise(pl.lit("overlapping_other_frame"))
            .alias("relation"),
            pl.lit(None, dtype=pl.Int64).alias("distance_nt"),
        )
        .select(list(RELATIONSHIP_SCHEMA))
        .cast(RELATIONSHIP_SCHEMA)
    )


def _nested_relationships(elong, fe) -> pl.DataFrame:
    spans = (
        fe.join(elong, on="event_id")
        .group_by("feature_id")
        .agg(
            pl.col("chrom").first(),
            pl.col("strand").first(),
            pl.col("start").min(),
            pl.col("end").max(),
        )
    )
    rows: List[tuple] = []
    for (chrom, strand), grp in spans.group_by(["chrom", "strand"]):
        recs = (
            grp.sort(["start", "end"], descending=[False, True])
            .select(["feature_id", "start", "end"])
            .rows()
        )
        active: List[Tuple[int, str, int]] = []
        for fid, start, end in recs:
            active = [a for a in active if a[0] > start]
            for a_end, a_id, a_start in active:
                if a_end >= end and not (a_start == start and a_end == end):
                    span = end - start
                    rows.append((fid, a_id, "nested_in", chrom, strand, start, end, span, None))
                    rows.append((a_id, fid, "contains", chrom, strand, start, end, span, None))
            active.append((end, fid, start))
    if not rows:
        return _empty(RELATIONSHIP_SCHEMA)
    return pl.DataFrame(rows, schema=RELATIONSHIP_SCHEMA, orient="row")


def _nearby_relationships(
    events, feature_event, event_type: str, relation: str, window_nt: int
) -> pl.DataFrame:
    points = (
        feature_event.filter(pl.col("role") == event_type)
        .select("feature_id", pl.col("event_id").cast(pl.UInt64))
        .join(
            events.filter(pl.col("type") == event_type).select(
                pl.col("event_id").cast(pl.UInt64), "chrom", "strand", pl.col("start").alias("pos")
            ),
            on="event_id",
        )
    )
    rows: List[tuple] = []
    for (chrom, strand), grp in points.group_by(["chrom", "strand"]):
        by_pos: Dict[int, List[str]] = {}
        for fid, pos in grp.select(["feature_id", "pos"]).rows():
            by_pos.setdefault(int(pos), []).append(fid)
        positions = sorted(by_pos)
        for i, p in enumerate(positions):
            j = i + 1
            while j < len(positions) and positions[j] - p <= window_nt:
                q = positions[j]
                for f in by_pos[p]:
                    for g in by_pos[q]:
                        rows.append((f, g, relation, chrom, strand, p, q + 1, None, q - p))
                        rows.append((g, f, relation, chrom, strand, p, q + 1, None, q - p))
                j += 1
    if not rows:
        return _empty(RELATIONSHIP_SCHEMA)
    return pl.DataFrame(rows, schema=RELATIONSHIP_SCHEMA, orient="row")


def _union_length(intervals: Sequence[Tuple[int, int]]) -> int:
    """Total length covered by possibly-overlapping half-open intervals."""
    merged: List[List[int]] = []
    for s, e in sorted(intervals):
        if merged and s <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    return sum(e - s for s, e in merged)


def _feature_contention(elong, fe, overlaps) -> pl.DataFrame:
    if fe.is_empty():
        return _empty(CONTENTION_SCHEMA)
    per_event: Dict[int, Dict[bool, List[Tuple[int, int]]]] = {}
    for e1, e2, s, e, same in overlaps.select(
        ["event_id", "other_event_id", "overlap_start", "overlap_end", "same_frame"]
    ).rows():
        for eid in (e1, e2):
            per_event.setdefault(int(eid), {True: [], False: []})[bool(same)].append((s, e))
    n_features = fe.group_by("event_id").len()
    ev = elong.select("event_id", (pl.col("end") - pl.col("start")).alias("length")).join(
        n_features, on="event_id", how="left"
    )
    rows = []
    for eid, length, n in ev.rows():
        ivs = per_event.get(int(eid), {True: [], False: []})
        same_nt = _union_length(ivs[True])
        other_nt = _union_length(ivs[False])
        any_nt = _union_length(ivs[True] + ivs[False])
        shared = (n or 0) > 1
        unique = 0 if shared else length - any_nt
        rows.append((eid, length, length if shared else 0, same_nt, other_nt, unique))
    stats = pl.DataFrame(
        rows,
        schema={
            "event_id": pl.UInt64,
            "length": pl.Int64,
            "shared_nt": pl.Int64,
            "same_nt": pl.Int64,
            "other_nt": pl.Int64,
            "unique_nt": pl.Int64,
        },
        orient="row",
    )
    return (
        fe.join(stats, on="event_id")
        .group_by("feature_id")
        .agg(
            pl.col("length").sum().alias("elongation_nt"),
            pl.col("shared_nt").sum(),
            pl.col("same_nt").sum().alias("same_frame_overlap_nt"),
            pl.col("other_nt").sum().alias("other_frame_overlap_nt"),
            pl.col("unique_nt").sum(),
        )
        .with_columns(
            (pl.col("unique_nt") > 0).alias("unique_segment_present"),
            (
                (pl.col("elongation_nt") > 0)
                & (pl.col("other_frame_overlap_nt") >= pl.col("elongation_nt"))
            ).alias("fully_contended_other_frame"),
        )
        .select(list(CONTENTION_SCHEMA))
        .cast(CONTENTION_SCHEMA)
        .sort("feature_id")
    )


def compute_feature_contention(
    events: pl.DataFrame,
    feature_event: pl.DataFrame,
    *,
    overlaps: Optional[pl.DataFrame] = None,
) -> pl.DataFrame:
    """Compute per-feature geometric contention without materialising pairwise
    relationship rows (O(|E| log |E|) via sweep-line overlaps).

    Returns ``CONTENTION_SCHEMA`` columns: ``feature_id``, ``elongation_nt``,
    ``shared_nt``, ``same_frame_overlap_nt``, ``other_frame_overlap_nt``,
    ``unique_nt``, ``unique_segment_present``, ``fully_contended_other_frame``.
    """
    elong, fe = _elongation(events, feature_event)
    ov = overlaps if overlaps is not None else event_overlaps(elong)
    return _feature_contention(elong, fe, ov)


def candidate_relationships(
    events: pl.DataFrame,
    feature_event: pl.DataFrame,
    *,
    window_nt: int = 60,
    overlaps: Optional[pl.DataFrame] = None,
) -> Tuple[pl.DataFrame, pl.DataFrame]:
    """(relationships, feature_contention) for one event set.

    ``relationships``: one row per (feature, other feature, relation), in both
    directions, for every relation in :data:`RELATIONS`. ``window_nt`` bounds
    ``nearby_start``/``nearby_stop`` (default 60 nt, the widest boundary flank).

    ``feature_contention``: per feature, how much of its elongation span other
    candidates claim — identically (``shared_nt``), overlapping in the same
    frame, overlapping in another frame — and how much is candidate-unique
    (``unique_nt``). A candidate with no unique segment is one whose evidence
    can only come from signal it shares with others.
    """
    elong, fe = _elongation(events, feature_event)
    ov = overlaps if overlaps is not None else event_overlaps(elong)
    relationships = pl.concat(
        [
            _overlap_relationships(elong, fe, ov),
            _nested_relationships(elong, fe),
            _nearby_relationships(events, feature_event, "init", "nearby_start", window_nt),
            _nearby_relationships(events, feature_event, "term", "nearby_stop", window_nt),
        ]
    ).sort(["feature_id", "relation", "other_feature_id"])
    return relationships, _feature_contention(elong, fe, ov)


def shared_event_relationships(
    feature_event: pl.DataFrame, roles: Sequence[str] = ("init", "term", "elongation")
) -> pl.DataFrame:
    """shares_start / shares_stop / shares_elongation_block pairs, derived from
    ``feature_event`` on demand (not stored: quadratic in group size).

    Returns feature_id, other_feature_id, relation, n_shared_events.
    """
    fe = (
        feature_event.filter(pl.col("role").is_in(list(roles)))
        .select("feature_id", pl.col("event_id").cast(pl.UInt64), "role")
        .unique()
    )
    pairs = fe.join(fe, on=["event_id", "role"], suffix="_other").filter(
        pl.col("feature_id") != pl.col("feature_id_other")
    )
    return (
        pairs.group_by(["feature_id", "feature_id_other", "role"])
        .agg(pl.len().cast(pl.Int64).alias("n_shared_events"))
        .select(
            "feature_id",
            pl.col("feature_id_other").alias("other_feature_id"),
            pl.col("role").replace_strict(_SHARED_RELATION).alias("relation"),
            "n_shared_events",
        )
        .sort(["feature_id", "relation", "other_feature_id"])
    )


def explain_attribution(
    events: pl.DataFrame,
    feature_event: pl.DataFrame,
    scores: Optional[pl.DataFrame] = None,
    *,
    relationships: Optional[pl.DataFrame] = None,
    contention: Optional[pl.DataFrame] = None,
    relationship_scope: str = "complete",
    window_nt: int = 60,
) -> pl.DataFrame:
    """Summarise attribution uncertainty without changing observations.

    ``scores`` is the raw event-score table, optionally filtered by the caller
    to one group/tier.  It is used only to distinguish testable from unavailable
    elongation evidence; no score is reweighted or recomputed.  When geometry
    tables are omitted they are derived from the complete supplied event store.

    ``relationship_scope`` is recorded in every row.  Callers using a candidate
    subset must pass ``"partial"``; a partial graph never masquerades as a
    complete competition explanation.
    """
    if relationship_scope not in {"complete", "partial"}:
        raise ValueError("relationship_scope must be 'complete' or 'partial'")
    elongation = feature_event.filter(pl.col("role") == "elongation").select(
        "feature_id", pl.col("event_id").cast(pl.UInt64)
    )
    if relationships is None or contention is None:
        derived_relationships, derived_contention = candidate_relationships(
            events, feature_event, window_nt=window_nt
        )
        relationships = relationships if relationships is not None else derived_relationships
        contention = contention if contention is not None else derived_contention

    feature_ids = sorted(feature_event["feature_id"].unique().to_list())
    event_to_features: Dict[int, set[str]] = {}
    feature_events: Dict[str, set[int]] = {str(fid): set() for fid in feature_ids}
    for fid, eid in elongation.iter_rows():
        fid = str(fid)
        eid = int(eid)
        feature_events.setdefault(fid, set()).add(eid)
        event_to_features.setdefault(eid, set()).add(fid)
    shared_by_feature: Dict[str, set[int]] = {fid: set() for fid in feature_events}
    for eid, fids in event_to_features.items():
        if len(fids) > 1:
            for fid in fids:
                shared_by_feature.setdefault(fid, set()).add(eid)

    score_by_event: Dict[int, dict] = {}
    if scores is not None and not scores.is_empty() and "aspect" in scores.columns:
        elong_scores = scores.filter(pl.col("aspect") == "elongation")
        for row in elong_scores.iter_rows(named=True):
            score_by_event.setdefault(int(row["event_id"]), row)

    rel_by_feature: Dict[str, List[dict]] = {fid: [] for fid in feature_events}
    if relationships is not None and not relationships.is_empty():
        for row in relationships.iter_rows(named=True):
            rel_by_feature.setdefault(str(row["feature_id"]), []).append(row)
    contention_by_feature: Dict[str, dict] = {}
    if contention is not None and not contention.is_empty():
        contention_by_feature = {
            str(row["feature_id"]): row for row in contention.iter_rows(named=True)
        }

    rows: List[dict] = []
    for feature_id in sorted(feature_events):
        event_ids = feature_events[feature_id]
        observed = [score_by_event[eid] for eid in event_ids if eid in score_by_event]
        testable = [
            row
            for row in observed
            if row.get("unavailable_reason") is None and row.get("metric") is not None
        ]
        rels = rel_by_feature.get(feature_id, [])
        competitor_ids = sorted(
            {
                str(row["other_feature_id"])
                for row in rels
                if row.get("other_feature_id") is not None
            }
        )
        relation_names = sorted({str(row["relation"]) for row in rels})
        cont = contention_by_feature.get(feature_id, {})
        unique_nt = cont.get("unique_nt")
        shared_nt = cont.get("shared_nt")
        unique_event_count = len(event_ids - shared_by_feature.get(feature_id, set()))
        has_other_frame = bool(
            {"overlapping_other_frame", "nested_in", "contains"} & set(relation_names)
        )
        reasons: List[str] = []
        if shared_by_feature.get(feature_id):
            reasons.append("shared_event")
        if relation_names:
            reasons.append("geometric_competitor")
        if has_other_frame:
            reasons.append("other_frame_or_nested_overlap")
        if unique_nt == 0 or (unique_nt is None and unique_event_count == 0):
            reasons.append("no_unique_segment")
        if not testable:
            reasons.append("no_testable_elongation_measurement")

        if not testable:
            state = "ATTRIBUTION_UNTESTABLE"
        elif has_other_frame:
            state = "COMPETING_MODELS"
        elif shared_by_feature.get(feature_id) and unique_event_count:
            state = "ATTRIBUTION_UNRESOLVED"
        elif shared_by_feature.get(feature_id):
            state = "SHARED_EVENT_SUPPORT"
        elif rels:
            state = "ATTRIBUTION_UNRESOLVED"
        elif unique_event_count:
            state = "UNIQUE_EVENT_SUPPORT"
            reasons.append("no_competitor_identified")
        else:
            state = "NO_COMPETITOR_IDENTIFIED"

        rows.append(
            {
                "feature_id": feature_id,
                "attribution_state": state,
                "attribution_reason": sorted(set(reasons)),
                "relationship_scope": relationship_scope,
                "relationship_graph_complete": relationship_scope == "complete",
                "competitor_ids": competitor_ids,
                "relationship_types": relation_names,
                "n_competitors": len(competitor_ids),
                "n_shared_events": len(shared_by_feature.get(feature_id, set())),
                "n_elongation_events": len(event_ids),
                "n_testable_elongation_events": len(testable),
                "n_observed_elongation_events": len(observed),
                "n_unique_elongation_events": unique_event_count,
                "elongation_nt": cont.get("elongation_nt"),
                "shared_nt": shared_nt,
                "unique_nt": unique_nt,
                "same_frame_overlap_nt": cont.get("same_frame_overlap_nt"),
                "other_frame_overlap_nt": cont.get("other_frame_overlap_nt"),
            }
        )
    return pl.DataFrame(rows)
