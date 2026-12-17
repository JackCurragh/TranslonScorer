"""Candidate relationships and contention (TranslonScorer/relationships.py)."""

from __future__ import annotations

import polars as pl

from TranslonScorer.events import _contention, event_overlaps, extract_events
from TranslonScorer.relationships import (
    RELATIONS,
    candidate_relationships,
    explain_attribution,
    shared_event_relationships,
)

# + strand, one chromosome:
#   CDS  canonical ORF          [100, 400)
#   TRUNC N-terminal truncation [160, 400)  same frame, same stop, start 60 nt away
#   OOF  internal ORF, frame +1 [201, 291)  inside both, other frame
#   UORF upstream ORF           [20, 50)    unrelated
#   CDS2 an isoform of CDS      [100, 400)  identical block (shares everything)
_TRANSLONS = [
    ("CDS", 100, 400),
    ("TRUNC", 160, 400),
    ("OOF", 201, 291),
    ("UORF", 20, 50),
    ("CDS2", 100, 400),
]


def _inputs():
    translons = pl.DataFrame(
        {
            "translon_id": [t for t, _, _ in _TRANSLONS],
            "bed_chrom": ["chr1"] * len(_TRANSLONS),
            "bed_start": [s for _, s, _ in _TRANSLONS],
            "bed_end": [e for _, _, e in _TRANSLONS],
            "seq_region_strand": [1] * len(_TRANSLONS),
        }
    )
    blocks = translons.with_columns(
        pl.lit(1).alias("translation_block_rank"),
        (pl.col("bed_end") - pl.col("bed_start")).alias("block_length_nt"),
    )
    return extract_events(blocks, translons)


def _rel(relationships, a, b):
    return set(
        relationships.filter((pl.col("feature_id") == a) & (pl.col("other_feature_id") == b))[
            "relation"
        ].to_list()
    )


def test_overlap_sweep_is_shared_with_scoring_contention():
    events, _, overlap = _inputs()
    elong = events.filter(pl.col("type") == "elongation")
    pairs = event_overlaps(elong)
    assert pairs["same_frame"].sum() == 1  # CDS block vs TRUNC block
    assert (~pairs["same_frame"]).sum() == 2  # OOF vs each of them
    assert overlap.height == _contention(elong).height == 4  # other-frame, both directions


def test_relationships_between_the_candidates():
    events, fe, _ = _inputs()
    rel, _ = candidate_relationships(events, fe)
    assert set(rel["relation"].unique().to_list()) <= set(RELATIONS)
    assert _rel(rel, "TRUNC", "CDS") == {"overlapping_same_frame", "nested_in", "nearby_start"}
    assert _rel(rel, "CDS", "TRUNC") == {"overlapping_same_frame", "contains", "nearby_start"}
    assert _rel(rel, "OOF", "CDS") == {"overlapping_other_frame", "nested_in"}
    assert _rel(rel, "UORF", "CDS") == set()
    assert _rel(rel, "CDS", "CDS2") == set()  # identical: a shared event, not an overlap
    oof = rel.filter(
        (pl.col("feature_id") == "OOF")
        & (pl.col("other_feature_id") == "TRUNC")
        & (pl.col("relation") == "overlapping_other_frame")
    ).row(0, named=True)
    assert (oof["region_start"], oof["region_end"], oof["overlap_nt"]) == (201, 291, 90)
    near = rel.filter((pl.col("feature_id") == "TRUNC") & (pl.col("relation") == "nearby_start"))
    assert set(zip(near["other_feature_id"], near["distance_nt"])) == {
        ("CDS", 60),
        ("CDS2", 60),
        ("OOF", 41),
    }


def test_nearby_window_is_a_parameter():
    events, fe, _ = _inputs()
    rel, _ = candidate_relationships(events, fe, window_nt=30)
    assert "nearby_start" not in _rel(rel, "TRUNC", "CDS")


def test_contention_separates_shared_overlapping_and_unique():
    events, fe, _ = _inputs()
    _, cont = candidate_relationships(events, fe)
    rows = {r["feature_id"]: r for r in cont.iter_rows(named=True)}
    assert rows["UORF"]["unique_nt"] == 30 and rows["UORF"]["unique_segment_present"]
    assert rows["OOF"]["other_frame_overlap_nt"] == 90
    assert rows["OOF"]["fully_contended_other_frame"] and rows["OOF"]["unique_nt"] == 0
    # CDS and CDS2 claim the identical block: all of it is shared, none unique
    assert rows["CDS"]["shared_nt"] == 300 and rows["CDS"]["unique_nt"] == 0
    assert rows["TRUNC"]["same_frame_overlap_nt"] == 240
    assert not rows["TRUNC"]["unique_segment_present"]


def test_shared_event_relationships_are_derived_not_stored():
    events, fe, _ = _inputs()
    rel, _ = candidate_relationships(events, fe)
    assert not rel["relation"].str.starts_with("shares_").any()
    shared = shared_event_relationships(fe)
    cds = shared.filter((pl.col("feature_id") == "CDS") & (pl.col("other_feature_id") == "CDS2"))
    assert set(cds["relation"].to_list()) == {
        "shares_start",
        "shares_stop",
        "shares_elongation_block",
    }
    trunc = shared.filter((pl.col("feature_id") == "TRUNC") & (pl.col("other_feature_id") == "CDS"))
    assert trunc["relation"].to_list() == ["shares_stop"]


def test_attribution_explanation_is_explicit_and_does_not_reweight_scores():
    events, fe, _ = _inputs()
    rel, cont = candidate_relationships(events, fe)
    elong_ids = events.filter(pl.col("type") == "elongation")["event_id"].to_list()
    scores = pl.DataFrame(
        {
            "event_id": pl.Series(elong_ids, dtype=pl.UInt64),
            "aspect": ["elongation"] * len(elong_ids),
            "metric": [0.8] * len(elong_ids),
            "unavailable_reason": [None] * len(elong_ids),
        }
    )
    explanation = explain_attribution(events, fe, scores, relationships=rel, contention=cont)
    rows = {row["feature_id"]: row for row in explanation.iter_rows(named=True)}
    assert rows["UORF"]["attribution_state"] == "UNIQUE_EVENT_SUPPORT"
    assert rows["OOF"]["attribution_state"] == "COMPETING_MODELS"
    assert rows["CDS"]["relationship_graph_complete"] is True
    assert "other_frame_or_nested_overlap" in rows["OOF"]["attribution_reason"]

    unavailable = scores.with_columns(
        pl.lit("provider_cannot_measure").alias("unavailable_reason"),
        pl.lit(None, dtype=pl.Float64).alias("metric"),
    )
    untestable = explain_attribution(events, fe, unavailable, relationships=rel, contention=cont)
    assert set(untestable["attribution_state"]) == {"ATTRIBUTION_UNTESTABLE"}


def test_extraction_writes_relationship_tables(tmp_path):
    from TranslonScorer.events import write_events
    from TranslonScorer.io.store import read_candidate_relationships, read_feature_contention

    events, fe, _ = _inputs()
    translons = pl.DataFrame(
        {
            "translon_id": [t for t, _, _ in _TRANSLONS],
            "bed_chrom": ["chr1"] * len(_TRANSLONS),
            "bed_start": [s for _, s, _ in _TRANSLONS],
            "bed_end": [e for _, _, e in _TRANSLONS],
            "seq_region_strand": [1] * len(_TRANSLONS),
        }
    )
    blocks = translons.with_columns(
        pl.lit(1).alias("translation_block_rank"),
        (pl.col("bed_end") - pl.col("bed_start")).alias("block_length_nt"),
    )
    summary = write_events(blocks, translons, str(tmp_path))
    assert summary["candidate_relationships"] > 0
    assert read_candidate_relationships(str(tmp_path)).height == summary["candidate_relationships"]
    assert read_feature_contention(str(tmp_path)).height == len(_TRANSLONS)
