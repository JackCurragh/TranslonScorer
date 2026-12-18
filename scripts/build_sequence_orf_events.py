"""Compatibility entry point for finalising chunked sequence event stores.

The chunked builder now lives in :mod:`TranslonScorer.candidates.events`.
This module preserves the historical script import used by downstream
regression tests and notebooks.
"""

import shutil
from pathlib import Path

import polars as pl

from TranslonScorer.candidates.events import _finalise_chrom_events
from TranslonScorer.events import event_overlaps
from TranslonScorer.relationships import candidate_relationships


def finalise_chrom(out: Path, chrom: str, *, include_overlap: bool = True):
    """Merge one chromosome's staged event parts and derive relationships.

    The current builder uses hidden staging directories.  Accept the historical
    public staging names too, because external callers used this script's
    ``finalise_chrom`` helper directly.
    """
    legacy_event_dir = out / "event_parts" / f"chrom={chrom}"
    legacy_link_dir = out / "feature_event_parts" / f"chrom={chrom}"
    if not legacy_event_dir.exists() and not legacy_link_dir.exists():
        return _finalise_chrom_events(out, chrom, include_overlap=include_overlap)

    result = {}
    for parts_name, final_name, unique_cols in (
        ("event_parts", "events", ["event_id"]),
        ("feature_event_parts", "feature_event", None),
    ):
        parts_dir = out / parts_name / f"chrom={chrom}"
        paths = sorted(parts_dir.glob("*.parquet"))
        if not paths:
            continue
        frame = pl.concat([pl.read_parquet(path) for path in paths], how="vertical_relaxed")
        if unique_cols:
            frame = frame.unique(unique_cols, maintain_order=False)
        final_dir = out / final_name
        final_dir.mkdir(parents=True, exist_ok=True)
        frame.write_parquet(final_dir / f"{chrom}.parquet")
        result[final_name] = frame.height
        shutil.rmtree(parts_dir)

    events_path = out / "events" / f"{chrom}.parquet"
    links_path = out / "feature_event" / f"{chrom}.parquet"
    overlap_dir = out / "event_overlap"
    overlap_dir.mkdir(parents=True, exist_ok=True)
    if include_overlap and events_path.exists() and links_path.exists():
        events = pl.read_parquet(events_path)
        links = pl.read_parquet(links_path)
        overlap = event_overlaps(events.filter(pl.col("type") == "elongation"))
        relationships, contention = candidate_relationships(events, links)
        overlap.write_parquet(overlap_dir / f"{chrom}.parquet")
        relationships_dir = out / "candidate_relationships"
        contention_dir = out / "feature_contention"
        relationships_dir.mkdir(parents=True, exist_ok=True)
        contention_dir.mkdir(parents=True, exist_ok=True)
        relationships.write_parquet(relationships_dir / f"{chrom}.parquet")
        contention.write_parquet(contention_dir / f"{chrom}.parquet")
        result["event_overlap"] = overlap.height
        result["candidate_relationships"] = relationships.height
        result["feature_contention"] = contention.height
    else:
        pl.DataFrame(
            schema={
                "event_id": pl.UInt64,
                "other_event_id": pl.UInt64,
                "overlap_start": pl.Int64,
                "overlap_end": pl.Int64,
                "same_frame": pl.Boolean,
            }
        ).write_parquet(overlap_dir / f"{chrom}.parquet")
        result["event_overlap"] = 0
    return result
