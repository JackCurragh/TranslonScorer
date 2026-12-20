"""Chunked, chromosome-complete event-store construction from sequence candidates.

Consumes partitioned candidate Parquet files directly (no BED12 text round-trip),
extracts events per chunk with ``compute_overlap=False``, merges and deduplicates
events per chromosome using lazy Polars plans, and computes chromosome-complete
``event_overlap``, ``candidate_relationships``, and ``feature_contention`` only
after all chunks for a chromosome are combined.
"""

from __future__ import annotations

import json
import shutil
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import polars as pl

from TranslonScorer.events import (
    SpliceContext,
    _contention,
    build_splice_context,
    event_overlaps,
    extract_events,
)
from TranslonScorer.io.feature_sources import _BLOCKS_SCHEMA, _TRANSLONS_SCHEMA
from TranslonScorer.relationships import candidate_relationships, compute_feature_contention

from .sequence import sha256_path

SPLICE_CONTEXT_SCHEMA = "translonscorer.splice_context.v1"


def build_splice_context_index(gtf_path: str | Path, out_path: str | Path) -> dict[str, Any]:
    """Materialise the GTF splice-context map once for reuse across chromosome jobs."""
    gtf = Path(gtf_path)
    out = Path(out_path)
    if not gtf.is_file():
        raise FileNotFoundError(f"GTF not found: {gtf}")
    context = build_splice_context(str(gtf))
    payload = {
        "schema": SPLICE_CONTEXT_SCHEMA,
        "source_gtf": str(gtf.resolve()),
        "source_gtf_sha256": sha256_path(gtf),
        "context": {
            f"{chrom}\t{strand}": [[int(donor), int(acceptor)] for donor, acceptor in junctions]
            for (chrom, strand), junctions in sorted(context.items())
        },
    }
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_name(f".{out.name}.tmp")
    tmp.write_text(json.dumps(payload, separators=(",", ":")) + "\n", encoding="utf-8")
    tmp.replace(out)
    return {"out": str(out.resolve()), "keys": len(context), "schema": SPLICE_CONTEXT_SCHEMA}


def load_splice_context_index(path: str | Path) -> SpliceContext:
    """Load a splice-context JSON index built by :func:`build_splice_context_index`."""
    source = Path(path)
    payload = json.loads(source.read_text(encoding="utf-8"))
    if payload.get("schema") != SPLICE_CONTEXT_SCHEMA:
        raise ValueError(f"unsupported splice-context schema: {payload.get('schema')!r}")
    out: SpliceContext = {}
    for key, junctions in payload["context"].items():
        chrom, strand = key.split("\t", 1)
        out[(chrom, strand)] = [(int(donor), int(acceptor)) for donor, acceptor in junctions]
    return out


def candidate_part_to_blocks_translons(
    part: pl.DataFrame,
) -> Tuple[pl.DataFrame, pl.DataFrame]:
    """Convert a candidate Parquet chunk into canonical ``(blocks, translons)`` frames.

    Genomic ``block_starts``/``block_ends`` are reversed on the minus strand so
    ``translation_block_rank`` follows 5'→3' transcription order, matching
    :func:`TranslonScorer.io.feature_sources._explode_per_tx`.
    """
    if part.is_empty():
        return pl.DataFrame(schema=_BLOCKS_SCHEMA), pl.DataFrame(schema=_TRANSLONS_SCHEMA)
    ordered = part.select(
        pl.col("candidate_id").cast(pl.Utf8).alias("translon_id"),
        pl.col("chrom").cast(pl.Utf8).alias("bed_chrom"),
        pl.col("strand").cast(pl.Int64).alias("seq_region_strand"),
        pl.col("chrom_start").cast(pl.Int64).alias("bed_start"),
        pl.col("chrom_end").cast(pl.Int64).alias("bed_end"),
        pl.when(pl.col("strand") < 0)
        .then(pl.col("block_starts").list.reverse())
        .otherwise(pl.col("block_starts"))
        .alias("_bstart"),
        pl.when(pl.col("strand") < 0)
        .then(pl.col("block_ends").list.reverse())
        .otherwise(pl.col("block_ends"))
        .alias("_bend"),
    )
    translons = ordered.select(
        "translon_id", "bed_chrom", "bed_start", "bed_end", "seq_region_strand"
    )
    blocks = (
        ordered.select("translon_id", "bed_chrom", "seq_region_strand", "_bstart", "_bend")
        .explode(["_bstart", "_bend"])
        .with_columns(
            pl.col("_bstart")
            .cum_count()
            .over("translon_id")
            .cast(pl.Int64)
            .alias("translation_block_rank"),
            (pl.col("_bend") - pl.col("_bstart")).cast(pl.Int64).alias("block_length_nt"),
        )
        .select(
            "translon_id",
            "translation_block_rank",
            "bed_chrom",
            pl.col("_bstart").cast(pl.Int64).alias("bed_start"),
            pl.col("_bend").cast(pl.Int64).alias("bed_end"),
            "seq_region_strand",
            "block_length_nt",
        )
    )
    return blocks, translons


def _discover_candidate_chrom_parts(candidates_dir: Path) -> Dict[str, List[Path]]:
    """Locate ``candidate_parts/chrom=<c>/*.parquet`` under a candidate store."""
    parts_root = candidates_dir / "candidates" / "candidate_parts"
    if not parts_root.is_dir():
        parts_root = candidates_dir / "candidate_parts"
    if not parts_root.is_dir():
        raise FileNotFoundError(f"candidate store is missing candidate_parts/: {candidates_dir}")
    by_chrom: Dict[str, List[Path]] = {}
    for chrom_dir in sorted(parts_root.glob("chrom=*")):
        if not chrom_dir.is_dir():
            continue
        chrom = chrom_dir.name[len("chrom=") :]
        files = sorted(chrom_dir.glob("*.parquet"))
        if files:
            by_chrom[chrom] = files
    if not by_chrom:
        raise ValueError(f"no candidate Parquet partitions found under {parts_root}")
    return by_chrom


def _finalise_chrom_events(
    out: Path,
    chrom: str,
    *,
    include_overlap: bool,
    include_relationships: bool = True,
) -> dict[str, int]:
    """Merge per-chunk event/link parts lazily and compute chromosome-complete overlaps."""
    result: dict[str, int] = {}

    ev_part_dir = out / ".event_parts" / f"chrom={chrom}"
    ev_paths = sorted(ev_part_dir.glob("*.parquet")) if ev_part_dir.is_dir() else []
    events_path = out / "events" / f"{chrom}.parquet"
    if ev_paths:
        events_path.parent.mkdir(parents=True, exist_ok=True)
        (
            pl.concat([pl.scan_parquet(p) for p in ev_paths], how="vertical_relaxed")
            .unique(["event_id"], maintain_order=False)
            .sort(["chrom", "strand", "type", "start", "end"])
            .sink_parquet(events_path, compression="zstd", compression_level=6)
        )
        result["events"] = int(pl.scan_parquet(events_path).select(pl.len()).collect().item())
        shutil.rmtree(ev_part_dir, ignore_errors=True)

    fe_part_dir = out / ".feature_event_parts" / f"chrom={chrom}"
    fe_paths = sorted(fe_part_dir.glob("*.parquet")) if fe_part_dir.is_dir() else []
    links_path = out / "feature_event" / f"{chrom}.parquet"
    if fe_paths:
        links_path.parent.mkdir(parents=True, exist_ok=True)
        (
            pl.concat([pl.scan_parquet(p) for p in fe_paths], how="vertical_relaxed")
            .sort(["feature_id", "rank", "event_id"])
            .sink_parquet(links_path, compression="zstd", compression_level=6)
        )
        result["feature_event"] = int(pl.scan_parquet(links_path).select(pl.len()).collect().item())
        shutil.rmtree(fe_part_dir, ignore_errors=True)

    overlap_dir = out / "event_overlap"
    overlap_dir.mkdir(parents=True, exist_ok=True)
    if include_overlap and events_path.is_file() and links_path.is_file():
        events = pl.read_parquet(events_path)
        links = pl.read_parquet(links_path)
        elong = events.filter(pl.col("type") == "elongation")
        all_overlaps = event_overlaps(elong)
        overlap = _contention(elong, overlaps=all_overlaps)
        overlap.sort(["event_id", "other_event_id"]).write_parquet(
            overlap_dir / f"{chrom}.parquet",
            compression="zstd",
            compression_level=6,
        )
        cont_dir = out / "feature_contention"
        cont_dir.mkdir(parents=True, exist_ok=True)
        if include_relationships:
            relationships, contention = candidate_relationships(
                events, links, overlaps=all_overlaps
            )
            rel_dir = out / "candidate_relationships"
            rel_dir.mkdir(parents=True, exist_ok=True)
            relationships.write_parquet(
                rel_dir / f"{chrom}.parquet",
                compression="zstd",
                compression_level=6,
            )
            result["candidate_relationships"] = relationships.height
        else:
            contention = compute_feature_contention(events, links, overlaps=all_overlaps)
            result["candidate_relationships"] = 0
        contention.write_parquet(
            cont_dir / f"{chrom}.parquet",
            compression="zstd",
            compression_level=6,
        )
        result["event_overlap"] = overlap.height
        result["feature_contention"] = contention.height
    else:
        pl.DataFrame(
            schema={
                "event_id": pl.UInt64,
                "other_event_id": pl.UInt64,
                "overlap_start": pl.Int64,
                "overlap_end": pl.Int64,
            }
        ).write_parquet(overlap_dir / f"{chrom}.parquet")
        result["event_overlap"] = 0
    return result


def extract_events_from_candidates(
    candidates_dir: str | Path,
    out_dir: str | Path,
    *,
    annotation_version: str = "",
    context_gtf: Optional[str | Path] = None,
    splice_context_json: Optional[str | Path] = None,
    chroms: Optional[Sequence[str]] = None,
    context_flank: int = 200,
    include_overlap: bool = True,
    include_relationships: bool = True,
) -> dict[str, Any]:
    """Build a chromosome-complete event store directly from candidate Parquet partitions.

    Chunk-local overlap is intentionally disabled during per-part extraction
    (``compute_overlap=False``); when ``include_overlap=True``, chromosome-complete
    ``event_overlap`` and ``feature_contention`` (plus pairwise
    ``candidate_relationships`` when ``include_relationships=True``) are computed
    after all candidate chunks for a chromosome are merged.
    """
    cand_root = Path(candidates_dir)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)

    splice_context: Optional[SpliceContext] = None
    if splice_context_json is not None:
        splice_context = load_splice_context_index(splice_context_json)
    elif context_gtf is not None:
        splice_context = build_splice_context(str(context_gtf))

    by_chrom = _discover_candidate_chrom_parts(cand_root)
    wanted = set(chroms) if chroms else None
    selected_chroms = [c for c in sorted(by_chrom) if wanted is None or c in wanted]

    chrom_summaries: dict[str, dict[str, int]] = {}
    total_events = 0
    total_links = 0
    total_overlaps = 0
    for chrom in selected_chroms:
        part_files = by_chrom[chrom]
        ev_part_dir = out / ".event_parts" / f"chrom={chrom}"
        fe_part_dir = out / ".feature_event_parts" / f"chrom={chrom}"
        ev_part_dir.mkdir(parents=True, exist_ok=True)
        fe_part_dir.mkdir(parents=True, exist_ok=True)
        for idx, part_path in enumerate(part_files):
            part_df = pl.read_parquet(
                part_path,
                columns=[
                    "candidate_id",
                    "chrom",
                    "strand",
                    "chrom_start",
                    "chrom_end",
                    "block_starts",
                    "block_ends",
                ],
            )
            blocks, translons = candidate_part_to_blocks_translons(part_df)
            events, feature_event, _ = extract_events(
                blocks,
                translons,
                annotation_version=annotation_version,
                splice_context=splice_context,
                context_flank=context_flank,
                compute_overlap=False,
            )
            events.write_parquet(ev_part_dir / f"part-{idx:06d}.parquet")
            feature_event.write_parquet(fe_part_dir / f"part-{idx:06d}.parquet")

        final = _finalise_chrom_events(
            out,
            chrom,
            include_overlap=include_overlap,
            include_relationships=include_relationships,
        )
        chrom_summaries[chrom] = final
        total_events += final.get("events", 0)
        total_links += final.get("feature_event", 0)
        total_overlaps += final.get("event_overlap", 0)

    # Clean up empty hidden staging directories
    for staging in (out / ".event_parts", out / ".feature_event_parts"):
        if staging.is_dir():
            shutil.rmtree(staging, ignore_errors=True)

    manifest = {
        "schema": "translonscorer.candidate_events.v1",
        "candidates_dir": str(cand_root.resolve()),
        "annotation_version": annotation_version,
        "context_gtf": str(Path(context_gtf).resolve()) if context_gtf else None,
        "splice_context_json": (
            str(Path(splice_context_json).resolve()) if splice_context_json else None
        ),
        "context_flank": context_flank,
        "include_overlap": include_overlap,
        "include_relationships": include_relationships,
        "chromosomes": chrom_summaries,
        "n_events": total_events,
        "n_feature_event": total_links,
        "n_overlaps": total_overlaps,
    }
    manifest_path = out / "manifest.json"
    tmp_manifest = out / ".manifest.json.tmp"
    tmp_manifest.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    tmp_manifest.replace(manifest_path)
    return {
        "events": total_events,
        "feature_event": total_links,
        "event_overlap": total_overlaps,
        "chroms": len(selected_chroms),
        "chromosomes": chrom_summaries,
        "by_type": {},
    }
