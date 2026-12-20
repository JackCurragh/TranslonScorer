"""Feature sources → (blocks, translons) for event extraction.

The event scorer is format-agnostic: :func:`TranslonScorer.events.extract_events`
consumes two DataFrames and never touches a file. This module builds those two
DataFrames from whatever the user has — a GTF/GFF, a BED12/bigBed, a FASTA (for
de-novo ORF finding), or the annotation sqlite — so you do **not** need a
pre-built annotation database to score features.

Canonical output schema (matches the sqlite ``translon_blocks``/``translons``):

    blocks    : translon_id, translation_block_rank, bed_chrom, bed_start,
                bed_end, seq_region_strand (+1/-1), block_length_nt
    translons : translon_id, bed_chrom, bed_start, bed_end, seq_region_strand

Block order is 5'→3' in *transcription* direction (left→right on +, right→left
on -), so phase is computed consistently regardless of source.

Public API
----------
from_gtf       — GTF/GFF feature blocks (default feature_type="CDS")
from_bed12     — BED12 file (blockSizes/blockStarts give exon structure)
from_bigbed    — bigBed file (via pyBigWig)
from_fasta     — de-novo ORFs found in FASTA records (single-block, both strands)
"""

from __future__ import annotations

import gzip
from pathlib import Path
from typing import List, Optional, Tuple

import polars as pl

_BLOCKS_SCHEMA = {
    "translon_id": pl.Utf8,
    "translation_block_rank": pl.Int64,
    "bed_chrom": pl.Utf8,
    "bed_start": pl.Int64,
    "bed_end": pl.Int64,
    "seq_region_strand": pl.Int64,
    "block_length_nt": pl.Int64,
}
_TRANSLONS_SCHEMA = {
    "translon_id": pl.Utf8,
    "bed_chrom": pl.Utf8,
    "bed_start": pl.Int64,
    "bed_end": pl.Int64,
    "seq_region_strand": pl.Int64,
}


def from_feature_set(feature_set_dir: str) -> Tuple[pl.DataFrame, pl.DataFrame]:
    """Read a validated canonical feature set.

    A feature set is a directory containing ``translons.parquet`` and
    ``blocks.parquet``.  This is deliberately a small interchange format: it
    lets callers reuse an already-normalised annotation without routing it
    through a lossy BED12 export or an annotation database.  Extra columns are
    ignored, but the canonical columns and basic relational invariants are
    checked here so malformed stores fail before event extraction.
    """
    root = Path(feature_set_dir)
    if not root.is_dir():
        raise ValueError(f"feature set is not a directory: {feature_set_dir}")
    missing = [
        name for name in ("translons.parquet", "blocks.parquet") if not (root / name).is_file()
    ]
    if missing:
        raise ValueError(f"feature set is missing required file(s): {', '.join(missing)}")

    translons = pl.read_parquet(root / "translons.parquet")
    blocks = pl.read_parquet(root / "blocks.parquet")
    _validate_feature_set_frame("translons", translons, _TRANSLONS_SCHEMA)
    _validate_feature_set_frame("blocks", blocks, _BLOCKS_SCHEMA)
    if translons.is_empty() or blocks.is_empty():
        raise ValueError("feature set must contain at least one translon and one block")

    t_ids = set(translons["translon_id"].to_list())
    b_ids = set(blocks["translon_id"].to_list())
    missing_translons = sorted(b_ids - t_ids)
    if missing_translons:
        raise ValueError(
            "blocks reference translon_id values absent from translons.parquet: "
            + ", ".join(map(str, missing_translons[:5]))
        )
    if blocks.is_duplicated().any():
        raise ValueError("blocks.parquet contains duplicate rows")
    if blocks.select(["translon_id", "translation_block_rank"]).is_duplicated().any():
        raise ValueError("blocks.parquet contains duplicate (translon_id, translation_block_rank)")

    # Ranks are semantic, not just labels: they define 5'→3' transcription
    # order. Validate contiguity and genomic direction before event derivation
    # so a malformed interchange file cannot silently change frame/phase.
    ordered_blocks = blocks.sort(["translon_id", "translation_block_rank"]).with_columns(
        pl.col("translation_block_rank")
        .cum_count()
        .over("translon_id")
        .alias("expected_block_rank"),
        pl.col("bed_start").shift(1).over("translon_id").alias("previous_start"),
        pl.col("bed_end").shift(1).over("translon_id").alias("previous_end"),
    )
    if ordered_blocks.filter(
        pl.col("translation_block_rank") != pl.col("expected_block_rank")
    ).height:
        raise ValueError("blocks.parquet ranks are not contiguous from 1")

    order_violations = ordered_blocks.filter(
        (
            (pl.col("seq_region_strand") == 1)
            & (
                (pl.col("bed_start") <= pl.col("previous_start"))
                | (pl.col("previous_end") > pl.col("bed_start"))
            )
        )
        | (
            (pl.col("seq_region_strand") == -1)
            & (
                (pl.col("bed_start") >= pl.col("previous_start"))
                | (pl.col("bed_end") > pl.col("previous_start"))
            )
        )
    )
    if not order_violations.is_empty():
        raise ValueError("blocks.parquet blocks are not in non-overlapping transcription order")

    # A block list is transcription-ordered, but coordinates remain genomic.
    # Check its per-feature metadata agrees with the translon record and that
    # the span is exactly the block envelope.
    summary = blocks.group_by("translon_id").agg(
        pl.col("bed_chrom").n_unique().alias("n_chrom"),
        pl.col("seq_region_strand").n_unique().alias("n_strand"),
        pl.col("bed_start").min().alias("min_start"),
        pl.col("bed_end").max().alias("max_end"),
        pl.col("bed_chrom").first().alias("block_chrom"),
        pl.col("seq_region_strand").first().alias("block_strand"),
    )
    checked = translons.join(summary, on="translon_id", how="left")
    bad = checked.filter(
        (pl.col("n_chrom") != 1)
        | (pl.col("n_strand") != 1)
        | (pl.col("bed_start") != pl.col("min_start"))
        | (pl.col("bed_end") != pl.col("max_end"))
        | (pl.col("bed_chrom") != pl.col("block_chrom"))
        | (pl.col("seq_region_strand") != pl.col("block_strand"))
        | pl.col("n_chrom").is_null()
    )
    if not bad.is_empty():
        ids = bad["translon_id"].head(5).to_list()
        raise ValueError(
            "translons.parquet does not match its block envelope for translon_id: "
            + ", ".join(map(str, ids))
        )

    return (
        blocks.select(list(_BLOCKS_SCHEMA)),
        translons.select(list(_TRANSLONS_SCHEMA)),
    )


def _validate_feature_set_frame(name: str, frame: pl.DataFrame, schema: dict) -> None:
    missing = [column for column in schema if column not in frame.columns]
    if missing:
        raise ValueError(f"{name}.parquet is missing required column(s): {', '.join(missing)}")
    for column in schema:
        if frame[column].null_count():
            raise ValueError(f"{name}.parquet column {column!r} contains null values")
    if frame["translon_id"].cast(pl.Utf8).str.len_chars().eq(0).any():
        raise ValueError(f"{name}.parquet contains an empty translon_id")
    if name == "translons" and frame["translon_id"].n_unique() != frame.height:
        raise ValueError("translons.parquet contains duplicate translon_id values")
    if name == "blocks":
        if frame.filter(
            (pl.col("bed_start") < 0)
            | (pl.col("bed_end") <= pl.col("bed_start"))
            | (pl.col("block_length_nt") != pl.col("bed_end") - pl.col("bed_start"))
            | (~pl.col("seq_region_strand").is_in([-1, 1]))
            | (pl.col("translation_block_rank") < 0)
        ).height:
            raise ValueError("blocks.parquet contains invalid coordinates, strand, rank, or length")
    else:
        if frame.filter(
            (pl.col("bed_start") < 0)
            | (pl.col("bed_end") <= pl.col("bed_start"))
            | (~pl.col("seq_region_strand").is_in([-1, 1]))
        ).height:
            raise ValueError("translons.parquet contains invalid coordinates or strand")


def _explode_per_tx(per_tx: pl.DataFrame) -> Tuple[pl.DataFrame, pl.DataFrame]:
    """Per-transcript list-column blocks (tran_id, chr, strand, start[], stop[])
    in transcription order → (blocks, translons) in the canonical schema."""
    if per_tx.is_empty():
        return pl.DataFrame(schema=_BLOCKS_SCHEMA), pl.DataFrame(schema=_TRANSLONS_SCHEMA)

    strand_int = pl.when(pl.col("strand") == "-").then(-1).otherwise(1)

    ex = per_tx.select("tran_id", "chr", "strand", "start", "stop").explode(["start", "stop"])
    blocks = ex.with_columns(
        pl.col("start").cum_count().over("tran_id").cast(pl.Int64).alias("translation_block_rank"),
        (pl.col("stop") - pl.col("start")).cast(pl.Int64).alias("block_length_nt"),
        strand_int.alias("seq_region_strand"),
    ).select(
        pl.col("tran_id").alias("translon_id"),
        "translation_block_rank",
        pl.col("chr").alias("bed_chrom"),
        pl.col("start").cast(pl.Int64).alias("bed_start"),
        pl.col("stop").cast(pl.Int64).alias("bed_end"),
        "seq_region_strand",
        "block_length_nt",
    )

    translons = per_tx.select(
        pl.col("tran_id").alias("translon_id"),
        pl.col("chr").alias("bed_chrom"),
        pl.col("start").list.min().cast(pl.Int64).alias("bed_start"),
        pl.col("stop").list.max().cast(pl.Int64).alias("bed_end"),
        strand_int.alias("seq_region_strand"),
    )
    return blocks, translons


# ---------------------------------------------------------------------------
# GTF / GFF
# ---------------------------------------------------------------------------


def from_gtf(gtf_path: str, feature_type: str = "CDS") -> Tuple[pl.DataFrame, pl.DataFrame]:
    """Build events input from a GTF/GFF, scoring the given feature type.

    ``feature_type="CDS"`` scores annotated coding regions; ``"exon"`` scores
    whole transcripts. Exon structure (splicing) is taken from the file.
    """
    from TranslonScorer.io.annotation import _blocks_from_gtf

    per_tx = _blocks_from_gtf(gtf_path, feature_type)
    return _explode_per_tx(per_tx)


# ---------------------------------------------------------------------------
# BED12 / bigBed
# ---------------------------------------------------------------------------


def _bed12_rows_to_per_tx(rows: List[dict]) -> pl.DataFrame:
    """rows: dicts with chrom, chromStart, name, strand, blockSizes, blockStarts.
    Returns per-tx list-column frame in transcription (5'→3') order."""
    recs = []
    for r in rows:
        cs = int(r["chromStart"])
        sizes = [int(x) for x in str(r["blockSizes"]).strip(",").split(",") if x != ""]
        starts = [int(x) for x in str(r["blockStarts"]).strip(",").split(",") if x != ""]
        if not sizes or len(sizes) != len(starts):
            continue
        blocks = [(cs + st, cs + st + sz) for st, sz in zip(starts, sizes)]
        blocks.sort()
        if str(r["strand"]) == "-":  # transcription order = right→left
            blocks.reverse()
        recs.append(
            {
                "tran_id": str(r["name"]),
                "chr": str(r["chrom"]),
                "strand": str(r["strand"]),
                "start": [b[0] for b in blocks],
                "stop": [b[1] for b in blocks],
            }
        )
    if not recs:
        return pl.DataFrame(
            schema={
                "tran_id": pl.Utf8,
                "chr": pl.Utf8,
                "strand": pl.Utf8,
                "start": pl.List(pl.Int64),
                "stop": pl.List(pl.Int64),
            }
        )
    return pl.from_dicts(recs)


def _is_gzip_file(path: str) -> bool:
    with open(path, "rb") as fh:
        return fh.read(2) == b"\x1f\x8b"


def from_bed12(bed_path: str) -> Tuple[pl.DataFrame, pl.DataFrame]:
    """Build events input from a BED12 file (plain or gzip-compressed; 12 columns;
    blockSizes/blockStarts define exon structure). Names (col 4) become translon ids.

    Parsed directly with Polars without materialising intermediate Python dicts
    so chromosome-scale BED12 inputs stay bounded in memory.
    """
    opener = gzip.open if _is_gzip_file(bed_path) else open
    skip_rows = 0
    first_data_line: Optional[str] = None
    with opener(bed_path, "rt", encoding="utf-8") as fh:
        for line in fh:
            stripped = line.rstrip("\r\n")
            if not stripped or stripped.startswith(("#", "track", "browser")):
                skip_rows += 1
                continue
            first_data_line = stripped
            break

    if first_data_line is None:
        return pl.DataFrame(schema=_BLOCKS_SCHEMA), pl.DataFrame(schema=_TRANSLONS_SCHEMA)

    first_fields = first_data_line.split("\t")
    if len(first_fields) < 12:
        raise ValueError(
            f"Not a BED12 line (need 12 columns, got {len(first_fields)}): {first_data_line[:60]}"
        )

    try:
        raw = pl.read_csv(
            bed_path,
            separator="\t",
            has_header=False,
            skip_rows=skip_rows,
            comment_prefix="#",
            columns=[0, 1, 3, 5, 10, 11],
            new_columns=["chrom", "chromStart", "name", "strand", "blockSizes", "blockStarts"],
            schema_overrides={
                "chrom": pl.Utf8,
                "chromStart": pl.Int64,
                "name": pl.Utf8,
                "strand": pl.Utf8,
                "blockSizes": pl.Utf8,
                "blockStarts": pl.Utf8,
            },
            null_values=[],
            truncate_ragged_lines=False,
        )
    except Exception as exc:
        raise ValueError(f"Failed to parse BED12 file {bed_path}: {exc}") from exc

    if raw.is_empty():
        return pl.DataFrame(schema=_BLOCKS_SCHEMA), pl.DataFrame(schema=_TRANSLONS_SCHEMA)

    parsed = (
        raw.with_columns(
            pl.when(pl.col("name").is_null() | (pl.col("name") == ""))
            .then(
                pl.concat_str([pl.col("chrom"), pl.col("chromStart").cast(pl.Utf8)], separator=":")
            )
            .otherwise(pl.col("name"))
            .alias("translon_id"),
            pl.when(pl.col("strand") == "-")
            .then(pl.lit(-1, dtype=pl.Int64))
            .otherwise(pl.lit(1, dtype=pl.Int64))
            .alias("seq_region_strand"),
            pl.col("blockSizes")
            .str.strip_chars(",")
            .str.split(",")
            .list.eval(pl.element().cast(pl.Int64, strict=False))
            .list.drop_nulls()
            .alias("_sizes"),
            pl.col("blockStarts")
            .str.strip_chars(",")
            .str.split(",")
            .list.eval(pl.element().cast(pl.Int64, strict=False))
            .list.drop_nulls()
            .alias("_starts"),
        )
        .select("translon_id", "chrom", "chromStart", "seq_region_strand", "_sizes", "_starts")
        .filter(
            (pl.col("_sizes").list.len() > 0)
            & (pl.col("_sizes").list.len() == pl.col("_starts").list.len())
        )
    )
    del raw

    if parsed.is_empty():
        return pl.DataFrame(schema=_BLOCKS_SCHEMA), pl.DataFrame(schema=_TRANSLONS_SCHEMA)

    # Build translons directly from list min/max without grouping the exploded frame.
    translons = parsed.select(
        "translon_id",
        pl.col("chrom").alias("bed_chrom"),
        (pl.col("chromStart") + pl.col("_starts").list.min()).cast(pl.Int64).alias("bed_start"),
        (
            pl.col("chromStart")
            + (
                pl.col("_starts").list.eval(pl.element()) + pl.col("_sizes").list.eval(pl.element())
            ).list.max()
        )
        .cast(pl.Int64)
        .alias("bed_end"),
        "seq_region_strand",
    )

    # Transcription order: ascending genomic order on '+', reversed on '-'.
    # Compute 1..k ranks per feature before exploding to avoid a global sort/over().
    blocks = (
        parsed.with_columns(
            pl.when(pl.col("seq_region_strand") < 0)
            .then(pl.col("_starts").list.reverse())
            .otherwise(pl.col("_starts"))
            .alias("_starts"),
            pl.when(pl.col("seq_region_strand") < 0)
            .then(pl.col("_sizes").list.reverse())
            .otherwise(pl.col("_sizes"))
            .alias("_sizes"),
            pl.int_ranges(1, pl.col("_sizes").list.len() + 1, dtype=pl.Int64).alias(
                "translation_block_rank"
            ),
        )
        .explode(["_starts", "_sizes", "translation_block_rank"])
        .select(
            "translon_id",
            "translation_block_rank",
            pl.col("chrom").alias("bed_chrom"),
            (pl.col("chromStart") + pl.col("_starts")).cast(pl.Int64).alias("bed_start"),
            (pl.col("chromStart") + pl.col("_starts") + pl.col("_sizes"))
            .cast(pl.Int64)
            .alias("bed_end"),
            "seq_region_strand",
            pl.col("_sizes").cast(pl.Int64).alias("block_length_nt"),
        )
    )
    return blocks, translons


def from_bigbed(bigbed_path: str) -> Tuple[pl.DataFrame, pl.DataFrame]:
    """Build events input from a bigBed (BED12) file via pyBigWig."""
    try:
        import pyBigWig
    except ImportError as exc:
        raise ImportError(
            "from_bigbed requires pyBigWig (pip install 'TranslonScorer[bigwig]')"
        ) from exc
    bb = pyBigWig.open(bigbed_path)
    if not bb.isBigBed():
        raise ValueError(f"{bigbed_path} is not a bigBed file")
    rows: List[dict] = []
    for chrom, length in bb.chroms().items():
        for start, end, rest in bb.entries(chrom, 0, int(length)) or []:
            f = rest.split("\t")  # BED fields from column 4 onward
            # name, score, strand, thickStart, thickEnd, itemRgb, blockCount, sizes, starts
            if len(f) < 9:
                continue
            rows.append(
                {
                    "chrom": chrom,
                    "chromStart": start,
                    "name": f[0] or f"{chrom}:{start}",
                    "strand": f[2],
                    "blockSizes": f[7],
                    "blockStarts": f[8],
                }
            )
    bb.close()
    return _explode_per_tx(_bed12_rows_to_per_tx(rows))


# ---------------------------------------------------------------------------
# De-novo from sequence (FASTA)
# ---------------------------------------------------------------------------

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def _revcomp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def from_fasta(
    fasta_path: str,
    *,
    start_codons: Optional[List[str]] = None,
    stop_codons: Optional[List[str]] = None,
    min_len: int = 0,
    max_len: int = 1_000_000,
) -> Tuple[pl.DataFrame, pl.DataFrame]:
    """De-novo ORF finding in FASTA records, both strands, as single-block
    genomic features (coordinates relative to each record = bed_chrom).

    Intended for genome / contig FASTAs (records are the sequences to score). For
    spliced features from a transcriptome, use a GTF/BED instead so exon
    structure is known.
    """
    import pyfaidx

    from TranslonScorer.core.orffinder import build_codon_automaton, find_orfs

    start_codons = start_codons or ["ATG"]
    stop_codons = stop_codons or ["TAA", "TAG", "TGA"]
    sa = build_codon_automaton(start_codons)
    pa = build_codon_automaton(stop_codons)

    recs = []
    fa = pyfaidx.Fasta(fasta_path)
    for name in fa.keys():
        seq = str(fa[name][:]).upper()
        n = len(seq)
        for strand, s in (("+", seq), ("-", _revcomp(seq))):
            for orf in find_orfs(s, str(name), sa, pa, minlength=min_len, maxlength=max_len):
                a, b = int(orf["start"]), int(orf["stop"])
                if strand == "-":  # map back to forward-strand genomic coords
                    a, b = n - b, n - a
                if b <= a:
                    continue
                recs.append(
                    {
                        "tran_id": f"{name}:{a}-{b}:{strand}",
                        "chr": str(name),
                        "strand": strand,
                        "start": [a],
                        "stop": [b],
                    }
                )
    if not recs:
        return pl.DataFrame(schema=_BLOCKS_SCHEMA), pl.DataFrame(schema=_TRANSLONS_SCHEMA)
    per_tx = pl.from_dicts(recs)
    return _explode_per_tx(per_tx)
