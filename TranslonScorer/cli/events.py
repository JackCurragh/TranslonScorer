"""CLI commands for candidate generation and event-store construction."""

from __future__ import annotations

import json
from typing import Optional

import click

from ..utils.logging import log_info, setup_logging
from ..utils.progress import ProgressReporter
from ._common import progress_options


@click.group("events")
def events_group() -> None:
    """Generate candidates, pre-build GTF indexes, and extract genomic event stores."""


@events_group.command("extract")
@click.option(
    "--out-dir",
    required=True,
    help="Output directory for events/, feature_event/, event_overlap/ Parquet trees.",
)
# --- feature source (exactly one) ---
@click.option("--gtf", "gtf_path", help="GTF/GFF annotation; scores --feature-type features.")
@click.option(
    "--feature-type",
    default="CDS",
    show_default=True,
    help="GTF feature type to score (e.g. CDS, exon).",
)
@click.option(
    "--bed12", "bed12_path", help="BED12 file (blockSizes/blockStarts give exon structure)."
)
@click.option("--bigbed", "bigbed_path", help="bigBed (BED12) file.")
@click.option(
    "--fasta", "fasta_path", help="FASTA for de-novo ORF finding (genome/contig records)."
)
@click.option("--sqlite", "sqlite_path", help="Annotation sqlite (translons + translon_blocks).")
@click.option(
    "--feature-set",
    "feature_set_dir",
    help="Canonical feature-set directory containing translons.parquet and blocks.parquet.",
)
@click.option(
    "--candidates-dir",
    "candidates_dir",
    type=click.Path(exists=True, file_okay=False, path_type=str),
    help="Sequence-derived candidate store directory from generate-candidates (chunked extraction).",
)
# --- de-novo ORF options (with --fasta) ---
@click.option(
    "--start-codons",
    default="ATG",
    show_default=True,
    help="Comma-separated start codons (--fasta).",
)
@click.option(
    "--stop-codons",
    default="TAA,TAG,TGA",
    show_default=True,
    help="Comma-separated stop codons (--fasta).",
)
@click.option(
    "--min-len", type=int, default=0, show_default=True, help="Minimum ORF length nt (--fasta)."
)
@click.option(
    "--max-len",
    type=int,
    default=1_000_000,
    show_default=True,
    help="Maximum ORF length nt (--fasta).",
)
@click.option(
    "--annotation-version",
    default="",
    help="Annotation version string stamped into event records (for reproducible event_ids).",
)
@click.option(
    "--chrom",
    "chroms",
    multiple=True,
    help="Restrict extraction to these chromosome(s) (repeatable; default: all).",
)
@click.option(
    "--context-gtf",
    "context_gtf",
    default=None,
    help=(
        "GTF annotation providing full transcript exon models for splice context. "
        "Required when the feature source (--bigbed / --bed12) is an ORF catalog "
        "whose entries only encode internal exon structure: without this flag, "
        "splice junctions in the 5'-UTR or 3'-UTR of the host transcript (e.g. a "
        "junction immediately upstream of a start codon) are not extracted and "
        "cannot be scored.  Adds context junction events within --context-flank nt "
        "of each ORF's genomic boundaries."
    ),
)
@click.option(
    "--splice-context-json",
    "splice_context_json",
    default=None,
    type=click.Path(exists=True, dir_okay=False, path_type=str),
    help="Optional prebuilt splice-context JSON index from build-splice-context (--candidates-dir).",
)
@click.option(
    "--context-flank",
    "context_flank",
    type=int,
    default=200,
    show_default=True,
    help="Window (nt) around each ORF to search for host-transcript context junctions.",
)
@click.option(
    "--scoring-only",
    is_flag=True,
    default=False,
    help="Write only events, feature_event, and event_overlap; skip relationship/contention tables.",
)
@click.option(
    "--include-relationships/--no-relationships",
    "include_relationships",
    default=True,
    show_default=True,
    help=(
        "Materialise pairwise candidate_relationships/ alongside feature_contention/. "
        "Pass --no-relationships at whole-chromosome scale to avoid quadratic pairwise blow-up "
        "while retaining O(|E| log |E|) event_overlap and feature_contention."
    ),
)
@progress_options
def extract_events_cmd(
    out_dir,
    gtf_path,
    feature_type,
    bed12_path,
    bigbed_path,
    fasta_path,
    sqlite_path,
    feature_set_dir,
    candidates_dir,
    start_codons,
    stop_codons,
    min_len,
    max_len,
    annotation_version,
    chroms,
    context_gtf,
    splice_context_json,
    context_flank,
    scoring_only,
    include_relationships,
    progress,
    progress_file,
    heartbeat_seconds,
):
    """Extract deduplicated genomic events from a feature source.

    Exactly one of --gtf / --bed12 / --bigbed / --fasta / --sqlite / --feature-set / --candidates-dir.
    No annotation database is required: score annotated CDSs from a GTF, your own ORFs from a
    BED12/bigBed, find ORFs de-novo in a FASTA, or build chunked chromosome-complete event stores
    from generate-candidates.
    """
    setup_logging()
    from ..workflows import extract_events_workflow

    n_src = sum(
        bool(x)
        for x in (
            gtf_path,
            bed12_path,
            bigbed_path,
            fasta_path,
            sqlite_path,
            feature_set_dir,
            candidates_dir,
        )
    )
    if n_src != 1:
        raise click.BadParameter(
            "provide exactly one source: --gtf | --bed12 | --bigbed | --fasta | --sqlite | --feature-set | --candidates-dir"
        )
    try:
        reporter = ProgressReporter(
            progress,
            progress_file=progress_file,
            heartbeat_seconds=heartbeat_seconds,
        )
    except ValueError as exc:
        raise click.BadParameter(str(exc), param_hint="--progress-file") from exc
    with reporter:
        reporter.phase_started("extract_events")
        summary = extract_events_workflow(
            out_dir,
            sqlite_path=sqlite_path or None,
            gtf_path=gtf_path or None,
            feature_type=feature_type,
            bed12_path=bed12_path or None,
            bigbed_path=bigbed_path or None,
            fasta_path=fasta_path or None,
            feature_set_dir=feature_set_dir or None,
            candidates_dir=candidates_dir or None,
            start_codons=[c.strip() for c in start_codons.split(",") if c.strip()],
            stop_codons=[c.strip() for c in stop_codons.split(",") if c.strip()],
            min_len=min_len,
            max_len=max_len,
            annotation_version=annotation_version,
            chroms=list(chroms) or None,
            context_gtf=context_gtf or None,
            splice_context_json=splice_context_json or None,
            context_flank=context_flank,
            scoring_only=scoring_only,
            include_relationships=include_relationships,
        )
        reporter.counter("extract_events", "events", summary["events"], force=True)
        reporter.counter("extract_events", "feature_links", summary["feature_event"], force=True)
        reporter.phase_completed("extract_events")
    log_info(
        f"Extracted events: {summary['events']} events, "
        f"{summary['feature_event']} feature links, "
        f"{summary['event_overlap']} overlaps across {summary['chroms']} chromosomes"
    )
    for t, n in sorted(summary.get("by_type", {}).items()):
        log_info(f"  {t}: {n}")


@events_group.command("candidates")
@click.option(
    "--gtf",
    "gtf_path",
    required=True,
    type=click.Path(exists=True, dir_okay=False, path_type=str),
    help="Transcript-model GTF (plain or .gz).",
)
@click.option(
    "--genome-fasta",
    required=True,
    type=click.Path(exists=True, dir_okay=False, path_type=str),
    help="Indexed reference genome FASTA (requires existing .fai).",
)
@click.option(
    "--out-dir",
    required=True,
    type=click.Path(file_okay=False, path_type=str),
    help="Output directory for chromosome-partitioned candidate Parquet files.",
)
@click.option(
    "--annotation-version",
    required=True,
    help="Immutable version string stamped into candidate IDs and manifests.",
)
@click.option(
    "--model-index",
    default=None,
    type=click.Path(exists=True, file_okay=False, path_type=str),
    help="Optional prebuilt transcript-model index directory from index-transcript-models.",
)
@click.option(
    "--start-codons",
    default="ATG,CTG,GTG,TTG,ACG",
    show_default=True,
    help="Comma-separated initiation codons.",
)
@click.option(
    "--stop-codons",
    default="TAA,TAG,TGA",
    show_default=True,
    help="Comma-separated termination codons.",
)
@click.option(
    "--chrom",
    "chroms",
    multiple=True,
    help="Restrict generation to these chromosome(s) (repeatable; default: all).",
)
@click.option(
    "--part-size",
    type=int,
    default=100_000,
    show_default=True,
    help="Candidate rows per output Parquet part.",
)
@click.option(
    "--write-bed12",
    is_flag=True,
    default=False,
    help="Also export compressed genomic BED12 files alongside Parquet parts.",
)
@click.option(
    "--summary-only",
    is_flag=True,
    default=False,
    help="Enumerate and record counts without writing candidate files.",
)
def generate_candidates_cmd(
    gtf_path: str,
    genome_fasta: str,
    out_dir: str,
    annotation_version: str,
    model_index: Optional[str],
    start_codons: str,
    stop_codons: str,
    chroms: tuple[str, ...],
    part_size: int,
    write_bed12: bool,
    summary_only: bool,
) -> None:
    """Enumerate profile-independent sequence-derived candidate ORFs from GTF + FASTA."""
    from ..candidates import generate_sequence_candidates

    summary = generate_sequence_candidates(
        gtf_path,
        genome_fasta,
        out_dir,
        annotation_version=annotation_version,
        model_index=model_index,
        start_codons=[c.strip() for c in start_codons.split(",") if c.strip()],
        stop_codons=[c.strip() for c in stop_codons.split(",") if c.strip()],
        chroms=list(chroms) or None,
        part_size=part_size,
        write_bed12=write_bed12,
        summary_only=summary_only,
    )
    click.echo(json.dumps(summary, indent=2, sort_keys=True))


@events_group.command("index-models")
@click.option(
    "--gtf",
    "gtf_path",
    required=True,
    type=click.Path(exists=True, dir_okay=False, path_type=str),
    help="Transcript-model GTF (plain or .gz).",
)
@click.option(
    "--out-dir",
    required=True,
    type=click.Path(file_okay=False, path_type=str),
    help="Output directory for per-chromosome chrom=<c>.parquet model indexes.",
)
def index_transcript_models_cmd(gtf_path: str, out_dir: str) -> None:
    """Build a reusable per-chromosome Parquet transcript-model index from a GTF."""
    from ..candidates import build_transcript_model_index

    summary = build_transcript_model_index(gtf_path, out_dir)
    click.echo(json.dumps(summary, indent=2, sort_keys=True))


@events_group.command("splice-context")
@click.option(
    "--gtf",
    "gtf_path",
    required=True,
    type=click.Path(exists=True, dir_okay=False, path_type=str),
    help="Transcript-model GTF (plain or .gz).",
)
@click.option(
    "--out",
    "out_path",
    required=True,
    type=click.Path(dir_okay=False, path_type=str),
    help="Output JSON path for the prebuilt splice-context index.",
)
def build_splice_context_cmd(gtf_path: str, out_path: str) -> None:
    """Materialise the GTF splice-context index once for reuse across chromosome jobs."""
    from ..candidates import build_splice_context_index

    summary = build_splice_context_index(gtf_path, out_path)
    click.echo(json.dumps(summary, indent=2, sort_keys=True))
