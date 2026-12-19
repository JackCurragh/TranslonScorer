"""Unified CLI command for scoring genomic events against BAMs or BigWigs."""

from __future__ import annotations

import tempfile
from contextlib import ExitStack
from typing import Optional, Sequence, Union, cast

import click

from ..utils.logging import log_info, setup_logging
from ..utils.progress import ProgressMode, ProgressReporter
from ._common import _effective_batch_rows, _progress_callback, progress_options


@click.command("score")
@click.option("--events-dir", required=True, help="Events directory produced by `events extract`.")
@click.option(
    "--partition",
    default=None,
    help="Optional single event-store partition/chromosome to score (creates a temporary shard view).",
)
@click.option(
    "--bam",
    "bams",
    multiple=True,
    help="Genome- or transcriptome-aligned BAM (repeatable, 1-20 samples).",
)
@click.option(
    "--bigwig",
    "bigwigs",
    multiple=True,
    help="Unstranded genomic bigwig (repeatable). Prefer --forward-bigwig/--reverse-bigwig.",
)
@click.option(
    "--forward-bigwig",
    "forward_bigwigs",
    multiple=True,
    help="Forward/plus-strand bigwig (repeatable; paired positionally with --reverse-bigwig).",
)
@click.option(
    "--reverse-bigwig",
    "reverse_bigwigs",
    multiple=True,
    help="Reverse/minus-strand bigwig (repeatable; paired positionally with --forward-bigwig).",
)
@click.option("--store-dir", required=True, help="Output fact_event_score store directory.")
@click.option(
    "--data-version", required=True, help="Data version label for the append-only score partition."
)
@click.option("--annotation-version", default="", help="Annotation version stamped into the store.")
@click.option(
    "--sample",
    "sample_names",
    multiple=True,
    help="Sample name(s) aligned with input order (default: file stems).",
)
@click.option(
    "--offset-method",
    type=click.Choice(["global", "file", "metagene"]),
    default="metagene",
    show_default=True,
    help="BAM mode: P-site offset calibration method.",
)
@click.option(
    "--global-offset",
    type=int,
    default=12,
    show_default=True,
    help="BAM mode: fixed P-site offset for --offset-method global.",
)
@click.option(
    "--offsets-file", help="BAM mode: CSV with read_length,offset for --offset-method file."
)
@click.option(
    "--multimap",
    type=click.Choice(["unique"]),
    default="unique",
    show_default=True,
    help="BAM mode: multimapper policy.",
)
@click.option(
    "--transcriptome",
    is_flag=True,
    default=False,
    help="BAM mode: BAMs are transcriptome-aligned; project reads via --annotation.",
)
@click.option(
    "--annotation",
    "-a",
    help="BAM mode: GTF annotation for transcriptome->genome projection (required with --transcriptome).",
)
@click.option(
    "--track-site",
    type=click.Choice(["P", "A"]),
    default="P",
    show_default=True,
    help="BigWig mode: ribosomal site recorded by the coverage track.",
)
@click.option(
    "--context-gtf",
    "context_gtf",
    default=None,
    help="GTF annotation providing full transcript exon models for splice-aware flanks.",
)
@click.option(
    "--mappability-bigwig",
    "mappability_bigwig",
    default=None,
    help="Optional unstranded mappability bigwig (diagnostic map_track_mean/map_track_low).",
)
@click.option(
    "--calibration-gtf",
    "calibration_gtf",
    default=None,
    help="Annotated GTF used only to check input frame registration before scoring.",
)
@click.option(
    "--registration",
    type=click.Choice(["enforce", "warn", "skip"]),
    default="enforce",
    show_default=True,
    help="Frame-registration pre-flight policy.",
)
@click.option(
    "--cluster-profiles",
    is_flag=True,
    default=False,
    help="Also score each locus on per-cluster raw summed profiles (multi-sample sources).",
)
@click.option(
    "--batch-rows",
    type=click.IntRange(min=1),
    default=None,
    help="Bounded event rows per chromosome batch.",
)
@click.option(
    "--batch-chrom",
    is_flag=True,
    default=False,
    help="Process each event partition/chromosome as one batch (mutually exclusive with --batch-rows).",
)
@click.option(
    "--resume",
    is_flag=True,
    default=False,
    help="BigWig mode: resume an interrupted partitioned run from its atomic checkpoint.",
)
@progress_options
def score_cmd(
    events_dir: str,
    partition: Optional[str],
    bams: tuple[str, ...],
    bigwigs: tuple[str, ...],
    forward_bigwigs: tuple[str, ...],
    reverse_bigwigs: tuple[str, ...],
    store_dir: str,
    data_version: str,
    annotation_version: str,
    sample_names: tuple[str, ...],
    offset_method: str,
    global_offset: int,
    offsets_file: Optional[str],
    multimap: str,
    transcriptome: bool,
    annotation: Optional[str],
    track_site: str,
    context_gtf: Optional[str],
    mappability_bigwig: Optional[str],
    calibration_gtf: Optional[str],
    registration: str,
    cluster_profiles: bool,
    batch_rows: Optional[int],
    batch_chrom: bool,
    resume: bool,
    progress: str,
    progress_file: Optional[str],
    heartbeat_seconds: float,
) -> None:
    """Measure Ribo-seq evidence over an event store using BAMs or BigWigs."""
    setup_logging()
    batch_rows = _effective_batch_rows(batch_rows, batch_chrom)

    has_bams = bool(bams)
    has_plain_bw = bool(bigwigs)
    has_stranded_bw = bool(forward_bigwigs) or bool(reverse_bigwigs)
    has_bw = has_plain_bw or has_stranded_bw

    if has_bams == has_bw:
        raise click.BadParameter(
            "provide either --bam (BAM mode) or --bigwig / --forward-bigwig+--reverse-bigwig "
            "(BigWig mode) — not both, not neither"
        )
    if has_plain_bw and has_stranded_bw:
        raise click.BadParameter(
            "provide either --bigwig (unstranded) or --forward-bigwig/--reverse-bigwig "
            "(stranded) — not both"
        )
    if has_stranded_bw and len(forward_bigwigs) != len(reverse_bigwigs):
        raise click.BadParameter(
            f"--forward-bigwig ({len(forward_bigwigs)}) and --reverse-bigwig "
            f"({len(reverse_bigwigs)}) counts must match — one pair per sample"
        )

    try:
        reporter = ProgressReporter(
            cast(ProgressMode, progress),
            progress_file=progress_file,
            heartbeat_seconds=heartbeat_seconds,
        )
    except ValueError as exc:
        raise click.BadParameter(str(exc), param_hint="--progress-file") from exc

    with ExitStack() as stack:
        effective_events_dir = events_dir
        if partition:
            from ..shards import write_event_shard_view

            shard_tmp = stack.enter_context(tempfile.TemporaryDirectory(prefix="ts_shard_"))
            write_event_shard_view(events_dir, partition, shard_tmp)
            effective_events_dir = shard_tmp

        with reporter:
            reporter.phase_started("validate_inputs")
            reporter.phase_completed("validate_inputs")
            reporter.phase_started("score_evidence")

            if has_bams:
                from ..model import OffsetParams
                from ..workflows import score_bams_workflow

                exon_df = None
                if transcriptome:
                    if not annotation:
                        raise click.BadParameter(
                            "--transcriptome requires --annotation (GTF) for projection."
                        )
                    from ..io.annotation import build_exon_blocks

                    exon_df = build_exon_blocks(annotation)

                written = score_bams_workflow(
                    effective_events_dir,
                    list(bams),
                    store_dir,
                    data_version=data_version,
                    annotation_version=annotation_version,
                    offsets=OffsetParams(
                        method=offset_method,
                        global_offset=global_offset,
                        offsets_file=offsets_file,
                    ),
                    sample_names=list(sample_names) or None,
                    multimap=multimap,
                    transcriptome=transcriptome,
                    exon_df=exon_df,
                    context_gtf=context_gtf,
                    mappability_bigwig=mappability_bigwig,
                    calibration_gtf=calibration_gtf,
                    registration=registration,
                    cluster_profiles=cluster_profiles,
                    progress_callback=_progress_callback(reporter),
                    batch_rows=batch_rows,
                )
            else:
                from ..workflows import score_bigwigs_workflow

                entries: Sequence[Union[str, dict[str, str]]] = (
                    [{"forward": f, "reverse": r} for f, r in zip(forward_bigwigs, reverse_bigwigs)]
                    if has_stranded_bw
                    else list(bigwigs)
                )
                written = score_bigwigs_workflow(
                    effective_events_dir,
                    entries,
                    store_dir,
                    data_version=data_version,
                    annotation_version=annotation_version,
                    sample_names=list(sample_names) or None,
                    stranded=has_stranded_bw,
                    track_site=track_site,
                    context_gtf=context_gtf,
                    mappability_bigwig=mappability_bigwig,
                    calibration_gtf=calibration_gtf,
                    registration=registration,
                    cluster_profiles=cluster_profiles,
                    progress_callback=_progress_callback(reporter),
                    batch_rows=batch_rows,
                    resume=resume,
                )

            reporter.phase_completed("score_evidence")
            reporter.phase_started("write_outputs")
            reporter.phase_completed("write_outputs")

    log_info(f"Scores written: {written or '(no events scored)'}")
