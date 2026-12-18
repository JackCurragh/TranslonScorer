"""Command-line interface for TranslonScorer."""

from __future__ import annotations

import json
import os
from functools import wraps
from typing import Any, Optional, cast

import click
import polars as pl

from .config import Config
from .file_handlers import bam as bam_handlers
from .utils.logging import log_info, setup_logging
from .utils.progress import ProgressMode, ProgressReporter


def _build_and_write_frame_support(profiles, cds_df, cfg):
    """Shell adapter: Config → FrameSupportParams, build frame support (pure),
    write to cfg.frame_support_out if set. Returns the support DataFrame."""
    from .frame_support import build_frame_support
    from .model import FrameSupportParams

    params = FrameSupportParams(
        frame_method=getattr(cfg, "frame_method", "none"),
        frame_by_length=bool(getattr(cfg, "frame_by_length", False)),
        frame_background=getattr(cfg, "frame_background", "uniform"),
        frame_hmm_lambda=float(getattr(cfg, "frame_hmm_lambda", 1.0)),
    )
    out = build_frame_support(profiles, cds_df, params)
    out_path = getattr(cfg, "frame_support_out", None)
    if out_path and not out.is_empty():
        out.write_parquet(out_path)
    return out


def common_options(func):
    """Apply common options to command functions."""
    # Input files
    func = click.option("--bam", "-b", help="Input BAM file from Ribo-seq data.")(func)
    func = click.option(
        "--bam-collapsed",
        is_flag=True,
        default=False,
        help="Treat BAM as collapsed (counts in name or tag).",
    )(func)
    func = click.option(
        "--bam-count-from",
        type=click.Choice(["name", "tag"]),
        help="Where to parse counts for collapsed BAM.",
    )(func)
    func = click.option(
        "--bam-count-pattern", help='Regex with named group "count" for name-based collapsed BAM.'
    )(func)
    func = click.option("--bam-count-tag", help="SAM tag for tag-based collapsed BAM (e.g. RC).")(
        func
    )
    func = click.option(
        "--chromsizes", "-c", help="Chromosome sizes file (required if processing BAM)"
    )(func)
    func = click.option(
        "--sequence", "-s", required=True, help="Input FASTA file (genomic or transcriptomic)"
    )(func)
    func = click.option(
        "--annotation",
        "-a",
        required=False,
        help="GTF annotation file for identifying exons and transcripts",
    )(func)
    func = click.option(
        "--annotation-dir", required=False, help="Annotation bundle directory (preferred)"
    )(func)

    # BigWig options
    func = click.option(
        "--bigwig",
        "-w",
        help="BigWig file containing Ribo-seq coverage. If provided, skips BAM/Zarr processing",
    )(func)
    func = click.option(
        "--forward-bigwig",
        "forward_bigwig",
        help="Forward strand BigWig file for strand-specific analysis",
    )(func)
    func = click.option(
        "--reverse-bigwig",
        "reverse_bigwig",
        help="Reverse strand BigWig file for strand-specific analysis",
    )(func)

    # Analysis options
    func = click.option(
        "--stranded/--unstranded", default=False, help="Process strands separately (default: False)"
    )(func)
    func = click.option(
        "--offsets", help="File containing read length-specific offsets for A-site calculation"
    )(func)
    func = click.option(
        "--start-codons",
        "start_codons",
        default="ATG",
        help="Comma-separated list of start codons (default: ATG)",
    )(func)
    func = click.option(
        "--stop-codons",
        "stop_codons",
        default="TAA,TAG,TGA",
        help="Comma-separated list of stop codons (default: TAA,TAG,TGA)",
    )(func)
    func = click.option(
        "--min-length",
        "min_length",
        type=int,
        default=0,
        help="Minimum ORF length in nucleotides (default: 0)",
    )(func)
    func = click.option(
        "--max-length",
        "max_length",
        type=int,
        default=1000000,
        help="Maximum ORF length in nucleotides (default: 1000000)",
    )(func)
    func = click.option(
        "--sru-range",
        "sru_range",
        type=int,
        default=15,
        help="Nucleotide range for Start Rise Up score calculation (default: 15)",
    )(func)
    func = click.option(
        "--plot-range",
        "plot_range",
        type=int,
        default=30,
        help="Plot range around start position (default: 30)",
    )(func)

    # Output options
    # Not all commands require an explicit -o (e.g., profiles when --profiles-out is given).
    # Keep optional here; commands that require -o should validate explicitly.
    func = click.option("--output", "-o", required=False, help="Base name for output files")(func)
    func = click.option(
        "--log-file",
        "log_file",
        help="Path to log file. If not provided, logs will only be written to console.",
    )(func)
    func = click.option(
        "--log-level",
        "log_level",
        type=click.Choice(["DEBUG", "INFO", "WARNING", "ERROR", "CRITICAL"]),
        default="INFO",
        help="Set the logging level (default: INFO)",
    )(func)

    return func


def progress_options(func):
    """Add the low-overhead progress controls shared by scoring commands."""
    func = click.option(
        "--progress",
        type=click.Choice(["human", "jsonl", "off"]),
        default="human",
        show_default=True,
        help="Progress output mode; Nextflow remains responsible for task caching and resume.",
    )(func)
    func = click.option(
        "--progress-file",
        type=click.Path(dir_okay=False, writable=True, path_type=str),
        default=None,
        help="JSONL progress destination (requires --progress jsonl).",
    )(func)
    func = click.option(
        "--heartbeat-seconds",
        type=click.FloatRange(min=0.0),
        default=60.0,
        show_default=True,
        help="Minimum interval between progress heartbeat events.",
    )(func)
    return func


def _phase_progress(phase: str):
    """Wrap a utility command with one cheap, truthful phase interval.

    Utility implementations often expose no safe inner work-unit callback.
    Keeping the reporter at the command boundary avoids adding per-read or
    per-position overhead while still making a long invocation observable.
    """

    def decorate(func):
        @wraps(func)
        def wrapped(*args, **kwargs):
            progress = kwargs.pop("progress", "human")
            progress_file = kwargs.pop("progress_file", None)
            heartbeat_seconds = kwargs.pop("heartbeat_seconds", 60.0)
            try:
                reporter = ProgressReporter(
                    progress,
                    progress_file=progress_file,
                    heartbeat_seconds=heartbeat_seconds,
                )
            except ValueError as exc:
                raise click.BadParameter(str(exc), param_hint="--progress-file") from exc
            with reporter:
                reporter.phase_started(phase)
                result = func(*args, **kwargs)
                reporter.phase_completed(phase)
                return result

        return wrapped

    return decorate


def _progress_callback(reporter: ProgressReporter):
    """Return a callback only when progress is enabled."""
    if reporter.mode == "off":
        return None
    return lambda completed, total: reporter.progress(
        "score_evidence", completed, total, unit="batch", force=completed == total
    )


def _effective_batch_rows(batch_rows: Optional[int], batch_chrom: bool) -> Optional[int]:
    """Resolve the two mutually exclusive CLI memory controls.

    ``None`` is the workflow API's explicit one-partition/chromosome mode;
    leaving ``batch_rows`` unchanged when ``--batch-chrom`` is present would
    silently make that flag a no-op.
    """
    if batch_chrom and batch_rows is not None:
        raise click.BadParameter("--batch-chrom and --batch-rows are mutually exclusive")
    return None if batch_chrom else batch_rows


@click.group()
def cli():
    """TranslonScorer: identify and score translational events from Ribo-seq data.

    The event-scoring workflow:
      pipeline        one-shot: extract-events → score → report
      extract-events  any feature source → deduplicated genomic event store
      score-matrix    score events against the sparse annotation-scale matrix
      score-bams      score events against 1-20 genome/transcriptome BAMs
      score-bigwig    score events against 1-20 bigWigs (coverage only)
      report          compose per-translon report + consequentiality
      annotate        apply a named annotation strategy to stored evidence
      consequential   re-gate an existing report under a policy

    Two command groups hold work that is not part of that path:
      research        frame-assignment experiments and method comparisons
      legacy          the older ORF-composite workflow

    Run `translonscorer <command> --help` for details.
    """


@cli.command("validate-annotation-policy")
@click.argument("policy_dir", type=click.Path(exists=True, file_okay=False, path_type=str))
def validate_annotation_policy_cmd(policy_dir: str) -> None:
    """Validate and summarise a versioned translon-annotation policy."""
    from .annotation import load_policy

    policy = load_policy(policy_dir)
    click.echo(f"valid: {policy.name} {policy.architecture_version}")


@cli.command("validate-store")
@click.option(
    "--store-dir",
    required=True,
    type=click.Path(exists=True, file_okay=False, path_type=str),
    help="Score store produced by score-matrix, score-bams, or score-bigwig.",
)
@click.option(
    "--events-dir",
    default=None,
    type=click.Path(exists=True, file_okay=False, path_type=str),
    help="Optional extract-events directory for event-ID and shard referential checks.",
)
@click.option(
    "--data-version",
    default=None,
    help="Version to validate; required when the store contains several versions.",
)
def validate_store_cmd(
    store_dir: str, events_dir: Optional[str], data_version: Optional[str]
) -> None:
    """Audit score/measurement shards and report broken or incomplete joins."""
    from .io.store import validate_store

    result = validate_store(store_dir, data_version=data_version, events_dir=events_dir)
    click.echo(json.dumps(result, indent=2, sort_keys=True))
    if not result["ok"]:
        raise click.exceptions.Exit(1)


@cli.command("shard-events")
@click.option(
    "--events-dir",
    required=True,
    type=click.Path(exists=True, file_okay=False, path_type=str),
    help="Complete event-store directory produced by extract-events.",
)
@click.option("--partition", required=True, help="One event-store partition/chromosome name.")
@click.option(
    "--out-dir",
    required=True,
    type=click.Path(file_okay=False, path_type=str),
    help="Fresh output directory for the symlink-only partition view.",
)
def shard_events_cmd(events_dir: str, partition: str, out_dir: str) -> None:
    """Create a one-partition event-store view for independent scoring."""
    from .shards import write_event_shard_view

    click.echo(
        json.dumps(write_event_shard_view(events_dir, partition, out_dir), indent=2, sort_keys=True)
    )


@cli.command("list-event-partitions")
@click.option(
    "--events-dir",
    required=True,
    type=click.Path(exists=True, file_okay=False, path_type=str),
)
def list_event_partitions_cmd(events_dir: str) -> None:
    """List event-store partitions as a small tab-separated manifest."""
    from .shards import event_partition_inventory

    click.echo("partition\trows")
    for item in event_partition_inventory(events_dir):
        click.echo(f"{item['partition']}\t{item['rows']}")


@cli.command("assemble-score-store")
@click.option(
    "--shard-store",
    multiple=True,
    required=True,
    type=click.Path(exists=True, file_okay=False, path_type=str),
    help="One isolated chromosome score store; repeat once per shard.",
)
@click.option(
    "--out-dir",
    required=True,
    type=click.Path(file_okay=False, path_type=str),
    help="Fresh canonical score-store output directory.",
)
@click.option("--data-version", required=True)
@click.option(
    "--events-dir",
    default=None,
    type=click.Path(exists=True, file_okay=False, path_type=str),
    help="Complete event store used for final referential validation.",
)
def assemble_score_store_cmd(
    shard_store: tuple[str, ...], out_dir: str, data_version: str, events_dir: Optional[str]
) -> None:
    """Assemble isolated score stores and validate the canonical result."""
    from .shards import assemble_score_stores

    result = assemble_score_stores(
        shard_store,
        out_dir,
        data_version=data_version,
        events_dir=events_dir,
    )
    click.echo(json.dumps(result, indent=2, sort_keys=True))


@cli.command("explain-competition")
@click.option(
    "--events-dir",
    required=True,
    type=click.Path(exists=True, file_okay=False, path_type=str),
    help="Complete extract-events directory.",
)
@click.option(
    "--store-dir",
    required=True,
    type=click.Path(exists=True, file_okay=False, path_type=str),
    help="Score store containing raw event measurements.",
)
@click.option("--out", "out_path", required=True, help="Output attribution explanation Parquet.")
@click.option(
    "--data-version",
    default=None,
    help="Score data version; required when the store contains several versions.",
)
@click.option("--group", default="aggregate", show_default=True, help="Score group to explain.")
@click.option("--tier", default="aggregate", show_default=True, help="Score tier to explain.")
@click.option(
    "--relationship-scope",
    type=click.Choice(["complete", "partial"]),
    default="complete",
    show_default=True,
    help="Whether the supplied event/candidate graph is complete or a subset.",
)
def explain_competition_cmd(
    events_dir: str,
    store_dir: str,
    out_path: str,
    data_version: Optional[str],
    group: str,
    tier: str,
    relationship_scope: str,
) -> None:
    """Explain shared and competing candidate support without changing scores."""
    from .io.store import (
        list_data_versions,
        read_candidate_relationships,
        read_events,
        read_feature_contention,
        read_feature_event,
        read_scores,
    )
    from .relationships import explain_attribution
    from .utils.io import write_parquet_atomic

    versions = list_data_versions(store_dir)
    if data_version is None and len(versions) > 1:
        raise click.BadParameter(
            "store contains several data versions; pass --data-version " + ", ".join(versions)
        )
    version = data_version or (versions[0] if versions else None)
    scores = read_scores(store_dir, data_version=version, tier=tier)
    if group and not scores.is_empty() and "group" in scores.columns:
        scores = scores.filter(pl.col("group") == group)
    events = read_events(events_dir)
    feature_event = read_feature_event(events_dir)
    relationships = read_candidate_relationships(events_dir)
    contention = read_feature_contention(events_dir)
    out = explain_attribution(
        events,
        feature_event,
        scores,
        relationships=relationships,
        contention=contention,
        relationship_scope=relationship_scope,
    )
    write_parquet_atomic(out, out_path)
    log_info(f"Competition explanation written: {out_path} ({out.height} features)")


@cli.command("annotate")
@click.option(
    "--profile",
    "profile_path",
    required=False,
    type=click.Path(exists=True, dir_okay=False, path_type=str),
    help="Optional profile table with locus_id; used by strategies that derive metrics from profiles.",
)
@click.option(
    "--candidates",
    "candidates_path",
    required=False,
    type=click.Path(exists=True, dir_okay=False, path_type=str),
    help="Normalized candidate table with locus_id and candidate_id.",
)
@click.option(
    "--metrics",
    "metrics_path",
    type=click.Path(exists=True, dir_okay=False, path_type=str),
    help="Optional metric table keyed by candidate_id.",
)
@click.option(
    "--events-dir",
    type=click.Path(exists=True, file_okay=False, path_type=str),
    help="Canonical extract-events directory; use with --store-dir instead of --candidates.",
)
@click.option(
    "--store-dir",
    type=click.Path(exists=True, file_okay=False, path_type=str),
    help="Canonical score store; use with --events-dir instead of --candidates.",
)
@click.option("--data-version", default=None, help="Score data version to read from the store.")
@click.option(
    "--test-alpha",
    type=float,
    default=0.05,
    show_default=True,
    help="Two-sided event-test alpha used for density and periodicity evidence.",
)
@click.option(
    "--group",
    "score_group",
    default="aggregate",
    show_default=True,
    help="Score group used when adapting event/score inputs.",
)
@click.option(
    "--tier",
    "score_tier",
    default="aggregate",
    show_default=True,
    help="Score tier used when adapting event/score inputs.",
)
@click.option(
    "--strategy",
    type=click.Choice(["density", "periodicity", "density-periodicity", "winner"]),
    required=True,
)
@click.option("--out-dir", required=True, type=click.Path(file_okay=False, path_type=str))
@click.option(
    "--policy-dir",
    default=None,
    type=click.Path(exists=True, file_okay=False, path_type=str),
    help="Optional versioned annotation policy bundle directory (policy.yaml, thresholds.yaml, etc.).",
)
@click.option(
    "--derived-cache-dir",
    default=None,
    type=click.Path(file_okay=False, path_type=str),
    help="Optional directory for caching deduplicated event-level boundary tests across policy runs.",
)
@click.option("--threshold", type=float, default=0.0, show_default=True)
@click.option(
    "--density-threshold",
    type=float,
    default=None,
    help="Override density threshold (defaults to policy bundle or 0.0).",
)
@click.option("--periodicity-threshold", type=float, default=0.0, show_default=True)
@click.option("--score-column", default="density_delta", show_default=True)
@click.option(
    "--margin",
    type=float,
    default=None,
    help="Override winner margin (defaults to policy bundle or 0.0).",
)
def run_strategy_cmd(
    profile_path: str,
    candidates_path: str,
    metrics_path: Optional[str],
    events_dir: Optional[str],
    store_dir: Optional[str],
    data_version: Optional[str],
    test_alpha: float,
    score_group: str,
    score_tier: str,
    strategy: str,
    out_dir: str,
    policy_dir: Optional[str],
    derived_cache_dir: Optional[str],
    threshold: float,
    density_threshold: Optional[float],
    periodicity_threshold: float,
    score_column: str,
    margin: Optional[float],
) -> None:
    """Apply one annotation strategy to precomputed evidence.

    Use either normalized ``--profile/--candidates/--metrics`` tables or the
    canonical ``--events-dir/--store-dir`` outputs of the scoring workflow.
    Strategies receive only per-locus tables; storage and simulator truth stay
    outside the strategy function.
    """
    from .annotation import (
        build_manifest,
        cached_boundary_event_tests,
        load_policy,
        make_strategy,
        policy_strategy_defaults,
        run_strategy_tables,
        write_strategy_run,
    )
    from .annotation.inputs import candidate_tables_from_evidence
    from .io.store import (
        list_data_versions,
        read_events,
        read_feature_event,
        read_measurements,
        read_scores,
    )

    def read_table(path: str) -> pl.DataFrame:
        return (
            pl.read_parquet(path)
            if path.endswith(".parquet")
            else pl.read_csv(path, separator="\t")
        )

    loaded_policy = load_policy(policy_dir) if policy_dir is not None else None
    policy_defaults = policy_strategy_defaults(loaded_policy) if loaded_policy is not None else {}
    effective_density_threshold = (
        density_threshold
        if density_threshold is not None
        else float(policy_defaults.get("density_threshold", 0.0))
    )
    effective_margin = margin if margin is not None else float(policy_defaults.get("margin", 0.0))

    table_mode = candidates_path is not None
    evidence_mode = events_dir is not None or store_dir is not None
    event_tests = pl.DataFrame()
    derivation_info: Optional[dict] = None
    measurement_version_used: Optional[str] = data_version
    if table_mode == evidence_mode:
        raise click.UsageError(
            "choose either --candidates (with --profile) or --events-dir together with --store-dir"
        )

    if table_mode:
        if profile_path is None:
            raise click.UsageError("--candidates requires --profile")
        profile = read_table(profile_path)
        candidates = read_table(candidates_path)
        metrics = read_table(metrics_path) if metrics_path else None
        if "locus_id" not in profile.columns:
            raise click.BadParameter("--profile must contain locus_id")
        if not {"locus_id", "candidate_id"}.issubset(candidates.columns):
            raise click.BadParameter("--candidates must contain locus_id and candidate_id")
    else:
        if events_dir is None or store_dir is None:
            raise click.UsageError("--events-dir and --store-dir must be supplied together")
        events = read_events(events_dir)
        feature_event = read_feature_event(events_dir)
        scores = read_scores(store_dir, data_version=data_version, tier=score_tier)
        if score_group and "group" in scores.columns:
            scores = scores.filter(pl.col("group") == score_group)
        measurement_version = data_version
        if measurement_version is None:
            versions = list_data_versions(store_dir)
            if len(versions) == 1:
                measurement_version = versions[0]
            elif len(versions) > 1:
                raise click.BadParameter(
                    "store contains several data versions; pass --data-version "
                    + ", ".join(versions)
                )
        measurement_version_used = measurement_version
        measurements = read_measurements(
            store_dir,
            data_version=measurement_version or "",
            family="boundary_window",
        )
        if score_group and "group" in measurements.columns:
            measurements = measurements.filter(pl.col("group") == score_group)
        if score_tier and "tier" in measurements.columns:
            measurements = measurements.filter(pl.col("tier") == score_tier)
        event_tests, derivation_info = cached_boundary_event_tests(
            measurements,
            scores,
            cache_dir=derived_cache_dir,
            measurement_version=measurement_version or "",
            group=score_group,
            tier=score_tier,
            test_alpha=test_alpha,
        )
        candidates, metrics = candidate_tables_from_evidence(
            events,
            feature_event,
            scores,
            event_tests=event_tests,
            group=score_group,
            tier=score_tier,
        )
        profile = (
            read_table(profile_path) if profile_path else pl.DataFrame(schema={"locus_id": pl.Utf8})
        )

    fn = make_strategy(
        strategy,
        threshold=threshold,
        density_threshold=effective_density_threshold,
        periodicity_threshold=periodicity_threshold,
        score_column=score_column,
        margin=effective_margin,
    )
    run = run_strategy_tables(fn, profile, candidates, metrics)
    provenance = {
        "schema_version": 1,
        "measurement_version": measurement_version_used,
        "derivation": derivation_info,
        "policy": (
            {
                "name": loaded_policy.name,
                "architecture_version": loaded_policy.architecture_version,
                "policy_dir": str(loaded_policy.root),
            }
            if loaded_policy is not None
            else None
        ),
        "strategy": strategy,
        "effective_parameters": {
            "threshold": threshold,
            "density_threshold": effective_density_threshold,
            "periodicity_threshold": periodicity_threshold,
            "score_column": score_column,
            "margin": effective_margin,
        },
    }
    write_strategy_run(run, out_dir, event_tests=event_tests, provenance=provenance)
    if loaded_policy is not None:
        from pathlib import Path

        manifest_inputs: list[str | Path] = [
            p for p in (profile_path, candidates_path, metrics_path) if p
        ]
        manifest = build_manifest(loaded_policy, manifest_inputs)
        manifest.write(os.path.join(out_dir, "manifest.json"))
    click.echo(f"wrote annotation results to {out_dir}")


@cli.group("research")
def research():
    """Experimental frame-assignment work and method comparisons."""


@cli.group("legacy")
def legacy():
    """The older ORF-composite workflow (pre-event-scoring).

    Self-contained: no module under `orf/` is imported by the event-scoring
    spine. Grouped rather than removed — these commands still run and the
    ORF-from-sequence work behind them is used.
    """


@cli.command("build-cache")
@click.option(
    "--partition-dir",
    "-p",
    required=True,
    help="Root of global_partitioned directory (contains per-prefix subdirs with BAMs and counts).",
)
@click.option(
    "--out-dir",
    "-o",
    required=True,
    help="Output root; alignments written to <out-dir>/alignments/, counts to <out-dir>/counts/.",
)
@click.option("--genome-id", default="GRCh38.p14", show_default=True, help="Genome assembly ID.")
@click.option(
    "--junction-set-id", default="GENCODE_v44", show_default=True, help="Junction set label."
)
@click.option(
    "--source-data-version",
    default="2026-06",
    show_default=True,
    help="Upstream read-data release version.",
)
@click.option(
    "--aligner-cfg-hash", default="default", show_default=True, help="Aligner config fingerprint."
)
@click.option(
    "--chroms",
    multiple=True,
    help="Chromosomes to build (repeat flag; default: all in BAM header).",
)
@click.option("--workers", default=4, show_default=True, help="Parallel chromosome workers.")
@click.option(
    "--samtools-threads",
    default=2,
    show_default=True,
    help="Threads per samtools call (alignment build only).",
)
@click.option(
    "--bam-glob",
    default="unique_reads.*.bam",
    show_default=True,
    help="Glob (per partition subdir) for the canonical BAM. Must match exactly "
    "one file per partition — e.g. 'unique_reads.*.filtered.bam' if both a "
    "raw and a filtered BAM are present.",
)
@click.option(
    "--skip-alignments",
    is_flag=True,
    default=False,
    help="Skip the alignment build (use when <out-dir>/alignments/ already exists).",
)
@click.option(
    "--skip-counts",
    is_flag=True,
    default=False,
    help="Skip the count-table build.",
)
@progress_options
def build_cache(
    partition_dir,
    out_dir,
    genome_id,
    junction_set_id,
    source_data_version,
    aligner_cfg_hash,
    chroms,
    workers,
    samtools_threads,
    bam_glob,
    skip_alignments,
    skip_counts,
    progress,
    progress_file,
    heartbeat_seconds,
):
    """Build the durable evidence cache: the alignment table + raw 5′ count tables.

    This is the one-time (per junction-set release) build that scans the partitioned BAMs
    and produces the Parquet artefacts everything else reads from.

    Example (full genome):

      translonscorer build-cache \\
        --partition-dir /data/global_partitioned \\
        --out-dir /cache/GRCh38_v44 \\
        --workers 8

    Example (resume / subset):

      translonscorer build-cache \\
        --partition-dir /data/global_partitioned \\
        --out-dir /cache/GRCh38_v44 \\
        --skip-alignments \\
        --chroms chr1 --chroms chr2 \\
        --workers 4
    """
    import logging
    from pathlib import Path

    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")

    from .alignments import build_alignments
    from .alignments.provenance import VersionKey
    from .counts import build_counts

    key = VersionKey(
        genome_id=genome_id,
        aligner_cfg_hash=aligner_cfg_hash,
        junction_set_id=junction_set_id,
        source_data_version=source_data_version,
        multimap_policy="unique_only",
    )

    partition_path = Path(partition_dir)
    out_path = Path(out_dir)
    alignment_path = out_path / "alignments"
    count_path = out_path / "counts"
    chrom_list = list(chroms) or None

    try:
        reporter = ProgressReporter(
            cast(ProgressMode, progress),
            progress_file=progress_file,
            heartbeat_seconds=heartbeat_seconds,
        )
    except ValueError as exc:
        raise click.BadParameter(str(exc), param_hint="--progress-file") from exc
    with reporter:
        if not skip_alignments:
            reporter.phase_started("build_alignments")
            logging.info("=== Building alignment table ===")
            build_alignments(
                partition_path,
                alignment_path,
                key,
                chroms=chrom_list,
                workers=workers,
                samtools_threads=samtools_threads,
                bam_glob=bam_glob,
            )
            reporter.counter(
                "build_alignments",
                "parquet_shards",
                sum(1 for path in alignment_path.rglob("*.parquet")),
                force=True,
            )
            reporter.phase_completed("build_alignments")
        else:
            reporter.phase_skipped("build_alignments", reason="--skip-alignments")
            logging.info(
                "Skipping alignments (--skip-alignments set); expecting shards in %s",
                alignment_path,
            )

        if not skip_counts:
            reporter.phase_started("build_counts")
            logging.info("=== Building count tables ===")
            build_counts(
                alignment_path,
                partition_path,
                count_path,
                key,
                chroms=chrom_list,
                workers=workers,
            )
            reporter.counter(
                "build_counts",
                "parquet_shards",
                sum(1 for path in count_path.rglob("*.parquet")),
                force=True,
            )
            reporter.phase_completed("build_counts")
        else:
            reporter.phase_skipped("build_counts", reason="--skip-counts")
            logging.info("Skipping counts (--skip-counts set)")

    logging.info("Cache build complete. alignments → %s  counts → %s", alignment_path, count_path)


def _process_bam_impl(bam: str, chromsizes: str, annotation: str, output: str, stranded: bool):
    """Implementation shared by the legacy command and compatibility alias."""
    setup_logging()
    config = Config(
        bam=bam,
        chromsizes=chromsizes,
        sequence="placeholder.fa",
        annotation=annotation,
        output=output,
        stranded=stranded,
    )
    # Minimal validation for this subcommand
    # bam/chromsizes are required click options on this subcommand, so they
    # are never None here even though Config types them Optional.
    config._validate_file_exists(str(config.bam), "BAM")
    config._validate_file_exists(str(config.chromsizes), "Chromosome sizes")
    config._validate_file_exists(config.annotation, "Annotation")
    from .legacy_workflow import process_bam_workflow

    process_bam_workflow(config)
    log_info("BAM processing complete!")


def _process_bam_options(func):
    func = click.option(
        "--bam", "-b", required=True, help="Input BAM file (genomic or transcriptomic)."
    )(func)
    func = click.option(
        "--chromsizes",
        "-c",
        required=True,
        help="Chromosome sizes file (required for bigWig conversion).",
    )(func)
    func = click.option("--annotation", "-a", required=True, help="GTF annotation file.")(func)
    func = click.option("--output", "-o", required=True, help="Base name for output files.")(func)
    func = click.option(
        "--stranded/--unstranded", default=False, help="Write strand-specific bigWigs if enabled."
    )(func)
    return func


@legacy.command("process-bam")
@_process_bam_options
def legacy_process_bam(bam: str, chromsizes: str, annotation: str, output: str, stranded: bool):
    """Legacy BAM-to-coverage conversion (use the event-scoring workflow instead)."""
    _process_bam_impl(bam, chromsizes, annotation, output, stranded)


@cli.command("process-bam")
@_process_bam_options
def process_bam_compat(bam: str, chromsizes: str, annotation: str, output: str, stranded: bool):
    """Deprecated compatibility alias for ``legacy process-bam``."""
    click.echo(
        "Warning: top-level process-bam is deprecated; use "
        "'translonscorer legacy process-bam' instead.",
        err=True,
    )
    _process_bam_impl(bam, chromsizes, annotation, output, stranded)


@cli.command("profiles")
@common_options
@progress_options
@_phase_progress("build_profiles")
@click.option(
    "--profiles-out",
    required=False,
    help="Optional output path. Defaults under -o: transcript_profiles.parquet (transcript) or locus_profiles.zarr (locus).",
)
@click.option("--loci-bed", help="BED of loci to build genomic A-site profile matrices (Zarr).")
@click.option("--offsets-file", help="CSV with columns length,offset to override defaults.")
# Matrix + indexing helpers
@click.option(
    "--zarr-root", help="Root of Zarr counts matrix (samples x reads or reads x samples)."
)
@click.option(
    "--sparse-matrix-manifest", help="Sparse Parquet global matrix manifest or output directory."
)
@click.option(
    "--matrix-scoring-mode",
    type=click.Choice(["aggregate", "per_sample"]),
    default="aggregate",
    show_default=True,
    help="Scoring mode for sparse Parquet matrix: aggregate (all samples) or per_sample.",
)
@click.option(
    "--sample-offsets-path",
    help="CSV/Parquet with per-sample A-site offsets (sample_id, length, offset) for per_sample mode.",
)
@click.option(
    "--read-index-parquet",
    help="Parquet mapping read_id (Zarr row) to genomic alignment (chr,start,stop,strand,length).",
)
@click.option(
    "--splits-index-parquet",
    help="Optional Parquet of per-read junctions (read_id, chr, donor_pos, acceptor_pos, strand).",
)
@click.option(
    "--sample", "samples", multiple=True, help="Sample name(s) to process from the Zarr matrix."
)
@click.option(
    "--all-samples",
    is_flag=True,
    default=False,
    help="Process all samples found in the Zarr counts array (uses /samples names if present).",
)
@click.option(
    "--zarr-metadata-parquet",
    help="Parquet with read row metadata (e.g., row_id,qname or sequence).",
)
@click.option(
    "--zarr-reads-fasta",
    help="FASTA with reads in Zarr row order; headers or sequences used for mapping.",
)
@click.option(
    "--zarr-read-key",
    type=click.Choice(["auto", "row_id", "qname", "sequence"]),
    default="auto",
    help="Key to align Zarr rows to BAM.",
)
@click.option(
    "--bam-key",
    type=click.Choice(["auto", "qname", "sequence"]),
    default="auto",
    help="Key to align BAM reads to Zarr.",
)
@click.option(
    "--hash-alg",
    type=click.Choice(["sha1", "md5", "xxh64"]),
    default="sha1",
    help="Hash algorithm for sequence-based mapping.",
)
# Outputs & policy
@click.option("--junctions-out", help="Path to write junction counts when available.")
@click.option("--offsets-out", help="Path to write discovered offsets per sample/length.")
@click.option(
    "--gene-expression-out", help="Optional wide gene x sample expression matrix Parquet output."
)
@click.option(
    "--gene-expression-long-out",
    help="Optional long gene expression Parquet output with gene_id,sample_id,count.",
)
@click.option(
    "--partitioned/--no-partitioned",
    default=False,
    help="Write profiles as a partitioned dataset by sample.",
)
@click.option(
    "--mapped-index",
    "mapped_index_parquet",
    help="Optional path to a precomputed mapped index (read_id→tran_id/tran_start_bam). If provided and missing, it will be built.",
)
@click.option(
    "--offsets-mode",
    type=click.Choice(["auto", "global", "required"]),
    default="auto",
    help="Offsets selection policy.",
)
# Frame assignment options (opt-in)
@click.option(
    "--frame-method",
    type=click.Choice(["none", "linear", "linear+hmm", "deblur+linear+hmm", "latent"]),
    default="none",
    help="Frame assignment method to run (default: none).",
)
@click.option(
    "--frame-by-length/--no-frame-by-length",
    default=True,
    help="Model frame per read length when available (default: on).",
)
@click.option(
    "--frame-support-out",
    help="Output Parquet for frame posteriors (default: derived from --profiles-out/-o).",
)
@click.option(
    "--profiles-with-length",
    is_flag=True,
    default=False,
    help="Retain read length in profiles (enables length-aware modeling).",
)
def profiles(**kwargs):
    """Generate transcript-space A-site profiles from BAM (classic/collapsed), Zarr, or BigWig."""
    setup_logging()
    config = Config.from_click_args(**kwargs)
    # Decide default output path when --profiles-out is omitted (do not require -o)
    if not kwargs.get("profiles_out"):
        out_base = kwargs.get("output")
        if out_base:
            # If -o provided, derive from it
            if out_base.endswith("/") or os.path.isdir(out_base):
                out_dir = out_base
                kwargs["profiles_out"] = os.path.join(
                    out_dir,
                    (
                        "locus_profiles.zarr"
                        if kwargs.get("loci_bed")
                        else "transcript_profiles.parquet"
                    ),
                )
            else:
                base = out_base.rstrip("/")
                kwargs["profiles_out"] = (
                    f"{base}_locus_profiles.zarr"
                    if kwargs.get("loci_bed")
                    else f"{base}_transcript_profiles.parquet"
                )
        else:
            # Neither --profiles-out nor -o given: write into cwd with sensible default name
            kwargs["profiles_out"] = (
                "locus_profiles.zarr" if kwargs.get("loci_bed") else "transcript_profiles.parquet"
            )
    # Minimal file checks: accept --annotation-dir (bundle) or --annotation (GTF)
    if not (config.annotation_dir or config.annotation):
        raise click.BadParameter("Provide --annotation-dir (bundle) or --annotation (GTF)")
    if config.annotation_dir:
        # Bundle provided; no need to validate GTF path here
        pass
    else:
        config._validate_file_exists(config.annotation, "Annotation")
    if not (
        config.bam
        or config.zarr_root
        or config.sparse_matrix_manifest
        or config.bigwig
        or (config.forward_bigwig and config.reverse_bigwig)
    ):
        raise click.BadParameter(
            "Provide one of: --bam (classic/collapsed), --sparse-matrix-manifest with --bam, --zarr-root with --read-index-parquet and --sample, or --bigwig/--forward-bigwig+--reverse-bigwig"
        )
    if config.sparse_matrix_manifest and not config.bam:
        raise click.BadParameter(
            "Sparse Parquet matrix mode requires --bam pointing at the global unique-read BAM."
        )

    log_info("Starting profiles workflow…")
    # Frame-related options (opt-in)
    frame_method = kwargs.get("frame_method") or "none"
    frame_by_length = bool(kwargs.get("frame_by_length")) if "frame_by_length" in kwargs else True
    frame_support_out = kwargs.get("frame_support_out")
    profiles_with_length = (
        bool(kwargs.get("profiles_with_length")) if "profiles_with_length" in kwargs else False
    )
    # Load annotation: prefer bundle if provided
    exon_df = cds_df = None
    if config.annotation_dir:
        from .io.annotation_bundle import load_annotation_bundle

        exon_df, cds_df, feats_df, fmap_df, tx_df, loci_bed, manifest = load_annotation_bundle(
            config.annotation_dir
        )
    else:
        cds_df, exon_df = bam_handlers.getexons_and_cds(config.annotation)

    from .coverage.cohort_profiles import (
        gene_expression_matrix_from_profiles,
        profiles_from_bam,
        profiles_from_bigwig,
        profiles_from_sparse_parquet_matrix,
        profiles_from_zarr,
        write_profiles_parquet,
    )
    from .coverage.locus_profiles import build_locus_profiles_zarr
    from .coverage.transcript_coords import cds_to_transcript_space

    log_info(
        "Inputs detected: "
        + (
            "Sparse Parquet"
            if config.sparse_matrix_manifest
            else (
                "BAM"
                if config.bam
                else (
                    "Zarr"
                    if config.zarr_root
                    else (
                        "BigWig"
                        if (config.bigwig or (config.forward_bigwig and config.reverse_bigwig))
                        else "Unknown"
                    )
                )
            )
        )
    )
    # Sparse Parquet lane: global unique-read BAM + sparse per-run count matrix
    if config.sparse_matrix_manifest:
        if config.bam is None:
            raise click.BadParameter(
                "Sparse Parquet profiles require --bam for read-to-genome mapping"
            )
        prof, offsets, _genomic_counts = profiles_from_sparse_parquet_matrix(
            bam_path=config.bam,
            manifest_path=config.sparse_matrix_manifest,
            exon_df=exon_df,
            cds_df=cds_df,
            samples=list(config.samples) if config.samples else None,
            keep_length=(profiles_with_length or (frame_by_length and (frame_method != "none"))),
        )
        log_info(f"Writing sample-resolved sparse matrix profiles to: {kwargs['profiles_out']}")
        write_profiles_parquet(prof, kwargs["profiles_out"])
        if config.offsets_out and offsets:
            rows = [
                {"sample": "all", "length": int(length), "offset": int(offset)}
                for length, offset in sorted(offsets.items())
            ]
            pl.from_dicts(rows).write_csv(config.offsets_out)
        if config.gene_expression_out or config.gene_expression_long_out:
            long, wide = gene_expression_matrix_from_profiles(
                prof,
                exon_df=exon_df,
                transcripts_df=tx_df if "tx_df" in locals() else None,
                feature_map_df=fmap_df if "fmap_df" in locals() else None,
            )
            if config.gene_expression_out:
                log_info(f"Writing wide gene expression matrix to: {config.gene_expression_out}")
                wide.write_parquet(config.gene_expression_out)
            if config.gene_expression_long_out:
                log_info(
                    f"Writing long gene expression matrix to: {config.gene_expression_long_out}"
                )
                long.write_parquet(config.gene_expression_long_out)
        log_info("Sparse Parquet profiles written")
        if frame_method and frame_method.lower() != "none":
            if not frame_support_out:
                base = kwargs["profiles_out"].rsplit(".", 1)[0]
                frame_support_out = (
                    f"{base.replace('_transcript_profiles','')}_frame_support.parquet"
                )
            cfg = Config.from_click_args(**kwargs)
            cfg.frame_method = frame_method
            cfg.frame_by_length = frame_by_length
            cfg.frame_support_out = frame_support_out
            cds_tran_df = cds_to_transcript_space(cds_df, exon_df)
            log_info(f"Building frame support with method={frame_method}...")
            _build_and_write_frame_support(prof, cds_tran_df, cfg)
            log_info(f"Frame support written to: {cfg.frame_support_out}")
    # BAM lane
    elif config.bam and not config.zarr_root:
        prof, offsets = profiles_from_bam(
            config.bam,
            exon_df,
            cds_df,
            collapsed=config.bam_collapsed,
            count_from=config.bam_count_from,
            count_pattern=config.bam_count_pattern,
            count_tag=config.bam_count_tag,
            keep_length=(profiles_with_length or (frame_by_length and (frame_method != "none"))),
        )
        log_info(f"Writing profiles to: {kwargs['profiles_out']}")
        write_profiles_parquet(prof, kwargs["profiles_out"])
        if config.offsets_out:
            # Persist discovered offsets
            odf = pl.from_dicts(
                [
                    {
                        "sample": kwargs.get("sample") or "sample",
                        "length": int(L),
                        "offset": int(ofs),
                    }
                    for L, ofs in offsets.items()
                ]
            )
            odf.write_csv(config.offsets_out)
        if config.junctions_out:
            # Aggregate junctions from BAM
            from .coverage.junctions import aggregate_bam_junctions

            log_info("Aggregating junctions from BAM…")
            j = aggregate_bam_junctions(config.bam)
            if not j.is_empty():
                from .utils.io import write_parquet_safe

                log_info(f"Writing junctions to: {config.junctions_out}")
                write_parquet_safe(j, config.junctions_out)
                log_info("Junction counts written from BAM")
        log_info("Profiles written")
        # Optional frame support
        if frame_method and frame_method.lower() != "none":
            # Derive default path if not provided
            if not frame_support_out:
                base = kwargs["profiles_out"].rsplit(".", 1)[0]
                frame_support_out = (
                    f"{base.replace('_transcript_profiles','')}_frame_support.parquet"
                )
            cfg = Config.from_click_args(**kwargs)
            cfg.frame_method = frame_method
            cfg.frame_by_length = frame_by_length
            cfg.frame_support_out = frame_support_out
            cds_tran_df = cds_to_transcript_space(cds_df, exon_df)
            log_info(f"Building frame support with method={frame_method}…")
            _build_and_write_frame_support(prof, cds_tran_df, cfg)
            log_info(f"Frame support written to: {cfg.frame_support_out}")
    # Zarr lane (with optional index build from BAM)
    elif config.zarr_root:
        # Ensure samples provided
        if not config.samples or len(config.samples) == 0:
            if kwargs.get("all_samples"):
                # Discover sample names from Zarr store (v2/v3; group/array roots)
                open_counts_helper: Any = None
                try:
                    # Reuse robust opener to locate counts array
                    from .file_handlers.zarr import (
                        _open_counts as open_counts_helper,  # type: ignore
                    )
                except Exception:
                    open_counts_helper = None
                names: list[str] | None = None
                if open_counts_helper is not None:
                    try:
                        arr = open_counts_helper(config.zarr_root)
                        # Heuristic: smaller dim = samples
                        n = arr.shape[0] if arr.shape[0] <= arr.shape[1] else arr.shape[1]
                        names = [str(i) for i in range(n)]
                    except Exception:
                        names = None
                if names is None:
                    # Fallback: open root, prefer group attrs['samples'] if present
                    import importlib

                    zmod = importlib.import_module("zarr")
                    store = zmod.open(config.zarr_root, mode="r")
                    # Prefer root attribute 'samples' (Zarr v3/v2 attrs)
                    try:
                        attrs = getattr(store, "attrs", None)
                        if attrs is not None and "samples" in attrs:
                            names_arr = attrs["samples"]
                            names = [
                                n.decode() if isinstance(n, (bytes, bytearray)) else str(n)
                                for n in list(names_arr)
                            ]
                        else:
                            raise KeyError("no attrs[samples]")
                    except Exception:
                        # Otherwise: if group has a dataset named 'samples', use it; else fall back to counts shape
                        grp = store if hasattr(store, "__contains__") else None
                        if grp is not None and "samples" in grp:
                            names_arr = grp["samples"][...]
                            try:
                                names = [
                                    n.decode() if isinstance(n, (bytes, bytearray)) else str(n)
                                    for n in list(names_arr)
                                ]
                            except Exception:
                                names = [str(n) for n in list(names_arr)]
                        else:
                            counts = zmod.open(config.zarr_root.rstrip("/") + "/counts", mode="r")
                            n = (
                                counts.shape[0]
                                if counts.shape[0] <= counts.shape[1]
                                else counts.shape[1]
                            )
                            names = [str(i) for i in range(n)]
                config.samples = names
            else:
                raise click.BadParameter(
                    "Zarr mode requires at least one --sample or use --all-samples"
                )
        # If index missing but BAM is present, build index now
        if not config.read_index_parquet and config.bam:
            from .coverage.index_from_bam import build_read_index_from_bam

            log_info("Building Zarr read index from BAM…")
            out_idx = (
                os.path.join(os.path.dirname(kwargs["profiles_out"]), "read_index.parquet")
                if kwargs.get("profiles_out")
                else "read_index.parquet"
            )
            assert config.zarr_read_key is not None
            assert config.bam_key is not None
            config.read_index_parquet = build_read_index_from_bam(
                bam_path=config.bam,
                zarr_root=config.zarr_root,
                out_index=out_idx,
                zarr_metadata=config.zarr_metadata_parquet,
                zarr_reads_fasta=config.zarr_reads_fasta,
                zarr_read_key=config.zarr_read_key,
                bam_key=config.bam_key,
                hash_alg=config.hash_alg,
            )
        if not config.read_index_parquet:
            raise click.BadParameter(
                "Zarr mode requires --read-index-parquet (or provide --bam to build it)."
            )
        if kwargs.get("loci_bed"):
            # Locus matrices path
            build_locus_profiles_zarr(
                config.zarr_root,
                config.read_index_parquet,
                list(config.samples),
                kwargs["loci_bed"],
                offsets_file=kwargs.get("offsets_file"),
                out_zarr=kwargs["profiles_out"],
            )
            log_info("Locus profile matrices written to Zarr")
        else:
            # Transcript-space tidy profiles
            for sample, prof in profiles_from_zarr(
                config.zarr_root,
                config.read_index_parquet,
                list(config.samples),
                exon_df,
                cds_df,
                offsets_mode=config.offsets_mode,
                offsets_out=config.offsets_out,
                mapped_index_parquet=kwargs.get("mapped_index_parquet"),
            ):
                out = kwargs["profiles_out"]
                stem, ext = (out.rsplit(".", 1) + ["parquet"])[:2]
                out_path = f"{stem}_{sample}.{ext}"
                log_info(f"Writing sample {sample} profiles to: {out_path}")
                write_profiles_parquet(prof, out_path, sample=sample)
            log_info("Profiles written for all samples")
            # Optional junction aggregation from splits index
            if config.junctions_out:
                if config.splits_index_parquet and os.path.isfile(config.splits_index_parquet):
                    # Aggregate per junction over read_ids using counts as weights
                    s = pl.read_parquet(config.splits_index_parquet)
                    # Join with counts per read_id per sample
                    # For Zarr, counts per read_id per sample are in the matrix; here we approximate unweighted counts (1 per split event)
                    j = s.group_by(["chr", "donor_pos", "acceptor_pos", "strand"]).agg(
                        pl.len().alias("count")
                    )
                    j.write_parquet(config.junctions_out)
                    log_info("Junction counts written from splits index")
                else:
                    log_info(
                        "No splits index provided; skipping junction aggregation for Zarr lane"
                    )
    else:
        # BigWig lane: single or stranded inputs
        bw = (
            {"forward": config.forward_bigwig, "reverse": config.reverse_bigwig}
            if (config.forward_bigwig and config.reverse_bigwig)
            else config.bigwig
        )
        log_info("Computing profiles from BigWig…")
        assert bw is not None
        prof = profiles_from_bigwig(bw, exon_df, stranded=config.stranded)
        log_info(f"Writing profiles to: {kwargs['profiles_out']}")
        write_profiles_parquet(prof, kwargs["profiles_out"])
        log_info("Profiles written from BigWig")
        # Optional frame support from BigWig-derived profiles
        if frame_method and frame_method.lower() != "none":
            if not frame_support_out:
                base = kwargs["profiles_out"].rsplit(".", 1)[0]
                frame_support_out = (
                    f"{base.replace('_transcript_profiles','')}_frame_support.parquet"
                )
            cfg = Config.from_click_args(**kwargs)
            cfg.frame_method = frame_method
            cfg.frame_by_length = frame_by_length
            cfg.frame_support_out = frame_support_out
            cds_tran_df = cds_to_transcript_space(cds_df, exon_df)
            log_info(f"Building frame support with method={frame_method} (BigWig lane)…")
            _build_and_write_frame_support(prof, cds_tran_df, cfg)
            log_info(f"Frame support written to: {cfg.frame_support_out}")


@research.command("validate-panel")
@click.option(
    "--panel-manifest", required=True, help="Panel manifest to validate/freeze (CSV/TSV/Parquet)."
)
@click.option("--out", "out_csv", help="Optional CSV path for the validation/freeze report.")
def validate_panel_cmd(panel_manifest: str, out_csv: Optional[str]):
    """Validate a frozen score panel manifest and report its SHA256."""
    setup_logging()
    from .orf.panel_manifest import panel_freeze_report

    report = panel_freeze_report(panel_manifest)
    if out_csv:
        from .utils.io import write_csv_safe

        write_csv_safe(report, out_csv)
        log_info(f"panel report: {out_csv}")
    else:
        click.echo(report)


@research.command("export-rdg-flux")
@click.option(
    "--profiles",
    required=True,
    help="Transcript profile parquet/CSV with tran_id,pos,count[, sample/length].",
)
@click.option(
    "--out",
    "out_path",
    required=True,
    help="Output Parquet path, or directory when --partition-by-sample is set.",
)
@click.option(
    "--frame-support",
    "frame_support_path",
    help="Existing frame_support parquet/CSV. If omitted, build from --cds/--annotation/--annotation-dir.",
)
@click.option(
    "--sample-id",
    help="Sample/replicate id to add when profiles do not already contain sample_id/sample.",
)
@click.option(
    "--cds",
    "cds_path",
    help="Transcript-space CDS table. Used only when --frame-support is omitted.",
)
@click.option(
    "--annotation",
    "annotation_path",
    help="GTF annotation. Used only when --frame-support is omitted.",
)
@click.option(
    "--annotation-dir",
    help="Annotation bundle directory. Used only when --frame-support is omitted.",
)
@click.option("--transcriptome-fasta", help="FASTA path recorded in RDG-Flux metadata.")
@click.option(
    "--psite-offset-model", default="unknown", help="P-site offset model/path recorded in metadata."
)
@click.option("--annotation-source", help="Annotation source string/path recorded in metadata.")
@click.option(
    "--normalization", default="raw_psite_counts", help="Normalization label recorded in metadata."
)
@click.option(
    "--model-stage", default="stage1_frame_posterior", help="Model stage recorded in metadata."
)
@click.option(
    "--frame-method",
    type=click.Choice(["linear", "linear+hmm", "deblur+linear+hmm", "latent"]),
    default="linear+hmm",
    help="Frame method to build when --frame-support is omitted.",
)
@click.option(
    "--frame-by-length/--no-frame-by-length",
    default=True,
    help="Use read-length-specific frame evidence when length is available.",
)
@click.option(
    "--background-probability",
    type=float,
    default=0.0,
    help="Constant background posterior mass for v1 exports without a learned background model.",
)
@click.option(
    "--background-model", default="none", help="Background model label recorded in metadata."
)
@click.option(
    "--preserve-read-length",
    is_flag=True,
    default=False,
    help="Emit read_length_bin and keep length-specific rows when profiles/frame support contain length.",
)
@click.option(
    "--partition-by-sample/--single-file",
    default=False,
    help="Write Hive-style sample_id=<id>/part.parquet directories.",
)
@click.option(
    "--metadata-out", "metadata_path", help="Sidecar metadata JSON path. Defaults next to output."
)
def export_rdg_flux_cmd(
    profiles: str,
    out_path: str,
    frame_support_path: Optional[str],
    sample_id: Optional[str],
    cds_path: Optional[str],
    annotation_path: Optional[str],
    annotation_dir: Optional[str],
    transcriptome_fasta: Optional[str],
    psite_offset_model: str,
    annotation_source: Optional[str],
    normalization: str,
    model_stage: str,
    frame_method: str,
    frame_by_length: bool,
    background_probability: float,
    background_model: str,
    preserve_read_length: bool,
    partition_by_sample: bool,
    metadata_path: Optional[str],
):
    """Export RDG-Flux v1 per-position frame posterior substrate."""
    setup_logging()
    from .frame.rdg_flux_export import export_rdg_flux_v1

    paths = export_rdg_flux_v1(
        profiles_path=profiles,
        out_path=out_path,
        frame_support_path=frame_support_path,
        sample_id=sample_id,
        annotation_path=annotation_path,
        annotation_dir=annotation_dir,
        cds_path=cds_path,
        transcriptome_fasta=transcriptome_fasta,
        psite_offset_model=psite_offset_model,
        annotation_source=annotation_source,
        normalization=normalization,
        model_stage=model_stage,
        frame_method=frame_method,
        frame_by_length=frame_by_length,
        background_probability=background_probability,
        background_model=background_model,
        preserve_read_length=preserve_read_length,
        partition_by_sample=partition_by_sample,
        metadata_path=metadata_path,
    )
    for label, path in paths.items():
        log_info(f"{label}: {path}")


@research.command("compare-read-assignment")
@click.option(
    "--candidates",
    required=True,
    help="Candidate table with read_key/read_id, tran_id, transcript position, and optional truth columns.",
)
@click.option("--out-prefix", required=True, help="Output prefix for assignment comparison tables.")
@click.option(
    "--frame-support",
    "frame_support_path",
    help="Optional frame_support table with tran_id,codon,p0,p1,p2.",
)
@click.option(
    "--cds", "cds_path", help="Optional transcript-space CDS table. Used for diagnostics only."
)
@click.option(
    "--methods",
    default="unique,fractional,em,frame_em",
    help="Comma-separated methods: unique,fractional,frame_fractional,em,frame_em,rdg_local_frame_em,rdg_gated_frame_em.",
)
@click.option(
    "--abundance-key",
    default="tran_id",
    help="Column whose abundance is estimated, e.g. tran_id for isoforms or locus_id for genomic origin.",
)
@click.option(
    "--truth-column",
    default="is_true",
    help="Optional boolean truth column for synthetic/benchmark summaries.",
)
@click.option(
    "--write-assignments/--no-write-assignments",
    default=False,
    help="Write per-candidate posterior assignment Parquets.",
)
@click.option("--max-iter", type=int, default=100, help="Maximum EM iterations for em/frame_em.")
@click.option(
    "--tol", type=float, default=1e-7, help="EM convergence tolerance on target abundance L1 delta."
)
@click.option(
    "--abundance-prior",
    type=float,
    default=1e-3,
    help="Small symmetric abundance prior for EM targets.",
)
@click.option(
    "--min-frame-support-count",
    type=float,
    default=0.0,
    help="Minimum frame-support total_count required before frame likelihood can affect assignment.",
)
@click.option(
    "--min-frame-support-evidence",
    type=float,
    default=0.0,
    help="Minimum support_evidence required before frame likelihood can affect assignment.",
)
@click.option(
    "--require-complete-frame-support/--allow-partial-frame-support",
    default=False,
    help="Only use frame likelihood for a read when every assignment target has gated frame support.",
)
@click.option(
    "--frame-gate-min-likelihood-range",
    type=float,
    default=0.25,
    help="Minimum read-local frame likelihood range for rdg_*_frame_em gate.",
)
@click.option(
    "--frame-gate-min-read-fraction",
    type=float,
    default=0.25,
    help="Minimum read-weighted local gate fraction for rdg_gated_frame_em consensus.",
)
def compare_read_assignment_cmd(
    candidates: str,
    out_prefix: str,
    frame_support_path: Optional[str],
    cds_path: Optional[str],
    methods: str,
    abundance_key: str,
    truth_column: str,
    write_assignments: bool,
    max_iter: int,
    tol: float,
    abundance_prior: float,
    min_frame_support_count: float,
    min_frame_support_evidence: float,
    require_complete_frame_support: bool,
    frame_gate_min_likelihood_range: float,
    frame_gate_min_read_fraction: float,
):
    """Compare unique, fractional, EM, and frame-aware read assignment."""
    setup_logging()
    from .frame.read_assignment import compare_read_assignment_methods

    method_list = [m.strip().lower() for m in methods.split(",") if m.strip()]
    paths = compare_read_assignment_methods(
        candidates_path=candidates,
        out_prefix=out_prefix,
        frame_support_path=frame_support_path,
        cds_path=cds_path,
        methods=method_list,
        abundance_key=abundance_key,
        truth_column=truth_column,
        write_assignments=write_assignments,
        max_iter=max_iter,
        tol=tol,
        abundance_prior=abundance_prior,
        min_frame_support_count=min_frame_support_count,
        min_frame_support_evidence=min_frame_support_evidence,
        require_complete_frame_support=require_complete_frame_support,
        frame_gate_min_likelihood_range=frame_gate_min_likelihood_range,
        frame_gate_min_read_fraction=frame_gate_min_read_fraction,
    )
    for label, path in paths.items():
        log_info(f"{label}: {path}")


@cli.command("index-from-bam")
@click.option("--bam", "-b", required=True, help="Input BAM used to align reads.")
@click.option(
    "--zarr-root",
    required=True,
    help="Root of Zarr counts matrix (samples x reads or reads x samples).",
)
@click.option("--out-index", required=True, help="Output Parquet path for read_id→alignment index.")
@click.option(
    "--zarr-metadata-parquet",
    help="Parquet with read row metadata (e.g., row_id,qname or sequence).",
)
@click.option(
    "--zarr-reads-fasta",
    help="FASTA with reads in Zarr row order; headers or sequences used for mapping.",
)
@click.option(
    "--zarr-read-key", type=click.Choice(["auto", "row_id", "qname", "sequence"]), default="auto"
)
@click.option("--bam-key", type=click.Choice(["auto", "qname", "sequence"]), default="auto")
@click.option("--hash-alg", type=click.Choice(["sha1", "md5", "xxh64"]), default="sha1")
@progress_options
def index_from_bam_cmd(
    bam: str,
    zarr_root: str,
    out_index: str,
    zarr_metadata_parquet: str | None,
    zarr_reads_fasta: str | None,
    zarr_read_key: str,
    bam_key: str,
    hash_alg: str,
    progress: str,
    progress_file: str | None,
    heartbeat_seconds: float,
):
    """Build read_index.parquet for Zarr counts by aligning rows to BAM reads."""
    setup_logging()
    from .coverage.index_from_bam import build_read_index_from_bam

    try:
        reporter = ProgressReporter(
            cast(ProgressMode, progress),
            progress_file=progress_file,
            heartbeat_seconds=heartbeat_seconds,
        )
    except ValueError as exc:
        raise click.BadParameter(str(exc), param_hint="--progress-file") from exc
    with reporter:
        reporter.phase_started("build_coverage_index")
        path = build_read_index_from_bam(
            bam_path=bam,
            zarr_root=zarr_root,
            out_index=out_index,
            zarr_metadata=zarr_metadata_parquet,
            zarr_reads_fasta=zarr_reads_fasta,
            zarr_read_key=zarr_read_key,
            bam_key=bam_key,
            hash_alg=hash_alg,
        )
        reporter.counter("build_coverage_index", "outputs_written", 1, force=True)
        reporter.phase_completed("build_coverage_index")
    log_info(f"Read index written: {path}")


@legacy.command("orfs-import")
@click.option("--bed12", required=True, help="Input ORFs in BED12 format.")
@click.option(
    "--annotation", "-a", required=True, help="GTF annotation file for exon/transcript models."
)
@click.option("--out", "out_parquet", required=True, help="Output canonical ORFs (Parquet).")
@click.option(
    "--assign-policy",
    type=click.Choice(["best", "all"]),
    default="best",
    help="Assignment policy when multiple transcripts match (default: best).",
)
@click.option(
    "--require-junction-match/--allow-junction-mismatch",
    default=True,
    help="Require all BED12 junctions to match transcript junctions (default: require).",
)
@click.option("--progress/--no-progress", default=True, help="Show progress bars (default: on).")
def orfs_import_cmd(
    bed12: str,
    annotation: str,
    out_parquet: str,
    assign_policy: str,
    require_junction_match: bool,
    progress: bool,
):
    """Import ORFs from BED12, map to transcripts, and write canonical ORFs (Parquet)."""
    setup_logging()
    from .orf.orfs_import import import_bed12

    import_bed12(
        bed12_path=bed12,
        gtf_path=annotation,
        out_parquet=out_parquet,
        assign_policy=assign_policy,
        require_junction_match=require_junction_match,
        progress=progress,
    )
    log_info("ORFs imported from BED12")


@cli.command("features")
@click.option("-a", "--annotation", required=True, help="GTF annotation file.")
@click.option("--out-dir", required=False, help="Output annotation bundle directory (recommended).")
@click.option(
    "-o",
    "--output",
    "--output-prefix",
    "output_prefix",
    required=False,
    help="Legacy output prefix for feature tables (Parquet).",
)
@click.option("--progress/--no-progress", default=True, help="Show progress bars (default: on).")
@click.option(
    "--progress-mode",
    type=click.Choice(["human", "jsonl", "off"]),
    default=None,
    help="Optional unified progress mode; the legacy --progress switch remains supported.",
)
@click.option(
    "--progress-file",
    type=click.Path(dir_okay=False, writable=True, path_type=str),
    default=None,
    help="JSONL progress destination (requires --progress-mode jsonl).",
)
@click.option(
    "--heartbeat-seconds",
    type=click.FloatRange(min=0.0),
    default=60.0,
    show_default=True,
    help="Minimum interval between progress heartbeat events.",
)
def features(
    annotation: str,
    out_dir: Optional[str] = None,
    output_prefix: Optional[str] = None,
    progress: bool = True,
    progress_mode: Optional[str] = None,
    progress_file: Optional[str] = None,
    heartbeat_seconds: float = 60.0,
):
    """Build an annotation bundle (exons, CDS, features, feature_map, transcripts, loci, manifest)."""
    setup_logging()
    # Backward-compat mode: if only -o is provided, write old files and also emit a bundle next to it
    if not out_dir and output_prefix:
        import os

        base = os.path.basename(output_prefix)
        root = os.path.dirname(output_prefix) or "."
        out_dir = os.path.join(root, f"{base}.annotation")
    if not out_dir and not output_prefix:
        raise click.BadParameter("Provide either --out-dir for the bundle or -o for legacy outputs")

    # Always build the bundle
    from .io.annotation_bundle import build_annotation_bundle

    assert out_dir is not None  # guarded by the BadParameter check above
    report_mode = cast(ProgressMode, progress_mode or ("human" if progress else "off"))
    try:
        reporter = ProgressReporter(
            report_mode,
            progress_file=progress_file,
            heartbeat_seconds=heartbeat_seconds,
        )
    except ValueError as exc:
        raise click.BadParameter(str(exc), param_hint="--progress-file") from exc
    with reporter:
        reporter.phase_started("build_features")
        bdir, paths = build_annotation_bundle(
            annotation,
            out_dir,
            progress=(report_mode == "human" and progress),
        )
        reporter.counter("build_features", "outputs_written", len(paths), force=True)
        reporter.phase_completed("build_features")
    log_info(f"Annotation bundle written at: {bdir}")

    # Write legacy outputs if requested
    if output_prefix:
        import polars as pl

        feats = pl.read_parquet(paths["features"])
        fmap = pl.read_parquet(paths["feature_map"])
        feats.write_parquet(f"{output_prefix}.features.parquet")
        fmap.write_parquet(f"{output_prefix}.feature_map.parquet")
        log_info("Legacy feature tables written")


@legacy.command("assemble")
@click.option(
    "--orfs-parquet", required=True, help="ORF candidates with composite scores (Parquet)."
)
@click.option("--out", "out_parquet", required=True, help="Output assembled translome Parquet.")
@click.option("--solver", type=click.Choice(["PULP", "GREEDY"]), default="PULP")
@click.option("--timeout", "timeout_sec", type=int, default=60)
def assemble_cmd(orfs_parquet: str, out_parquet: str, solver: str, timeout_sec: int):
    """Assemble a locus translome by selecting a consistent set of ORFs under soft penalties."""
    setup_logging()
    from .assemble import assemble_translome

    assemble_translome(orfs_parquet, out_parquet, solver=solver, timeout_sec=timeout_sec)
    log_info("Translome assembly complete")


@legacy.command("map-orfs")
@click.option(
    "--orfs",
    "orfs_parquet",
    required=True,
    help="Canonical ORFs with tran_id,start_pos_tran,stop_pos_tran (Parquet).",
)
@click.option(
    "--feature-map",
    "feature_map_parquet",
    required=True,
    help="Transcript→feature mapping Parquet.",
)
@click.option("--features", "features_parquet", required=True, help="Feature table Parquet.")
@click.option("--out", "out_parquet", required=True, help="Output per-ORF feature chains Parquet.")
@click.option("--progress/--no-progress", default=True, help="Show progress bars (default: on).")
@click.option(
    "--tis-range",
    default=15,
    type=int,
    help="Half-window around TIS/TTS in transcript coords (default: 15).",
)
@click.option(
    "--flank-nt",
    default=60,
    type=int,
    help="Upstream/downstream chunk window size in nt (default: 60).",
)
def map_orfs_cmd(
    orfs_parquet: str,
    feature_map_parquet: str,
    features_parquet: str,
    out_parquet: str,
    progress: bool,
    tis_range: int,
    flank_nt: int,
):
    """Slice transcript feature chains into per-ORF chains and ranges."""
    setup_logging()
    from .orf.map_orfs import map_orfs

    map_orfs(
        orfs_parquet,
        feature_map_parquet,
        features_parquet,
        out_parquet,
        progress=progress,
        tis_range=tis_range,
        flank_nt=flank_nt,
    )
    log_info("Mapped ORFs to feature chains")


@cli.command("inspect")
@click.option("--parquet", "parquet_path", required=True, help="Parquet file to inspect.")
@click.option("--limit", default=5, type=int, help="Number of ORFs to preview (default: 5).")
@click.option(
    "--expand/--no-expand",
    default=True,
    help="Expand composite parts in the preview (default: on).",
)
@click.option(
    "--out-csv", type=click.Path(), help="Optional path to write an expanded CSV preview."
)
def inspect_cmd(parquet_path: str, limit: int, expand: bool, out_csv: Optional[str]):
    """Inspect a Parquet file (schema, summary, and an optional expanded composite preview)."""
    setup_logging()
    from .io.inspect import inspect_parquet

    inspect_parquet(parquet_path, limit=limit, expand=expand, out_csv=out_csv)


# ===========================================================================
# Event-scoring workflows (functional-core/imperative-shell architecture).
# These wrap TranslonScorer.workflows and supersede the ORF-composite commands.
# ===========================================================================


@cli.command("index-transcript-models")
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
    from .candidates import build_transcript_model_index

    summary = build_transcript_model_index(gtf_path, out_dir)
    click.echo(json.dumps(summary, indent=2, sort_keys=True))


@cli.command("build-splice-context")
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
    from .candidates import build_splice_context_index

    summary = build_splice_context_index(gtf_path, out_path)
    click.echo(json.dumps(summary, indent=2, sort_keys=True))


@cli.command("generate-candidates")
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
    from .candidates import generate_sequence_candidates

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


@cli.command("extract-events")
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
    from .workflows import extract_events_workflow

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


@cli.command("build-psite-index")
@click.option("--matrix-dir", required=True, help="Matrix ROOT directory (global_partitioned).")
@click.option(
    "--cds-bigbed",
    default=None,
    help="ORF/CDS annotation BigBed (BED12) — restricts Phase 2 index to in-CDS reads.",
)
@click.option(
    "--cds-gtf",
    default=None,
    help="GTF — used for Phase 2 CDS filtering (and Phase 1 calibration if "
    "--calibration-gtf is not supplied).",
)
@click.option(
    "--calibration-gtf",
    default=None,
    help="GTF used exclusively for Phase 1 offset calibration. "
    "Use a canonical CDS annotation (e.g. GENCODE) when --cds-bigbed points to a "
    "comprehensive ORF catalog — canonical CDS gives much stronger frame signal for "
    "calibration than novel/non-canonical ORFs.",
)
@click.option("--out-dir", required=True, help="Output directory for the P-site index.")
@click.option(
    "--chrom",
    default=None,
    help="Restrict output index to one chromosome (for testing). "
    "Phase 1 calibration always uses the full annotation.",
)
@click.option(
    "--skip-calibration",
    is_flag=True,
    default=False,
    help="Skip Phase 1 and use existing offsets.parquet in --out-dir.",
)
@click.option("--n-workers", type=int, default=None, help="Worker processes (default: all cores).")
@progress_options
def build_psite_index_cmd(
    matrix_dir,
    cds_bigbed,
    cds_gtf,
    calibration_gtf,
    out_dir,
    chrom,
    skip_calibration,
    n_workers,
    progress,
    progress_file,
    heartbeat_seconds,
):
    """Build a P-site index from the cohort matrix (one-time, fast subsequent queries).

    Two-phase process:

    \b
    Phase 1 — calibrate (minutes):
      Runs build_matrix_rollup → calibrate_offsets → rollup_to_periodicity.
      Uses --calibration-gtf if provided, otherwise --cds-gtf / --cds-bigbed.
      Canonical CDS (GENCODE GTF) gives much stronger periodicity signal than
      a comprehensive ORF catalog for calibration.
      Writes out-dir/offsets.parquet and out-dir/qc_per_sample.parquet.

    \b
    Phase 2 — build index (hours):
      Scans all partition BAMs, bakes calibrated P-site offsets in at build time.
      Uses --cds-bigbed / --cds-gtf to restrict the index to in-CDS reads.
      Writes chrom-partitioned Parquet sorted by p_site.
      All subsequent scoring queries are O(log N) range scans — no BAM rescans.

    Typical usage for a comprehensive ORF catalog:

    \b
      build-psite-index \\
        --cds-bigbed transcod.bigBed \\
        --calibration-gtf gencode.v45.gtf \\
        --out-dir psite_index/

    Use --chrom chr22 to test Phase 2 on one chromosome.
    Use --skip-calibration to re-run Phase 2 after editing the annotation.
    """
    setup_logging()
    from pathlib import Path as _Path

    from .io.annotation import build_cds_blocks, build_cds_blocks_from_bigbed
    from .matrix.psite_index import build_psite_index, calibrate_cohort

    # Phase 2 annotation (what to index)
    if cds_bigbed:
        log_info(f"loading index CDS blocks from BigBed: {cds_bigbed}")
        cds_df = build_cds_blocks_from_bigbed(cds_bigbed)
    elif cds_gtf:
        log_info(f"loading index CDS blocks from GTF: {cds_gtf}")
        cds_df = build_cds_blocks(cds_gtf)
    else:
        raise click.UsageError("Provide --cds-bigbed or --cds-gtf for CDS annotation.")

    # Phase 1 annotation (what to calibrate against) — separate from Phase 2
    if calibration_gtf:
        log_info(f"loading calibration CDS from GTF: {calibration_gtf}")
        cal_cds_df = build_cds_blocks(calibration_gtf)
    else:
        cal_cds_df = cds_df  # fall back to same annotation

    out_path = _Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    try:
        reporter = ProgressReporter(
            progress,
            progress_file=progress_file,
            heartbeat_seconds=heartbeat_seconds,
        )
    except ValueError as exc:
        raise click.BadParameter(str(exc), param_hint="--progress-file") from exc
    with reporter:
        offsets_df = None
        if not skip_calibration:
            # Phase 1: calibrate using the FULL annotation (not chrom-filtered)
            # so all samples get calibrated offsets even for a chrom-restricted build.
            reporter.phase_started("calibrate_offsets")
            offsets_df, qc_df = calibrate_cohort(matrix_dir, cal_cds_df, n_workers=n_workers)
            offsets_df.write_parquet(out_path / "offsets.parquet")
            qc_df.write_parquet(out_path / "qc_per_sample.parquet")
            log_info(
                f"Phase 1 complete: {offsets_df.height} (sample, length) offsets, "
                f"{qc_df.height} samples QC'd → {out_path}"
            )
            reporter.counter("calibrate_offsets", "offsets", offsets_df.height, force=True)
            reporter.counter("calibrate_offsets", "samples_qc", qc_df.height, force=True)
            reporter.phase_completed("calibrate_offsets")
        else:
            reporter.phase_skipped("calibrate_offsets", reason="--skip-calibration")

        # Phase 2: build index with baked offsets
        reporter.phase_started("build_coverage_index")
        build_psite_index(
            matrix_dir,
            cds_df,
            out_dir,
            offsets_df=offsets_df,
            n_workers=n_workers,
            chrom=chrom,
        )
        reporter.counter(
            "build_coverage_index",
            "index_files",
            sum(1 for path in out_path.rglob("*.parquet")),
            force=True,
        )
        reporter.phase_completed("build_coverage_index")


@cli.command("build-matrix-cache")
@click.option("--matrix-dir", required=True, help="Matrix ROOT directory (all partitions).")
@click.option("--n-workers", type=int, default=None, help="Worker processes (default: all cores).")
@progress_options
def build_matrix_cache_cmd(matrix_dir, n_workers, progress, progress_file, heartbeat_seconds):
    """Pre-build the per-partition (read_id, total_count) cache (one-time).

    After this, aggregate score-matrix reads compact per-read totals instead of
    the full per-sample count matrix — independent of cohort size. Set
    TS_MATRIX_CACHE_DIR for a read-only matrix.
    """
    setup_logging()
    from .matrix.rollup import build_read_totals_cache

    try:
        reporter = ProgressReporter(
            progress,
            progress_file=progress_file,
            heartbeat_seconds=heartbeat_seconds,
        )
    except ValueError as exc:
        raise click.BadParameter(str(exc), param_hint="--progress-file") from exc
    with reporter:
        reporter.phase_started("build_matrix_cache")
        summary = build_read_totals_cache(matrix_dir, n_workers=n_workers)
        for name in ("partitions", "built", "already_cached", "empty"):
            if name in summary:
                reporter.counter("build_matrix_cache", name, int(summary[name]), force=True)
        reporter.phase_completed("build_matrix_cache")
    log_info(
        f"cache: {summary['built']} built, {summary['already_cached']} existing, "
        f"{summary['empty']} empty ({summary['partitions']} partitions)"
    )


@cli.command("score-matrix")
@click.option("--events-dir", required=True, help="Events directory produced by extract-events.")
@click.option(
    "--matrix-dir",
    help="Matrix ROOT directory; ALL partitions under it are scanned together "
    "(the matrix is sharded by read sequence and must always be used in full).",
)
@click.option(
    "--partitions",
    multiple=True,
    help="Explicit partition directories (advanced; normally use --matrix-dir). "
    "If used you must pass every partition — a subset gives sequence-biased coverage.",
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
    help="Restrict to these sample name(s) (default: all).",
)
@click.option(
    "--n-workers", type=int, default=None, help="Worker processes for partition scanning."
)
@click.option(
    "--psite-index",
    "psite_index_dir",
    required=True,
    help=(
        "Directory produced by build-psite-index. Coverage is read from it as "
        "per-(sample, length) offset-corrected genomic positions — the only "
        "matrix coverage strategy, because a flat offset across read lengths "
        "collapses elong_in_frame to the ~0.33 random floor. (sample, length) "
        "pairs listed in usable_sample_lengths.parquet (if present in the index "
        "dir) are honoured."
    ),
)
@click.option(
    "--context-gtf",
    "context_gtf",
    default=None,
    help=(
        "GTF annotation providing full transcript exon models.  When given, init/term "
        "leader/UTR flanks near a splice site are projected across the intron instead "
        "of read as raw flanking genomic bases (which otherwise spuriously biases "
        "init_rise/term_drop). Same GTF as extract-events' --context-gtf."
    ),
)
@click.option(
    "--mappability-bigwig",
    "mappability_bigwig",
    default=None,
    help=(
        "Precomputed mappability track (Umap/GEM-mappability style bigwig, values "
        "~0..1). Annotates every scored event with a diagnostic map_track_mean/"
        "map_track_low, surfaced in the report — never affects eligibility/call."
    ),
)
@click.option(
    "--calibration-gtf",
    "calibration_gtf",
    default=None,
    help=(
        "Annotated GTF used ONLY to check the input's frame registration before "
        "scoring (its CDS are calibration input, never scoring context). Without it "
        "the check uses the longest candidate elongation events."
    ),
)
@click.option(
    "--registration",
    type=click.Choice(["enforce", "warn", "skip"]),
    default="enforce",
    show_default=True,
    help=(
        "Frame-registration pre-flight: 'enforce' stops when the coverage is periodic "
        "in the wrong frame (e.g. a 1-nt P-site slip); 'warn' records it and scores "
        "anyway; 'skip' does not check. The result is stored as provenance."
    ),
)
@click.option(
    "--cluster-profiles",
    is_flag=True,
    default=False,
    help=(
        "Also score every locus on per-cluster profiles: runs are clustered on "
        "depth-normalised profiles and each cluster is scored on its members' RAW "
        "summed coverage (tier 'cluster'); the report counts, per aspect, how many "
        "clusters support it. Needs a multi-sample source."
    ),
)
@click.option(
    "--batch-rows",
    type=click.IntRange(min=1),
    default=None,
    help="Bounded event rows per chromosome batch for streaming matrix scoring.",
)
@click.option(
    "--batch-chrom",
    is_flag=True,
    default=False,
    help="Process each event partition/chromosome as one scoring batch (mutually exclusive with --batch-rows).",
)
@progress_options
def score_matrix_cmd(
    events_dir,
    matrix_dir,
    partitions,
    store_dir,
    data_version,
    annotation_version,
    sample_names,
    n_workers,
    psite_index_dir,
    context_gtf,
    mappability_bigwig,
    calibration_gtf,
    registration,
    cluster_profiles,
    batch_rows,
    batch_chrom,
    progress,
    progress_file,
    heartbeat_seconds,
):
    """Score extracted events against the sparse annotation-scale matrix.

    The matrix is sharded by read sequence; point --matrix-dir at the root and
    all partitions are scanned together (there is no valid single-partition use).

    Coverage always comes from --psite-index (build it with build-psite-index),
    giving per-(sample, length) offset-corrected positions and scoring every
    event type through the same pipeline as score-bams / score-bigwig.
    """
    setup_logging()
    from .io.matrix import discover_partitions
    from .workflows import score_matrix_workflow

    batch_rows = _effective_batch_rows(batch_rows, batch_chrom)

    if bool(matrix_dir) == bool(partitions):
        raise click.BadParameter(
            "provide exactly one of --matrix-dir (recommended) or --partitions"
        )
    part_dirs = (
        [str(p) for p in discover_partitions(matrix_dir)] if matrix_dir else list(partitions)
    )
    log_info(f"Scoring against {len(part_dirs)} matrix partitions")
    log_info(f"Reading offset-corrected coverage from P-site index {psite_index_dir}")

    try:
        reporter = ProgressReporter(
            progress,
            progress_file=progress_file,
            heartbeat_seconds=heartbeat_seconds,
        )
    except ValueError as exc:
        raise click.BadParameter(str(exc), param_hint="--progress-file") from exc
    with reporter:
        reporter.phase_started("validate_inputs")
        reporter.phase_completed("validate_inputs")
        reporter.phase_started("score_evidence")
        written = score_matrix_workflow(
            events_dir,
            part_dirs,
            store_dir,
            data_version=data_version,
            annotation_version=annotation_version,
            psite_index_dir=psite_index_dir,
            sample_names=list(sample_names) or None,
            n_workers=n_workers,
            context_gtf=context_gtf,
            mappability_bigwig=mappability_bigwig,
            calibration_gtf=calibration_gtf,
            registration=registration,
            cluster_profiles=cluster_profiles,
            progress_callback=_progress_callback(reporter),
            batch_rows=batch_rows,
        )
        reporter.phase_completed("score_evidence")
        reporter.phase_started("write_outputs")
        reporter.phase_completed("write_outputs")
    log_info(f"Scores written: {written or '(no events scored)'}")


@cli.command("score-bams")
@click.option("--events-dir", required=True, help="Events directory produced by extract-events.")
@click.option(
    "--bam",
    "bams",
    required=True,
    multiple=True,
    help="Genome-aligned BAM (repeatable, 1-20 samples).",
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
    help="Sample name(s) aligned with --bam order (default: BAM stems).",
)
@click.option(
    "--offset-method",
    type=click.Choice(["global", "file", "metagene"]),
    default="metagene",
    show_default=True,
    help=(
        "P-site offsets per read length. metagene (default): from read 5' ends around "
        "the annotated start codons of --calibration-gtf, or without it the offset that "
        "puts the most reads in frame over the longest candidate blocks; lengths whose "
        "reads do not land in frame are dropped. file: a read_length,offset CSV. "
        "global: one flat --global-offset for every length (degrades frame-resolved "
        "evidence). Offsets and per-length QC are stored as provenance."
    ),
)
@click.option(
    "--global-offset",
    type=int,
    default=12,
    show_default=True,
    help="Fixed P-site offset for --offset-method global.",
)
@click.option("--offsets-file", help="CSV with read_length,offset for --offset-method file.")
@click.option(
    "--multimap",
    type=click.Choice(["unique"]),
    default="unique",
    show_default=True,
    help="Multimapper policy (unique only for now).",
)
@click.option(
    "--transcriptome",
    is_flag=True,
    default=False,
    help="BAMs are transcriptome-aligned; project reads to genome via --annotation.",
)
@click.option(
    "--annotation",
    "-a",
    help="GTF annotation for transcriptome→genome projection (required with --transcriptome).",
)
@click.option(
    "--context-gtf",
    "context_gtf",
    default=None,
    help=(
        "GTF annotation providing full transcript exon models.  When given, init/term "
        "leader/UTR flanks near a splice site are projected across the intron instead "
        "of read as raw flanking genomic bases (which otherwise spuriously biases "
        "init_rise/term_drop). Same GTF as extract-events' --context-gtf."
    ),
)
@click.option(
    "--mappability-bigwig",
    "mappability_bigwig",
    default=None,
    help=(
        "Precomputed mappability track (Umap/GEM-mappability style bigwig, values "
        "~0..1). Annotates every scored event with a diagnostic map_track_mean/"
        "map_track_low, surfaced in the report — never affects eligibility/call."
    ),
)
@click.option(
    "--calibration-gtf",
    "calibration_gtf",
    default=None,
    help=(
        "Annotated GTF used ONLY to check the input's frame registration before "
        "scoring (its CDS are calibration input, never scoring context). Without it "
        "the check uses the longest candidate elongation events."
    ),
)
@click.option(
    "--registration",
    type=click.Choice(["enforce", "warn", "skip"]),
    default="enforce",
    show_default=True,
    help=(
        "Frame-registration pre-flight: 'enforce' stops when the coverage is periodic "
        "in the wrong frame (e.g. a 1-nt P-site slip); 'warn' records it and scores "
        "anyway; 'skip' does not check. The result is stored as provenance."
    ),
)
@click.option(
    "--cluster-profiles",
    is_flag=True,
    default=False,
    help=(
        "Also score every locus on per-cluster profiles: runs are clustered on "
        "depth-normalised profiles and each cluster is scored on its members' RAW "
        "summed coverage (tier 'cluster'); the report counts, per aspect, how many "
        "clusters support it. Needs a multi-sample source."
    ),
)
@click.option(
    "--batch-rows",
    type=click.IntRange(min=1),
    default=None,
    help="Bounded event rows per chromosome batch for streaming BAM scoring.",
)
@click.option(
    "--batch-chrom",
    is_flag=True,
    default=False,
    help="Process each event partition/chromosome as one scoring batch (mutually exclusive with --batch-rows).",
)
@progress_options
def score_bams_cmd(
    events_dir,
    bams,
    store_dir,
    data_version,
    annotation_version,
    sample_names,
    offset_method,
    global_offset,
    offsets_file,
    multimap,
    transcriptome,
    annotation,
    context_gtf,
    mappability_bigwig,
    calibration_gtf,
    registration,
    cluster_profiles,
    batch_rows,
    batch_chrom,
    progress,
    progress_file,
    heartbeat_seconds,
):
    """Score extracted events against 1-20 genome- or transcriptome-aligned BAMs."""
    setup_logging()
    from .model import OffsetParams
    from .workflows import score_bams_workflow

    batch_rows = _effective_batch_rows(batch_rows, batch_chrom)

    exon_df = None
    if transcriptome:
        if not annotation:
            raise click.BadParameter("--transcriptome requires --annotation (GTF) for projection.")
        # Full exon structure (mRNA-origin coords) so UTR reads — 5'UTR uORFs in
        # particular — project to the correct genomic position, not just CDS.
        from .io.annotation import build_exon_blocks

        exon_df = build_exon_blocks(annotation)
    offsets = OffsetParams(
        method=offset_method, global_offset=global_offset, offsets_file=offsets_file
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
        reporter.phase_started("validate_inputs")
        reporter.phase_completed("validate_inputs")
        reporter.phase_started("score_evidence")
        written = score_bams_workflow(
            events_dir,
            list(bams),
            store_dir,
            data_version=data_version,
            annotation_version=annotation_version,
            offsets=offsets,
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
        reporter.phase_completed("score_evidence")
        reporter.phase_started("write_outputs")
        reporter.phase_completed("write_outputs")
    log_info(f"Scores written: {written or '(no events scored)'}")


@cli.command("score-bigwig")
@click.option("--events-dir", required=True, help="Events directory produced by extract-events.")
@click.option(
    "--bigwig",
    "bigwigs",
    multiple=True,
    help="Unstranded bigwig (repeatable, 1-N samples). Mutually exclusive with "
    "--forward-bigwig/--reverse-bigwig — Ribo-seq is stranded, so prefer those.",
)
@click.option(
    "--forward-bigwig",
    "forward_bigwigs",
    multiple=True,
    help="Forward/plus-strand bigwig (repeatable; paired positionally with --reverse-bigwig, "
    "i.e. the Nth --forward-bigwig is the same sample as the Nth --reverse-bigwig).",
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
    help="Sample name(s) aligned with bigwig order (default: file stems).",
)
@click.option(
    "--track-site",
    type=click.Choice(["P", "A"]),
    default="P",
    show_default=True,
    help=(
        "Ribosomal site the coverage track records. Initiation is read at the "
        "P-site and elongation and termination at the A-site, one codon 3' of it."
    ),
)
@click.option(
    "--context-gtf",
    "context_gtf",
    default=None,
    help=(
        "GTF annotation providing full transcript exon models.  When given, init/term "
        "leader/UTR flanks near a splice site are projected across the intron instead "
        "of read as raw flanking genomic bases. Same GTF as extract-events' --context-gtf."
    ),
)
@click.option(
    "--mappability-bigwig",
    "mappability_bigwig",
    default=None,
    help=(
        "Precomputed mappability track (Umap/GEM-mappability style bigwig, values "
        "~0..1). Annotates every scored event with a diagnostic map_track_mean/"
        "map_track_low, surfaced in the report — never affects eligibility/call. "
        "Independent of --bigwig/--forward-bigwig/--reverse-bigwig (a separate, "
        "always-unstranded track)."
    ),
)
@click.option(
    "--calibration-gtf",
    "calibration_gtf",
    default=None,
    help=(
        "Annotated GTF used ONLY to check the input's frame registration before "
        "scoring (its CDS are calibration input, never scoring context). Without it "
        "the check uses the longest candidate elongation events."
    ),
)
@click.option(
    "--registration",
    type=click.Choice(["enforce", "warn", "skip"]),
    default="enforce",
    show_default=True,
    help=(
        "Frame-registration pre-flight: 'enforce' stops when the coverage is periodic "
        "in the wrong frame (e.g. a 1-nt P-site slip); 'warn' records it and scores "
        "anyway; 'skip' does not check. The result is stored as provenance."
    ),
)
@click.option(
    "--cluster-profiles",
    is_flag=True,
    default=False,
    help=(
        "Also score every locus on per-cluster profiles: runs are clustered on "
        "depth-normalised profiles and each cluster is scored on its members' RAW "
        "summed coverage (tier 'cluster'); the report counts, per aspect, how many "
        "clusters support it. Needs a multi-sample source."
    ),
)
@click.option(
    "--batch-rows",
    type=click.IntRange(min=1),
    default=None,
    help="Bounded event rows per chromosome batch for score-bigwig.",
)
@click.option(
    "--batch-chrom",
    is_flag=True,
    default=False,
    help="Process each event partition/chromosome as one scoring batch (mutually exclusive with --batch-rows).",
)
@click.option(
    "--resume",
    is_flag=True,
    default=False,
    help="Resume an interrupted partitioned BigWig run from its atomic checkpoint.",
)
@progress_options
def score_bigwig_cmd(
    events_dir,
    bigwigs,
    forward_bigwigs,
    reverse_bigwigs,
    store_dir,
    data_version,
    annotation_version,
    sample_names,
    track_site,
    context_gtf,
    mappability_bigwig,
    calibration_gtf,
    registration,
    cluster_profiles,
    batch_rows,
    batch_chrom,
    resume,
    progress,
    progress_file,
    heartbeat_seconds,
):
    """Score extracted events against 1-N genomic bigwig coverage tracks.

    Bigwig is a LOSSY coverage source: one site per track (--track-site, the
    other derived one codon away), no junction spanning (no CIGAR), no
    multimapper resolution — init/term/elongation only.

    Pass --forward-bigwig/--reverse-bigwig pairs (strongly recommended —
    Ribo-seq is stranded, and unstranded coverage silently mixes +/- signal
    at every position) or plain --bigwig for unstranded coverage only.
    """
    setup_logging()
    from .workflows import score_bigwigs_workflow

    batch_rows = _effective_batch_rows(batch_rows, batch_chrom)

    try:
        reporter = ProgressReporter(
            progress,
            progress_file=progress_file,
            heartbeat_seconds=heartbeat_seconds,
        )
    except ValueError as exc:
        raise click.BadParameter(str(exc), param_hint="--progress-file") from exc

    has_plain = bool(bigwigs)
    has_stranded = bool(forward_bigwigs) or bool(reverse_bigwigs)
    if has_plain == has_stranded:
        raise click.BadParameter(
            "provide either --bigwig (repeatable, unstranded) or "
            "--forward-bigwig/--reverse-bigwig pairs (repeatable, stranded) — not both, not neither"
        )
    if has_stranded and len(forward_bigwigs) != len(reverse_bigwigs):
        raise click.BadParameter(
            f"--forward-bigwig ({len(forward_bigwigs)}) and --reverse-bigwig "
            f"({len(reverse_bigwigs)}) counts must match — one pair per sample"
        )

    stranded = has_stranded
    entries = (
        [{"forward": f, "reverse": r} for f, r in zip(forward_bigwigs, reverse_bigwigs)]
        if stranded
        else list(bigwigs)
    )
    with reporter:
        reporter.phase_started("validate_inputs")
        reporter.phase_completed("validate_inputs")
        reporter.phase_started("score_evidence")
        written = score_bigwigs_workflow(
            events_dir,
            entries,
            store_dir,
            data_version=data_version,
            annotation_version=annotation_version,
            sample_names=list(sample_names) or None,
            stranded=stranded,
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


@cli.command("report")
@click.option(
    "--store-dir",
    required=True,
    help="fact_event_score store directory produced by score-matrix/score-bams.",
)
@click.option(
    "--events-dir",
    required=True,
    help="Events directory produced by extract-events (must contain feature_event/).",
)
@click.option(
    "--out",
    "out_path",
    required=True,
    help="Output per-translon report Parquet (with consequentiality columns).",
)
@click.option(
    "--data-version",
    default=None,
    help="Data version to report on. Required when the store holds more than one: "
    "a report never mixes versions.",
)
@click.option(
    "--tier",
    default=None,
    help="Tier to report (default: the only tier, or aggregate when there are several).",
)
@click.option(
    "--min-tier-confidence",
    type=float,
    default=0.0,
    show_default=True,
    help="Confidence floor for the consequential flag.",
)
@click.option(
    "--min-expression-percentile",
    type=float,
    default=0.0,
    show_default=True,
    help="Expression-percentile floor for the consequential flag.",
)
@click.option(
    "--context-weight",
    type=float,
    default=1.0,
    show_default=True,
    help="Scale applied to the composite consequentiality score.",
)
@progress_options
def report_cmd(
    store_dir,
    events_dir,
    out_path,
    data_version,
    tier,
    min_tier_confidence,
    min_expression_percentile,
    context_weight,
    progress,
    progress_file,
    heartbeat_seconds,
):
    """Compose a per-translon report from scored events and apply the policy."""
    setup_logging()
    from .model import ConsequentialityPolicy
    from .workflows import report_workflow

    policy = ConsequentialityPolicy(
        min_tier_confidence=min_tier_confidence,
        min_expression_percentile=min_expression_percentile,
        context_weight=context_weight,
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
        reporter.phase_started("compose_report")
        rep = report_workflow(
            store_dir,
            events_dir,
            out_path,
            data_version=data_version,
            tier=tier,
            policy=policy,
        )
        reporter.phase_completed("compose_report")
    n_conseq = (
        int(rep["consequential"].sum()) if "consequential" in rep.columns and rep.height else 0
    )
    log_info(f"Report written: {out_path} ({rep.height} translons, {n_conseq} consequential)")


@cli.command("annotation-report")
@click.option(
    "--events-dir", required=True, type=click.Path(exists=True, file_okay=False, path_type=str)
)
@click.option(
    "--store-dir", required=True, type=click.Path(exists=True, file_okay=False, path_type=str)
)
@click.option(
    "--annotation-dir", required=True, type=click.Path(exists=True, file_okay=False, path_type=str)
)
@click.option("--data-version", required=True)
@click.option("--gtf", required=True, type=click.Path(exists=True, dir_okay=False, path_type=str))
@click.option("--fasta", required=True, type=click.Path(exists=True, dir_okay=False, path_type=str))
@click.option("--out-dir", required=True, type=click.Path(file_okay=False, path_type=str))
@click.option("--tier", default=None, help="Score tier; defaults to the only tier or aggregate.")
@click.option(
    "--forward-bigwig", default=None, type=click.Path(exists=True, dir_okay=False, path_type=str)
)
@click.option(
    "--reverse-bigwig", default=None, type=click.Path(exists=True, dir_okay=False, path_type=str)
)
@click.option("--metagene-window", default=60, show_default=True, type=click.IntRange(min=1))
def annotation_report_cmd(
    events_dir,
    store_dir,
    annotation_dir,
    data_version,
    gtf,
    fasta,
    out_dir,
    tier,
    forward_bigwig,
    reverse_bigwig,
    metagene_window,
):
    """Generate a standalone HTML, table, and plot report for one annotation run."""
    setup_logging()
    if bool(forward_bigwig) != bool(reverse_bigwig):
        raise click.UsageError("provide both --forward-bigwig and --reverse-bigwig, or neither")
    from .annotation_report import generate_annotation_report

    summary = generate_annotation_report(
        events_dir=events_dir,
        store_dir=store_dir,
        annotation_dir=annotation_dir,
        data_version=data_version,
        gtf=gtf,
        fasta=fasta,
        out_dir=out_dir,
        tier=tier,
        forward_bigwig=forward_bigwig,
        reverse_bigwig=reverse_bigwig,
        metagene_window=metagene_window,
    )
    log_info(
        f"Annotation report written: {out_dir} "
        f"({summary['counts']['unique_events']} unique events, "
        f"{summary['counts']['features']} features)"
    )


@cli.command("consequential")
@click.option(
    "--report", "report_path", required=True, help="Per-translon report Parquet/CSV to label."
)
@click.option(
    "--out", "out_path", required=True, help="Output Parquet with consequentiality columns."
)
@click.option(
    "--min-tier-confidence",
    type=float,
    default=0.0,
    show_default=True,
    help="Confidence floor for the consequential flag.",
)
@click.option(
    "--min-expression-percentile",
    type=float,
    default=0.0,
    show_default=True,
    help="Expression-percentile floor for the consequential flag.",
)
@click.option(
    "--context-weight",
    type=float,
    default=1.0,
    show_default=True,
    help="Scale applied to the composite consequentiality score.",
)
@progress_options
def consequential_cmd(
    report_path: str,
    out_path: str,
    min_tier_confidence,
    min_expression_percentile,
    context_weight,
    progress,
    progress_file,
    heartbeat_seconds,
):
    """Apply the consequentiality policy to an existing per-translon report."""
    setup_logging()
    from .model import ConsequentialityPolicy
    from .workflows import consequential_workflow

    policy = ConsequentialityPolicy(
        min_tier_confidence=min_tier_confidence,
        min_expression_percentile=min_expression_percentile,
        context_weight=context_weight,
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
        reporter.phase_started("load_report")
        report = (
            pl.read_parquet(report_path)
            if report_path.endswith(".parquet")
            else pl.read_csv(report_path)
        )
        reporter.phase_completed("load_report")
        reporter.phase_started("apply_policy")
        out = consequential_workflow(report, policy)
        from .utils.io import write_parquet_atomic

        write_parquet_atomic(out, out_path)
        reporter.phase_completed("apply_policy")
    log_info(f"Consequentiality labels written: {out_path}")


@cli.command("pipeline")
@click.option(
    "--out-dir", required=True, help="Output directory; writes events/, scores/, report.parquet."
)
# --- feature source for extract-events (exactly one) ---
@click.option("--gtf", "gtf_path", help="GTF/GFF; scores --feature-type features.")
@click.option("--feature-type", default="CDS", show_default=True, help="GTF feature type to score.")
@click.option("--bed12", "bed12_path", help="BED12 feature file.")
@click.option("--bigbed", "bigbed_path", help="bigBed (BED12) feature file.")
@click.option("--fasta", "fasta_path", help="FASTA for de-novo ORF finding.")
@click.option("--sqlite", "sqlite_path", help="Annotation sqlite (translons + translon_blocks).")
@click.option(
    "--feature-set",
    "feature_set_dir",
    help="Canonical feature-set directory containing translons.parquet and blocks.parquet.",
)
@click.option("--start-codons", default="ATG", show_default=True, help="Start codons for --fasta.")
@click.option(
    "--stop-codons", default="TAA,TAG,TGA", show_default=True, help="Stop codons for --fasta."
)
@click.option(
    "--matrix-dir",
    help="Sparse-matrix ROOT directory → matrix mode (ALL partitions scanned together).",
)
@click.option(
    "--bam", "bams", multiple=True, help="Genome/transcriptome BAM (repeatable) → BAM mode."
)
@click.option(
    "--bigwig",
    "bigwigs",
    multiple=True,
    help=(
        "Unstranded genomic bigwig (repeatable, 1-N samples) → bigwig mode. "
        "Prefer --forward-bigwig/--reverse-bigwig: Ribo-seq is stranded and an "
        "unstranded track mixes +/- signal at every position. NOTE: bigwig "
        "coverage cannot score junction events (no read-level splice info) — "
        "they are recorded INSUFFICIENT."
    ),
)
@click.option(
    "--forward-bigwig",
    "forward_bigwigs",
    multiple=True,
    help="Forward/plus-strand bigwig (repeatable; Nth pairs with Nth --reverse-bigwig).",
)
@click.option(
    "--reverse-bigwig",
    "reverse_bigwigs",
    multiple=True,
    help="Reverse/minus-strand bigwig (repeatable; pairs with --forward-bigwig).",
)
@click.option(
    "--chrom", "chroms", multiple=True, help="Restrict to chromosome(s) (repeatable; default: all)."
)
@click.option(
    "--data-version", default="run", show_default=True, help="Score-store partition label."
)
@click.option(
    "--annotation-version", default="", help="Annotation version stamped into events/scores."
)
@click.option(
    "--sample",
    "sample_names",
    multiple=True,
    help="Sample name(s) aligned with --bam/--matrix order.",
)
@click.option(
    "--offset-method",
    type=click.Choice(["global", "file", "metagene"]),
    default="metagene",
    show_default=True,
    help=(
        "P-site offsets per read length. metagene (default): from read 5' ends around "
        "the annotated start codons of --calibration-gtf, or without it the offset that "
        "puts the most reads in frame over the longest candidate blocks; lengths whose "
        "reads do not land in frame are dropped. file: a read_length,offset CSV. "
        "global: one flat --global-offset for every length (degrades frame-resolved "
        "evidence). Offsets and per-length QC are stored as provenance."
    ),
)
@click.option(
    "--global-offset",
    type=int,
    default=12,
    show_default=True,
    help="Fixed P-site offset for global method (BAM mode).",
)
@click.option("--offsets-file", help="CSV read_length,offset for --offset-method file (BAM mode).")
@click.option(
    "--track-site",
    type=click.Choice(["P", "A"]),
    default="P",
    show_default=True,
    help=(
        "Ribosomal site the coverage track records. Initiation is read at the "
        "P-site and elongation and termination at the A-site, one codon 3' of it."
    ),
)
@click.option(
    "--transcriptome",
    is_flag=True,
    default=False,
    help="BAMs are transcriptome-aligned; project via --annotation (BAM mode).",
)
@click.option(
    "--annotation", "-a", help="GTF for transcriptome→genome projection (with --transcriptome)."
)
@click.option(
    "--min-tier-confidence",
    type=float,
    default=0.0,
    show_default=True,
    help="Consequential confidence floor.",
)
@click.option(
    "--min-expression-percentile",
    type=float,
    default=0.0,
    show_default=True,
    help="Consequential expression-percentile floor.",
)
@click.option(
    "--n-workers", type=int, default=None, help="Worker processes for matrix partition scanning."
)
@click.option(
    "--context-gtf",
    "context_gtf",
    default=None,
    help=(
        "GTF annotation providing full transcript exon models.  Forwarded to both "
        "extract-events (adds context junction events near ORF boundaries; needed "
        "e.g. for uORFs a few nt downstream of a splice site) and scoring (projects "
        "init/term leader/UTR flanks across nearby introns)."
    ),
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
    "--mappability-bigwig",
    "mappability_bigwig",
    default=None,
    help=(
        "Precomputed mappability track (Umap/GEM-mappability style bigwig, values "
        "~0..1). Annotates every scored event with a diagnostic map_track_mean/"
        "map_track_low, surfaced in the report — never affects eligibility/call."
    ),
)
@click.option(
    "--psite-index",
    "psite_index_dir",
    default=None,
    help=(
        "Directory produced by build-psite-index. REQUIRED in matrix mode "
        "(--matrix-dir): supplies the per-(sample, length) offset-corrected "
        "genomic coverage. Not used in BAM mode, which calibrates its own "
        "offsets (see --offset-method)."
    ),
)
@click.option(
    "--calibration-gtf",
    "calibration_gtf",
    default=None,
    help=(
        "Annotated GTF used ONLY to check the input's frame registration before "
        "scoring (its CDS are calibration input, never scoring context). Without it "
        "the check uses the longest candidate elongation events."
    ),
)
@click.option(
    "--registration",
    type=click.Choice(["enforce", "warn", "skip"]),
    default="enforce",
    show_default=True,
    help=(
        "Frame-registration pre-flight: 'enforce' stops when the coverage is periodic "
        "in the wrong frame (e.g. a 1-nt P-site slip); 'warn' records it and scores "
        "anyway; 'skip' does not check. The result is stored as provenance."
    ),
)
@click.option(
    "--cluster-profiles",
    is_flag=True,
    default=False,
    help=(
        "Also score every locus on per-cluster profiles: runs are clustered on "
        "depth-normalised profiles and each cluster is scored on its members' RAW "
        "summed coverage (tier 'cluster'); the report counts, per aspect, how many "
        "clusters support it. Needs a multi-sample source."
    ),
)
@click.option(
    "--batch-rows",
    type=click.IntRange(min=1),
    default=None,
    help="Bounded event rows per chromosome batch for the scoring stage.",
)
@click.option(
    "--batch-chrom",
    is_flag=True,
    default=False,
    help="Process each event partition/chromosome as one scoring batch (mutually exclusive with --batch-rows).",
)
@progress_options
def pipeline_cmd(
    out_dir,
    gtf_path,
    feature_type,
    bed12_path,
    bigbed_path,
    fasta_path,
    sqlite_path,
    feature_set_dir,
    start_codons,
    stop_codons,
    matrix_dir,
    bams,
    bigwigs,
    forward_bigwigs,
    reverse_bigwigs,
    chroms,
    data_version,
    annotation_version,
    sample_names,
    offset_method,
    global_offset,
    offsets_file,
    track_site,
    transcriptome,
    annotation,
    min_tier_confidence,
    min_expression_percentile,
    n_workers,
    context_gtf,
    context_flank,
    mappability_bigwig,
    psite_index_dir,
    calibration_gtf,
    registration,
    cluster_profiles,
    batch_rows,
    batch_chrom,
    progress,
    progress_file,
    heartbeat_seconds,
):
    """One-shot event-scoring run: extract-events → score → report.

    Feature source (exactly one): --gtf / --bed12 / --bigbed / --fasta / --sqlite / --feature-set.
    Coverage source (exactly one): --matrix-dir (whole sharded matrix), --bam
    (1-20 BAMs), or bigwigs (--bigwig, or --forward-bigwig/--reverse-bigwig
    pairs). Equivalent to running extract-events, score-matrix/score-bams/
    score-bigwig and report in sequence, into one output directory.

    Bigwig is the simplest source — no offsets to calibrate, no index to build —
    and the most lossy: no P/A-site distinction and NO junction scoring, so
    junction events come back INSUFFICIENT (unassessable, not unsupported).
    """
    setup_logging()
    from .io.matrix import discover_partitions
    from .model import ConsequentialityPolicy, OffsetParams
    from .workflows import pipeline_workflow

    batch_rows = _effective_batch_rows(batch_rows, batch_chrom)

    if forward_bigwigs or reverse_bigwigs:
        if len(forward_bigwigs) != len(reverse_bigwigs):
            raise click.BadParameter(
                f"--forward-bigwig and --reverse-bigwig must be given in pairs "
                f"(got {len(forward_bigwigs)} forward, {len(reverse_bigwigs)} reverse)"
            )
        if bigwigs:
            raise click.BadParameter(
                "use either --bigwig (unstranded) or --forward-bigwig/--reverse-bigwig "
                "(stranded), not both"
            )
    stranded = bool(forward_bigwigs)
    bigwig_arg = (
        [{"forward": f, "reverse": r} for f, r in zip(forward_bigwigs, reverse_bigwigs)]
        if stranded
        else list(bigwigs)
    )
    if sum(bool(x) for x in (matrix_dir, bams, bigwig_arg)) != 1:
        raise click.BadParameter(
            "provide exactly one coverage source: --matrix-dir (matrix mode), --bam "
            "(BAM mode), or --bigwig / --forward-bigwig+--reverse-bigwig (bigwig mode)"
        )
    n_src = sum(
        bool(x)
        for x in (gtf_path, bed12_path, bigbed_path, fasta_path, sqlite_path, feature_set_dir)
    )
    if n_src != 1:
        raise click.BadParameter(
            "provide exactly one feature source: --gtf | --bed12 | --bigbed | --fasta | --sqlite | --feature-set"
        )
    partition_dirs = [str(p) for p in discover_partitions(matrix_dir)] if matrix_dir else None
    if partition_dirs:
        if not psite_index_dir:
            raise click.BadParameter(
                "matrix mode requires --psite-index (build it with build-psite-index)"
            )
        log_info(f"Scoring against {len(partition_dirs)} matrix partitions")
    exon_df = None
    if transcriptome:
        if not annotation:
            raise click.BadParameter("--transcriptome requires --annotation (GTF).")
        from .io.annotation import build_exon_blocks

        exon_df = build_exon_blocks(annotation)
    policy = ConsequentialityPolicy(
        min_tier_confidence=min_tier_confidence,
        min_expression_percentile=min_expression_percentile,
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
        reporter.phase_started("pipeline")
        paths = pipeline_workflow(
            out_dir,
            partition_dirs=partition_dirs,
            bams=list(bams) or None,
            bigwigs=bigwig_arg or None,
            stranded=stranded,
            data_version=data_version,
            chroms=list(chroms) or None,
            annotation_version=annotation_version,
            offsets=OffsetParams(
                method=offset_method, global_offset=global_offset, offsets_file=offsets_file
            ),
            sample_names=list(sample_names) or None,
            track_site=track_site,
            transcriptome=transcriptome,
            n_workers=n_workers,
            exon_df=exon_df,
            policy=policy,
            context_gtf=context_gtf,
            context_flank=context_flank,
            mappability_bigwig=mappability_bigwig,
            calibration_gtf=calibration_gtf,
            registration=registration,
            cluster_profiles=cluster_profiles,
            batch_rows=batch_rows,
            progress_callback=_progress_callback(reporter),
            psite_index_dir=psite_index_dir,
            # feature source forwarded to extract-events
            sqlite_path=sqlite_path or None,
            gtf_path=gtf_path or None,
            feature_type=feature_type,
            bed12_path=bed12_path or None,
            bigbed_path=bigbed_path or None,
            fasta_path=fasta_path or None,
            feature_set_dir=feature_set_dir or None,
            start_codons=[c.strip() for c in start_codons.split(",") if c.strip()],
            stop_codons=[c.strip() for c in stop_codons.split(",") if c.strip()],
        )
        reporter.phase_completed("pipeline")
    log_info(f"Pipeline complete: {paths['report']}")


if __name__ == "__main__":
    cli()
