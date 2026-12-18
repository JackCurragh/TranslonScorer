"""Command-line interface for TranslonScorer."""

from __future__ import annotations

import json
import os
from functools import wraps
from typing import Optional, cast

import click
import polars as pl

from .utils.logging import log_info, setup_logging
from .utils.progress import ProgressMode, ProgressReporter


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
