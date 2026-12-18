"""CLI commands for per-translon reports, consequentiality, and HTML annotation reports."""

from __future__ import annotations

import click
import polars as pl

from ..utils.logging import log_info, setup_logging
from ..utils.progress import ProgressReporter
from ._common import progress_options


@click.group("report")
def report_group() -> None:
    """Compose per-translon reports, apply consequentiality, and build HTML annotation reports."""


@report_group.command("translons")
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
    from ..model import ConsequentialityPolicy
    from ..workflows import report_workflow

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



@report_group.command("consequential")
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
    from ..model import ConsequentialityPolicy
    from ..workflows import consequential_workflow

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
        from ..utils.io import write_parquet_atomic

        write_parquet_atomic(out, out_path)
        reporter.phase_completed("apply_policy")
    log_info(f"Consequentiality labels written: {out_path}")



@report_group.command("annotation")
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
    from ..annotation_report import generate_annotation_report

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


