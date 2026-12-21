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


@report_group.command("release")
@click.option(
    "--store-dir",
    required=True,
    type=click.Path(exists=True, file_okay=False, path_type=str),
    help="fact_event_score store directory produced by score-matrix/score-bams.",
)
@click.option(
    "--events-dir",
    required=True,
    type=click.Path(exists=True, file_okay=False, path_type=str),
    help="Events directory produced by extract-events (must contain events/ and feature_event/).",
)
@click.option(
    "--out-dir",
    required=True,
    type=click.Path(file_okay=False, path_type=str),
    help="Output directory for the stratified v0.1 annotation release bundle.",
)
@click.option("--data-version", default=None, help="Score data version to report on.")
@click.option("--tier", default=None, help="Score tier (defaults to only tier or aggregate).")
@click.option(
    "--start-codon-table",
    default=None,
    type=click.Path(exists=True, dir_okay=False, path_type=str),
    help="Optional Parquet/TSV/CSV table with candidate_id and start_codon (and optional stop_included).",
)
@click.option("--source-label", default="", help="Provenance label for the input dataset.")
@click.option("--release-label", default="v0.1", show_default=True, help="Release provenance tag.")
@click.option(
    "--mappability-available",
    is_flag=True,
    default=False,
    help="Record that mappability tracks were available for this run.",
)
def report_release_cmd(
    store_dir,
    events_dir,
    out_dir,
    data_version,
    tier,
    start_codon_table,
    source_label,
    release_label,
    mappability_available,
):
    """Compose a stratified v0.1 locus annotation release and audit bundle."""
    setup_logging()
    from pathlib import Path

    from ..annotation import (
        LocusAnnotationConfig,
        annotate_candidates,
        write_annotation_release,
    )
    from ..io.store import read_events, read_feature_event
    from ..workflows import report_workflow

    out_root = Path(out_dir)
    out_root.mkdir(parents=True, exist_ok=True)
    report_path = out_root / "per_translon_report.parquet"
    rep = report_workflow(
        store_dir,
        events_dir,
        str(report_path),
        data_version=data_version,
        tier=tier,
    )

    events_df = read_events(events_dir)
    fe_df = read_feature_event(events_dir)
    if not events_df.is_empty() and not fe_df.is_empty() and "role" in fe_df.columns:
        spans = (
            fe_df.filter(pl.col("role") == "elongation")
            .join(events_df.select("event_id", "chrom", "strand", "start", "end"), on="event_id")
            .group_by("feature_id")
            .agg(
                pl.col("chrom").first().alias("chrom"),
                pl.col("strand").first().alias("strand"),
                pl.col("start").min().alias("start"),
                pl.col("end").max().alias("stop"),
            )
        )
        cands = spans.join(rep, on="feature_id", how="inner").rename({"feature_id": "candidate_id"})
    else:
        cands = rep.rename({"feature_id": "candidate_id"})

    if start_codon_table is not None:
        meta_path = Path(start_codon_table)
        meta = (
            pl.read_parquet(meta_path)
            if meta_path.suffix == ".parquet"
            else pl.read_csv(meta_path, separator="\t" if meta_path.suffix == ".tsv" else ",")
        )
        keep = [
            c
            for c in (
                "candidate_id",
                "feature_id",
                "start_codon",
                "stop_included",
                "isoform_context",
            )
            if c in meta.columns
        ]
        meta = meta.select(keep)
        if "feature_id" in meta.columns and "candidate_id" not in meta.columns:
            meta = meta.rename({"feature_id": "candidate_id"})
        drop_cols = [c for c in meta.columns if c != "candidate_id" and c in cands.columns]
        if drop_cols:
            cands = cands.drop(drop_cols)
        cands = cands.join(meta, on="candidate_id", how="left")

    cfg = LocusAnnotationConfig(
        source_label=source_label,
        release_label=release_label,
        mappability_available=mappability_available,
    )
    master, unnorm = annotate_candidates(cands, cfg)
    prov = write_annotation_release(master, unnorm, out_root, config=cfg)
    log_info(
        f"Annotation release written: {out_dir} "
        f"(primary={prov['n_primary']}, comprehensive={prov['n_comprehensive']}, "
        f"ambiguous={prov['n_ambiguous']}, unassessable={prov['n_unassessable']}, "
        f"not_supported={prov['n_not_supported']})"
    )
