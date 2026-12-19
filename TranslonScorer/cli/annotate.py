"""CLI commands for applying, validating, and explaining annotation policies."""

from __future__ import annotations

import os
from typing import Optional

import click
import polars as pl

from ..utils.logging import log_info


@click.group("annotate")
def annotate_group() -> None:
    """Apply annotation policies, validate policy bundles, and explain competition."""


@annotate_group.command("run")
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
    from ..annotation import (
        build_manifest,
        cached_boundary_event_tests,
        load_policy,
        make_strategy,
        policy_strategy_defaults,
        run_strategy_tables,
        write_strategy_run,
    )
    from ..annotation.inputs import candidate_tables_from_evidence
    from ..io.store import (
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
        events = read_events(events_dir, columns=["event_id", "chrom", "strand", "start", "end"])
        feature_event = read_feature_event(events_dir, columns=["feature_id", "event_id", "role"])
        scores = read_scores(
            store_dir,
            data_version=data_version,
            tier=score_tier,
            columns=[
                "event_id",
                "aspect",
                "group",
                "tier",
                "metric",
                "n_reads",
                "evidence",
                "unavailable_reason",
            ],
        )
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
            columns=[
                "event_id",
                "aspect",
                "group",
                "tier",
                "window_side",
                "window_nt",
                "signal",
                "n_codons",
                "frame_0",
                "codon_signal_sumsq",
                "signal_unit",
            ],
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
        del events, feature_event, scores, measurements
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


@annotate_group.command("validate-policy")
@click.argument("policy_dir", type=click.Path(exists=True, file_okay=False, path_type=str))
def validate_annotation_policy_cmd(policy_dir: str) -> None:
    """Validate and summarise a versioned translon-annotation policy."""
    from ..annotation import load_policy

    policy = load_policy(policy_dir)
    click.echo(f"valid: {policy.name} {policy.architecture_version}")


@annotate_group.command("explain")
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
    from ..io.store import (
        list_data_versions,
        read_candidate_relationships,
        read_events,
        read_feature_contention,
        read_feature_event,
        read_scores,
    )
    from ..relationships import explain_attribution
    from ..utils.io import write_parquet_atomic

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
