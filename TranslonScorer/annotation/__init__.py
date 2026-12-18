"""Policy-driven translon annotation primitives.

The scorer produces evidence; this package loads an explicit annotation
policy, records the inputs used for a run, and validates the resulting report.
Project-specific policy files live under ``translon_annotation/`` in the
repository and are never embedded as implicit Python constants.
"""

from .benchmark import (
    FDR_TARGETS,
    STRATEGIES,
    Scenario,
    build_external_cases,
    build_failure_attribution,
    calibrate_strategy,
    evaluate_external_cases,
    load_coverage_sim_inputs,
    load_manifest,
    profile_to_metrics,
    run_benchmark,
    summarize_failure_attribution,
)
from .evaluate_strategies import evaluate_strategy
from .ledger import (
    ATTRIBUTION,
    INFORMATION,
    LEDGER_SCHEMA,
    MEASURABILITY,
    OBSERVATION,
    build_evidence_ledger,
    build_partitioned_ledgers,
    validate_evidence_ledger,
)
from .manifest import AnnotationManifest, build_manifest
from .policy import AnnotationPolicy, load_policy
from .runner import (
    DERIVED_EVIDENCE_VERSION,
    StrategyRun,
    cached_boundary_event_tests,
    make_strategy,
    policy_strategy_defaults,
    run_strategy_tables,
    write_strategy_run,
)
from .strategies import (
    apply_evidence_policy,
    body_frame_dominance_strategy,
    body_frame_stop_dropoff_strategy,
    body_frame_uniformity_strategy,
    density_and_frame_strategy,
    density_and_periodicity_strategy,
    density_boundary_strategy,
    density_frame_stop_strategy,
    density_frame_uniformity_strategy,
    frame_and_periodicity_strategy,
    full_evidence_strategy,
    periodicity_boundary_strategy,
    policy_depth_calibrated_strategy,
    policy_global_cutoff_strategy,
    policy_locus_comparison_strategy,
    policy_v1_fixed_strategy,
    policy_v1_strategy,
    winner_with_margin_strategy,
)
from .testing import (
    evaluate_boundary_measurements,
    evaluate_density_change,
    evaluate_periodicity_change,
)
from .validation import ValidationResult, validate_report

__all__ = [
    "AnnotationManifest",
    "AnnotationPolicy",
    "ValidationResult",
    "build_manifest",
    "ATTRIBUTION",
    "INFORMATION",
    "LEDGER_SCHEMA",
    "MEASURABILITY",
    "OBSERVATION",
    "build_evidence_ledger",
    "build_partitioned_ledgers",
    "validate_evidence_ledger",
    "load_policy",
    "validate_report",
    "density_boundary_strategy",
    "apply_evidence_policy",
    "body_frame_dominance_strategy",
    "body_frame_uniformity_strategy",
    "body_frame_stop_dropoff_strategy",
    "density_and_frame_strategy",
    "periodicity_boundary_strategy",
    "density_and_periodicity_strategy",
    "density_frame_uniformity_strategy",
    "density_frame_stop_strategy",
    "frame_and_periodicity_strategy",
    "full_evidence_strategy",
    "policy_global_cutoff_strategy",
    "policy_depth_calibrated_strategy",
    "policy_locus_comparison_strategy",
    "policy_v1_strategy",
    "policy_v1_fixed_strategy",
    "winner_with_margin_strategy",
    "evaluate_strategy",
    "FDR_TARGETS",
    "STRATEGIES",
    "Scenario",
    "calibrate_strategy",
    "build_external_cases",
    "build_failure_attribution",
    "evaluate_external_cases",
    "load_manifest",
    "load_coverage_sim_inputs",
    "profile_to_metrics",
    "run_benchmark",
    "summarize_failure_attribution",
    "DERIVED_EVIDENCE_VERSION",
    "StrategyRun",
    "cached_boundary_event_tests",
    "make_strategy",
    "policy_strategy_defaults",
    "run_strategy_tables",
    "write_strategy_run",
    "evaluate_boundary_measurements",
    "evaluate_density_change",
    "evaluate_periodicity_change",
]
