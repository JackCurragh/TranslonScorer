# Translon annotation architecture

TranslonScorer measures ribosome-profiling evidence. `translon-annotation` is
the explicit, versioned decision layer that turns those measurements into
auditable feature annotations.

The evidence/decision boundary is described in
[`evidence_vs_annotation_decision_boundary.md`](evidence_vs_annotation_decision_boundary.md).
In short, events and event scores are computed once and retained as evidence;
the annotation decision tree queries that evidence and must remain a separate,
versioned layer.

The mm39-specific post-G2 execution sequence is recorded in
[`mm39_annotation_decision_execution_plan.md`](mm39_annotation_decision_execution_plan.md).

## Repository boundaries

Reusable code lives in `TranslonScorer/annotation/`. Policy artifacts live in
`translon_annotation/`. The initial policy is under
`translon_annotation/policies/transcode_v45/v1/`; TransCODE v45 is a concrete
calibration scope, not a pancreas-specific implementation.

Raw BigWig/BAM/BigBed inputs, full Parquet reports, and run directories belong
in analysis storage outside Git. A run is identified by its policy version,
input snapshot, code revision, and run identifier. Its `manifest.json` records
checksums for the policy and every declared input.

## Policy contract

Each policy directory contains `policy.yaml`, `thresholds.yaml`,
`categories.yaml`, `decision_tree.mmd`, and `rationale.md`. A policy is a
complete snapshot. Changing thresholds, decision semantics, category meaning,
or the output contract creates a new version.

Load and validate a policy from Python:

```python
from TranslonScorer.annotation import load_policy

policy = load_policy("translon_annotation/policies/transcode_v45/v1")
assert policy.architecture_version == "v1"
```

The reusable manifest and report checks are intentionally biology-neutral:

```python
from TranslonScorer.annotation import build_manifest, validate_report

manifest = build_manifest(policy, ["/path/to/events.parquet"])
manifest.write("/external/run/v1/manifest.json")
result = validate_report(rows)
if not result.passed:
    raise ValueError(result.errors)
```

The existing scorer policy in `TranslonScorer/policy.py` remains the event-call
policy. The new annotation layer must consume those calls and retain their raw
metrics; it must not silently replace them with a single global score.

## Execution stages

The eventual top-level runner will execute inventory, event metrics,
observability, event calls, competition, category assignment, and report
validation. Existing exploratory shell/Python workflows remain compatibility
entry points until that runner is complete; they should not become additional
unversioned biological decision implementations.

## Version transition rules

For every policy change, run the complete candidate set and fixed review
panels, then write a transition table containing old/new categories, the
changed decision node, reasons, and metrics. Never overwrite an earlier run.
