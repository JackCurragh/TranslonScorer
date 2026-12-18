# TranslonScorer Progress Reporting Specification

## Status

Implemented. This document records the user-facing behaviour and performance
contract; it does not prescribe the implementation.

## Objective

TranslonScorer must make long-running commands understandable while they are running and auditable after they finish. A user should not need to prepare a configuration file or progress file before starting a run.

Progress reporting must work both for direct CLI use and when TranslonScorer is
executed as a process inside a Nextflow pipeline. Nextflow remains the
authoritative orchestration, caching, retry, and resume layer; this document
does not define a second workflow engine inside TranslonScorer.

## Design principles

- Human-readable progress is the default.
- Progress is written to `stderr`; command results and data outputs remain available on `stdout` or in declared output paths.
- Any metadata emitted by a command is lightweight and does not require a
  run-level checkpoint protocol.
- Machine-readable progress is optional and intended primarily for pipeline integration.
- Reported counts and states must be authoritative; percentages and ETAs may be approximate.
- Progress reporting must not change scoring or annotation semantics.
- A failed command must return a useful exit status and leave atomically
  published outputs only. Nextflow records task-level failure and resume
  state; a monolithic command may add narrowly scoped checkpoints when task
  decomposition is impractical.

## Performance contract

Progress, logging, and cache metadata are observability features, not part of
the scoring hot path. The following are requirements:

- `--progress off` must omit the scoring callback entirely; scoring code must
  not poll a reporter or touch the filesystem in this mode.
- Progress callbacks may run only at coarse boundaries such as completed
  batches or chromosomes. They must never run once per event, alignment, or
  coverage value.
- Heartbeats are throttled by default. JSONL output is buffered, and progress
  writes must not call `fsync` or rewrite a run-level manifest.
- Cache identity and scientific provenance must be computed from the inputs and
  scoring configuration, not from progress files or log timestamps. Missing or
  stale progress output must never invalidate a reusable cache entry.
- Any future performance claim must compare the same scoring workload with
  progress disabled and enabled; a reporting change is acceptable only when
  its overhead is measured and immaterial relative to scoring and I/O.

## Human-readable CLI progress

Every multi-stage command should report a common set of phases. The initial phase vocabulary is:

```text
validate_inputs
build_events
finalise_events
build_competition
score_evidence
assess_observability
apply_policy
write_report
```

Commands need only report the phases they actually perform.

Matrix preparation uses these additional phase names where applicable:

```text
calibrate_offsets
build_coverage_index
build_alignments
build_counts
build_matrix_cache
```

Each phase should emit:

- a start message;
- periodic progress updates;
- counters for completed work and important outputs;
- warnings when work is valid but incomplete or untestable;
- a completion or failure message.

Example:

```text
[3/6] Scoring evidence
  shard: 42/177 complete
  events scored: 8,421,003
  untestable measurements: 312,884
  elapsed: 01:14:08
```

Where a reliable total is unavailable, the command must report completed units and counters without inventing a percentage or ETA.

Long-running commands should emit a heartbeat even when the current unit is slow, so that an overnight run can be distinguished from a stalled process.

## Run metadata and checkpoints

Run manifests are not required for every CLI command. Existing scientific
provenance records and Nextflow task metadata remain authoritative for normal
workflow execution. A command may write a small summary or provenance record
when its output format already requires one.

For a command that is too large to decompose into Nextflow tasks, such as a
single very large streaming score, narrowly scoped checkpoint records may be
used. Such records identify committed output shards and the input/config
fingerprint needed to reject an incompatible resume. They are not a shared run
lifecycle or general-purpose orchestration contract.

Checkpoint writes must be cheap and infrequent:

- write temporary state and atomically rename;
- record only committed shard identifiers and a compact fingerprint;
- never fsync or rewrite a run-level record for every batch;
- never infer completion from output-file existence alone.

If a workflow is represented as separate Nextflow tasks, no internal
checkpoint is needed merely because the task has multiple phases.

Existing per-run score provenance remains responsible for scientific identity;
this specification does not introduce a second run-ID namespace.

## Optional machine-readable progress

TranslonScorer should provide an optional JSON Lines progress stream for pipeline integration:

```bash
translonscorer score-bigwig ... --progress jsonl --progress-file progress.jsonl
```

This stream is not required for normal users and must not require a pre-existing file.
Emission is buffered and optional; it must not be placed on the scoring hot
path by default.

Events should use a small stable vocabulary, initially:

A phase that raises before completion emits a `phase_failed` event; the
original command exception and exit status are unchanged.

```json
{"event":"phase_started","phase":"score_evidence"}
{"event":"progress","phase":"score_evidence","completed":42,"total":177,"unit":"shard"}
{"event":"counter","phase":"score_evidence","name":"events_scored","value":8421003}
{"event":"warning","phase":"score_evidence","code":"UNTESTABLE_MEASUREMENTS","count":312884}
{"event":"phase_failed","phase":"score_evidence","error_type":"RuntimeError","error":"...","duration_s":12.3}
{"event":"phase_completed","phase":"score_evidence","duration_s":4448}
```

The exact event schema should be versioned. Nextflow may retain these streams as
task artifacts or use them for monitoring, but it should not need to scrape
human-readable log text.

## Nextflow integration

The production Nextflow pipeline should invoke TranslonScorer commands and preserve:

- human-readable task logs;
- command-owned provenance or narrowly scoped checkpoint records when needed;
- optional JSONL progress streams;
- final reports and intermediate validation summaries.

Nextflow remains responsible for task scheduling, resources, retries, caching, and resume. TranslonScorer remains responsible for scientific progress counters and semantic validation, including whether events, competition, scoring, and observability are complete and valid.

## Required semantic progress states

Progress reporting must make the following states distinguishable:

- completed successfully;
- currently running;
- failed;
- skipped intentionally;
- unavailable or untestable;
- completed with warnings.

In particular, missing evidence, zero evidence, and untestable evidence must not be collapsed into a single progress or result state.

For scoring runs that depend on competition, progress must state whether competition tables were found and validated before scoring proceeds. A run must not report scoring as fully valid if required competition information is absent.

## Acceptance criteria

1. A long-running CLI command displays phase, unit, counter, elapsed-time, and completion information without extra user configuration.
2. Progress is sent to `stderr` and does not corrupt machine-readable command output.
3. Optional JSONL events are emitted without requiring a pre-existing file.
4. Any command-owned checkpoint identifies only atomically committed outputs
   and rejects incompatible resumes.
5. Existing scientific provenance and Nextflow task metadata identify the run
   and its outputs.
6. Nextflow can consume or retain structured progress without parsing human log text.
7. Progress reporting does not alter scoring, competition, observability, or policy decisions.
8. Tests cover stdout/stderr separation, progress modes, warning events, and
   atomic command-owned checkpoint behavior where checkpoints are used.

## Explicit non-goals

- Requiring users to author YAML or JSON run configurations.
- Building a general-purpose workflow engine inside TranslonScorer.
- Inferring progress solely from output-file existence.
- Requiring every command to maintain a manifest or lifecycle state machine.
- Reimplementing Nextflow scheduling, caching, retry, or resume inside the CLI.
- Replacing Nextflow's scheduling, retry, caching, or resume responsibilities.
- Adding richer biological aggregation or final annotation categories as part of progress reporting.
