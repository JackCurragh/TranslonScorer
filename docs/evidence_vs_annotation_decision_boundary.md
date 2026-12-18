# Evidence versus annotation decisions

## Purpose

This document records an architectural clarification for the mm39 first-pass
run. Event construction and event scoring should produce a complete,
lossless evidence/context layer. Annotation should then query that layer with
a versioned decision tree. The evidence layer must not quietly become a
second annotation policy.

## The intended separation

```text
sequence / reference
        |
        v
candidate ORFs
        |
        v
deduplicated events + lossless feature_event links
        |
        v
event-level measurements and source/provenance context
        |
        v
candidate/locus decision tree
        |
        v
exhaustive annotated set with confidence and review states
```

### Evidence and context

The evidence layer describes what was measured and how it can be interpreted.
It may contain:

- candidate, locus, event, geometry, strand, frame, and block relationships;
- raw event-level measurements and family-specific payloads;
- signal units and score/data/code versions;
- measurability, information sufficiency, and observability states;
- missingness and unavailable reasons;
- shared-event, overlap, alternative-start, and competing-feature context;
- source IDs and enough provenance to reproduce the value.

These are properties or states of the data. They are not, by themselves,
annotation categories such as `confident`, `translated`, or `release`.

### Annotation decisions

The decision layer operates on the evidence/context layer. For each locus or
candidate path, it should query the required properties in an explicit,
versioned order—for example:

```text
representation/provenance
  -> technical measurability and information sufficiency
  -> stop evidence
  -> coding-body/block evidence
  -> start evidence
  -> shared/alternative/overlap explanation
  -> candidate disposition
```

Each decision should retain the inputs queried, the decision-tree node,
policy version, and reason code. A decision must not rewrite a raw event
measurement or turn an unknown state into a negative observation.

## What is already solved by event construction

The event builder already does the central computational optimisation:

1. derive sequence-based candidate ORFs;
2. decompose each candidate into genomic events;
3. deduplicate identical event geometry into one `event_id`;
4. retain the complete `feature_event` mapping from candidates to events.

Therefore an event should be scored once. Candidate-level evidence can then be
obtained by joining `feature_event` to the event measurements and aggregating
or querying the linked rows. Rescoring the same event for every candidate is
not required and would violate the intended scoring model.

## What G2 is currently doing

The G2 ledger is intended to make a decision-ready, auditable view of those
existing relationships. It is not intended to calculate new scores. In
particular, it adds or normalises:

- stop/block/start aspect labels;
- source-measurement identity and raw payload retention;
- explicit measurable/unmeasurable/unknown states;
- shared-event and alternative-feature context;
- source and unit provenance.

This is justified only where those fields are absent, inconsistent, or
difficult to query in the existing stores. If the event store and score store
already contain a complete version of a property, G2 should reference or
materialize that property without recomputing it. The output should be treated
as a derived evidence index/view, not as a new scoring result or a hidden
decision pass.

## Why the current build can be slow

The slowness is primarily an implementation/data-movement issue:

- the source has about 502 million candidate-to-event links and 379 million
  measurement rows;
- each feature-event partition is read, and matching measurement shards are
  scanned and filtered again;
- the current implementation materializes Polars joins for each partition and
  measurement-family combination;
- raw measurement structs are JSON-serialized into ledger rows;
- evidence is written separately for stop, block, and start aspects;
- missing-evidence rows and resumability require additional scans and output
  bookkeeping.

The compact layout avoids a full candidate-by-measurement Cartesian product,
but it does not make the operation cheap. In particular, compactness of the
output is different from avoiding repeated input scans. A faster design should
partition both sides by the same event/chromosome key, read only required
columns, and materialize shared event evidence once with candidate links kept
as a separate relation.

## Required architectural checks before treating G2 as necessary

1. Inventory which required evidence/context fields already exist in
   `events`, `feature_event`, score measurements, and overlap/relationship
   stores.
2. Mark each G2 field as one of: copied, normalized, derived context, or
   genuinely new evidence. G2 must not label a policy-derived field as raw
   evidence.
3. Demonstrate that G2 preserves a one-to-one or explicitly documented
   one-to-many relationship to source rows.
4. Demonstrate that a candidate decision can be recomputed directly from the
   evidence/context layer without reading G2-specific policy outcomes.
5. Benchmark input scans, join volume, JSON serialization, and output volume
   separately. Do not describe the total as “scoring time.”
6. Keep the annotation decision tree as a separate, versioned step that can be
   rerun against the same evidence snapshot without rebuilding event scores.

## Invariants

- Identical events are scored once and retain their full candidate links.
- Raw measurements and units are never replaced by policy labels.
- Unknown, unmeasurable, missing, zero, and observed signal remain distinct.
- Shared evidence cannot resolve competing candidates by itself.
- A decision-tree change creates a new policy/run result, not a new event-score
  build.
- The evidence snapshot and the decision output are independently checksummed
  and versioned.
