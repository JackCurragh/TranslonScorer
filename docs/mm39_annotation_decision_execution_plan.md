# mm39 annotation decision pass: execution plan

## Purpose

Prepare the annotation decision pass so it can begin as soon as the compact G2
evidence build and its source reconciliation are accepted. This document keeps
the decision layer separate from event construction, event scoring, and G2
evidence materialization.

The existing `transcode_v45/v1` policy is a useful software/template reference,
but it is scoped to a different candidate set, coordinate build, and datasets.
It must not be applied to mm39 without a new mm39 policy snapshot and declared
calibration rationale.

## Inputs

The decision pass will query, rather than rebuild:

1. the canonical mm39 `feature_event` relationship;
2. the unique mm39 event table;
3. the accepted G2 `stop/`, `block/`, and `start/` evidence outputs;
4. the candidate BED12 plus mm39 GTF/FASTA projection context;
5. explicit overlap, alternative-start, and shared-event relationships when
   available;
6. a versioned mm39 policy bundle.

The unique event evidence and candidate-event relationship should remain
separate. A candidate summary may be materialized for speed, but raw event
evidence must not be duplicated once per candidate unnecessarily.

## Decision unit

The first-pass output should retain both:

- a **candidate path**: the sequence-derived ORF with start, ordered BED12
  blocks, frame, and terminal stop; and
- a **locus context**: the shared stop/geometry context in which alternative
  starts, overlapping features, and shared events are assessed.

Do not collapse transcript candidates into one gene row before the alternative
and overlap review. A gene label is context, not a substitute for the
candidate-path identity.

## Planned outputs

For each chromosome/contig, write resumable outputs:

- `candidate_evidence_summary.parquet`: one row per candidate path with the
  queried evidence summaries and explicit missingness/observability states;
- `candidate_decisions.parquet`: one row per candidate path with decision-node
  states, category, reason codes, policy/version identifiers, and provenance;
- `locus_context.parquet`: shared events, alternative starts, overlap groups,
  and attribution context;
- `review_candidates.parquet`: unresolved, shared, competing, or technically
  limited cases retained for inspection;
- `annotated_candidates.bed12.gz`: the complete candidate universe with
  annotation state and decision provenance attached. No candidate is silently
  dropped because it is unresolved or weak.

The exhaustive decision table and complete annotated BED12 are the primary
products. A high-confidence subset may be exported as a convenience view, but
it is not the annotation set and must never replace the complete output.

## Decision state model

Evidence properties must be kept distinct from final categories. At minimum,
retain these states independently:

```text
representation/provenance
technical measurability
information sufficiency
observability
signal observation
aspect support: stop / block / start
attribution: candidate-specific / shared / unresolved
alternative/overlap context
final candidate disposition
```

The first implementation should use explicit states such as `PASS`, `FAIL`,
`UNKNOWN`, `NOT_ASSESSED`, and `NOT_APPLICABLE` where appropriate. It must not
turn missing or unmeasurable evidence into an unsupported biological call.

## Decision tree to implement

The executable tree should be structured in this order:

```text
valid candidate representation and provenance?
  no  -> technical_unresolved (candidate retained)
  yes
    required evidence technically measurable and informative?
      no  -> insufficient_evidence / unresolved
      yes
        termination evidence interpretable?
          no  -> unresolved
          yes
            coding-body/block evidence interpretable?
              no  -> unresolved
              yes
                initiation evidence interpretable?
                  no  -> unresolved
                  yes
                    competing start/overlap attribution resolved?
                      no  -> annotated_unresolved_review
                      yes -> annotated_confident candidate
```

The exact support thresholds and category names must be frozen in the mm39
policy bundle after chromosome-1 stratified review. The tree above defines the
ordering and the distinction between evidence states; it does not silently
choose those thresholds. A technical failure is an annotation state, not a
reason to remove the candidate from the complete output.

## Chromosome-1 stratified review

Chromosome 1 can be used immediately as a policy-development tranche because
its G2 outputs are complete. The review should calculate, without changing
source evidence:

- stop, block, and start measurability/information strata;
- observed, absent, mixed, and unknown signal states;
- shared-event burden and number of linked candidates;
- alternative-start and overlap strata;
- candidates with complete, partial, or unresolved evidence chains;
- counts entering each proposed decision-tree node;
- representative cases for each stratum, following the Joanna review style.

This is a calibration/review product, not a final release. Any threshold or
semantic change resulting from it must create a new mm39 policy version and be
recorded with its rationale.

## Runtime strategy

The decision pass must be chromosome/contig resumable and should begin with a
dry-run inventory. It should:

1. read event evidence once per event partition;
2. read only the columns needed for the current decision node;
3. aggregate or query through `feature_event` without rescoring events;
4. write one completed decision shard atomically;
5. skip completed shards on restart;
6. record counts, checksums, policy identity, input snapshot, and code revision.

The decision pass should not wait for a new score build or reread raw BigWigs.

## Acceptance criteria

Before any external release:

- every candidate has exactly one exhaustive decision row;
- every candidate remains represented in the complete annotated output;
- every candidate decision traces to valid source event IDs;
- no event score is recomputed by the decision pass;
- all required evidence states are explicit;
- shared and unresolved cases are retained as explicit annotations, not
  silently promoted or discarded;
- candidate and locus counts reconcile to the canonical source;
- chromosome-level outputs are deterministic on rerun;
- policy, input, code, and output checksums are recorded;
- the target BED12/ORBL parser is tested on the actual output;
- a human reviews the confident set and representative unresolved/technical
  cases.

## Immediate next work after G2

The first implementation should be a read-only chromosome-1 decision/review
runner. It should produce evidence summaries and node counts before freezing
any threshold. Once the state model and strata are accepted, run the same
runner across the remaining partitions and produce an exhaustive annotated
set. Policy iteration should seek the largest set of candidates that remains
defensible under the declared evidence requirements; it must not be achieved
by relabelling unknown or unresolved evidence as confident.
