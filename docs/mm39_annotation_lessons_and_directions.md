# mm39 annotation lessons and TranslonScorer directions

This note converts the 2026-10-09 mm39 annotation review into engineering
requirements. It complements the evidence/decision boundary and does not make
the 15,454-row strict export a biological truth set.

## Non-negotiable semantics

- Measurements are immutable observations. A relationship or competition pass
  may explain, attribute, or suppress a candidate disposition, but must not
  rewrite the measurement or primary score.
- A shared event is one observation. Candidate summaries must carry shared,
  unique, and discriminating extents separately; event count is not independent
  evidence when the same event is linked to many paths.
- `body_supported_event_count / body_event_count` is an event-link fraction,
  not codon coverage, nucleotide breadth, or whole-body translation.
- Missing, unobservable, technically unavailable, confirmed zero, and observed
  negative evidence are distinct states.
- Annotation-relative labels require transcript/isoform identity, ordered GTF
  CDS segments, phase, completeness tags, and transcript-space projection.

## Required data contract

The annotation layer must retain one exhaustive row per candidate path and a
separate locus-context relation table. Candidate rows must include:

`candidate_path_id`, `locus_id`, transcript/isoform ID, ordered spliced blocks,
strand, start/stop coordinates, frame, split-codon flags, source snapshot,
policy version, body/start/stop states, attribution state, observability state,
technical state, annotation relationship, final disposition, and reason codes.

Evidence summaries should additionally retain informative codons, frame
breadth, gaps, concentration, shared/discriminating bases or codons, event
numerator/denominator, and source event IDs. Sidecars must reconcile to the
exact exported path, not merely to its start/stop pair.

## Implementation backlog

1. Build a phase-aware GTF projection utility and use it in all CDS-relative
   classification; add incomplete-CDS and negative-strand fixtures.
2. Add path identity to exporter joins. If a predicate is evaluated on a path,
   select that path deterministically and re-evaluate the predicate after
   export; fail on mismatch.
3. Add shared-event attribution and alternative-start connected-component
   summaries without modifying raw score tables.
4. Add spliced-window utilities that explicitly report windows crossing blocks,
   split terminal codons, and insufficient informative codons.
5. Require a typed state model (`PASS`, `FAIL`, `UNKNOWN`, `NOT_ASSESSED`,
   `NOT_APPLICABLE`) for evidence and technical observability.
6. Add a dry-run/exhaustive decision runner with atomic shard writes, resume,
   deterministic output, and manifest checksums.
7. Add regression panels covering the 45 `doTranslon` audit, shared-stop
   groups, one-event bodies, short bodies, multi-path splice cases, missing
   BigWig partitions, and sample/run loss.

## Release gates

Before an Ensembl/ORBL export is produced, assert that candidate, event,
sidecar, and exported-coordinate counts reconcile; every candidate has an
exhaustive decision row; all unknown/technical cases remain represented; raw
observations are unchanged by competition; and the output parser round-trips
the actual BED12/ORBL geometry. The release manifest must name the policy,
source snapshots, code revision, environment, and checksums.

