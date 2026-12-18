# TranslonScorer score finalisation and annotation-decision specification

**Status:** execution specification. This document defines the work required to
lock the scoring and annotation-decision method before applying it as a frozen
method to a biological project such as CLS.

## Relationship to the overarching strategy

This is an execution layer for, not a replacement of:

- [Evidence architecture](evidence_architecture.md): measurements are canonical;
  confounds are data; belief is produced by iterative locus resolution.
- [Annotation decisions](annotation_decisions.md): annotation unit, scoring unit,
  missing-evidence semantics, and retained candidate records.
- [Open questions](open_questions.md): unresolved feature-level, competition,
  and diagnostic requirements.

The primary deliverable is a versioned, interpretable scoring and review method.
CLS is one of the real-data development panels; a CLS biological conclusion is
not an objective of this method-finalisation phase.

## Objective

Finalise which profile-derived measurements TranslonScorer stores, how they are
visualised at a locus, and which explicit annotation decisions can be made from
them. The method must explain its failures: a high score in an implausible event
is a review case that identifies missing attribution, geometry, observability or
profile-shape evidence.

The work does **not** seek a universal confidence score, a single global
threshold, or a feature-class-specific gate. Canonical CDSs are calibration
landmarks, not truth labels for all candidate classes.

## Development panels

Method changes must be assessed across a deliberately diverse panel. A result
seen in only one profile is a hypothesis, not a score finalisation decision.

| Panel | Role in finalisation | Required coverage of cases |
| --- | --- | --- |
| Synthetic/regression fixtures | Assert arithmetic, frame, strand, and missing-data semantics with known expected behaviour | clean signal, wrong frame, no coverage, isolated peak, competing frames |
| Corrected pooled pancreas profiles | Deep independent human aggregate with established BED12 candidates and mappability context | canonical CDS, uORF/dORF, overlap, spliced and unspliced loci, high-depth disagreement cases |
| CLS unique-read aggregate profiles | A distinct real cohort used to expose cohort-specific failure modes without tuning to its biological conclusion | low and high depth, novel/non-coding candidates, local peaks, transcript edges, competing models |
| Profile variants | Same underlying cohort under alternate read-selection/aggregation policies | ranking stability, depth loss, frame-register sensitivity, changed outliers |
| Additional assay/profile groups when available | Test whether evidence interpretation holds beyond one aggregate | tissue/study variation, local profile clusters, and initiation-enriched evidence kept separate from elongating evidence |

No panel is a control that authorises discarding candidates. Diversity is used to
test whether a measurement and its explanation generalise.

## Method-finalisation loop

For each scorer version:

1. **Measure without collapse.** Score all available event aspects and retain
   raw counts, frame composition, window-specific values, missing/unavailable
   reasons, candidate relationships, and profile provenance.
2. **Create review strata.** Sample loci from high-scoring plausible cases,
   high-scoring implausible cases, low-scoring high-depth cases, competing
   candidate models, localised peaks, transcript/splice boundaries,
   low-mappability regions, and cross-panel/profile disagreements.
3. **Plot the locus.** Display stranded coverage, candidate and competitor
   frames, transcript/exon/CDS context, codon-frame body profile, and
   initiation/termination windows. A plot must make the alternative explanation
   inspectable, not merely decorate a score.
4. **Record the explanation.** For every reviewed surprise, record whether the
   likely explanation is candidate competition, overlap with an established
   feature, local peak/pausing, boundary/truncation, sparse body evidence,
   mappability, frame-registration issue, unresolved splice path, or a viable
   independent translation model.
5. **Change one attributable thing.** Add or revise one measurement, derived
   view, plot, or locus-resolution rule only when the reviewed evidence says
   what is missing. Do not hide the case with a post-hoc threshold.
6. **Re-run the full panel.** Preserve before/after score stores and review
   strata. A change is accepted only if it improves interpretability without
   breaking established measurement semantics or silently changing unreviewed
   behaviour.

## Evidence and annotation-decision contract

The scorer produces measurements and context. Annotation decisions consume
those records and must be versioned separately.

Every proposed annotation decision must state:

- the question it answers at a locus;
- the supporting measurements and required observability conditions;
- alternative explanations and confound records it considers;
- which outcomes remain unresolved rather than being forced negative;
- the profile/candidate/measurement/policy versions;
- the panel and reviewed locus examples that motivated it.

Candidate overlap is not a failure state. More than one model may remain
supported; the decision layer must be able to record that ambiguity or
multi-model support explicitly.

## BigWig-specific rule

BigWig profiles are valid for stranded density, frame, and boundary
measurements, but they cannot establish splice-junction spanning evidence.
Junction rows from BigWig scoring are unassessable, not negative evidence.
Any annotation decision requiring junction support must wait for BAM or matrix
evidence.

## Method-lock acceptance criteria

The method is ready to freeze for an application pass when:

1. input registration and provenance are checked and stored for every panel;
2. the measurement schema, missing-evidence semantics, and derived views are
   versioned and covered by regression tests;
3. every review stratum has representative locus plots across more than one
   real-data panel where possible;
4. high-scoring implausible loci have documented explanations or remain
   explicitly unresolved, rather than being silently filtered;
5. each accepted annotation decision is reason-coded and linked to its evidence
   and known limitations;
6. the final method does not depend on a CLS-specific threshold, feature class,
   or manually curated exception; and
7. rerunning the fixed panel reproduces its score stores, plots, and decision
   records from versioned inputs.

## Application boundary

After method lock, a biological application freezes the scoring and annotation
policy versions. A newly discovered failure mode may trigger a new method
iteration, but it must be evaluated across the development panel and rerun as a
new version—not patched only where it changes the application result.
