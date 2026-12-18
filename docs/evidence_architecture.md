# TranslonScorer: evidence architecture and scoring redesign

**Status:** agreed direction, 2026-09-13. Phase 0 (§4, §39) is implemented;
Phase 1 onward is not. Once Phase 1a lands, this supersedes the aspect-call output model described in
`scoring_model.md`. The motivating defects are recorded in the scoring audit of
`main @ 152ce68` (v0.3.1).

---

## 0. Decisions taken in review (2026-09-13)

These amend the first draft of this document. They are reflected in the
sections below.

1. **Profile groups, not samples.** Evidence is computed on the global aggregate
   profile and on per-locus cluster-aggregated profiles. Per-sample scoring is
   possible later as an opt-in; it is not built now and never the default. (§25)
2. **Keep the existing flanks.** Boundary windows stay at 9 / 18 / 30 / 60 nt
   (3 / 6 / 10 / 20 codons). Per-flank values are retained; nothing is collapsed
   to a median in the canonical layer. (§8)
3. **Belief is inferred, never given.** There is no ground-truth feature set.
   "Believed" status is an output of iterative locus resolution. (§12)
4. **Phase 0 gains three input-integrity items:** a frame-registration pre-flight,
   offset calibration with no silent flat fallback, and a small bundled real-like
   dataset so CI exercises real-data paths. (§39)
5. **Measurements are the canonical layer.** Evidence features that can be
   computed from stored measurements are derived views. Only features that need
   the per-position profile are computed at scoring time. (§6, §7)
6. **Grouped rows, not one value per row.** One row per event × profile group ×
   assay × feature family × window, carrying that family's measurement columns.
   (§7)
7. **Known-broken metrics are not migrated as v1.** The termination register and
   nucleotide breadth are fixed during migration, not preserved as a versioned
   baseline. (§39, Phase 2)
8. **Phase 1 is split** into 1a (store contract) and 1b (relationships and cluster
   profile groups). (§39)
9. **Normalised profiles only cluster; raw profiles are scored.** Depth-normalised
   profiles are used to assign runs to clusters and nowhere else. The profile scored
   for a cluster at a locus is built from the raw profiles of the runs in that
   cluster at that locus. (§25)
10. **Annotated CDS is calibration input only.** The registration check and offset
    calibration may use annotated CDS, recorded in provenance, never as scoring
    context and never marked believed. Without annotation they fall back to the
    longest, deepest elongation events. (§36)
11. **Acceptance order is recorded and tested** by the resolver. (§12)

---

## 1. Purpose

TranslonScorer should evolve from a system that assigns aspect-level scores and
calls into one that produces a granular, extensible **evidence record** for
translation annotation.

The durable product is not

```text
initiation = SUPPORTED
elongation = STRONG
termination = UNSUPPORTED
```

but a record of:

- what was measured;
- where, and over what window;
- which assay and which profile group produced it;
- how much information supported it;
- whether the feature was observable and measurable;
- what could confound it;
- which other candidate hypotheses overlap it;
- how it varies across window sizes and profile groups;
- which method and feature versions produced it.

Interpretation happens later, through explicit, versioned annotation policy and
locus resolution.

```text
candidate hypotheses
        ↓
deduplicated genomic events
        ↓
coverage / read observations (per profile group)
        ↓
measurements                         ← canonical, belief-independent
        ↓
evidence features                    ← derived views where possible
        ↓
testability + context + confounds
        ↓
iterative locus resolution           ← produces belief
        ↓
versioned annotation policy
        ↓
annotation claims
```

Central principle: **do not collapse information earlier than necessary.**

## 2. Scope of the first implementation

Two assay classes.

**Elongating Ribo-seq** (conventional CHX-style) stays the main evidence source,
because it is the data most likely to exist. It must be enough for useful evidence
on initiation, elongation, termination, splice/transcript compatibility, candidate
attribution, and consistency across profile groups.

**Initiation-enriched Ribo-seq** — lactimidomycin (LTM) and harringtonine (HARR) —
adds initiation-specific evidence. These are separate evidence sources, never
converted into the same scores as elongating data, and never required for routine
scoring.

## 3. Relationship to the current repository

Keep what is already strong:

- event-centric decomposition and deduplicated genomic events;
- shared evidence scored once;
- several coverage providers feeding one scoring core;
- event-to-translon composition;
- the scalar reference implementation used to validate the vectorised scorer;
- separation between the production scorer and research frame-assignment code.

This is **not** a package reorganisation. The structural problems found in review
are local: duplicated chromosome-name resolution, duplicated junction counting,
private helpers used as the scorer's real interface, swallowed data-path errors,
stale scripts and docs, polars deprecations, and no real-data CI. The new
architecture is built incrementally on the existing spine.

## 4. Phase 0 cleanup and input integrity

Precedes or accompanies the first evidence-store changes.

### 4.1 One chromosome-name resolver

One utility used by BAM, bigWig, bedGraph, matrix, sparse parquet, BED and every
feature source. It matches equivalent names (`1` / `chr1`), keeps the resolved
source name, and fails explicitly when it cannot resolve. A missing chromosome
never silently produces no rows. (Today there are about seven implementations, and
the bigWig and bedGraph providers have none.)

### 4.2 One junction counter

One implementation used by the BAM and matrix paths. It owns exact donor/acceptor
matching, the minimum-overhang definition, unique/multimapper policy,
secondary/supplementary handling, strand checking and count categories. (Today
`coverage/bam.py` and `matrix/rollup.py` each carry a copy, and they have drifted.)

### 4.3 A public scorer utility interface

Functions used across scoring modules stop being underscore-prefixed accidental
APIs. A small documented interface covers frame-resolved sums, prefix/range sums,
codon projection, frame assignment and boundary-window extraction.

### 4.4 Remove stale material

`run_test.sh` (calls a command that no longer exists), the `test_output/` fixtures
used only by it, the dead README link to `runs/run_matrix_scoring.sh`, and
`requirements.txt` drift from `pyproject.toml`. Genuine golden fixtures stay.

### 4.5 Clear polars deprecations

The three `is_in` warnings (`scoring/run.py`, `file_handlers/bam.py`,
`core/coordinates.py`) are fixed before a polars upgrade turns them into failures.

### 4.6 No silent disappearance

```text
event exists → evidence row exists → the row records why measurement was unavailable
```

never

```text
event exists → provider fails → event disappears
```

Recoverable failures are recorded per event and scoring continues. A whole
malfunctioning file or provider fails loudly.

### 4.7 Frame-registration pre-flight

Every provider that supplies frame-resolved evidence is checked before scoring:
the dominant `pos % 3` over a reference set of long, deep elongation regions must
match the expected frame. Record `expected_frame_fraction`,
`dominant_observed_frame` and `frame_registration_pass` in provenance, and refuse
to score frame-resolved features when registration clearly fails. A one-nucleotide
registration error in a real track once moved every high-depth event out of frame;
nothing in the pipeline caught it. The reference set is the open decision in §36.

### 4.8 Offsets without silent fallback

For BAM and matrix inputs: calibrate per read length from a reference that is not
the candidate set under test; keep only read lengths whose frame dominance passes a
per-length check; remove the silent flat-offset fallback from production scoring
(it reproduces the 0.33 in-frame floor); record offset method and quality as
provenance and testability.

### 4.9 A bundled real-like CI dataset

A small self-contained dataset (or a script that generates it) sufficient for CI
to exercise offsets, frame assignment, boundaries, junctions and more than one
sample. Today every real-data test (35 of them) skips in CI.

## 5. Separate measurement from interpretation

The scorer answers: how much signal is present; how it splits across frames; does
density change across a coordinate; does frame preference change; how many codons
are observed; how concentrated occupancy is; does signal continue past a boundary;
does a junction have footprint support; how a feature behaves across profile
groups; which other candidates overlap the window.

It does not answer: is this a true start; is this translon translated; is this
strong evidence; should this enter annotation; is the product functional.

## 6. Core data layers

Conceptual layers; some may share physical storage.

### 6.1 Candidate / event layer

Candidates; start, elongation-block, stop and junction events; feature-to-event
membership; geometric relationships among candidates (§13). Event deduplication
stays central.

### 6.2 Measurement layer (canonical)

Observations close to the coverage or read data, with denominators kept:

```text
frame0_reads = 782
frame1_reads = 117
frame2_reads = 103
total_frame_reads = 1002
```

rather than only `candidate_frame_fraction = 0.7804`.

Measurements do not depend on any belief state (§12). They are computed once per
event set, coverage dataset and method version.

### 6.3 Evidence-feature layer

Biologically meaningful descriptors, with no annotation decision. Two kinds:

- **Count-derivable features** — computable from stored measurements (frame
  fractions, density ratios, frame change across a boundary, frame-decoy
  comparisons, consistency across profile groups). These are **derived views**:
  a v2 definition can be recomputed without rescoring.
- **Profile-derived features** — need the per-position profile (codon breadth, gap
  structure, occupancy concentration, local frame stability, per-codon tests).
  These are computed at scoring time and versioned with the scorer.

Which kind a feature is gets recorded in its registry entry (§22), and this split
decides what "adding a feature" costs.

### 6.4 Testability layer

Per feature, not per aspect:

```text
init density change, 9 nt:   measurable = yes, observable = yes
init density change, 60 nt:  measurable = yes, observable = limited,
                             reason = transcript_start_truncates_upstream_flank
init peak enrichment:        measurable = no,  reason = assay_not_supplied
```

### 6.5 Context / confound layer

Factors that may explain or distort a feature: overlapping candidates, assay
limits, mappability, transcript and splice boundaries, frame bleed, read-length and
offset uncertainty.

### 6.6 Resolution layer

Belief-dependent quantities, keyed by resolution run, round and resolver version
(§12): expected bleed from accepted features, candidate-frame signal in excess of
what accepted features explain, and junction sharing with accepted transcripts.

### 6.7 Annotation-policy layer

Consumes evidence (and, where available, resolution output) and produces
reason-coded claims. Policies are versioned independently of measurements.

## 7. Canonical evidence representation

**Row grain:** one row per

```text
event_id × profile_group × assay × feature_family × window
```

carrying that family's measurement columns (for example a frame-count family
carries `frame0_reads`, `frame1_reads`, `frame2_reads`, `n_positions`,
`n_codons`, `n_covered_codons`), plus shared columns:

```text
event_id, profile_group_id, assay, feature_family, family_version,
window_side, window_nt, window_start, window_end,
signal_unit,
observable, measurable, testability_reason,
method_version, event_set_version, coverage_dataset_version
```

Pure one-value-per-row storage (a `value` / `numerator` / `denominator` triple
per row) is rejected: it multiplies row counts roughly tenfold and makes every
report a pivot. Families with their own columns keep the store long in the
dimensions that grow (events, groups, windows, assays) and wide only where a
family's columns belong together.

Adding a feature family must not require changing the core schema or report logic.
Wide materialised tables may be generated for convenience; they are never the
canonical representation.

`signal_unit` is `raw_count`, `depth_normalised` or `track_units`. Features that
rely on count statistics (binomial tests, read floors, pseudocounts) are only
computed on `raw_count` measurements; the others are marked
`measurable = no, reason = non_count_units`.

## 8. Multi-scale evidence

Boundary and profile measurements are kept at every flank already in use:
9, 18, 30 and 60 nt (3, 6, 10 and 20 codons). These are valid scales and the
coverage fetch already covers them (`_EVENT_FLANK_PAD = 128`).

```text
density_change:  9 nt: 4.8   18 nt: 3.9   30 nt: 2.1   60 nt: 0.3
```

says more than `density_change = 2.9`. Behaviour across scales can separate sharp
boundaries, sustained transitions, pausing, nearby competing ORFs, transcript-edge
artefacts and truncated windows. Today's cross-flank median becomes, at most, a
derived feature.

## 9. Testability, eligibility and information content

The current `eligibility` is split into four things.

- **Observable** — could this experiment in principle show the phenomenon?
  (Internal initiation inside an already-translated CDS is near-unobservable in
  steady-state elongating data.)
- **Measurable** — does the supplied data allow the statistic at all? (Junction
  spanning cannot be reconstructed from a coverage-only bigWig.)
- **Information content** — `n_reads`, `n_codons`, `n_covered_codons`,
  `n_samples_in_group`, effective mappable positions.
- **Policy adequacy** — whether that is enough. This belongs to policy.

So `candidate_frame_fraction = 0.71, n_reads = 7` is stored as measured. The
scorer does not replace it with `INSUFFICIENT` because of today's threshold.

## 10. Missingness semantics

Missing evidence always carries a reason. Initial vocabulary:

```text
no_coverage_source          provider_cannot_measure     chromosome_not_found
window_outside_sequence     transcript_boundary_truncation
below_data_resolution       no_informative_positions    low_mappability
assay_not_supplied          not_observable_with_assay   read_error
offset_unavailable          registration_failed         non_count_units
cluster_not_computed
```

Zero, unavailable, unobservable and too-little-information are different states.

## 11. Confounds are evidence context

Each feature definition documents: the proposition it may inform; what is measured;
other mechanisms that produce the same observation; which candidates overlap its
window; whether the confound can be modelled; and whether it weakens inference or
makes the feature uninterpretable. A confound is recorded, not turned into failure.

## 12. Belief comes from locus resolution, not a reference set

There is no ground-truth feature set. Every feature, annotated or not, enters as a
candidate hypothesis. "Believed" is an **output** of iterative locus resolution:

```text
round 0   every candidate is a hypothesis; measurements are computed once
round r   the resolver accepts a set B_r at each locus from evidence + policy
round r+1 B_r becomes context: expected bleed from B_r, signal unexplained by B_r,
          junction sharing with B_r's transcripts
stop      when B is stable
```

Consequences:

- The measurement layer never depends on belief, so it is never recomputed when
  the resolver changes.
- Belief-dependent quantities live in the resolution layer (§6.6), keyed by
  resolution run, round and resolver version.
- Whether a candidate is annotated (and by which source) is a candidate attribute
  the resolver or a policy may weigh. It is not a trust flag and is never
  hard-coded as context.
- Two candidates explaining the same observation (start `x` and start `x + 9`)
  are recorded as mutually confounding; neither is trusted context for scoring the
  other.
- Iterative acceptance can be path-dependent: accepting A first can make B look
  redundant. The resolver records acceptance order and checks stability, for
  example by re-resolving with each accepted feature removed. This is the bridge to
  the model comparison in §21.

## 13. Candidate relationships are stored explicitly

Geometry only, among candidates, with no trust attribute:

```text
shares_stop            shares_start           shares_elongation_block
overlapping_same_frame overlapping_other_frame nested
nearby_start           nearby_stop            unique_segment_present
fully_contended
```

Each relationship carries the shared coordinates and the frames involved. This
generalises today's `event_overlap` (different-frame elongation overlaps only).
On permissive catalogues, relationships are numerous (45% of elongation events at
GAPDH had 3+-way overlaps under ORF-finder candidates), so the table is built per
chromosome and sized with that in mind.

## 14. Assay model

Each feature declares which assays can provide it. Initial vocabulary:

```text
elongating_riboseq    initiation_ltm    initiation_harr
```

Every row keeps assay identity. A scoring run may take providers for more than one
assay; today's orchestration assumes exactly one provider per run, and that changes.

## 15. First-pass evidence vocabulary

The first implementation does not need to solve every biological problem. It needs
a reasonable set of granular, extensible features.

## 16. Initiation evidence

Proposition: does translation plausibly initiate at this candidate start? No single
CHX-derived feature proves it; several distinct observations are kept.

### 16.1 Density transition (elongating)

At each flank (9 / 18 / 30 / 60 nt): `upstream_signal`, `downstream_signal`,
observed positions and covered codons on each side, and robust summaries (median
codon occupancy) alongside totals. Derived: `density_ratio`,
`log_density_change`. No collapse across flanks.

Confounds: transcript 5′ boundary, upstream ORFs, overlapping candidates, nearby
alternative starts, splice boundaries, pause sites, incomplete flank projection.

### 16.2 Frame transition across the start

At each flank, upstream and downstream frame composition relative to the
candidate (`frame0/1/2` each side). Derived: candidate-frame fraction upstream and
downstream, and their change. This lets a policy ask whether density rises **in
the candidate's frame**, not merely whether total coverage rises — the current
step is frame-blind.

### 16.3 Downstream periodicity

Candidate-relative frame counts per downstream window, with candidate-frame
fraction, frame entropy and a directional periodicity statistic. The schema does
not depend on any one test.

### 16.4 Downstream profile shape

Codon breadth, largest gap, top-codon share, top-N-codon share, occupancy
dispersion. Descriptive only.

### 16.5 LTM / HARR start enrichment

Candidate-position signal, local background, peak enrichment, candidate peak rank
in window, distance to the local peak, peak width, candidate-frame versus
neighbouring-frame signal, at several local windows where useful. LTM and HARR stay
separately labelled and never feed a shared `initiation_score`.

### 16.6 Consistency across profile groups

Initiation features are computed per profile group. Derived summaries (number of
informative groups, number with a same-direction transition, number with
candidate-frame gain, number with a local initiation peak) come from those rows.

## 17. Elongation evidence

Proposition: is the footprint profile consistent with sustained translation in this
candidate frame? The strongest evidence source in CHX data.

### 17.1 Frame composition

`candidate_frame_reads`, `alt_frame_1_reads`, `alt_frame_2_reads`, `total_reads`,
and their fractions. The two alternative frames are never merged.

### 17.2 By segment

Separately for candidate-unique (clean) regions, contended regions and the whole
body. A candidate whose unique region shows strong same-frame signal differs
qualitatively from one whose evidence all comes from an overlapping feature.

### 17.3 Codon breadth

Replaces nucleotide breadth (which is capped at 1/3 by precise P-sites and caused
89% of elongation UNSUPPORTED calls on the pancreas run): `n_codons`,
`n_codons_with_any_signal`, `n_codons_with_candidate_frame_signal`, and the two
breadths. Not a call threshold.

### 17.4 Occupancy concentration

`top_codon_fraction`, `top_3_codon_fraction`, `top_5_percent_codons_fraction`.

### 17.5 Gap structure

`longest_zero_signal_gap_codons`, `longest_no_candidate_frame_gap_codons`,
`fraction_body_in_long_gaps`.

### 17.6 Local frame stability

For long enough bodies, `candidate_frame_fraction_by_window`, then variance and
the fraction of windows where the candidate frame dominates. Optional for short
ORFs.

### 17.7 Bleed inputs

The measurement layer stores frame counts in contended regions per competing frame.
A per-profile-group **bleed baseline** is estimated self-consistently: the
off-frame share distribution among events with the highest in-frame dominance, so
no reference set is needed. "Excess candidate-frame signal over bleed expected from
accepted features" is computed in the resolution layer (§6.6), because it depends
on which features are accepted.

### 17.8 Consistency across profile groups

Per-group elongation measurements, summarised later as informative groups,
candidate-frame-dominant groups, median candidate-frame fraction and between-group
variability. Aggregate-only support stays distinguishable from multi-group support.

## 18. Termination evidence

Proposition: does candidate-frame translation plausibly terminate at this stop? A
total density decrease alone is not enough.

### 18.1 Density decrease

At each flank: `upstream_signal`, `downstream_signal`, `density_ratio`,
`log_density_drop`. Flanks kept separate.

### 18.2 Frame-specific disappearance

Candidate-frame reads and fractions before and after the stop, and the drop. Built
on codon-aligned windows (the current boundary axes read codon position 3 at stops;
fixed in migration).

### 18.3 Downstream persistence / readthrough

Downstream candidate-frame reads, fraction and covered codons, stored as possible
readthrough evidence rather than as failure. Policies may later separate canonical
termination, readthrough, a downstream ORF, or unresolved.

### 18.4 Stop-local profile

Stop-codon signal, near-stop peak, pre- and post-stop periodicity.

### 18.5 Confounds

Transcript 3′ boundary, polyadenylation proximity where known, downstream
candidates, shared stops, stop pausing, readthrough, reinitiation, nearby splice
boundaries.

## 19. Splice / transcript compatibility

Structural compatibility, not direct translation evidence. Store confident,
short-overhang and straight-through reads, plus left and right overhang
distributions, from the single junction counter (§4.2). Relationships record which
other candidates use the same junction and in which frames. Whether the junction is
shared with an **accepted** transcript is a resolution-layer quantity: if an
accepted feature already traverses it, the junction supports the structure but
says little about the candidate's frame.

## 20. Candidate attribution

At difficult loci the question is which set of translated features best explains
the signal. The first implementation preserves the ingredients: overlapping
candidates, shared and unique regions, shared starts and stops, frame
relationships, candidate-specific measurable sequence, fully contended regions, and
the evidence on each.

## 21. Locus-level competing models

The architecture must allow later comparison of models such as

```text
M0 = currently accepted set
M1 = accepted + candidate A
M2 = accepted + candidate B
M3 = accepted + A + B
```

using unique-segment signal, frame-specific signal, expected bleed, boundary
evidence, LTM/HARR peaks, consistency across groups and complexity penalties.
Iterative resolution (§12) is the practical first form of this.

## 22. Evidence-feature registry

Every feature family has a machine-readable definition, kept in code and rendered
to docs:

```yaml
name: initiation_density_change
version: 1
aspect: initiation
kind: count_derivable          # or profile_derived (§6.3)
question: Does ribosome density increase across the proposed start boundary?
assays: [elongating_riboseq]
windows: {unit: nt, sizes: [6, 9, 18, 30, 60]}
requires: [coverage, raw_count]
measurements: [upstream_signal, downstream_signal]
derived: [density_ratio, log_density_change]
known_confounds: [transcript_start, upstream_translated_feature,
                  overlapping_candidate, nearby_candidate_start,
                  splice_boundary, local_pause]
does_not_establish: [initiation_in_candidate_frame]
```

Adding an entry must not require changes to core report logic.

## 23. Versioning

Rows carry `family_version` and `method_version`. Policies state which versions
they accept. A definition change creates a new version; it never silently changes
stored values.

## 24. Provenance

Every measurement is attributable to: candidate-set version, event-set version,
coverage dataset version, assay, profile group (and its clustering definition),
provider, site definition, offset method and quality, read-length policy,
multimapper policy, registration result, family version, software version, and,
where relevant, reference annotation and genome assembly. The existing `VersionKey`
(`alignments/provenance.py`) is the starting point; the free-text `data_version`
(default `"run"`) is not sufficient.

## 25. Profile groups: aggregate and cluster profiles

Scoring works on any profile, so the evidence layer is computed on:

- **the global aggregate** — every usable sample summed, always computed;
- **cluster aggregates** — per-locus clusters from `matrix/clustering.py`. Runs are
  assigned to clusters using depth-normalised profiles; those normalised values are
  used for clustering only and never reach the scorer. The scoring profile for
  cluster *k* at locus *L* is generated from the **raw** profiles of the runs
  assigned to *k* at *L*.

Per-sample evidence is an opt-in later extension, never the default.

Consequences:

- **Identity.** Cluster labels are local to a locus. A profile group is identified
  as `(locus_id, clustering_id, cluster_id)`, where `clustering_id` hashes the
  method, parameters, sample set and QC version. A membership table records each
  cluster's samples, `sample_count` and `low_confidence` flag. Low-confidence
  clusters are excluded by default but recorded.
- **Units.** Because cluster scoring profiles are raw sums, every profile group is
  in read counts and every count-based feature holds. The current
  `aggregate_score_profiles_by_cluster` default (`sum_depth_norm`) must not feed
  the scorer; Phase 1b builds scoring profiles from raw runs. `signal_unit` (§7)
  still records units, for user-supplied normalised tracks.
- **Meaning.** Consistency across clusters is not consistency across samples: a
  cluster groups samples by profile shape, and a one-sample cluster is a sample.
  Summaries carry cluster `sample_count` so a policy can tell the difference.
- **Coverage of paths.** Clusters need at least two samples per locus. The matrix
  path supports them directly; BAM and bigWig paths with several tracks can
  cluster; single-track inputs have the aggregate only
  (`cluster_not_computed`).
- **Cost.** Cluster scoring multiplies work by the number of accepted clusters, on
  the loci where clustering runs, not by the number of samples. Row volume stays
  bounded.

## 26. Aggregate views are derived products

Summaries such as median candidate-frame fraction across groups, supportive groups
and informative groups are produced from granular evidence, never in place of it.

## 27. Frame-decoy evidence

The same event can be measured in the candidate frame and in the two alternative
frames. Because all three frame counts are stored (§17.1), decoy comparisons
(`candidate_vs_best_decoy`, `candidate_vs_decoy_distribution`) are count-derivable
views, not extra scoring. They support empirical null calibration, FDR estimation
and locus-specific comparison. They are a matched null for frame assignment, not
proof of translation, and not the architecture.

## 28. No universal confidence score

The lens batteries and the single `confidence` column are removed from the
evidence layer. The individual statistics that are worth keeping become evidence
features in their own right. A policy may compute a temporary summary if it needs
one.

## 29. Annotation policies

A future initiation policy might ask whether initiation is observable for this
candidate class; whether coverage is suitable; whether there is a density
transition, a candidate-frame gain downstream and compatible periodicity; whether
the behaviour holds across flanks and profile groups; whether an accepted feature
or another candidate could explain it; and whether LTM/HARR evidence resolves the
remaining ambiguity. The evidence store does not impose this sequence.

Until iterative resolution exists (Phase 7), policies run at round 0: they make
single-candidate claims and report overlapping candidates as limitations.

## 30. Reason-coded outcomes

```text
claim:                  initiation_supported
supporting_evidence:    density_transition, downstream_candidate_frame_enrichment,
                        consistent_across_clusters, harr_peak_at_candidate
limitations:            long_flank_truncated
candidate_confounds:    candidate_B_nearby
resolution:             run 7, round 2, resolver v1
policy_version:         initiation_policy_v3
```

## 31. Physical data products

```text
events/        events, feature_event, candidate_relationships
evidence/      measurements/ (partitioned by assay, feature_family, chrom)
               profile_groups/ (group definitions + cluster membership)
resolution/    accepted sets and belief-dependent quantities, per run and round
decisions/     annotation_claims/
```

Partitioning is chosen for performance; the conceptual boundaries are what matter.

## 32. Backward-compatible report

`translonscorer report` remains during transition as a derived view built from the
evidence store. It stops converting untestable evidence into failure (four states
per aspect plus a reason) and names the policy and version behind any summary call.
Later the CLI separates `evidence`, `decide` and `report`, where `report` is
presentation only.

## 33. Store semantics

- unique shards per write, and no overwrite under an existing version;
- method, family and policy versions stored explicitly;
- reporting across incompatible versions refused unless explicitly requested;
- a row, or a row with a reason, for every event × expected feature family.

## 34. Provider contract

For each requested event a provider either supplies the measurement input or states
why it cannot. It never silently omits the event. Capabilities are declarative and
drive testability automatically:

```text
BAM:       nucleotide_coverage, strand, read_length, junctions
matrix:    nucleotide_coverage, strand, read_length, junctions
bigWig:    nucleotide_coverage (strand via paired tracks); no read_length, no junctions
bedGraph:  nucleotide_coverage (strand via paired tracks); no read_length, no junctions
```

## 35. Registration validation

See §4.7. Frame-resolved features are not computed for a provider whose
registration fails; they are recorded as `registration_failed`.

## 36. Offsets and the calibration reference

See §4.8 for the mechanics.

**Decided (2026-09-13).** The registration check and offset calibration need a
reference set of regions, and §12 says no feature set is ground truth. Annotated CDS
is therefore used **only as instrument calibration input**: recorded in provenance,
never used as scoring context, never marked believed. Calibrating the assay is not a
claim about biology. When no annotation is supplied, calibration falls back to the
longest, deepest elongation events, choosing the offset and frame that maximise
in-frame agreement across them. That fallback fixes the offset modulo 3 (the frame)
but not the absolute codon register, so its provenance says so.

## 37. Error handling

Broad exception swallowing on scientific data paths is removed. Recoverable:
record the failed measurement and its reason, continue. Whole provider or file
failure: fail loudly. Silent absence can be mistaken for biological absence.

## 38. Testing

- **Unit:** known synthetic profiles per feature family — candidate-frame-only
  elongation, off-frame elongation, exact and shifted boundaries, truncated flanks,
  competing candidates, bleed from an overlapping feature, readthrough, junctions
  with and without adequate overhang, stops with a known register.
- **Cross-provider contract:** equivalent synthetic inputs through BAM, bigWig,
  bedGraph and matrix give equal measurements where capabilities overlap.
- **Golden evidence fixtures:** small fixed expected outputs that test the evidence
  schema, not only final calls.
- **Bundled real-like dataset** (§4.9), run in CI.

## 39. Implementation phases

**Phase 0 — cleanup and input integrity.** No scoring changes.

1. shared chromosome-name resolution (§4.1)
2. shared junction counting (§4.2)
3. public scorer helper interface (§4.3)
4. stale scripts, fixtures, links and requirements drift (§4.4)
5. polars deprecations (§4.5)
6. explicit provider errors, no silent drops (§4.6)
7. frame-registration pre-flight (§4.7)
8. offset calibration without silent fallback, with per-length QC (§4.8)
9. bundled real-like CI dataset (§4.9)

**Phase 1a — store contract.** Grouped long-form measurement schema (§7),
feature-family registry (§22), testability and reason-coded missingness (§9–10),
assay and profile-group identity, family/method versioning and provenance on
`VersionKey` (§23–24), append-safe store (§33), a row per event and expected
family, and the compatibility report with four states per aspect (§32). Existing
metrics are emitted into the new structure unchanged, except those fixed in
Phase 2.

**Phase 1b — relationships and profile groups.** The candidate relationship table
(§13); cluster profile groups wired end to end (assign runs to clusters on
depth-normalised profiles, build each cluster's scoring profile from its runs' raw
profiles at that locus, score each group) with group provenance and membership
(§25).

**Phase 2 — migrate current metrics into measurement form.** Init rise → density
per flank; `elong_in_frame` → explicit frame counts and fractions for clean,
contended and whole body; termination drop → per-flank density; junction score →
raw counts from the shared counter. Early aggregation is removed. Known-broken
quantities are fixed as part of the migration, not carried as v1: the termination
register and nucleotide breadth (replaced by codon breadth). The confidence batteries
and `ScoreThresholds` cut-offs leave the scorer; thresholds move to policy.

**Phase 3 — remaining defects.** Directional frame statistics; P-site for
initiation and A-site for elongation and termination, applied consistently;
context-flank performance (build the intron lookups once per chromosome and strand);
vectorised per-codon tests. Each change is a new family version.

**Phase 4 — CHX evidence expansion.** Initiation: multi-flank density and frame
transitions, downstream periodicity, profile shape. Elongation: segment-resolved
frame composition, codon breadth, concentration, gaps, local frame stability.
Termination: frame-specific disappearance, downstream persistence. Attribution:
unique-region evidence, candidate overlap, bleed inputs and baseline.

**Phase 5 — LTM / HARR evidence.** Local candidate-site signal, enrichment, peak rank,
displacement and width, frame compatibility where meaningful, per profile group.
LTM and HARR kept separate.

**Phase 6 — annotation-policy layer.** Versioned decisions (`translated`,
`translated_start_unresolved`, `translated_qualified`, `candidate`,
`contradicted`, `unassessable`) with evidence codes and policy provenance, at
round 0 (§29).

**Phase 7 — iterative locus resolution and model comparison.** The resolver that
produces belief (§12), the belief-dependent resolution layer (§6.6), stability
checks against acceptance order, and formal comparison of competing models (§21).

**Deferred requirement — the matrix path on real partitions (recorded
2026-09-14).** `build-psite-index` and `score-matrix` are built to the same
contracts as the BAM and bigWig paths (provider contract, registration pre-flight,
the shared junction counter, measurement tables), but they have not been run on
real `global_partitioned` data since the offset, junction and measurement changes
of Phases 0–2. None of the phases above waits on it. It is a requirement before
any release that claims matrix support, and it is discharged by:

1. building a P-site index and scoring a real partition subset, with the
   registration pre-flight passing against annotated CDS;
2. the cross-provider contract (§38) holding between the BAM and matrix paths on
   the same reads — equal measurements where their capabilities overlap;
3. comparing the matrix path's offsets (per sample and read length, from frame
   rollups in `matrix/psite_index.calibrate_cohort`) with the BAM path's
   start-codon register (`offsets.start_codon_offsets`), which the matrix path
   does not use. Frame agreement alone fixes an offset only modulo 3.

Tests on synthetic partitions (`tests/test_psite_index*.py`) exercise the code, not
this requirement.

## 40. Not in the first implementation

- a package-tree redesign;
- merging production scoring with experimental HMM / frame research code;
- a universal confidence score;
- requiring LTM/HARR for ordinary annotation;
- permanent thresholds inside measurement definitions;
- a full Bayesian locus model;
- per-sample scoring as a default;
- discarding measurements that fail today's policy threshold;
- treating any annotated feature set as ground truth;
- treating every downstream stop signal as failed termination;
- equating structural junction support with translation evidence.

## 41. Core principles

- **Preserve observations** — never discard a measurement because today's policy
  doesn't use it.
- **Preserve denominators.**
- **Delay aggregation** across profile groups, windows, features and events.
- **Make missingness meaningful** — zero, unavailable, unobservable and
  too-little-information differ.
- **Testability is per feature.**
- **Keep CHX useful** for every aspect.
- **Initiation profiling adds evidence**; it is never mandatory.
- **Confounds are data.**
- **Belief is inferred** by locus resolution, never supplied.
- **Compare competing explanations later**, with the inputs preserved.
- **Extensible** — a new assay or feature family never forces a schema redesign.
- **Version inference independently** of measurement.

## 42. Scientific endpoint

```text
Ribo-seq and related assays
        ↓
granular observations
        ↓
explicit evidence features
        ↓
testability and alternative explanations
        ↓
iterative locus resolution
        ↓
auditable annotation claims
```

The resource should answer not only "is this translon supported?" but: what exactly
was observed; which parts of the candidate are independently supported; which
aspects this experiment could assess; what came from ordinary elongating Ribo-seq
and what from initiation profiling; which competing hypotheses remain plausible and
which were accepted, in what order; what evidence a decision used; and which policy
and resolver versions made it.
