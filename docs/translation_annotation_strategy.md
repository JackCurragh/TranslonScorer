# Translation annotation strategy

## Status and purpose

This document defines the proposed biological annotation strategy for
TranslonScorer. It is deliberately separate from the low-level scoring model:
the scorer measures ribosome-profile evidence, while this layer interprets the
measurements as claims about translation.

The central claim is not that every annotated feature has an independently
visible start. The central claim is:

> A stop-defined sequence interval is translated when the ribosome-profile
> signal within the interval is credible and is followed by a credible loss of
> signal at the stop. Individual start-to-stop ORFs are then assessed as
> candidate explanations for that signal.

This distinction is important because several candidate starts may lie in the
same stop-to-stop ORF. Each start-to-stop feature still has one start, but more
than one feature may be supported if more than one initiation site contributes
to the translated signal.

The first implementation will use uniquely mapped Ribo-seq reads. The design
must, however, preserve enough observability and assignment information to add
multimapped evidence as a later, explicitly tiered source.

## Terminology

### Stop-stop ORF

A sequence interval in one reading frame bounded by in-frame stops. It is the
unit within which translation evidence is first assessed. It may contain zero,
one, or several candidate starts.

### Feature

One start-to-stop ORF hypothesis. A feature has exactly one candidate start and
one stop. Several features may share a stop-stop ORF and may share the same
downstream stop.

### Translation interval

The portion of a stop-stop ORF for which the data support translation. The
translation interval can be supported even when the precise start is uncertain.

### Candidate start contribution

Evidence that a particular feature's start contributes to the translated
signal before the stop. This is not a choice of one best start. Multiple
candidate features can be assigned supported contribution.

### Observability context

Evidence about whether signal could have been measured reliably: mappability,
uniqueness, missing values, coverage, masked bases, effective codon count and
available flank lengths.

### Competition context

Evidence that the observed signal could also be explained by another candidate:
overlapping ORFs, nested ORFs, alternative starts, shared events, other frames,
opposite-strand candidates or transcript/junction ambiguity.

Observability and competition are separate. Poor mappability is not the same
as absence of signal, and possible competition is not evidence against
translation.

## Biological annotation questions

The annotation layer should answer these questions in order:

1. Is the stop-stop ORF observable and testable?
2. Is there credible translated signal in the interval?
3. Is there a credible loss of signal at the stop?
4. Which candidate starts contribute to the signal before the stop?
5. How much of the conclusion is affected by mappability, coverage and
   competing candidates?

The stop is the primary boundary because it provides the clearest common
termination signature in the current data. Periodicity, uniformity and frame
enrichment are supporting evidence for the translated body; they should not
be treated as an absolute prerequisite when the interval is short, shallow or
otherwise difficult to measure.

## Evidence model

### Evidence remains granular

The annotation layer must retain the detailed measurements for every aspect.
It must not replace them with one curated feature score. At minimum, the output
must preserve:

- raw reads and codon counts;
- density estimates and effect sizes;
- all requested flank lengths;
- periodicity and uniformity measurements;
- significance tests and their testability status;
- mappability and observability values;
- competing-candidate summaries;
- the policy and method versions used.

The current event-level `call` and `call_reason` columns remain useful and
should be retained. Translation annotation adds interpretation columns rather
than hiding or replacing the event evidence.

### Evidence states

Evidence states should distinguish support, contradiction and inability to
measure:

```text
strong
supported
local_supported
ambiguous
contradicted
unassessable
```

`unassessable` means the data could not test the question. It must not be
converted to `unsupported`.

`local_supported` means that the signal change is credible at short flank
lengths but lacks sufficient support at broader scales. It remains a positive
local observation, with lower confidence than broad support.

### Multiple scales and incomplete feature availability

The canonical record retains one result per flank length. The summary is
availability-aware:

- missing flank lengths do not count as contradictions;
- agreement across many lengths increases confidence;
- agreement at only short lengths can still support a local event;
- contradictory tested lengths lower confidence;
- one strong, well-powered test can outweigh several unavailable tests;
- a result that is only statistically significant but has negligible effect
  size is not sufficient.

The summary should report counts, not only a label:

```text
n_flanks_requested
n_flanks_available
n_density_tested
n_density_support
n_density_contradicted
n_periodicity_tested
n_periodicity_support
n_uniformity_tested
n_uniformity_support
n_scales_supported
```

## Stop-defined translation detection

For each stop-stop ORF, calculate a stop evidence record from the body-side and
post-stop windows. The main measurements are:

- upstream versus downstream density effect size;
- post-stop signal share;
- continuity or drop-off significance;
- codon-position periodicity in the upstream body;
- uniformity/breadth of upstream coverage;
- available flank lengths;
- observability and competing-source context.

The stop evidence should be interpreted using both a minimum effect size and a
coverage-appropriate significance criterion. A very deep profile can make a
tiny change statistically significant; that must not produce a strong call
without a biologically meaningful effect.

The initial stop evidence hierarchy is:

1. measurable, reproducible signal in the interval;
2. a density loss at the stop;
3. frame-compatible periodicity or body structure;
4. adequate observability;
5. no dominant alternative explanation.

The loss at the stop is the defining event. Body periodicity and uniformity
increase confidence but should not veto every valid short or weak ORF.

### Proposed stop states

`strong` requires a meaningful stop-associated loss, adequate observation, and
support across multiple available scales or a highly powered, well-observed
single scale with no substantial contradiction.

`supported` requires a meaningful loss and sufficient body/observability
support, but may have limited scale agreement or one unavailable component.

`local_supported` is used when short windows give coherent support but broader
windows are unavailable or inconsistent without a strong contradiction.

`ambiguous` is used for weak or conflicting changes, especially where the
coverage is adequate but the evidence does not distinguish a real stop from
local profile variation.

`contradicted` is reserved for sufficiently observed intervals where the
profile consistently disagrees with a stop-associated loss. It is not used for
low coverage or poor mappability.

`unassessable` is used when the required signal cannot be observed, for example
because of insufficient reads, unavailable BigWig values, unusable flanks or
unresolved coordinate/strand problems.

## Body evidence

Body evidence is separate from stop evidence. It should expose:

- candidate-frame fraction;
- frame identifiability or contention;
- breadth of codons with signal;
- uniformity across the interval;
- total reads and effective codons;
- periodicity significance and effect size;
- whether the result is dominated by a small local peak.

Suggested body states are:

```text
strong
supported
weak
contradicted
unassessable
```

The body is `weak` when the stop is credible but periodicity or breadth is
limited. This is preferable to rejecting the translation interval outright.

Body support should be especially cautious for very short ORFs: a few codons
cannot establish broad uniformity, so the report should say that the metric was
structurally unavailable rather than treating the ORF as biologically
negative.

## Candidate-start attribution

Start attribution is assessed among all candidate starts in the same
stop-stop ORF, not among the starts of one feature. Each feature retains its
own identity and has one start.

For each feature, assess:

- initiation-boundary change at its start;
- downstream frame-compatible signal;
- signal between this start and the common stop;
- whether the candidate is distinguishable from upstream candidates;
- whether its evidence is unique or shared;
- whether the candidate is compatible with transcript and junction geometry.

Possible per-feature states are:

```text
supported
possible
unsupported
unresolved
unassessable
```

Several features may be `supported` in the same stop-stop ORF. The annotation
layer must not force a single preferred start when the data support multiple
initiations.

An `unsupported` start does not imply that the parent stop-stop interval is
untranslated. It means that this particular start is not supported as a source
of the observed signal.

## Read-depth-aware confidence

Read depth should affect how much evidence is required, but should not replace
effect-size requirements.

At low depth:

- require larger effect sizes;
- require more conservative interpretation of isolated peaks;
- prefer `ambiguous` or `unassessable` when tests are underpowered;
- avoid treating a few frame-compatible reads as sufficient body evidence.

At high depth:

- allow some local heterogeneity;
- use significance tests more effectively;
- retain minimum effect-size requirements;
- penalize strong contradictory periodicity or competition;
- avoid calling every tiny change significant evidence for translation.

The implementation should use a depth-aware policy with either coverage bins or
a smooth calibration function. The output should expose the bin or calibration
version so that calls are reproducible.

The minimum useful model is:

```text
support = effect_size_threshold(read_depth)
          AND significance_or_reproducibility_requirement
```

The thresholds should be calibrated using null intervals, frame-shuffled
profiles, decoy stops and matched nontranslated regions. They should not be
chosen from the positive reference set alone.

## Observability context

For each event and each relevant flank, record whether the region could be
measured. Important quantities include:

- fraction of bases/codons uniquely mappable;
- fraction with valid BigWig values;
- effective observable codons;
- missing signal fraction;
- masked/repetitive sequence;
- read depth in each window;
- whether the stop or body overlaps an unobservable segment;
- whether the strand and frame are registered.

The annotation must distinguish at least:

```text
observable
partially_observable
poorly_observable
unassessable
```

The absence of uniquely mapped signal in a poorly mappable interval is not a
negative translation result. It is an observability limitation.

## Competition context

Competition context should explain possible alternative sources without
altering the measured signal.

Relevant relationships include:

- same-stop alternative starts;
- shared genomic events;
- same-frame overlap;
- other-frame overlap;
- nested ORFs;
- opposite-strand candidates;
- overlapping transcript models;
- junction-spanning alternatives;
- upstream candidates whose signal may extend through the feature.

Competition states should describe attribution only:

```text
unique_event_support
shared_event_support
competing_models
attribution_unresolved
attribution_untestable
no_competitor_identified
```

Competition must never subtract signal, down-weight a score, or turn a positive
observation into a negative observation. It qualifies how specifically the
signal can be assigned.

## Scalable context calculation

The current strategy of constructing detailed conflict context while creating
the complete event list does not scale to millions of candidates. Context
calculation should become a downstream, staged operation.

### Stage 1: cheap candidate inventory

Generate sequence candidates and retain compact geometry:

```text
candidate_id
stop_stop_id
chromosome
strand
frame
start
stop
transcript/junction metadata
```

### Stage 2: cheap evidence prefilter

Calculate only inexpensive summaries:

- total reads;
- approximate frame enrichment;
- approximate stop density change;
- observable codon count;
- coarse mappability;
- strand/frame integrity.

Candidates that are clearly unobservable or have no usable signal can be
retained as lightweight records without building a full relationship graph.

### Stage 3: detailed scoring

Calculate all flank-level density, periodicity, uniformity and significance
measurements for candidates that pass the prefilter or belong to a requested
review set.

### Stage 4: context on demand

Only candidates with potentially reportable evidence receive detailed
competition explanation. Use indexed interval structures for:

- chromosome and strand;
- reading frame;
- stop-stop group;
- candidate overlap;
- shared event IDs.

Store compact summaries for all candidates and detailed competitor IDs only for
reportable or ambiguous cases. This makes the expensive context layer
resumable and subsettable without changing the underlying scores.

The output must distinguish a complete relationship graph from a partial or
filtered graph.

## Uniquely mapped reads: initial tier

The first production tier should use uniquely mapped reads because their signal
has the clearest assignment semantics.

The run manifest should record:

```text
read_assignment_tier = unique
mapping_policy
MAPQ/uniqueness rule
deduplication policy
strand policy
P-site/footprint site definition
frame-registration result
```

Unique-read evidence should be sufficient for a strong annotation when the
region is observable and the stop/body evidence is coherent. Low unique
mappability should lower observability, not silently produce a negative call.

## Future multimapped-read tiers

Multimapped evidence should be introduced as additional evidence tiers, not
mixed invisibly into the unique-read score.

### Tier 0: uniquely mapped evidence

Direct assignment. Highest specificity, but incomplete in repetitive or shared
sequence.

### Tier 1: fractional multimapper allocation

Assign each multimapped read fractionally across compatible loci/features, using
the mapper's alignment set and an explicit assignment rule. This is simple and
auditable but can dilute signal across many candidates.

### Tier 2: compatibility-weighted allocation

Allocate multimapped signal using sequence, strand, frame, transcript and
profile compatibility. The weights must be defined before looking at the final
annotation and must be retained per read or aggregation unit.

### Tier 3: joint candidate modelling

Model competing features jointly and estimate the most plausible allocation of
multimapped signal. This is potentially more sensitive but depends strongly on
the candidate set and prior assumptions.

Each tier should produce separate measurements:

```text
unique_metric
fractional_multimap_metric
weighted_multimap_metric
joint_model_metric
```

The annotation policy can then state, for example:

```text
high_confidence_unique
supported_unique_plus_multimap
multimap_rescued
multimap_dependent_ambiguous
unresolved_due_to_mapping
```

A multimapped rescue should never silently overwrite a unique-read result. The
report should say whether the conclusion is supported independently by unique
reads or depends on allocation assumptions.

## Detecting whether an event is real

No single statistic should define a real translation event. Realness should be
assessed using several complementary approaches.

### 1. Effect size and significance

Require a meaningful density change at the stop and, where testable, a
significance or confidence measure. Significance without effect size is
insufficient.

### 2. Multi-scale consistency

Check whether the event persists across available flank lengths. Short-scale
support is retained but labelled as local when broader support is absent.

### 3. Frame structure

Test whether the upstream signal is enriched in the candidate frame and whether
the frame is stable across the body. A real translation event should not depend
only on a single nucleotide peak.

### 4. Spatial breadth and uniformity

Check whether signal spans a meaningful fraction of the interval. A single
high peak near the stop is more likely to be a local artefact, pause, or
contaminating feature than broad translation evidence.

### 5. Replicate or profile-group reproducibility

Where profile groups or replicates are available, assess whether the stop loss
and frame signal recur. Replicate agreement should increase confidence but
absence of a replicate should not be treated as contradiction.

### 6. Null and decoy controls

Use frame-shifted intervals, decoy stops, matched nontranslated regions and
within-locus permutation/null profiles to estimate false-positive behaviour at
different depths and mappability levels.

### 7. Context-aware assignment

Ask whether the signal is unique to the candidate or also naturally explained
by another feature. Shared signal can support a translated interval while
remaining insufficient for unique attribution.

### 8. External evidence

Peptide evidence, initiation-enriched assays, conservation, perturbation
response and transcript support can be incorporated as separate evidence
families. They should not be silently folded into the Ribo-seq score or made
mandatory for routine Ribo-seq annotation.

### 9. Stability analysis

Assess sensitivity to reasonable changes in:

- flank lengths;
- minimum-read thresholds;
- mappability thresholds;
- candidate-set boundaries;
- multimapper allocation method;
- profile-group composition.

An event that changes category under every small parameter change should be
reported as unstable or ambiguous.

## Proposed output contract

The primary output remains detailed and event-oriented. A feature row is a
projection of those records, not a replacement for them.

At minimum, each feature row should include:

```text
feature_id
stop_stop_id
start
stop
frame

translation_interval_state
start_contribution_state
observability_state
competition_state
overall_annotation_state

init_call
init_boundary_state
init_metric
init_evidence_json
term_call
term_boundary_state
term_metric
term_evidence_json
elongation_call
elongation_metric
elongation_evidence_json

n_reads
n_codons
effective_codons
unique_mappability_fraction
multimap_tier_available

n_competing_candidates
n_shared_events
relationship_graph_complete

annotation_policy
annotation_policy_version
```

The full per-flank evidence remains available either as repeated rows in an
evidence table or as lossless structured columns/JSON. The report layer may
summarise it, but the stored annotation product must not discard it.

## Short ORFs

Short ORFs are not a separate biological exception: the same stop-defined
translation logic should apply to them. The implementation risk is that some
supporting measurements become structurally unavailable or cease to be
independent.

For example, a fixed 60-nt stop flank may overlap the start of a short ORF. A
body periodicity or uniformity statistic may have too few codons to be
meaningful. A requirement for several independent flank lengths may therefore
systematically exclude short ORFs even when the local stop loss is real.

The solution is not to call short ORFs permissively or to impose a fixed
confidence ceiling. It is to make the tested information explicit and to fall
back from fine-grained metrics to coarser metrics when the fine-grained tests
cannot be run:

- retain short ORFs during candidate generation;
- do not require a body metric that has too few codons to be estimable;
- mark overlapping or unavailable windows as `unassessable`, not
  `unsupported`;
- use whatever evidence remains available, including total/codon coverage,
  candidate-frame coverage, stop-local density change, mappability and
  depth-aware confidence;
- require adequate read depth when the body is too short to provide independent
  confirmation; use mappability to determine eligibility and the amount of
  observable evidence, not as an extra biological penalty;
- attach `short_orf` and `n_effective_codons` quality fields;
- calibrate short-ORF thresholds against length-matched null and decoy
  intervals.

The number of metrics that can be calculated is not itself a confidence ceiling.
An ORF with one codon has no meaningful broad-body uniformity statistic, but it
can still be an ultra-confident translation call if the available signal is
strong, frame-compatible, well observed, mappability-eligible and has a clear
stop-associated loss. This is the type of case represented by a compact ATF4
5-prime-leader feature. Conversely, a longer ORF with noisy or competing signal
may remain ambiguous even though more metrics are technically available.

The annotation should therefore retain two separate concepts:

```text
evidence_completeness = how much of the intended evidence was testable
annotation_confidence = how convincing the available evidence is
```

`evidence_completeness` is descriptive. It must not be multiplied into the
confidence as an automatic penalty. Confidence is assigned from the evidence
that was actually available, using length- and depth-matched calibration.

### Coarse-to-fine evidence fallback

The scorer should attempt evidence in a defined hierarchy, retaining the
results at every level:

1. valid signal and read depth in the feature/stop-stop interval;
2. candidate-frame coverage or frame fraction;
3. stop-local density change and post-stop loss;
4. coarse body breadth or coverage across available codons;
5. periodicity and uniformity when enough codons exist;
6. multi-flank consistency when enough independent flanks exist;
7. replicate/profile-group consistency when such groups are part of the run.

Failure to reach a later level records that level as unassessable; it does not
invalidate support from earlier levels. The policy should permit a decisive
coarse result to produce an ultra-confident call when calibration shows that
the evidence has a low false-positive rate for that feature-length/depth
stratum.

## Scope of caveats and implementation checks

Several points that are sometimes listed as generic caveats are already part
of the intended design and should not be treated as additional biological
penalties:

- **Depth:** depth-dependent confidence is the intended solution to sparse
  counts. Low depth should make a result less confident, not introduce a new
  unsupported category. High depth should permit more robust modelling of
  noisy structure, but the existing peakiness/context model and minimum effect
  requirements must still govern the call.
- **Peakiness:** a local density change is not automatically a trivial change.
  If peakiness and flank context explain the change, it is part of the model.
  The remaining requirement is to verify that the model is calibrated against
  null/decoy events rather than adding an ad hoc penalty.
- **Missing values and zero:** for biological annotation both are absence of
  observed evidence. The mappability/observability layer determines whether
  that absence is eligible for interpretation. The raw representation may
  retain the distinction for provider QC, but annotation should not turn a
  missing value into an independent negative result.
- **Mappability:** poor mappability makes an event ineligible or partially
  eligible for interpretation. It is not evidence that translation is
  unsupported.
- **Overlapping/nested ORFs:** this is a core part of the proposed method, not
  an overlooked caveat. Competition context should explain shared signal and
  attribution, without down-weighting or subtracting it.
- **Annotation releases:** a run should define its feature set and rescore it
  consistently. Release mismatch is not a biological caveat within a properly
  defined run; it is a provenance error to prevent.
- **ORF finding rules:** mitochondrial genetic codes, non-AUG starts and
  circRNA/back-splice structures primarily affect candidate generation and
  coordinate interpretation. They do not require a new generic translation
  principle, but they do require the appropriate ORF-finding contract.
- **Aggregate evidence:** aggregate tracks are valid evidence for the scope
  they represent. Independent replicates/profile groups are optional
  corroboration, not a prerequisite or an automatic confidence penalty.

The remaining items are workflow or validation requirements rather than reasons
to downgrade a biological event automatically:

- junction evidence needs a provider that can observe junction-spanning reads;
  an ordinary BigWig simply makes that aspect unassessable;
- P-site offsets, digestion and frame registration need input QC because they
  can corrupt all downstream evidence;
- RNA abundance and transcript structure affect how density should be
  interpreted, but are not themselves evidence against translation;
- candidate-set completeness defines the scope of competition claims;
- future multimapper allocation must be kept separate and provenance-tracked
  to avoid circular assignment;
- absence of peptide evidence is not negative evidence;
- positive reference sets calibrate sensitivity and failure modes, whereas
  specificity requires matched negatives, decoys or nulls.

## Implementation plan in TranslonScorer

The implementation should proceed without changing the existing measurement
semantics.

1. Keep `scoring.aspects` as the source of raw event measurements.
2. Keep the current event-call policy for compatibility and provenance.
3. Retain and extend the multi-scale boundary summary in
   `scoring.boundary`.
4. Add a stop-stop grouping layer that links candidate features sharing a
   parent stop-defined interval.
5. Add `scoring.annotation` with pure functions for stop evidence, body
   evidence, start contribution, observability and competition summaries.
6. Add a downstream feature projection that exposes all component evidence and
   does not collapse it into one hidden score.
7. Move detailed competition/context calculation out of initial event-list
   construction and make it an indexed, optional, resumable stage.
8. Add depth- and mappability-stratified calibration fixtures before changing
   production thresholds.
9. Add separate unique-read and multimapper evidence columns before introducing
   any multimapped rescue tier.
10. Version the annotation policy independently from the scoring method and
    preserve run manifests with input, mapping, context and policy provenance.

The first acceptance target is a run in which every candidate feature retains
its detailed initiation, body and termination evidence, while the parent
stop-stop interval receives an independent translation annotation and every
candidate start receives an independent contribution state. No missing,
unobservable or competing-context result should be silently converted into a
negative biological call.

