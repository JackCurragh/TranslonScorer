# Mouse mm39 confidently characterised translons

## Status

Goal-ready execution specification for the first-draft mouse mm39 annotation
and a separately gated external test set for Irwin. This is an application of
existing evidence, not a new universal scoring method. A deadline cannot
lower an evidence gate; a small set or no set is acceptable if that is what
the data support.

## Objective

Produce a defensible set of mm39 translon candidates that are confidently
characterised from the available pooled Ribo-seq evidence. Every released
candidate must have an auditable link from candidate geometry, through event
scoring and observability, to its decision state. Competition is a downstream
explanation of observed signal and is not part of primary scoring today.

Candidates that cannot be characterised confidently must remain available in a
review or unresolved table. They must not be silently discarded or treated as
negative findings.

For the first release, candidates with unresolved alternative starts or
overlapping-feature attribution are withheld from the high-confidence export.
Their full decision traces and ambiguity evidence must nevertheless be
retained for a later investigation of whether such candidates can be
confidently characterised. ORBL is not assumed to resolve competing starts or
overlapping features.

## Scope of this application pass

The candidate universe is the existing complete mm39 sequence-ORF set using:

- reference assembly: mm39;
- candidate starts: `ATG`, `CTG`, `GTG`, `TTG`, `ACG`;
- in-frame terminal stop required;
- no length cutoff;
- pooled `great` unique, no-junction aggregate profile for first-pass calls;
- the existing mm39 FASTA, GTF, and P-site-shifted stranded BigWigs.

Spliced ORFs preserve all BED12 blocks; no single-block restriction applies.
The `good` aggregate is reserved for a later coverage/rescue audit: measure
the proportion of bases and regions with usable `good` coverage missed by
`great`, then decide whether to run a new annotation pass. Do not average or
call the aggregates replicates.

The existing event and score stores may be used for the immediate scoring pass.
The existing `great` score store should be treated as an input to audit and
comparison, not as competition-aware evidence. Full competition relationships
are deferred to the separate `competition_explanation_spec.md`.

## Interpretation boundary

This pass produces **confidently characterised translons**, not a claim that
every released candidate is biologically proven or functionally important.

“Confidently characterised” means that the available assay provides an
interpretable profile consistent with the candidate and that plausible
competing explanations have been assessed. It does not mean that every aspect
  optional assay aspect is measurable, nor that a single composite score has
  been maximised. All **required** aspects must be interpretable for the
  released candidate claim.

## Required processing

1. Validate inputs, versions, coordinate conventions, and strand registration.
2. Audit and use the existing event and `great` score stores, streaming by
   chromosome/partition rather than loading all shards at once.
3. Build source-linked granular stop, exon-block, and start evidence ledgers.
4. Establish technical measurability, information sufficiency, signal
   observation, and support as distinct states.
5. Freeze an application policy after declared calibration/holdout review.
6. Assess stop termination, then upstream-block elongation, then start
   initiation, followed by attribution/alternative explanations.
7. Conduct a second, rule-bound confound pass and rerun affected partitions
   under a new policy version when rules change.
8. Export exhaustive candidate classes and, only after human review, a
   release-eligible subset in validated BED12/ORBL-compatible form.

## Decision logic

The decision path is ordered and must be visible in the output:

```text
representation and provenance
  -> technical measurability and information sufficiency
  -> stop-locus termination
  -> candidate-path exon-block elongation
  -> candidate-start initiation
  -> attribution and confound review
  -> candidate disposition -> externally approved subset
```

The policy must preserve each intermediate state and reason code. A later state
must not override an earlier technical failure.

### 1. Representation

The candidate must have a coherent **spliced transcript-path frame** from
start to terminal stop and a valid mapping to finalised genomic events. Check
reference build, strand, ordered BED12 blocks, exon chain, start/stop codons,
internal stops, and genomic/transcript coordinate conversions. A stop locus
(chromosome, strand, terminal stop interval) is distinct from a candidate
path (start, ordered blocks, frame, stop). Shared stop evidence cannot by
itself resolve alternative starts or splice paths. Retain malformed candidates
as technical exclusions and uncertain mappings as unresolved records.

### 2. Measurability and observability

Required aspects are assessed separately:

- coding-body coverage and frame observability;
- initiation-region observability;
- termination-region observability;
- boundary/profile-shape observability;
- junction observability, where relevant.

Zero signal, missing signal, low information, and technically unmeasurable
signal remain distinct states. Current `n_codons_observable` is actually a
nonzero-signal count; it cannot establish technical observability of zeros.
Validate track scope, geometry, usable windows, and masks before calling
absence. BigWig data cannot establish junction-spanning reads, but that does
not exclude all multi-block ORFs: only a splice-path-specific claim lacking
discriminating evidence stays unresolved. The BigWig `n_reads`/`total_reads`
fields are `track_units` signal sums, not validated independent read counts;
do not derive count p-values or FDR from them.

### 3. Event support

For stop loci, use granular stop-centred upstream/downstream windows,
drop-off/readthrough, frame signal, and window adequacy. A local peak or low
downstream signal alone is insufficient, especially at transcript ends or
truncated windows. For each candidate path, assess elongation in ordered exon
blocks using frame preference/stability, codon breadth, density, and clean
versus contended windows; a strong shared block does not resolve a splice
path. For each start, use multiple boundary-window sizes, density change,
frame transition, peak/shape, breadth, and P-site alignment. A weak start
score may reflect an unobservable or confounded window rather than absent
initiation. The Joanna start-review thresholds are exploratory examples, not
mouse policy. A composite/coarse score never makes the final call.

### 4. Attribution limitation and proxy

Full competition explanation is deferred because it may not fit today's
deadline. Scoring observations must not be altered by competition. Instead,
use the existing candidate-to-event links to report:

- unique versus shared events;
- the number of candidate links per event;
- whether decisive support comes from unique or shared events.

This is a conservative shared-event warning, not a complete competition graph.
Candidates whose decisive support is shared should normally be classified as
`Supported but unresolved` unless another independent aspect provides a clear
characterisation. The full functionality is specified separately in
`competition_explanation_spec.md`.

### 5. Second-pass confound review

Review poorly scoring or contradictory starts/stops for neighbouring ORFs,
overlapping frames, transcript ends, splice structure, mapping gaps, local
pauses, P-site offset, and window truncation. A predeclared rule may relabel a
metric as confounded or untestable, **not** turn weak evidence into support.
New rules require a policy version, counterexamples, and rerunning every
affected candidate. Keep before/after decisions and reasons. The later `good`
audit must not retroactively change first-pass `great` calls.

## Evidence vocabulary and output classes

Each aspect has separate `geometry` (`VALID/INVALID/UNRESOLVED`),
`measurability` (`MEASURABLE/UNMEASURABLE/UNKNOWN`), `information`
(`ADEQUATE/LOW/MISSING`), `observation`
(`PRESENT/ABSENT/MIXED/UNKNOWN`), `support`
(`SUPPORTED/CONTRADICTED/AMBIGUOUS/UNTESTABLE`), and `attribution`
(`DISCRIMINATING/SHARED/UNRESOLVED/NOT_ASSESSED`) fields. `ABSENT` requires a
validated measurable window and adequate information; otherwise use
`UNKNOWN`. `CONTRADICTED` requires a prespecified conflicting pattern, not
merely a low score. Record raw metrics and units, source-row IDs, event IDs,
window definition, rule ID, alternatives, and reason codes. A later strong
aspect cannot erase an earlier missing or invalid required aspect.

Every candidate appears in exactly one of five exhaustive classes:

1. **`PROFILE_SUPPORTED_RESOLVED`** — supported stop, candidate-specific
   upstream-block elongation, and start initiation under a frozen policy;
   material alternative starts/paths and shared events do not explain all
   decisive evidence equally well. This remains a profile-supported claim,
   not proof of translation or function.
2. **`SUPPORTED_UNRESOLVED`** — credible evidence exists but an alternative
   start/path, shared decisive signal, missing decisive aspect, or confound
   prevents a unique candidate-level call.
3. **`OBSERVABLE_NOT_SUPPORTED_IN_GREAT`** — the relevant tests were
   technically measurable and adequately informative, but the profile did
   not satisfy support rules. This is not a biological negative.
4. **`UNTESTABLE_IN_GREAT`** — required evidence is missing, low-information,
   or unmeasurable; do not infer a negative.
5. **`INVALID_OR_TECHNICAL_EXCLUSION`** — broken representation, reference
   mismatch, corrupted source, or irreconcilable coordinates; retain reason.

Disposition precedence must be implemented as a tested table: failed
representation/provenance excludes; otherwise credible but unresolved support
stays unresolved; otherwise missing required evidence is untestable; otherwise
fully measurable failure is not-supported. No candidate may be promoted by a
manual one-off exception. The first-pass release policy withholds a supported
stop with unresolved starts, competing features, or unresolved candidate-level
attribution from the high-confidence ORF export. Such rows remain in the
exhaustive decision table and review/unresolved outputs; withholding is a
release decision, not a biological negative.

Each output row must include candidate/path and stop-locus identifiers, event
IDs, alternative candidate IDs, per-aspect states, observability reasons,
`great`-specific states, policy/version identifiers, and links to the
supporting measurements.

## Deliberate exclusions from the confident set

Unless independent evidence is added, the following cannot be confidently
characterised from these BigWigs alone:

- candidates whose decisive claim requires splice-junction spanning reads;
- candidates with no adequately observable body or boundary evidence;
- candidates whose decisive signal is shared with an unresolved alternative
  start or splice path, or whose attribution is confounded by overlapping
  features;
- candidates with missing required measurements or unresolved geometry.

These remain in the appropriate unresolved, untestable, or excluded output.

## Required deliverables

The run must produce:

1. `run_plan.md` and `manifest.json`: scope, complete input/shard inventories
   and hashes, assembly/coordinate/site conventions, `track_units`, runtime,
   commands, code commit **plus dirty diff/snapshot**, and reviewer decisions.
2. A versioned `policy.yaml` and rationale: all metrics, windows, minimum
   information gates, threshold calibration, precedence, confound rules, and
   prohibited inferences. The hg38 Transcode policy is not a mouse policy.
3. Source-linked, partitioned stop, exon-block, start, and candidate decision
   ledgers, including null reasons and competing candidate/path IDs.
4. Strict output schema, deterministic runner, fixtures, calibration cases,
   held-out review, row/key reconciliation, and reproducibility checks.
5. All five output-class tables and counts at every decision stage; a
   `decision_changes.tsv` recording any policy/data correction and before/
   after state. No silent in-place row edits.
6. Representative plots (supported, unresolved, observable-not-supported,
   untestable, confounded), each linked by ID to track and ledger provenance.
7. Separately gated external BED12/ORBL-compatible file, README, checksum
   list, limitations, and withheld-set counts **only after human approval**.

## Acceptance criteria

The mouse set is ready to use when:

- scoring completes without requiring competition tables and does not alter
  observations based on candidate relationships;
- every input candidate is accounted for in exactly one output class;
- no candidate receives confident status with missing required observability;
- shared events are traceable by ID and are labelled as a proxy limitation;
- BigWig junction limitations are represented as unassessed, not negative;
- `great` alone drives first-pass decisions; `good` is not silently merged;
- every confident row has reason-coded evidence and reproducible provenance;
- a reviewer can move from a released row to the supporting measurements and
  reproducibly render its locus plot;
- the decision table can be regenerated from versioned inputs without manual
  exceptions, and all five output classes exactly partition the input set.

## Non-goals

- Producing a universal confidence score.
- Using `good` to make or rescue first-pass calls; averaging aggregates.
- Adding diverse aggregation or tool-voting rules today.
- Claiming functional importance from Ribo-seq evidence alone.
- Finalising policy changes based on a single surprising mouse locus.
- Treating unresolved or untestable candidates as biological negatives.
- Presenting the shared-event proxy as a complete competition analysis.

## Calibration and policy freeze

No numeric support threshold is ratified by this document. Before a
genome-wide call, declare a bounded calibration panel spanning CDS-like
positives, plausible negatives or shifted-window controls, multi-block paths,
alternative starts, short blocks, shared events, low coverage, and confounds.
Record selection criteria and prevent calibration cases from masquerading as
independent validation. Inspect distributions and plots, propose explicit
per-aspect rules with units and information requirements, and freeze v1.
Assess a held-out stratified panel and blinded/masked discrepancies. If a
metric cannot defensibly distinguish support from artefact, assign
`AMBIGUOUS` or `UNTESTABLE`; do not choose a convenient percentile. Publish
failed examples as well as successful ones.

The deterministic runner, not model prose, applies the policy. Lower-tier
models may extract evidence, make plots, run fixture tests, and propose
diagnoses. They cannot change thresholds, promote rows, or make the external
release decision. The existing `TranslonScorer/annotation/` package is a
useful nucleus (policy loading, manifests, validation), but it does not yet
implement this decision chain. Extend it with a mouse-specific policy,
streaming evidence views, strict schema, and tested runner. Keep exploratory
scripts for analysis, not as an unversioned parallel source of final calls.

## Goal work packages and acceptance gates

Each gate ends with a checkpoint containing commands, counts, failures, and
the next action. A failed gate produces a blocker report, not a guessed call.
The event store is large (tens of millions of events, hundreds of millions of
links), so processing must be partitioned and resumable.

| Gate | Required work and artifact | Acceptance criterion |
| --- | --- | --- |
| G0 scope | Record this spec version, user release choices, exact local assets, recipient/format, and non-goals in `run_plan.md`. | No unresolved external choice silently assumed. |
| G1 source audit | Inventory and hash BED12, GTF/FASTA, BigWigs, event and score shards; validate counts, keys, reference, strand, P-site shift, BED12 blocks and sampled sequence/coordinate round trips. | Every candidate counted; no unresolved assembly/site/unit mismatch; code state captured. |
| G2 evidence ledger | Stream stop-, block-, and start-centred granular metrics into separate ledgers, with raw values/units, source IDs, testability, sharing, missingness, and alternatives. | Ledger keys reconcile to source; stratified independent recomputation agrees; no track units treated as reads. |
| G3 policy v1 | Build declared calibration/holdout panels; write rule rationale, thresholds, precedence, strict schema, and deterministic runner. | Fixture tests cover missing/zero/low-information/shared/multi-block/alternative-start cases; held-out review documented; policy hash frozen. |
| G4 pilot | Run full chain on a stratified pilot; plot and review concordant and discordant cases. | Every pilot call is traceable; discrepancies become data correction, versioned policy proposal, or unresolved state—never one-off promotion. |
| G5 whole-universe draft | Run by partition; produce exhaustive five-class decision table, aspect ledgers, stage counts, alternatives, and release-eligible subset. | Counts reconcile exactly; rerun is deterministic; no high-confidence row lacks required support. |
| G6 confound pass | Audit poor/ambiguous starts/stops and stratified high calls; version any rule change and rerun affected partitions. | Before/after ledger and rationale complete; remaining ambiguity explicit. |
| G7 external gate | Independently review export subset; validate actual recipient format/parser, BED12 round trip and sequence, README, limitations, hashes, withheld counts. | No sharing until human approval; sample and automated format checks pass. |
| G8 later `good` audit | Separately quantify usable `good` base/region coverage missing from `great`, stratified by feature and disposition. | Explicit denominators/coverage definitions and rescue recommendation; no retroactive v1 blending. |

G7 is the first Goal's finish line. G8 is a separate follow-on objective. If
time is short, deliver only an already audited G7 subset. If G7 cannot be
completed, deliver the intermediate ledger and blocker, not an unchecked BED.

## External format and release questions

Irwin needs coordinates for testing, not a final biological catalogue; BED
or `orbl.py` input is useful and biotypes are unnecessary. The current
[ORBL README](https://github.com/iljungr/ORBL_tools) says non-ATG first codons
yield `NA` ORBL scores, and shows a two-exon input example. Keep all five starts
internally, but do not pass near-cognate starts as ORBL input until the exact
target version is tested or Irwin confirms support. An ATG-only ORBL file
plus a separately labelled BED12 near-cognate file is possible. Multi-block
ORFs must remain multi-block, with BED12 block/thickStart/thickEnd and strand
round-trip checks. Do not email or share externally without explicit user
approval.

Release decision for the first pass: stop loci with unresolved alternative
starts, competing starts, or overlapping-feature attribution are withheld from
the external high-confidence file. They remain available in the internal
exhaustive decision table and a separately labelled exploratory/review output
with candidate IDs, shared-event and overlap relationships, per-aspect raw
metrics, observability and attribution states, alternatives considered,
reason codes, policy version, and links to the supporting measurements. This
preserves the evidence needed to test whether a later ORBL-aware or
competition-aware analysis can resolve them. No exploratory file is an ORBL
input unless its parser behavior and intended interpretation have been
independently validated.

## Goal-ready contract

When explicitly activated by the user, start a fresh Codex Goal using this
spec as the execution contract:

> Produce an audited first-draft mm39 `great`-aggregate annotation and,
> only after G7 approval, an Irwin-compatible test export. Complete gates
> G0–G7 with source-linked stop, block, start, and candidate decisions;
> preserve spliced BED12 paths, all input candidates, raw metric units,
> observability, alternatives, policy versions, and decision traces. Treat
> missing/low-information evidence as unknown, never negative. Do not use
> `good` for first-pass calls. At each gate verify acceptance criteria and
> continue only if they pass. If a biological threshold or release choice
> cannot be justified, stop with the specific blocker and minimal user
> decision needed. Do not email or externally share without explicit
> approval. Completion means the validation report and approved export
> both pass, not merely that a BED file exists.

This contract gives the Goal an outcome, verification surface, boundaries,
iteration rule, and honest stop condition. It does not activate a Goal now.

## Handoff snapshot for the Goal thread

Project objective: deliver an auditable, conservative mm39 profile-supported
ORF test set for Irwin, with every candidate decision traceable to original
`great` scores and no external sharing before approval. The mental model is
stop-locus termination → candidate-path exon-block elongation → candidate-
start initiation → alternative/confound assessment → deterministic policy
disposition. The main invariant is that technical unobservability never
becomes biological absence, shared stop/body signal never resolves an
alternative start/path by itself, and multi-block BED12 paths stay intact.

Current milestone: this **plan only**; no mouse annotations, thresholds,
runner, or export have been produced. The existing annotation contract
baseline passed (`pytest -q tests/annotation/test_contracts.py`: 3 passed).
The repo is
`/Users/jackt/projects/all-RiboSeq/translonscorer`, branch `dev`, with many
pre-existing modified/untracked files. This spec is the file touched for this
planning turn. Existing source anchors to verify at G1 are:

- `/Users/jackt/projects/all-RiboSeq/local_mm39_sequence_orfs/mm39_transcript_orfs.ATG_CTG_GTG_TTG_ACG.complete_v1.bed12.gz`
- `/Users/jackt/projects/all-RiboSeq/local_mm39_events_ATG_CTG_GTG_TTG_ACG_v1`
- `/Users/jackt/projects/all-RiboSeq/local_mm39_scores_great_ATG_CTG_GTG_TTG_ACG_v1`
- `/Users/jackt/projects/all-RiboSeq/hpc_evidence/mouse_mm39_orfs_20261004/aggregates/`

The next task is G0/G1, then G2–G7 only as each acceptance gate passes. Do
not copy hg38 policy thresholds, interpret `track_units` as reads, infer
technical observability from `n_codons_observable`, flatten spliced ORFs,
promote a row from a plot alone, or quietly export near-cognate starts into
an ATG-only ORBL parser. G8 (`good` coverage audit) is a later Goal.

Initial read-only commands for the new thread (not a substitute for G1's
full checks):

```bash
cd /Users/jackt/projects/all-RiboSeq/translonscorer
git status --short --branch
sed -n '1,380p' docs/mouse_confident_translons_spec.md
pytest -q tests/annotation/test_contracts.py
```

After runner implementation, the Goal must add and run fixture tests for
multi-block positive/negative strands, alternative starts and shared stops,
missing versus zero versus low-information windows, `track_units`, policy
precedence, cardinality reconciliation, deterministic rerun, and BED12/ORBL
round trips. Record the exact commands and outputs in `validation_report.md`.
