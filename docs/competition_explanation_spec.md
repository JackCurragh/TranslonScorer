# Competition-aware signal explanation

## Status

Implemented as an opt-in downstream explanation stage. This functionality is
separate from primary signal measurement and is not required for ordinary
scoring.

## Objective

Explain how observed ribosome-profile signal may be shared, confused, or
alternatively attributed among candidate translons. Competition analysis must
not change the underlying observations produced by TranslonScorer.

The scorer measures events once and preserves their raw measurements. A later
explanation layer consumes those measurements, candidate geometry, and event
relationships to describe attribution uncertainty.

## Separation of responsibilities

### Scoring layer

The scoring layer must identify and deduplicate genomic events, measure signal
for each event or block once, retain frame/boundary/depth/observability
measurements, and preserve candidate-to-event links. It must distinguish zero,
missing, unavailable, and untestable measurements.

Scoring must not down-weight, reassign, suppress, or otherwise modify an
observation because another candidate overlaps it.

### Competition explanation layer

The explanation layer may identify shared events, geometric overlaps, nesting,
alternative starts, nearby models, and possible signal-sharing. It may explain
why strong signal is not uniquely attributable and classify attribution
uncertainty, but it must not create a second score or replace the observation.

## Inputs and outputs

The future implementation consumes finalised event and candidate tables,
lossless candidate-to-event links, event measurements and observability, and
candidate geometry/frame information.

It produces relationship tables, shared-event and unique-event summaries,
attribution states and reason codes, competitor IDs, and report/plot links. All
outputs reference the original candidate and event IDs.

## Relationship types

The first implementation should distinguish:

- shared event;
- same-stop alternative start;
- same-frame overlap;
- other-frame overlap;
- nested candidate;
- boundary overlap;
- nearby but non-overlapping candidate.

Relationship discovery must operate on complete chromosome-finalised data. It
must not infer a complete relationship graph independently within arbitrary
input chunks.

## Attribution states

Use explicit states such as:

- `UNIQUE_EVENT_SUPPORT`;
- `SHARED_EVENT_SUPPORT`;
- `COMPETING_MODELS`;
- `ATTRIBUTION_UNRESOLVED`;
- `NO_COMPETITOR_IDENTIFIED`;
- `ATTRIBUTION_UNTESTABLE`.

These states describe attribution only. They must not be encoded as negative
signal or subtracted from the scorer's measurements.

## Performance and completeness

Competition explanation should be an explicit downstream command or workflow
stage. It should be independently resumable, partitionable, and able to run on
a requested candidate subset or review stratum. A coarse summary may precede a
full relationship graph.

The output must state whether relationships are complete or partial. A partial
graph must never be presented as complete.

Every scoring run also records the structural status of its
`event_overlap` input in the scientific provenance record: `present`,
`empty_valid`, `unavailable`, or `invalid`. This is an observation about
competition completeness, not a workflow lifecycle state. Missing or invalid
relationships therefore remain visible as a qualification on the run rather
than being silently reported as fully attributable evidence.

The current implementation is available through the pure
`relationships.explain_attribution` transform and the
`translonscorer explain-competition` command. It writes one row per candidate
with `attribution_state`, reason codes, competitor IDs, shared/unique event and
length counts, and `relationship_graph_complete`. The command consumes raw
event scores only to identify testable observations; it never changes or
reweights those scores.

## Immediate proxy when full analysis is unavailable

The annotation workflow may calculate a clearly labelled shared-event proxy
from existing candidate-to-event links:

- number and fraction of unique versus shared events;
- number of candidate links per event;
- whether decisive evidence comes from unique or shared events.

This proxy does not identify all geometric competitors and must not be called a
competition result. It is an attribution warning used to prevent shared
evidence being mistaken for unique support.

## Acceptance criteria

1. Scoring results are unchanged when competition explanation is enabled or
   disabled.
2. Every relationship references valid candidate and event IDs.
3. Complete and partial relationship outputs are distinguishable.
4. Shared evidence is reported without being double-counted as independent
   evidence.
5. Relationship types and attribution states are reason-coded.
6. Fixtures cover shared events, same-frame alternatives, cross-frame overlap,
   nesting, and no-competitor cases.
7. A locus report shows observations and competing explanations separately.

## Non-goals

- Changing event-level measurements after scoring;
- subtracting competitor signal from candidate signal;
- producing a universal competition-adjusted score;
- making competition a prerequisite for ordinary scoring;
- treating an unidentified competitor as proof of unique biology.
