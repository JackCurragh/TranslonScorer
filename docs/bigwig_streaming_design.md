# BigWig streaming design

## Boundary

The current production Nextflow module invokes one `translonscorer all` task.
The scorer therefore needs a bounded-memory BigWig path that works when called
as one CLI process. This is deliberately a BigWig-specific implementation
detail, not a shared execution contract for every command.

Nextflow remains responsible for task scheduling, caching, retry, and resume
when a future pipeline exposes scoring shards as separate tasks.

## Execution model

The streaming path now iterates event-store partitions rather than loading the
complete event table. The run fingerprint is computed from event IDs and
registration references are reduced to a bounded candidate set before scoring.
Within a partition, `--batch-rows` bounds the event, score, measurement, and
relationship batch. Relationship and feature partitions are predicate-read for
the active event IDs rather than materialised in full.

1. Load and validate the coverage providers, scoring parameters, and event-store
   schema once.
2. Establish the existing whole-run `ScoreRunKey` once from the complete event
   set and coverage configuration.
3. Iterate event-store chromosome files, with a bounded row subdivision for a
   chromosome that is too large for memory.
4. Query, score, and materialise only the active batch. Measurement rows and
   profile-group rows belong to that batch.
5. Write score and measurement files to same-directory temporary paths and
   publish each file with atomic rename.
6. Release batch dataframes and coverage arrays before reading the next batch.
7. Write the final run provenance record only after all batches have completed.

The provider, calibrated state, splice context, and scoring configuration stay
alive across batches. Scientific scoring semantics do not change. Ordinary BAM
and matrix workflows use the same helper; initiation-enriched BAM and BigWig
measurements are also emitted per event batch.

## Optional internal resume

Resume is justified only because the current production task is monolithic. It
must remain local to `score-bigwig` and must not become a package-wide lifecycle
system.

If enabled, the command writes a compact checkpoint beside the output store
containing:

- whole-run `run_id`;
- event/configuration fingerprint;
- expected shard IDs;
- committed shard IDs;
- scorer/schema version.

Each shard is committed only after all score and measurement files for that
shard have been atomically published. Resume accepts committed shard records
only when the run fingerprint matches. It never infers completion from the
presence of a Parquet file.

Checkpoint updates happen only when `--resume` is requested. They are compact
atomic JSON writes and do not use `fsync`; ordinary runs perform no checkpoint
I/O. `--progress off` also disables progress callbacks.

An ordinary streaming run refuses to append to a data version that already has
score shards. This avoids a full existing-key scan before every new batch. Use a
new data version for a new scoring configuration, or use `--resume` with the
matching checkpoint when continuing an interrupted run.

## Invariants

- Every input event produces exactly one score row per requested group/tier, or
  an explicit unavailable/untestable row.
- Event IDs, group, tier, and run ID remain unchanged by batching.
- The complete event set, not an individual shard, defines the run identity.
- All partitions of the event store remain one logical scoring run.
- BigWig junction limitations remain explicit.
- Matrix and BAM paths now use the same bounded event-batch persistence helper.

## Acceptance tests

- Streaming output matches the current synthetic scorer after sorting by keys.
- A forced interruption leaves only committed shards and can resume without
  duplicate score or measurement keys.
- A changed event set or scoring configuration rejects resume.
- A large synthetic event set does not retain the complete score or measurement
  universe in memory.
- Progress-off execution performs no reporter callback work.
- Existing full tests remain green.

`scripts/benchmark_event_streaming.py` provides the reproducible synthetic
resource benchmark. It generates event Parquet partitions without materialising
the full event universe, measures peak RSS, and reports throughput and shard
counts. The 50M-event gate is run explicitly with:

```bash
uv run python scripts/benchmark_event_streaming.py \
  --n-events 50000000 --partition-events 1000000 --batch-rows 50000 \
  --out-dir /path/to/benchmark-output
```

The benchmark provider emits empty coverage so event-store/scoring overhead is
isolated; coverage-provider throughput should be measured separately on the
target BAM, matrix, or BigWig inputs.

A bundled BAM smoke run (`data/gapdh_cohort_genome.bam` with the focused chr12
annotation) completed through batched scoring in 1.47 seconds and passed
`validate-store` (636 score rows, 3,134 measurements). Its frame-registration
check was inconclusive because the fixture is small; it is not a production
calibration benchmark.

On the development machine, a 50M-event empty-provider run with 1k-row batches
completed in 3,711.8 seconds at 13,470 events/s, with approximately 1.03 GiB
peak RSS and 50,000 score shards. A lazy Parquet audit found exactly 50M score
rows and 50M unique event IDs spanning 0–49,999,999. Larger batches can use
more memory: an exploratory 5M run with 50k-row batches reached roughly 2 GiB
RSS before it was stopped, so batch size must be selected from measured memory.
