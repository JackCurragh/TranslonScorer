# TranslonScorer

Score translation events (**translons**) from Ribo-seq data — for **individual
samples** (1–20 BAMs or bigWigs) and at **annotation scale** (a sparse
multi-sample matrix of thousands of samples).

TranslonScorer scores each *aspect* of a translation event chain separately —
**initiation** (P-site at the start codon), **elongation** (A-site, in-frame),
**termination** (A-site at the stop), and **splice junctions** — and reports
per-translon evidence plus a dynamic, context-aware *consequentiality* score. It
does **not** apply hard length/biotype gates: a start-stop ORF or a translated
small RNA is scored on its evidence like anything else.

---

## Installation

```sh
pip install "TranslonScorer @ git+https://github.com/jackcurragh/translonscorer"
# optional extras: [bigwig] [zarr] [viz] [fastbam] [dev] or [full]
pip install "TranslonScorer[full] @ git+https://github.com/jackcurragh/translonscorer"
```

Core needs `pysam`, `polars`, `numpy`. `scipy` is optional (hierarchical
clustering of confusing loci). `pyBigWig` (the `[bigwig]` extra) is needed for
bigWig coverage and bigBed feature input.

---

## Concepts (read this first)

The scoring model is **event-centric**. Translons are decomposed into
*deduplicated genomic events* (one start codon shared by many isoforms is one
init event, etc.), each event is scored **once**, and the scores are composed
back into per-translon reports. This is ~78× less work than scoring every
translon independently and guarantees shared evidence is consistent.

The pipeline is the same regardless of data source — only the **coverage
provider** changes:

| source | provider | command |
|---|---|---|
| 1–20 genome/transcriptome BAMs | `BamSetProvider` | `translonscorer score --bam ...` |
| 1–N bigWigs (coverage only) | `BigwigSetProvider` | `translonscorer score --forward-bigwig ... --reverse-bigwig ...` |

Both feed one scoring core and produce the same `fact_event_score` store,
per-translon report, and annotation outputs. *(Cohort-scale sparse matrix
indexing and rollup were extracted into the standalone `ribomatrix` repository
in `v0.5.0`.)*

**bigWig is the simplest source and the most lossy.** No offsets to calibrate
and no index to build, but per-base depth carries no read-level splice
information — so **junction events cannot be scored at all** and come back
`INSUFFICIENT` with a null call (unassessable, *not* unsupported). The run warns
with the count. Score junctions with `--bam`.

The **feature source** (what to score) and the **coverage source** (the reads)
are independent — mix any of them: e.g. score GTF CDSs or sequence-derived
candidates against BAMs or BigWigs.

**You do not need a pre-built annotation database.** `events extract` builds the
features to score from whatever you have — a GTF/GFF (score annotated CDSs), a
BED12/bigBed (your own ORF set), a FASTA (de-novo ORF finding), a sequence
candidate directory (`events candidates`), or the annotation sqlite:

```sh
translonscorer events extract --gtf anno.gtf --feature-type CDS --out-dir run/events
translonscorer events extract --bed12 orfs.bed --out-dir run/events
translonscorer events extract --fasta contigs.fa --start-codons ATG,CTG --out-dir run/events
translonscorer events extract --sqlite anno.translons.sqlite --out-dir run/events
```

### The 5-command CLI (`v0.5.0`)

```text
events    extract | candidates | index-models | splice-context
score     BAM or BigWig scoring (optional --partition for HPC sharding)
annotate  run | validate-policy | explain
store     partitions | shard | assemble | validate
report    translons | consequential | annotation
```

---

## Quick start

```sh
# 1. Build genomic event store (once per candidate/feature set)
translonscorer events extract --gtf annotation.gtf --feature-type CDS \
    --out-dir run/events --chrom chr12

# 2a. Score from genome-aligned BAMs ...
translonscorer score --events-dir run/events \
    --bam sampleA.bam --bam sampleB.bam \
    --calibration-gtf annotation.gtf \
    --store-dir run/scores --data-version v1

# 2b. ... or from stranded BigWig tracks (optionally one partition at a time)
translonscorer score --events-dir run/events \
    --forward-bigwig fwd.bw --reverse-bigwig rev.bw \
    --sample mysample --track-site P \
    --store-dir run/scores --data-version v1

# 3. Validate the score store (optional integrity audit)
translonscorer store validate --store-dir run/scores --events-dir run/events \
    --data-version v1

# 4. Compose per-translon report (+ default consequentiality)
translonscorer report translons --store-dir run/scores --events-dir run/events \
    --out run/report.parquet --data-version v1

# 5. Apply a versioned annotation policy (and optionally explain competition)
translonscorer annotate run --events-dir run/events --store-dir run/scores \
    --data-version v1 --strategy density-periodicity --out-dir run/annotation

translonscorer annotate explain --events-dir run/events --store-dir run/scores \
    --data-version v1 --out run/competition.parquet
```

For transcriptome-aligned BAMs, pass `--transcriptome --annotation annotation.gtf`
to `translonscorer score`. To re-gate an existing report under a stricter
consequentiality policy without re-scoring, run `translonscorer report consequential`.

Key options: `--offset-method {metagene,file,global}` (default metagene, with
`--calibration-gtf` as the annotated reference), `--global-offset` and
`--offsets-file` control P-site offsets (BAM mode); `--registration
{enforce,warn,skip}` controls the frame-registration pre-flight; `--track-site {P,A}`
declares the site a bigWig track records (initiation is read at the P-site, elongation
and termination at the A-site); `--multimap unique` keeps only unique mappers; `--min-tier-confidence`
and `--min-expression-percentile` set the consequentiality floors.

### Output

- `events/` — `events`, `feature_event`, `event_overlap` Parquet trees (the
  deduplicated genomic events and translon→event membership).
- `scores/` — `fact_event_score` store, append-only, partitioned by
  `data_version`/`tier`. Re-scoring with new data/methods adds partitions; it
  never mutates existing ones (reproducible, A/B-able).
- `report.parquet` — one row per translon: `{init,elongation,term}_{call,metric,
  n_reads,supported_frac}`, `junction_*`, `total_reads`, `tier_confidence`,
  `expression_percentile`, `consequentiality_score`, `consequential`.

---

## Package layout

The package is organised as a **functional core** (pure transforms) wrapped by
an **imperative shell** (I/O + orchestration). See
[`docs/architecture.md`](docs/architecture.md) for the design rationale.

The spine is one line of dependency:

```
sources → events → provider.coverage() → scorer → report → consequentiality → store
```

Everything else hangs off it or sits beside it.

```
TranslonScorer/
├── cli.py              Click CLI (top level = the workflow; research/ legacy groups)
├── workflows.py        orchestration shell: pipeline / extract / score / report
├── model.py            dataclasses: Region, OffsetParams, MeasurementParams,
│                       FrameSupportParams, ConsequentialityPolicy
│
│   ── the spine (pure, no I/O) ──
├── events.py           features → deduplicated genomic events + membership
├── io/feature_sources.py  GTF / BED12 / bigBed / FASTA / sqlite → features
├── offsets.py          P/A-site offset calibration (global | file | metagene)
├── scoring/            the ONE event scorer
│   ├── aspects.py        init / elongation / termination / junction scorers
│   ├── evidence.py       evidence records and score rows (no decisions)
│   └── run.py            score_events() — batched elongation + per-event loop
├── policy.py           versioned aspect-call policy: stored evidence → calls
├── report.py           compose per-translon report from event scores
├── consequential.py    dynamic consequentiality policy (no hard gates)
│
│   ── coverage providers: the ONE point where sources differ ──
├── coverage/
│   ├── bam.py            BamSetProvider (1–20 BAMs; offsets; transcriptome→genome)
│   ├── bigwig.py         BigwigSetProvider (coverage-only, lossy by design)
│   ├── profile.py        pure P/A-site profile from reads + offset table
│   ├── transcriptome.py  transcript→genome projection (exon walk)
│   ├── base.py           MAPPABILITY_LEDGER_SCHEMA + the duck-typing convention
│   └── profiles.py, locus_profiles.py, locus_features.py, transcript_coords.py,
│       mapped_index.py, index_from_bam.py, junctions.py
│                         a separate cohort profile BUILDER (the `profiles` and
│                         `index-from-bam` commands) — not the scorer's providers
│
│   ── the sparse-matrix engine ──
├── matrix/
│   ├── provider.py       MatrixProvider (requires a P-site index)
│   ├── psite_index.py    build-psite-index + query_genomic_coverage
│   ├── rollup.py         partition scanning; FrameRollup; junction tabulation
│   ├── qc.py             per-sample length/periodicity QC off the matrix
│   ├── normalisation.py  per-locus matrix normalisation
│   └── clustering.py     profile clustering for confusing/contended loci
│
│   ── I/O adapters ──
├── io/
│   ├── annotation.py     GTF → CDS / exon blocks
│   ├── annotation_bundle.py  build/load an annotation bundle directory
│   ├── bam.py            read-id parsing, chrom normalisation, CIGAR, junctions
│   ├── matrix.py         sparse-matrix partition manifests / readers
│   ├── store.py          event + fact_event_score Parquet store read/write
│   └── inspect.py        Parquet inspection helper (the `inspect` command)
│
│   ── in-flight: a read/position index (nothing reads it yet) ──
├── alignments/         builder.py, schema.py, provenance.py  (one row per alignment)
├── counts/             builder.py, schema.py      (5′-end + junction counts per sample)
│
│   ── research: frame assignment (the `research` command group) ──
├── frame_support.py    frame-posterior estimation (linear/latent/HMM)
├── frame/
│   ├── bleed.py, deblur.py, hmm.py, latent.py   frame-correction models
│   ├── validation.py             posteriors vs annotated CDS frame
│   ├── rdg_flux_export.py        RDG-Flux per-position frame-posterior export
│   └── read_assignment.py        unique/fractional/EM/frame-aware assignment
│
│   ── ORF table handling (the `legacy` command group) ──
├── orf/
│   ├── orfs_import.py (BED12→transcripts), map_orfs.py
│   └── score_schema.py, panel_manifest.py
├── assemble.py         overlap resolution over scored candidates
│
│   ── single-sample path (kept for `process-bam` / `profiles`) ──
├── config.py           Config dataclass + validate_config
├── legacy_workflow.py  process-bam / zarr orchestration
├── qc.py               periodicity / frame-dominance QC (pure)
├── core/               coordinates.py, orffinder.py
│                       (orffinder is NOT legacy — it is the shared ORF-from-
│                        sequence rule engine behind feature_sources.from_fasta)
│
│   ── lower-level format readers & misc ──
├── file_handlers/      bam.py, bed.py, bigwig.py, sparse_parquet.py, zarr.py
└── utils/              io.py, logging.py
```

### Reading the CLI

`translonscorer --help` shows the workflow plus build/inspect infrastructure.
Two groups hold everything that is not on the scoring path:

- **`research`** — `compare-read-assignment`, `validate-panel`,
  `export-rdg-flux`. Nothing under `frame/` is imported by the scorer; these
  support the frame-assignment analyses.
- **`legacy`** — `orfs-import`, `assemble`, `map-orfs`. ORF table handling;
  `orf/` is not imported by the spine.

Both still run (`translonscorer research export-rdg-flux --help`). They are
grouped, not deprecated — the split exists so the top level reads as the
product.

---

## Documentation

Reference/design docs live in [`docs/`](docs/):

- [`architecture.md`](docs/architecture.md) — functional-core/imperative-shell design + module map.
- [`event_scoring_model.md`](docs/event_scoring_model.md) — the event model, dedup measurements, scoring spec.
- [`matrix_query_engine.md`](docs/matrix_query_engine.md) / [`matrix_normalisation_strategy.md`](docs/matrix_normalisation_strategy.md) — matrix querying + normalisation.
- [`rdg_flux_export.md`](docs/rdg_flux_export.md) — RDG-Flux export format.
- [`RELEASE.md`](docs/RELEASE.md) — release machinery.

(Research lab-notes and internal tracking are kept in a git-ignored `notes/`
directory, not in `docs/`.)

---

## Development

```sh
make gate        # the regression gate (golden + BAM-provider tests)
make test        # full test suite
make lint        # ruff + black --check
make format      # black + ruff --fix
make typecheck   # mypy (advisory)
```

## License

MIT.
