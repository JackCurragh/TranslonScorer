# Changelog

All notable changes to TranslonScorer are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the project adheres
to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.5.2] - 2026-12-20

### Enriched report metrics, performance & memory bug fixes, and compact Parquet storage

**Added**

- **Enriched per-translon report metrics (`TranslonScorer/report.py`, `scoring/derived.py`):**
  Surfaced depth/length-expected codon breadth (`elongation_obs_exp_breadth_ratio`),
  5th–95th percentile active span (`elongation_active_span_p05_p95_frac`),
  cross-exon density consistency (`elongation_exon_density_cv`,
  `elongation_exon_min_periodicity`), empirical +1/+2 bleed-adjusted PIF
  (`elongation_bleed_adjusted_pif`), start/stop site-peak enrichment
  (`init_site_peak_enrichment_log2`), multi-scale boundary profiles
  (`init_rise_{9,30}nt`, `term_drop_{9,30}nt`, `term_readthrough_persistence`),
  and geometric contention (`contention_*`, `overlapping_frame_unresolved`).
- **Opt-out pairwise relationship materialisation (`--no-relationships`):**
  Added `--include-relationships/--no-relationships` on `translonscorer events extract`
  (and `include_relationships` on `extract_events_from_candidates` / `write_events`)
  plus `compute_feature_contention()` ($O(|E|\log|E|)$) so whole-chromosome
  extraction retains chromosome-complete `event_overlap` and `feature_contention`
  without quadratic pairwise `candidate_relationships` memory blow-up.
- **Configurable Nextflow publish mode & relationship toggle:**
  Added `params.publish_mode` (default `'copy'`) across `nextflow/modules/*.nf`
  and `params.include_relationships` in `nextflow/modules/extract_events.nf`.

**Fixed**

- **Vectorized BED12 loading with native `.bed12.gz` support (`io/feature_sources.py`):**
  Replaced the two-copy Python `list[dict]` BED12 parser with Polars CSV ingestion
  and in-list strand reversal (~27× faster on 478k translons) and automatic gzip
  detection (fixes `UnicodeDecodeError` on `.bed12.gz` inputs).
- **Single-pass chromosome overlap computation (`events.py`, `candidates/events.py`, `relationships.py`):**
  Eliminated the duplicate `event_overlaps()` sweep-line pass during chromosome
  finalisation by sharing `overlaps=all_overlaps` across `_contention()`,
  `candidate_relationships()`, and `compute_feature_contention()`.
- **Preserve missingness in aspect calling (`policy.py`):**
  Routed null `metric` (init/term/elongation) and null `breadth` (elongation) on
  eligible reads to `call_reason="unavailable"` (`eligibility="INSUFFICIENT"`,
  `call=None`) instead of collapsing missing measurements into `UNSUPPORTED` or
  `AMBIGUOUS`.
- **Omit empty granular measurements on zero-signal boundaries (`scoring/aspects.py`):**
  Zero-read `init` and `term` events no longer emit empty `boundary_window`,
  `site_peak`, or `dropoff_window` rows while retaining their compact score rows
  and all non-zero measurements.
- **Sorted Zstd-6 event Parquets & compact `evidence` JSON (`events.py`, `candidates/events.py`, `scoring/evidence.py`):**
  Sorted `events/`, `feature_event/`, and `event_overlap/` before writing with
  Zstd level 6 compression; serialized `"{}"` for zero-read event `evidence` JSON,
  stripped the unconsumed per-codon `sig_mask` array, and used compact JSON
  separators.

## [0.5.0] - 2026-12-19

### Translation annotation engine consolidation, 5-command CLI, and `ribomatrix` extraction

**Breaking changes (CLI)**

- Collapsed the 35-command flat CLI (`cli.py`, 3,749 lines) into a modular
  5-command surface under `TranslonScorer/cli/`:
  - `events {extract, candidates, index-models, splice-context}` (replaces `extract-events`, `generate-candidates`, `index-transcript-models`, `build-splice-context`)
  - `score` — unified BAM and BigWig scoring with built-in `--partition` support (replaces `score-bams`, `score-bigwig`, and `pipeline`)
  - `annotate {run, validate-policy, explain}` (replaces `annotate`, `validate-annotation-policy`, `explain-competition`)
  - `store {partitions, shard, assemble, validate}` (replaces `list-event-partitions`, `shard-events`, `assemble-score-store`, `validate-store`)
  - `report {translons, consequential, annotation}` (replaces `report`, `consequential`, `annotation-report`)
- Updated all Nextflow modules in `nextflow/modules/` to the `v0.5` CLI (`score --partition` removes the separate `shard-events` step in `score_bigwig.nf`).

**Removed & Extracted**

- **Extracted `ribomatrix`:** Moved the cohort-scale sparse matrix stack (`matrix/`, `alignments/`, `counts/`, `qc.py`, `io/matrix.py`, and matrix tests/history) into a standalone `ribomatrix` repository. Removed `zarr`, `numcodecs`, and `oxbow` from `TranslonScorer` core dependencies and `requirements.txt`.
- **Removed dead legacy & research code:** Deleted `frame/`, `frame_support.py`, `orf/`, `legacy_workflow.py`, `assemble.py`, `config.py`, `coverage/cohort_profiles.py`, `coverage/mapped_index.py`, `coverage/index_from_bam.py`, `io/annotation_bundle.py`, `io/inspect.py`, and their CLI groups (`legacy`, `research`, `profiles`, `features`, `inspect`, `process-bam`, `index-from-bam`).
- **Dissolved `file_handlers/`:** Moved `getexons_and_cds` into `TranslonScorer/io/annotation.py` and deleted `file_handlers/`.
- **Retained annotation & store compatibility:** Kept `TranslonScorer/annotation/` and `annotation_report.py` inside `TranslonScorer` with full compatibility with `v0.4.0` event and score stores.

## [0.4.0] - 2026-12-18

### Streaming scoring, chromosome sharding, sequence candidates, and performance

**Added**

- **Sequence-derived candidate & chunked event stores (`TranslonScorer/candidates/`):**
  `index-transcript-models`, `build-splice-context`, `generate-candidates`, and
  `extract-events --candidates-dir` (plus `--splice-context-json`) enumerate
  profile-independent complete start-to-stop transcript ORFs from a GTF and
  indexed genome FASTA, write partitioned Parquet candidate tables (with
  optional BED12 export and reference-CDS membership metadata), and build
  chromosome-complete event, overlap (`_contention`), and relationship stores
  without materialising genome-scale BED12 files in memory.
- **Chromosome sharding & store assembly (`TranslonScorer/shards.py`):**
  `list-event-partitions`, `shard-events` (symlink-only partition views), and
  `assemble-score-store` (streaming SHA-256 provenance + `validate-store` gate),
  alongside DSL2 orchestration modules under `nextflow/`.
- **Streaming & resumable event scoring:** `--batch-rows`, `--batch-chrom`,
  `--resume` checkpointing, and structured progress reporting
  (`--progress`, `--progress-file`).
- **Experimental annotation layer (`TranslonScorer/annotation/`, `translonscorer annotate`):**
  versioned policy bundle loading (`--policy-dir`), event-level derived
  boundary-test caching (`--derived-cache-dir`) with independent measurement /
  derivation / policy versioning, and exploratory benchmark strategies (marked
  experimental in `docs/RELEASE.md`).

**Fixed**

- Cross-batch overlap resolution: `_overlaps_for_event_batch` now resolves
  competitor phases against the full chromosome partition rather than only the
  active batch, establishing measurement-level invariance across `--batch-rows`
  sizes and chromosome sharding.
- Cross-batch splice-context coverage fetching: `_event_coverage_regions`
  extends coverage windows across introns longer than the default flank pad
  when `--context-gtf` is supplied.
- Batch-dependent measurement schema drift: `persist_measurements` buckets rows
  by `feature_family` so family schemas stay identical regardless of batching.
- Minus-strand coordinates, HMM zero-codon bridging, and BAM alignment
  deduplication across overlapping fetch windows.
- Pinned `requires-python = ">=3.11,<3.13"` in `pyproject.toml` (avoiding
  Python 3.13 C-ABI incompatibility with `pysam==0.22.1` / `numpy<2`) and added
  `PyYAML>=6.0,<7` to `requirements.txt`.

**Performance**

- Bounded-memory columnar `validate_store` (replacing Python `set[tuple]`
  accumulators; ~14–17× faster on representative chromosome partitions).
- Streaming 1 MiB chunked SHA-256 hashing and file comparison in `shards.py`.
- Zero-coverage fast paths and single-pass vector/fragment extraction in
  `score_elongation_batch`, plus vectorised gap-run calculations.
- Single-pass max-flank projection and shared coverage sampling across
  `_step_score`, `site_peak_rows`, and termination `dropoff` (with all
  statistical tests and measurement definitions preserved identically).
- Sparse `bw.intervals` reads, cached contig headers, and removal of redundant
  `group_by().sort()` passes in `BigwigSetProvider` / `_score_events_over_provider`.

### Trusted inputs and explicit missing evidence

No scoring metric changes: what changes is which inputs are trusted (P-site
offsets, frame registration, chromosome names, junction reads) and what the
output says when something could not be measured. Part of the move to an
evidence record described in docs/evidence_architecture.md.

**Breaking behaviour changes**

- `score-bams` and `pipeline` default to `--offset-method metagene` (was
  `global`, a flat offset for every read length). Offsets come from reads
  around the annotated start codons of the new `--calibration-gtf`, or,
  without it, from frame consistency over the longest candidate blocks. The
  candidate starts under test are no longer used as calibration truth.
- Read lengths are QC'd per BAM: a length whose reads land out of frame over
  the reference blocks is dropped. A read of a length with no calibrated
  offset is skipped instead of being given the global offset; metagene on
  transcriptome BAMs is an error asking for explicit offsets.
  `build-psite-index` drops uncalibrated (sample, length) pairs instead of
  indexing them at a flat default of 15, and fails when none remain.
- Scoring commands run a frame-registration pre-flight before scoring
  (`--registration {enforce,warn,skip}`, default `enforce`): coverage that is
  clearly periodic in the wrong frame stops the run.
- Every event gets a score row. Events on a chromosome the coverage source
  lacks, and junction events from a source that cannot measure junctions, are
  recorded with the new `unavailable_reason` column instead of being dropped
  or silently scored as zero; an empty coverage result is scored (zero reads)
  instead of skipping the chromosome.
- Coverage-provider read failures raise `ProviderReadError` naming the file
  instead of being swallowed per file.
- BAM junction evidence follows the provider's multimapper policy (unique by
  default) and counts only sense-strand, non-supplementary reads, as coverage
  already did. On the GAPDH cohort BAM this lowers confident spanning reads
  from 2,342 to 352 (GAPDH's processed pseudogenes make most of its reads
  multimappers). The matrix path no longer counts secondary, supplementary
  or antisense reads.

**Added**

- `coverage/registration.py`: per-strand frame-registration check against
  annotated CDS or the longest candidate blocks; result stored as
  `<store>/data_version=<v>/provenance/registration.json`.
- Offset provenance (`provenance/offsets.json`): per-BAM source, whether the
  absolute codon register was calibrated, the offset table and per-length QC.
- Provider `capabilities` and `chromosomes()`; `coverage.base.ProviderReadError`.
- `utils/chrom.py` (one chromosome-name resolver: `1`/`chr1`, `M`/`MT`/`chrM`),
  `io/junctions.py` (one junction-read classifier), `scoring/primitives.py`
  (the scorer's measurement helpers as a public interface).
- `tests/synthetic_riboseq.py`: a deterministic, sub-second Ribo-seq-like
  dataset with known offsets, junctions and a misregistered track, so CI
  exercises the BAM, offset, junction, registration and track paths (35
  real-data tests still skip in CI for want of cohort data).

**Fixed**

- The bigWig and bedGraph providers matched chromosome names exactly, so an
  Ensembl GTF (`12`) against a UCSC track (`chr12`) silently produced no
  coverage for the whole chromosome.
- polars `is_in` called with a same-dtype Series (deprecated) in four places.
- `read_scores` reads stores written before newer columns existed.
- Removed `run_test.sh` (called a command that no longer exists), its
  `test_output/` fixtures and a dead README link; `requirements.txt` (the
  Docker dependency layer) now mirrors `pyproject.toml` and adds `scipy`,
  without which the significance statistics were silently null in the image.

### Scores backed by stored measurements

The score store keeps every run and says which run produced each row, the
translon report separates "not supported" from "could not be tested",
candidates carry their geometric relationships, loci can also be scored on
per-cluster profiles, and every score is backed by stored measurements. Two
scoring defects are fixed, so elongation and termination values change
(thresholds version `v2`). See docs/evidence_architecture.md and
docs/evidence_features.md.

**Breaking behaviour changes**

- Elongation `breadth` is the fraction of codons carrying candidate-frame
  signal (was covered positions over span). With precise P-site assignment
  only one position per codon carries signal, so the old value could not
  exceed 1/3 and well-translated blocks failed the 0.2 gate. Expect many
  elongation calls to move from UNSUPPORTED to SUPPORTED. The old value stays
  in evidence as `covered_nt_fraction`.
- The termination step is measured across the base after the stop codon (was
  the stop codon's last base), so its windows start on codon position 1 and
  the stop codon is the last upstream codon. `term_drop` and the
  frame-resolved termination evidence change; the drop-off window was
  already aligned.
- `ScoreThresholds.version` is `v2`.
- The store is append-only. Each run writes a uniquely named shard, and
  writing an (event, profile group) already present in that data version and
  tier raises `ScoreStoreConflict` instead of overwriting it: score changed
  inputs under a new `--data-version`.
- Report aspect calls have four states — SUPPORTED, AMBIGUOUS, UNSUPPORTED,
  UNTESTABLE — with per-aspect counts (`{aspect}_n_events`, `_n_testable`,
  `_n_supported`, `_n_ambiguous`, `_n_unsupported`), `_supported_frac` and
  `_untestable_reason`. An aspect none of whose events could be measured is
  UNTESTABLE, not UNSUPPORTED; on the pancreas bigWig cohort most former
  UNSUPPORTED aspect labels are untestable. `consequential` leaves untestable
  aspects out of its denominator.
- A report is built from one data version; with several in the store, name
  one with `--data-version`.

**Added**

- Run identity: every score row carries `run_id`, the fingerprint of
  software and method version, thresholds, event set, coverage source, site,
  annotation version and data version (`alignments.provenance.ScoreRunKey`).
  The manifest is `provenance/run-<run_id>.json`.
- `extract` writes `candidate_relationships/` (overlapping in the same or
  another frame, nested in, contains, nearby start, nearby stop within 60 nt)
  and `feature_contention/` to the events directory (`relationships.py`).
  Geometry only: a relationship is not an explanation.
- `--cluster-profiles` on the scoring commands. At each locus, runs are
  clustered on depth-normalised profiles; each accepted cluster is scored on
  the raw sum of its members' profiles as profile group `cluster:<locus>:<k>`
  (`coverage/profile_groups.py`). Membership is stored in `profile_groups/`,
  and the report adds `{aspect}_n_cluster_groups`,
  `_n_cluster_groups_testable` and `_n_cluster_groups_supported`.
- Measurement tables under `<store>/data_version=<v>/measurements/family=<name>/`
  for four families — `boundary_window`, `frame_composition`,
  `junction_reads`, `dropoff_window` — each row stamped with its `run_id`.
  Rows an input cannot provide are kept with `measurable=false` and a reason.
  Families are defined in `scoring/registry.py` (rendered to
  docs/evidence_features.md); `scoring/derived.py` recomputes the scores from
  the stored rows; `io.store.read_measurements` reads them.
- Providers declare a `signal_unit`: `raw_count` (BAM, matrix) or
  `track_units` (bigWig, bedGraph).

### Calls made by a versioned policy, not by the scorer

The scorer now measures and never decides (docs/evidence_architecture.md §5,
§9, §28). Eligibility and calls are made from stored rows by a named,
versioned policy, so a cut-off changes without rescoring and every report
says which policy made its calls. The cut-offs are unchanged: on the pancreas
a15 bigWig store the policy reproduces all 488,888 stored calls and
eligibilities exactly, as it does the committed GAPDH golden.

**Breaking behaviour changes**

- Score rows no longer carry `eligibility`, `call`, `confidence`,
  `map_track_low` or `thresholds_version`; they carry `method_version`.
  `policy.apply_aspect_calls(scores, AspectCallPolicy())` adds `eligibility`,
  `call`, `call_reason` (which branch decided, e.g. `low_breadth`,
  `borderline_step_periodic`, `unavailable`), `map_track_low`, `policy` and
  `policy_version`; `policy.decide` does the same for one scorer output.
  Calls found on rows from older stores are replaced, never trusted.
- `ScoreThresholds` is gone. Measurement parameters are `MeasurementParams`
  (`version`, `step_pseudocount`, `periodicity_min_codons`,
  `codon_test_min_reads`, `codon_test_alpha`, `elong_uniformity_min_codons`);
  cut-offs are `AspectCallPolicy`. Scoring functions and workflows take
  `params=` instead of `thr=`; `report_workflow` and `pipeline_workflow` take
  `aspect_policy=`. The run manifest records `measurement_params` instead of
  `thresholds`.
- The report adds `aspect_policy` and `aspect_policy_version` to every row;
  `compose_report` refuses score rows without calls.
- The lens batteries and the `confidence` column are removed
  (`scoring/attribution.py`, with its neighbour-attribution helpers, which
  were used only by tests). The report no longer has `{aspect}_confidence`,
  and `tier_confidence` is the supported fraction of the testable chain
  aspects, unweighted.

### Each aspect at its own site, and a directional frame test

Measurement method `v3`. Initiation is read at the P-site and elongation and
termination at the A-site, count-based tests run on counts only, and the
elongation frame test is directional.

**Breaking behaviour changes**

- Providers are asked for P-site coverage and the scorer derives the A-site
  one codon 3' along the transcript (`scoring.run.ASPECT_SITE`,
  `site_coverage`). Initiation reads the P-site, so an initiating ribosome
  sits on the start codon; elongation and termination read the A-site, so a
  terminating ribosome sits on the stop codon. Previously every aspect read
  whichever site the input supplied — A-site for BAM and matrix by default,
  which put the start-codon peak one codon into the leader. `score-bams`,
  `score-matrix` and `pipeline` drop `--site`; `score-bigwig` and `pipeline`
  take `--track-site {P,A}` (default `P`) for the site a track records.
  Measurement rows carry `site`, and `boundary_window`, `frame_composition` and
  `dropoff_window` are version 2.
- Elongation evidence drops `frame_chisq_p`, a goodness-of-fit test against
  uniform frames that called signal concentrated in an alternative frame
  significant. `derived.frame_fractions` adds `candidate_vs_best_decoy_p`, a
  one-sided binomial test that the candidate frame out-reads the stronger
  alternative frame, computed from stored frame counts.
- Count-based tests run on raw counts only (docs/evidence_architecture.md §7).
  On bigWig and bedGraph track units `cif_significance` is null and
  `count_statistics_unavailable` is `non_count_units`; rank-based and
  descriptive statistics are kept.

**Changed**

- Intron lookups for splice-aware flanks are built once per chromosome and
  strand instead of on every flank (about 5x faster per start event with a
  context GTF).
- The per-codon frame test is one vectorised binomial call per block (same
  p-values as `scipy.stats.binomtest`).

### Elongating-assay evidence: shape, local frames, bleed inputs and peaks

Measurement method `v4`. More of what the design asks of elongating (CHX)
Ribo-seq is measured and stored, each as a measurement family or a view over
one (docs/evidence_architecture.md §16–§18, §20; docs/evidence_features.md).
No call changes: the aspect-call policy reads none of it.

**Added**

- `boundary_window` version 3: per window, codons with candidate-frame
  signal, the top and top-three codon signal, the longest empty run and the
  sum of squared codon signal.
- `frame_composition` version 3: signal in the top 5% of codons and codons in
  long empty runs (`MeasurementParams.long_gap_codons`, 10) on `whole` rows;
  on `contended` rows, the number of competing candidates and how many sit in
  each alternative frame (bleed inputs).
- `frame_windows` family: candidate and alternative-frame signal in
  consecutive 20-codon windows along each block
  (`MeasurementParams.frame_window_codons`), stored as lists.
- `site_peak` family, on start codons (P-site) and stop codons (A-site): the
  candidate codon's signal and its three positions, the local background,
  the candidate's rank, the distance to the window's highest codon and that
  peak's width, at 9, 18, 30 and 60 nt either side.
- Views in `scoring/derived.py`: `boundary_profile` (candidate-frame
  fraction, frame entropy, best decoy and its directional test, codon
  breadth, top-codon shares, dispersion per window),
  `log_candidate_frame_density_change` in `boundary_density_change` (does
  density change in the candidate's frame, not merely in total),
  `readthrough` (candidate-frame persistence past a stop),
  `local_frame_stability`, `top_5_percent_codons_fraction` and
  `fraction_body_in_long_gaps` in `codon_breadth`, `bleed_baseline` (per
  profile group, alternative-frame bleed among the most candidate-dominant
  blocks), `group_consistency` (per event, agreement across profile groups)
  and `site_peak_enrichment`.

### Fixed

- Start-codon offset calibration took each read length's P-site offset from a
  bare maximum, which on thin data can land a codon off (GAPDH cohort BAM:
  29 nt at 9 while 28 and 30 nt peaked clearly at 12). The frame now comes
  from the reference blocks and the codon register is kept only when the
  start-codon peak beats the next in-frame candidate (one-sided binomial,
  `OffsetParams.register_alpha`); otherwise it follows the nearest clearly
  resolved lengths. `offsets.json` records the register per length.
- Three real runtime bugs surfaced by making `mypy` fatal:
  - `assemble.py` called `DataFrame.take`, removed in polars 1.x (and with no
    `DataFrame.gather` replacement — only `Series` has one), so every ILP
    `assemble` solve raised `AttributeError`. Row selection by positional index
    is `df[indices]`.
  - `file_handlers/sparse_parquet._parse_read_id` and
    `io/matrix._parse_read_id` passed pysam's `Optional[str]` `query_name`
    straight into `re.search`, raising `TypeError` on an unnamed record. They
    are now None-in/None-out: a record with no name has no read id.
  - `io/bam.readbam` keyed its per-qname count dict on `aln.query_name` without
    checking for None, so an unnamed record would key the dict on `None`.
- `matrix/qc` used `LazyFrame.collect(streaming=True)`, deprecated since
  polars 1.25 in favour of `engine="streaming"`. It still ran on the pinned
  1.36.1 (with a `DeprecationWarning`), so this was not a live failure — it
  would have become one on the polars release that removes the keyword.
- `utils/logging.log_error` typed `exception_type` as `Optional`, which would
  mean `None(message)`; it is never None.
- Partitions with no BAM now fail at discovery with the directory named
  (`io/matrix.require_bam`) instead of passing `None` into pysam and failing
  further down with a message that did not say which partition was empty.

### Changed

- **`mypy` is now fatal in CI** (229 errors → 0). Where a third-party stub is
  genuinely wider than the runtime — polars scalar aggregates typed as
  `int | float | Decimal | date | time | ... | None`, pysam's `Optional`
  `reference_end`/`query_name` — narrowing goes through the new
  `TranslonScorer/utils/narrow.py` (`as_int`, `as_float`, `opt_float`,
  `require`) rather than scattered `# type: ignore`, so a real error on those
  lines is not silenced later.
- Dropped an unreachable polars <1.0 `scan_csv(dtypes=...)` fallback
  (`schema_overrides` is the 1.x spelling; polars is pinned `==1.36.1`).

### Known limitations

- **The matrix path is not validated on real partitions.** `build-psite-index`
  and `score-matrix` follow the same contracts as the BAM and bigWig paths but
  have only been run on synthetic partitions since the offset, junction and
  measurement changes above. This is a deferred requirement before any release
  that claims matrix support; docs/evidence_architecture.md §39 lists what
  discharges it.

## [0.3.1] - 2026-09-07

**First published release.** Every prior release run failed before reaching
PyPI: `pyproject.toml` declared `name = "TranslonScorer"`, so the wheel was
built as `TranslonScorer-*.whl` and PyPI rejected it with a 400 ("should
contain the normalized project name") — after a fully green build, because
`twine check` does not catch a non-normalised wheel filename. The name was
corrected in 88adeb8; this release adds a CI assertion on the dist filenames
so the failure mode cannot recur, and is the first tag cut after the fix.
Trusted Publishing itself was never the problem — the v0.3.0 run
authenticated successfully and failed only on the filename.


### Added

- init/term boundary events now carry frame-resolved evidence alongside the
  unchanged depth-only `init_rise`/`term_drop` headline: per flank length
  (9/18/30/60), both sides of the boundary — periodicity (frame-0 share),
  uniformity (peakiness and a new Gini coefficient, `signature.gini`),
  breadth (fraction of codons with any signal), and a one-sided Mann-Whitney
  significance test on the periodicity change (`aspects._periodicity_significance`,
  scipy optional/lazy-imported, inspired by RiboCode's use of a nonparametric
  periodicity test but not a reproduction of it). All evidence-only (`evidence`
  JSON, `boundary_axes_by_flank`), except one narrow case: in the existing
  borderline band (`0 < consensus_rise < threshold`), a periodicity
  significance test passing at enough flank lengths now resolves the call
  from AMBIGUOUS to SUPPORTED (`ScoreThresholds.periodicity_significance_alpha`/
  `periodicity_min_agree_frac`), recorded via
  `evidence["periodicity_resolved_ambiguous"]` so the upgrade is auditable.
  Cannot flip an event that was already SUPPORTED/UNSUPPORTED by depth alone.
- `cif` and `n_codons` (the codon count CIF was actually computed over) are
  now first-class columns on the score record, not evidence-JSON-only —
  needed so translon-level composition can weight by codon count.
- `report.compose_block_detail`: per-block CIF, preserved exactly, one row
  per (feature_id, event_id) elongation block — the un-collapsed data behind
  the new `elongation_cif_approx` composite below.
- `compose_report`'s per-translon output gains `elongation_cif_approx`, a
  codon-count-weighted (not read-weighted) mean of per-block CIF. Labelled
  "approx" deliberately: the real translon-level CIF needs codons
  concatenated across blocks in transcript order (crossing the intron),
  which is the deferred isoform/transcript-projection work.

### Fixed

- Mappability-track annotation (`map_track_mean`/`map_track_low`) no longer
  treats a position absent from the mappability bigwig (wrong chrom name,
  off-contig, an assembly gap) the same as a confirmed 0.0. `_map_track_for_chrom`
  now reads via `BigwigSetProvider.coverage(..., include_zero=True)`, which
  keeps explicit zeros distinguishable from true gaps; an event whose window
  has no known value anywhere now gets `map_track_mean=None`/
  `map_track_low=None` instead of being scored as low-mappability by default.
  Still diagnostic-only — never affects eligibility/call.
- `BamSetProvider.junction_support()` no longer crashes on real cohorts.
  Junction IDs are a deterministic hash and roughly half exceed signed
  Int64; `pl.DataFrame(rows)` infers a column's dtype from only its first
  ~100 rows, so a small early sample followed by one later large ID raised
  a `ComputeError` instead of just mis-typing. Fixed by building each
  column as a plain Python list and passing the target schema explicitly
  (`_junction_rows_to_df`), bypassing that row-sampling inference.
- `build_locus_profiles_zarr`'s A-site placement was strand-naive
  (`start + offset` for both strands). Minus-strand reads' 5' end is
  genomically `stop - 1`, not `start` — the old formula anchored a
  reverse-strand read at its 3' end and walked the offset the wrong
  direction, destroying its frame assignment. Fixed via `_a_site_positions`.
- Event partitions with differing inferred integer widths no longer break
  concatenation. Polars infers a large integer ID column as Int128 in one
  chromosome's parquet and UInt64 in another (depending on the values that
  chromosome happens to hold), so reading the event store back could fail
  outright or silently push every downstream join onto Polars' much slower
  Int128 path. `_read_event_subdir` now normalises each partition to the
  first partition's schema, pinning the declared UInt64 width for
  `event_id`/`other_event_id`/`junction_id`.

### Changed

- **Release machinery consolidated to one gate and one release path.** Four
  overlapping workflows became two. `ci.yml` is now the single definition of
  "does this pass" (lint, typecheck, test, build) and `release.yml` *calls*
  it via `workflow_call`, so a tagged release re-runs the identical gate
  rather than a drifting copy. `ruff`/`black` are enforced in CI for the
  first time — they were defined in the Makefile but run by no workflow.
- **Container tags now have one owner each.** `docker-latest.yml` and
  `publish-translonscorer.yml` both pushed `:latest` on every push to `main`,
  one of them with no test gate at all, racing for the same tag; both are
  deleted. `:latest`, `:vX.Y.Z` and `:X.Y` are written only by `release.yml`
  and mean *the most recent release*; `ci.yml` publishes `:main` and
  `:sha-<short>` for the tip of `main`, gated on lint+test. Consumers
  pinning `ghcr.io/jackcurragh/translonscorer:latest` (the riboseq Nextflow
  modules) now follow releases instead of every commit — pin `:main` for the
  previous behaviour.
- `black`/`ruff`/`mypy` targeted Python 3.10 while `requires-python` is
  `>=3.11`; aligned to 3.11.
- The `Makefile` runs every target through one `$(PYTHON)` (default
  `python3`) using `-m` module invocation, so targets no longer fail with
  "command not found" when tools are not on `PATH`
  (`make test PYTHON=.venv/bin/python`). The TestPyPI `release-test` target
  is replaced by `make preflight`, which mirrors CI's build job; TestPyPI
  exercises neither OIDC nor the trusted-publisher binding, so it could
  never rehearse the real path.

## [0.3.0] - 2026-08-09

**Contains breaking changes.** `score-matrix --ref-offset` and the FrameRollup
scoring path are gone, and twelve CLI commands moved under `research`/`legacy`
groups. Pre-1.0, so these land in a minor bump; see Removed/Changed below.

### The output contract

Because the score store feeds downstream annotation work, the output schema is
treated as a public contract from this release on. One row per
`(event_id, aspect)`, with exactly **one headline metric per row** carried in
`metric` and named by `metric_name`. Secondary statistics live in the
`evidence` JSON blob. The four headline metrics are unchanged from 0.2.0:

| aspect | `metric_name` | meaning | scale |
| --- | --- | --- | --- |
| init | `init_rise` | consensus log2 fold-change, body / outer flank, over flanks (9, 18, 30, 60) | log2, unbounded |
| term | `term_drop` | consensus log2 fold-change, body / UTR; positive = drop | log2, unbounded |
| elongation | `elong_in_frame` | frame-0 share over *uncontended* positions, falling back to all positions | [0, 1] |
| junction | `junc_confident_spanning` | confident spanning-read support | count |

Metrics are on **different scales**; a consumer must switch on `metric_name`
before comparing or thresholding. This was already true and is now written down.

### Added
- **Translation signature scores** from Chothani et al., *Molecular Cell* (2022),
  as `TranslonScorer/scoring/signature.py`: PIF, CIF and ribosome drop-off, as
  pure transforms over a signal vector.
- **`cif`** in the `evidence` blob of every elongation row. Null when the span
  is not a whole number of codons.
- **`dropoff`** in the `evidence` blob of every termination row. It rides on
  termination rather than elongation because it needs positions past the ORF
  end, which is where the splice-aware flank machinery already lives. Null when
  the 33-nt window runs off the contig.
- `tests/reference_signature.py`, a deliberately unrefactored transliteration of
  the published R, used as an independent oracle. Never imported by product code.
- Evidence-blob agreement tests. `_assert_identical` compares only
  `metric`/`call`/`eligibility`, so everything in `evidence` was previously
  pinned by no test at all; the batched and scalar scorers are now diffed field
  by field across both fixtures.

### Removed
- **Flat-offset matrix coverage.** `score-matrix --ref-offset` is gone and
  `--psite-index` is now **required** (likewise in `pipeline` matrix mode).
  A single offset applied across all read lengths smears the P-site across
  frames and pinned `elong_in_frame` to the ~0.33 random floor, so the mode's
  only behaviour was to produce noise that looked like a score.
- **The FrameRollup *scoring* path.** `score-matrix --gtf`, `pipeline
  --cds-gtf/--cds-bigbed`, `workflows.score_matrix_rollup_workflow` and
  `scoring.run.score_elongation_from_rollup` are removed. It got offsets right
  but ran as a separate transcript-coordinate pipeline that never went through
  `_score_events_over_provider`: elongation only, `--context-gtf` and
  `--mappability-bigwig` ignored, `identifiability`/`breadth` hardcoded. The
  P-site index delivers the same offset accuracy for every event type through
  the shared scorer.
  The FrameRollup **utilities** (`build_frame_rollup`, `calibrate_offsets`,
  `score_frame_rollup`) are unchanged and still used by `build-psite-index`
  and the QC/figure scripts.

- **The second scorer.** `scoring.run.score_events_vectorised` is renamed to
  `score_events` and is now the only scorer in product code. The scalar
  implementation — which carried a "must reproduce this" docstring and so was a
  standing hand-sync drift risk — moved to `tests/reference_scorer.py` as
  `score_events_scalar`, where it stays useful as an independent oracle the
  shipped scorer is diffed against on every run.

### Changed
- **CLI surface: 27 top-level commands → 15 + 2 groups.** Nothing is deleted or
  deprecated; twelve commands moved under two groups so the top level reads as
  the product:
  - `research` — `score-compare-frame`, `score-compare-existing`,
    `compare-profiles`, `compare-frame-methods`, `frame-disambiguation`,
    `compare-read-assignment`, `validate-panel`, `export-rdg-flux`
  - `legacy` — `plot`, `orfs-import`, `assemble`, `map-orfs`

  Invoke as `translonscorer research compare-profiles …`. Scripts calling these
  at the top level need the group name inserted.
- `MatrixProvider` now requires `psite_index_dir` and raises if it is missing,
  rather than silently defaulting to the flat offset.
- Matrix and BAM/bigWig remain two first-class coverage strategies that differ
  only at `provider.coverage()`; everything downstream is one shared path.
- **`score_events` signature**: coverage is now a `cov_df` DataFrame
  (`pos`, `count`), matching what providers return. The old scalar took a
  `{pos: count}` dict; that shape survives only in the test reference.
- The GAPDH golden test now runs the **shipped** scorer. It previously ran the
  scalar reference, so the product was only validated against the golden
  transitively via the scalar≡vectorised comparison.

### Fixed
- `_flank_positions` returned ascending genomic order on the minus strand,
  making the non-splice-aware fallback the exact reverse of the splice-aware
  path for every minus-strand flank. **No score changed** — the only consumer
  was `_codon_levels`, which bins in 3s and takes median/max/total, and every
  flank length in use is a multiple of 3, so the bin set was identical either
  way. Fixed because the next order-sensitive consumer would have read every
  minus-strand window backwards; `dropoff` is that consumer.

### Notes for consumers
- **PIF was already being emitted, under another name.** The existing
  `overall_in_frame` evidence field is exactly Chothani PIF
  (`sum(psites[seq(1,n,3)]) / sum(psites)`). No new field was added for it. The
  headline `elong_in_frame` is *not* PIF: it is the same ratio restricted to
  positions not contended by an overlapping event in a different frame. The two
  differ exactly where events overlap.
- **`term_drop` and `dropoff` both mean "signal falls after the stop" and are
  not interchangeable.** `term_drop` is an unbounded multi-flank consensus log2
  fold-change over all positions, flanks out to 60 nt. `dropoff` is a bounded
  [0,1] ratio over a fixed 33-nt window using frame-0 positions only. Neither
  supersedes the other; report which one you used.
- **CIF reproduces two quirks of the published R deliberately.** Its threshold
  is the literal `33.33`, not `100/3`, so a codon with exactly equal signal in
  all three frames counts as frame-0 dominant. Its denominator is *every* codon
  including zero-signal ones, so uncovered codons lower the score rather than
  being excluded. Both are pinned by tests; changing either would silently move
  every CIF value away from the published definition.
- **Drop-off assumes the translon span includes its stop codon**, since the
  window is frame-locked so index 17 is the terminal stop nucleotide. If an
  upstream annotation excludes the stop, every value is 3 nt out of register —
  worth checking per source. Verified against
  `translon_db/translons.sqlite` (8,852,481 rows): 99.9% have
  `terminal_codon_class = 'stop'` and 100.0% have `length_mod3 = 0`, so it
  holds there. `reference_cds` carries both conventions explicitly (`bed_*`
  stop-included, `stop_excluded_*`) plus a `reference_stop_policy` column.
- **Not yet validated against published Chothani values.** These agree with the
  R *formulas* (fuzz-tested against the transliteration); they have not been
  compared to numbers from the original pipeline on real data.

## [0.2.0] - 2026-06-26

### Added
- **FrameRollup scoring path** (`matrix_rollup.py`): reads projected to
  transcriptome coordinates, `phase0 = tx_pos % 3` stored offset-free.
  `build_frame_rollup` replaces the flat-offset genomic scan for elongation
  scoring.
- **`calibrate_offsets(target_frame=0)`**: per-(sample, length) P-site offset
  calibration that correctly finds offsets mapping in-frame reads to frame 0.
  Fixes the root cause of the ~33% random-floor periodicity on mixed-protocol
  cohorts. Optimised: evaluates 3 mod-3 classes instead of 9 raw offsets.
- **`score_frame_rollup`**: fully vectorised Polars implementation (join +
  pivot) replacing the Python dict accumulation loop.
- **`prevalence_from_rollup`**: per-feature sample-axis prevalence (FR5) — 
  fraction of samples showing in-frame periodicity above threshold. Pure Polars.
- **`score_elongation_from_rollup`** (`scoring/run.py`): maps feature-level
  FrameRollup scores to per-event elongation evidence in the standard schema.
- **`score_matrix_rollup_workflow`** (`workflows.py`): end-to-end FrameRollup
  scoring pipeline wired for use from the CLI.
- **`build_coverage_index`**: full `(sample, feature_id, tx_pos, length) →
  count` primary substrate (FR6) for per-translon read profiles and clustering.
  Shares `_fr_worker_init` / `_ci_worker` parallelism with `build_frame_rollup`.
- **`profile_from_index`**: aggregate CoverageIndex to `(feature_id, tx_pos) →
  count` with optional per-sample and per-length filters and normalisation.
- **`score-matrix --gtf`** CLI option: pass a GTF to activate the FrameRollup
  path with calibrated offsets; legacy flat-offset path retained as fallback.
- FR3 positive-control gate test: canonical GAPDH CDS scores SUPPORTED via
  FrameRollup. 25 tests in `tests/test_frame_rollup.py` (all green).

### Fixed
- Matrix elongation frame scoring was at the random 33% floor for mixed-protocol
  cohorts. Flat `ref_offset=15` applied to samples with calibrated offsets in
  different mod-3 classes (12, 13, 14) averages to 1/3. Fixed by
  `build_frame_rollup` + `calibrate_offsets(target_frame=0)`.

## [0.1.1]

- Initial alpha: CLI for scoring translational events from Ribo-seq data.
