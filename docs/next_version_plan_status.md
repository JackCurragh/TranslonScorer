# TranslonScorer next-version plan status

This is the implementation status of the development plan supplied with the
next-version design discussion. It records the orchestration decision made
during review: workflow lifecycle, caching, retries, and resume belong to
Nextflow; TranslonScorer exposes scientific provenance, optional progress, and
atomic data products without implementing a second workflow engine.

| Work package | Status | Evidence or remaining gate |
| --- | --- | --- |
| Run/execution contract | Re-scoped | No shared lifecycle manifest. Existing score provenance and the opt-in BigWig checkpoint are retained; Nextflow remains the orchestration boundary. The supplied plan explicitly keeps Nextflow changes out of scope. |
| Unified progress and logging | Implemented | `ProgressReporter`, stderr logging, buffered JSONL mode, throttling, explicit failed-phase events, `--progress off`; extraction, scoring, preparation, reporting, `profiles`, `index-from-bam`, and `features` are covered while retaining the legacy feature switch. A 200k-event comparison measured JSONL overhead at 0.61% (13.69 s versus 13.77 s) with 202 coarse records. Report, consequentiality, and competition-explanation outputs also use atomic renames without `fsync`. |
| Complete event-set boundary | Implemented | `--feature-set DIR` validates canonical `translons.parquet` and `blocks.parquet`, including vectorized rank continuity, strand-consistent transcription order, non-overlap, and block envelopes; event, membership, overlap, and relationship stores are written together, with workflow-level equivalence coverage against both GTF- and BED12-derived stores. |
| BigWig streaming/resume | Implemented and benchmarked | Atomic shard writes, bounded row batches, functional one-partition `--batch-chrom` mode, opt-in checkpoint resume that records and verifies all published score/measurement/profile artifacts before skipping, partial-shard recovery, and a verified 50M-event run. |
| BAM and matrix streaming | Implemented locally | Shared bounded event-batch runner, initiation-assay batching, synthetic batch-equivalence tests, and actual on-disk P-site-index MatrixProvider comparisons. The reproducible `scripts/benchmark_matrix_workflow.py` harness now compares streaming and whole-run modes; a deterministic index fixture produced 43 scores and 250 measurements in both modes with identical score rows and clean validation. A real 68 MB transcriptome BAM with its matching RiboMetric annotation also passed end to end: 43 scores, 250 measurements across seven families, provenance-complete `validate-store`, and a report with exact-CIF columns at 352 MB peak RSS. Real `--batch-chrom` output matched the bounded-row output for all 43 scores and 19 CIF fragments. The bundled genome BAM also exercised metagene calibration: 636 scores, 3,470 measurements, clean validation, and 293 MB peak RSS. These are provider/algorithm smoke gates; production-scale BAM and real matrix-cohort validation remain outstanding. |
| Matrix preparation and retained utilities | Mostly implemented | Preparation commands and retained utilities remain supported; phase-level progress is present, and `build-cache` now reports post-phase Parquet-shard counters without instrumenting read-level loops. A representative matrix cohort is still required. |
| Competition and observability | Implemented locally | Attribution explanation, competition provenance statuses, relationship-reference validation, and scientific `complete_with_warnings` provenance for missing/invalid competition are present. Full real-data competition review remains separate. |
| Legacy CLI surface | Implemented | `process-bam` is under `legacy`; the top-level alias remains with a deprecation warning. Other public commands remain. |
| Tests and benchmarks | Core gates passed | Full suite: 606 passed, 28 skipped. Synthetic 50M gate: 50M rows, 50k shards, 13,470 events/s, ~1.03 GiB RSS. Reproducible BigWig, BAM, and matrix harnesses now record runtime, RSS, shards, rows, and read-only validation; the matrix harness also compares streaming against whole-run score rows. A compatible human transcriptome BAM smoke passed with 43 scores and 250 measurements at 352 MB peak RSS; matching three-transcript BigWig validation also passed. The BigWig harness completed a real mm39 100k-event subset with 100,000 scores, 1,002,647 measurements, and no validation errors. At 1k-row batches it measured ~50 s scoring and 449 MB peak RSS; 10k-row batches used 1.58 GB. Against the retained non-streaming path, scientific score values matched after excluding run identity: 41.28 s / 5.996 GB versus 54.08 s / 449 MB. A full local pancreas compatibility run also produced 799,675 scores and 5,008,486 measurements with validation passing; its 5.06 GB peak is tracked separately because the legacy input uses Int128 relationship IDs. The event-streaming harness now also compares progress overhead, CLI coverage verifies that `--batch-chrom` selects partition mode rather than becoming a no-op, the GTF/GFF3 source boundary (including multi-parent GFF3) has direct coverage, and the suite enforces CLI stdout/stderr separation. |
| Release type checking | Verified | `uv run mypy TranslonScorer` passes with no errors; CI already runs mypy as a fatal gate. A current-tree isolated build produced normalized `translonscorer-0.3.1` sdist/wheel artifacts and `twine check` passed both. The remaining skipped contract tests still require a real matrix cohort. |

## Remaining work and gates

The local implementation is not the same thing as completion of every plan
acceptance criterion. The remaining work is deliberately separated here so it
is not mistaken for a missing shared execution contract:

1. **Representative matrix run.** Supply a non-empty, representative sparse
   matrix cohort; run `build-psite-index` (including calibration), score the
   complete matrix with `score-matrix`, and compare the resulting evidence
   against a compatible BAM run. The current on-disk P-site-index tests prove
   the query and batching path, but cannot prove cohort-scale behavior.
2. **Production-scale provider benchmarks.** A real transcriptome BAM smoke
   now passes end to end (43 scores, 250 measurements, 352 MB peak RSS), but
   it uses an explicit global offset and a small 1,000-entry annotation. A
   and a genome-BAM metagene-calibration smoke now pass, but a calibrated
   production-scale BAM benchmark is still required. A full local
   pancreas BigWig scoring run completed 799,675 events and wrote 5,008,486 measurements
   across 27 score and 161 measurement shards; read-only validation passed.
   It took 540.8 s at 50k-row batches and peaked at 5.06 GB RSS. The high
   memory is attributable to the legacy Int128 relationship encoding in that
   input and is being treated as a compatibility result, not as the bounded
   production target. A comparable real BAM benchmark remains outstanding.
3. **Real competition review.** The local pancreas event store has now been
   exercised with both commands. `explain-competition` produced 369,794
   feature rows; 271,996 were `SHARED_EVENT_SUPPORT`, 66,042 were
   `ATTRIBUTION_UNRESOLVED`, and 31,756 were `UNIQUE_EVENT_SUPPORT`. The
   corresponding legacy score store fails `validate-store` honestly because
   it has no `run_id` columns/provenance and no persisted relationship tables;
   this is evidence that the old store cannot be treated as a fully validated
   next-version artifact, not a reason to weaken the validator. A fresh
   next-version run with committed provenance and measurements is still
   required to close this gate.
4. **Nextflow integration compatibility.** The existing
   both `ensembl-genes-nf` and `ensembl-genes-nf-feature` wrappers still invoke
   the removed `translonscorer all` command (and legacy flags such as
   `--output`), so their tasks cannot currently run against this checkout. The
   wrappers must either be updated to the supported
   `extract-events`/`score-bigwig`/`report` sequence, or explicitly pinned to a
   compatible TranslonScorer release. Once that
   compatibility decision is made, exercise both the full end-to-end process
   and representative subcommands through Nextflow, confirming that Nextflow
   remains the owner of task caching/resume and that optional JSONL progress
   does not contaminate task stdout. This requires the external pipeline
   checkout and is not a TranslonScorer code change under the current scope.

The shared lifecycle manifest is **not** a remaining implementation task: it
was intentionally rejected as a second orchestration layer. Nextflow owns
workflow lifecycle, caching, retries, and resume; TranslonScorer owns only
scientific provenance, optional low-overhead progress, atomic outputs, and its
narrow BigWig recovery checkpoint.

## Adjacent product backlog surfaced by the audit

These items are real unresolved work in the wider TranslonScorer design, but
they are not silently counted as completed next-version streaming/progress work:

- BAM and matrix mappability ledgers are now implemented as opt-in diagnostic
  sweeps. Matrix mappability delegates to partition `unique_reads.*.bam`
  files and is therefore sequence/alignment-level, not abundance-weighted by
  sample; normal scoring does not scan BAMs or P-site shards.
- Exact feature-level CIF now has a bounded report-stage implementation: scoring
  emits one compact per-block fragment (up to four leading and two trailing
  nucleotides plus codon summaries for each phase), and report composition joins
  complete ranked fragments through `feature_event.rank`. It handles shared
  events whose rank differs across isoforms without duplicating coverage work.
  Remaining validation is scientific: confirm feature membership, first-block
  phase, and provider strand/offset semantics on a representative production
  cohort before using the result as a headline call.
- Decide and implement the multiscale summary/reference-distribution policy for
  threshold calibration on real providers.
- Revisit codon continuity across exon/block boundaries and the competition
  grouping model described in `docs/open_questions.md`.
- Seven cohort-independent alignment/count contract tests are now active. The
  remaining 22 skips are genuinely cohort-dependent; unskip them once a real
  matrix cohort is available. Python support is currently intentionally
  unbounded above at the package level (`>=3.11`); CI verifies 3.11 and 3.12,
  and an upper bound should be added only in response to a demonstrated
  dependency/runtime incompatibility.
- Both the ordinary CI gate and the stricter
  `mypy --check-untyped-defs TranslonScorer` run pass with no errors. The
  legacy handlers were brought up to date with current Polars APIs while
  preserving their existing behavior.

The first two are scientific/product decisions rather than orchestration
features; they should not be “solved” by adding more lifecycle metadata or
per-event logging.
