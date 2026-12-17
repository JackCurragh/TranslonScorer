# Comprehensive-catalog aggregate review workflow

This workflow evaluates every feature in the TransCODE GENCODE v45
comprehensive catalog against the Human Body Map and RiboCrypt aggregate
BigWig pairs.  It is a review workflow: it produces measurements and
strata for visual inspection, not a feature-level translated/not-translated
call set.

## Inputs

Download or register local immutable copies from:

`https://ftp.ebi.ac.uk/pub/databases/ensembl/riboseq/TransCODE_GENCODEv45_riboseqORF_catalog/hg38/`

Required files:

- `TransCODE_GENCODE_v45_RiboSeqORFs_TransCODE_GENCODEv45_RiboseqORF_catalog_comprehensive.bigBed`
- `TransCODE_GENCODE_v45_RiboSeqORFs_Human_BodyMap_all_forward.bigWig`
- `TransCODE_GENCODE_v45_RiboSeqORFs_Human_BodyMap_all_reverse.bigWig`
- `TransCODE_GENCODE_v45_RiboSeqORFs_RiboCrypt_all_forward_unique.bigWig`
- `TransCODE_GENCODE_v45_RiboSeqORFs_RiboCrypt_all_reverse_unique.bigWig`

Also supply a coordinate-compatible GTF for transcript context and an hg38
mappability BigWig.  The GTF is context only for BigBed features; the BigBed
is the candidate coordinate authority.

## Run

From the `translonscorer` repository:

```bash
export TRANSLONSCORER_PYTHON="$PWD/.venv/bin/python"  # omit if python3 is already the active environment
scripts/run_comprehensive_aggregate_review.sh \
  /path/to/output \
  /path/to/catalog_comprehensive.bigBed \
  /path/to/bodymap_forward.bigWig \
  /path/to/bodymap_reverse.bigWig \
  /path/to/ribocrypt_forward_unique.bigWig \
  /path/to/ribocrypt_reverse_unique.bigWig \
  /path/to/gencode.annotation.gtf \
  /path/to/hg38_mappability.bigWig \
  /path/to/catalog_primary.bigBed
```

The driver runs `extract-events` once, then runs `score-bigwig` twice against
the same event tree.  It sets `--registration skip` for this current
visual-review iteration.  BigWig junction rows are preserved with
`provider_cannot_measure`; they are not evidence against the feature.

The driver refuses to append to an existing output directory.  Use a fresh,
versioned output location for every rerun.

## Outputs and review order

`analysis/feature_event_metrics_long.parquet` is the canonical analysis export:
one row per `feature_id × event_id × dataset`.  Never replace it with a single
feature score during review.

For CSV-oriented tools, the same rows are also emitted separately as
`analysis/feature_event_scores_human_bodymap.csv` and
`analysis/feature_event_scores_ribocrypt.csv`. Each row is an event linked to
one catalogue feature: a feature with multiple body blocks, start/stop events,
or junction events therefore has multiple rows. The `metric`, `n_reads`,
`map_track_mean`, `aspect`, `role`, and `rank` columns retain the granular
measurement context needed to interpret each score.

`analysis/feature_metric_divergence_between_aggregates.csv` has one row per
feature, ordered by its largest absolute score difference between the two
aggregates. The row identifies the event that drove the difference, preserves
the two measurements and read depths, and includes aspect-specific maxima.
Boundary and elongation metrics have different units, so compare rows within an
`aspect` rather than interpreting the global rank as a cross-aspect confidence
scale.

`analysis/feature_support_classes_three_goals.csv` has one row per feature and
calls the three assessable translation goals (`init`, `elongation`, `term`) in
each aggregate with the versioned `aspect_calls v2` policy. Its
`support_class_*` fields explicitly give `0_of_3` through `3_of_3` goals
supported. `UNTESTABLE` remains distinct in the accompanying per-aspect call
and count columns; it is not folded into unsupported. The
`ultra_high_confidence_both_aggregates` flag requires 3/3 goals supported in
both independent aggregates. This is a reproducible review label, not a frozen
biological annotation decision.

All feature-level and event-level CSV exports include `in_primary_catalog`,
derived from the supplied primary BigBed catalogue.

`analysis/review_low_body_both_aggregates.tsv` contains features with adequate
depth and mappability but low periodicity in every body block in both
aggregates.  These are candidates for weak/implausible-complete-feature visual
review, not automatic removal.

`analysis/review_multiblock_discordance_both_aggregates.tsv` contains features
with both a high periodic block and a deep low periodic block in both datasets.
These are the primary geometry, splice-path, competitor-attribution, and
localisation review stratum.  It retains every elongation block for each
flagged feature, so filter by `feature_id` when choosing visual examples.

The thresholds are command-line parameters in
`summarize_comprehensive_aggregate_review.py`; they define a reproducible
sampling stratum and are not annotation-policy thresholds.
