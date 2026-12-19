# TranslonScorer Nextflow workflow

This is a thin execution layer around the TranslonScorer CLI.  Nextflow owns
task scheduling, caching, retries, resource reporting, and publication;
TranslonScorer owns event extraction, scoring, shard assembly, validation, and
annotation decisions.

The workflow has four explicit entry points, selected with `--entry` because
the strict Nextflow parser does not support `-entry`:

```bash
nextflow run main.nf --entry CHECK --manifest inputs.tsv --outdir results
nextflow run main.nf --entry BUILD --manifest candidates.tsv --outdir results
nextflow run main.nf --entry SCORE --manifest profiles.tsv --outdir results
nextflow run main.nf --entry ANNOTATE --manifest annotations.tsv --outdir results
```

`CHECK` validates paths and writes resolved input/checksum tables. `BUILD`
extracts events once per candidate set (`translonscorer events extract`) and then
scores them. `SCORE` reuses existing event stores (`translonscorer score --partition`).
`ANNOTATE` calls `translonscorer annotate run` against an existing event/score-store pair.

`BUILD` and `SCORE` shard scoring by event-store partition. Each task creates a
local one-partition event view, writes an isolated score store, and the
TranslonScorer assembly command creates the canonical store only after all
shards complete. The assembly is validated against the complete event store.
`BUILD` retains the complete event relationships needed by later annotation.
`ANNOTATE` remains one call to the existing annotation interface over a
complete event/score-store pair; no new policy execution architecture is
introduced here.

The first-column manifest is TSV. `SCORE` requires:

```text
id  species  profile_id  events_dir  context_gtf  calibration_gtf  forward_bigwig  reverse_bigwig  data_version  annotation_version  sample_name
```

`BUILD` replaces `events_dir` with `candidate_source` and
`candidate_source_type` (for example `gtf` or `bed12`). `ANNOTATE` requires
`events_dir`, `store_dir`, and `strategy` in addition to the common columns.

Use the same work directory and `-resume` for reruns. The scorer executable is
explicitly configurable with `--translonscorer_bin`; production runs should
use a pinned environment or container rather than runtime installation.
