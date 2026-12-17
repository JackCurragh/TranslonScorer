# Per-run annotation reports

`translonscorer annotation-report` consumes one event store, score store, and
annotation output directory. It also requires the matching GTF and genome
FASTA so that reference status and actual start/stop codons are explicit.

```bash
translonscorer annotation-report \
  --events-dir events \
  --store-dir scores \
  --annotation-dir annotation \
  --data-version human_gencode_v50_good_unique_chr1 \
  --gtf reference.gtf \
  --fasta reference.fa \
  --forward-bigwig forward.bw \
  --reverse-bigwig reverse.bw \
  --out-dir report
```

The command writes `report.html`, `report_summary.json`, Parquet summary
tables, and plots. The report keeps two labels separate: the selected or
rejected status from the annotation strategy and whether the feature exists in
the reference GTF. Metagenes are generated in per-event-normalised and raw
track-unit views. Junctions remain unassessable when the coverage source is a
BigWig; BAM or matrix scoring is required for junction-aware evidence.

Ordinary `.fa.gz` files are supported by streaming only the contigs in the
event store. Indexed plain or BGZF FASTA is preferred for full-genome runs.
