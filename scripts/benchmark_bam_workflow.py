#!/usr/bin/env python3
"""Benchmark streamed BAM scoring on an existing event store.

The harness records performance and validation evidence; it does not delete or
modify the event store or BAMs. Use a fresh ``--store-dir``/``--data-version``
for each run.

Example::

    uv run python scripts/benchmark_bam_workflow.py \
        --events-dir /data/events \
        --bam sample.bam \
        --store-dir /tmp/ts-bam-stream \
        --data-version benchmark \
        --batch-rows 1000
"""

from __future__ import annotations

import argparse
import json
import platform
import resource
import time
from pathlib import Path

import polars as pl

from TranslonScorer.io.store import validate_store
from TranslonScorer.model import OffsetParams
from TranslonScorer.workflows import score_bams_workflow


def _max_rss_bytes() -> int:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return int(value if platform.system() == "Darwin" else value * 1024)


def _parquet_rows(paths: list[Path]) -> int:
    return sum(int(pl.scan_parquet(str(path)).select(pl.len()).collect().item()) for path in paths)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--events-dir", type=Path, required=True)
    parser.add_argument("--bam", type=Path, action="append", required=True)
    parser.add_argument("--store-dir", type=Path, required=True)
    parser.add_argument("--data-version", required=True)
    parser.add_argument("--sample-name", action="append")
    parser.add_argument("--annotation", type=Path, help="GTF/GFF exon annotation for transcriptome BAMs.")
    parser.add_argument("--transcriptome", action="store_true")
    parser.add_argument("--offset-method", choices=("global", "file", "metagene"), default="metagene")
    parser.add_argument("--global-offset", type=int, default=12)
    parser.add_argument("--offsets-file", type=Path)
    parser.add_argument("--calibration-gtf", type=Path)
    parser.add_argument("--batch-rows", type=int, default=1000)
    parser.add_argument("--registration", choices=("enforce", "warn", "skip"), default="skip")
    parser.add_argument("--out-json", type=Path)
    args = parser.parse_args()

    if args.batch_rows <= 0:
        parser.error("--batch-rows must be positive")
    if not args.events_dir.is_dir():
        parser.error(f"events directory does not exist: {args.events_dir}")
    for path in args.bam:
        if not path.is_file():
            parser.error(f"BAM does not exist: {path}")
    if args.transcriptome and args.annotation is None:
        parser.error("--transcriptome requires --annotation")
    if args.annotation is not None and not args.annotation.is_file():
        parser.error(f"annotation does not exist: {args.annotation}")
    if args.calibration_gtf is not None and not args.calibration_gtf.is_file():
        parser.error(f"calibration annotation does not exist: {args.calibration_gtf}")

    exon_df = None
    if args.transcriptome:
        from TranslonScorer.io.annotation import build_exon_blocks

        exon_df = build_exon_blocks(str(args.annotation))
    offsets = OffsetParams(
        method=args.offset_method,
        global_offset=args.global_offset,
        offsets_file=str(args.offsets_file) if args.offsets_file else None,
    )
    sample_names = args.sample_name
    if sample_names is not None and len(sample_names) != len(args.bam):
        parser.error("repeat --sample-name once per --bam")

    args.store_dir.mkdir(parents=True, exist_ok=True)
    start = time.perf_counter()
    written = score_bams_workflow(
        str(args.events_dir),
        [str(path) for path in args.bam],
        str(args.store_dir),
        data_version=args.data_version,
        offsets=offsets,
        sample_names=sample_names,
        transcriptome=args.transcriptome,
        exon_df=exon_df,
        calibration_gtf=str(args.calibration_gtf) if args.calibration_gtf else None,
        registration=args.registration,
        batch_rows=args.batch_rows,
    )
    elapsed = time.perf_counter() - start
    scoring_max_rss_bytes = _max_rss_bytes()

    version_root = args.store_dir / f"data_version={args.data_version}"
    score_paths = sorted((version_root / "tier=aggregate").glob("*.parquet"))
    measurement_paths = sorted((version_root / "measurements").glob("family=*/*.parquet"))
    validation = validate_store(
        str(args.store_dir), events_dir=str(args.events_dir), data_version=args.data_version
    )
    result = {
        "events_dir": str(args.events_dir),
        "store_dir": str(args.store_dir),
        "data_version": args.data_version,
        "bams": [str(path) for path in args.bam],
        "transcriptome": args.transcriptome,
        "offset_method": args.offset_method,
        "calibration_gtf": str(args.calibration_gtf) if args.calibration_gtf else None,
        "batch_rows": args.batch_rows,
        "elapsed_seconds": elapsed,
        "max_rss_bytes": scoring_max_rss_bytes,
        "score_rows": _parquet_rows(score_paths),
        "score_shards": len(score_paths),
        "measurement_rows": _parquet_rows(measurement_paths),
        "measurement_shards": len(measurement_paths),
        "written": bool(written),
        "validation_ok": bool(validation.get("ok")),
        "validation_errors": validation.get("errors", []),
        "validation_warnings": validation.get("warnings", []),
    }
    rendered = json.dumps(result, indent=2, sort_keys=True)
    print(rendered)
    if args.out_json:
        args.out_json.parent.mkdir(parents=True, exist_ok=True)
        args.out_json.write_text(rendered + "\n", encoding="utf-8")
    return 0 if result["validation_ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
