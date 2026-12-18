#!/usr/bin/env python3
"""Benchmark streamed sparse-matrix scoring on an existing event store.

The matrix root is discovered as a complete set of manifest-bearing
partitions; no subset is accepted. The harness records runtime, peak RSS,
shard/row counts, and read-only store validation. It does not modify the input
matrix, P-site index, or event store.
"""

from __future__ import annotations

import argparse
import json
import platform
import resource
import time
from pathlib import Path

import polars as pl

from TranslonScorer.io.matrix import discover_partitions
from TranslonScorer.io.store import validate_store
from TranslonScorer.workflows import score_matrix_workflow


def _max_rss_bytes() -> int:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return int(value if platform.system() == "Darwin" else value * 1024)


def _parquet_rows(paths: list[Path]) -> int:
    return sum(int(pl.scan_parquet(str(path)).select(pl.len()).collect().item()) for path in paths)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--events-dir", type=Path, required=True)
    parser.add_argument("--matrix-dir", type=Path, required=True)
    parser.add_argument("--psite-index", type=Path, required=True)
    parser.add_argument("--store-dir", type=Path, required=True)
    parser.add_argument("--data-version", required=True)
    parser.add_argument("--sample-name", action="append")
    parser.add_argument("--batch-rows", type=int, default=1000)
    parser.add_argument("--n-workers", type=int)
    parser.add_argument("--calibration-gtf", type=Path)
    parser.add_argument("--registration", choices=("enforce", "warn", "skip"), default="skip")
    parser.add_argument("--whole-run", action="store_true", help="Disable event-batch streaming for comparison.")
    parser.add_argument("--out-json", type=Path)
    args = parser.parse_args()

    if args.batch_rows <= 0:
        parser.error("--batch-rows must be positive")
    if not args.events_dir.is_dir():
        parser.error(f"events directory does not exist: {args.events_dir}")
    if not args.matrix_dir.is_dir():
        parser.error(f"matrix directory does not exist: {args.matrix_dir}")
    if not args.psite_index.is_dir():
        parser.error(f"P-site index does not exist: {args.psite_index}")
    if args.calibration_gtf is not None and not args.calibration_gtf.is_file():
        parser.error(f"calibration annotation does not exist: {args.calibration_gtf}")

    partitions = discover_partitions(args.matrix_dir)
    args.store_dir.mkdir(parents=True, exist_ok=True)
    start = time.perf_counter()
    written = score_matrix_workflow(
        str(args.events_dir),
        [str(path) for path in partitions],
        str(args.store_dir),
        data_version=args.data_version,
        psite_index_dir=str(args.psite_index),
        sample_names=args.sample_name,
        n_workers=args.n_workers,
        calibration_gtf=str(args.calibration_gtf) if args.calibration_gtf else None,
        registration=args.registration,
        streaming=not args.whole_run,
        batch_rows=None if args.whole_run else args.batch_rows,
    )
    elapsed = time.perf_counter() - start
    version_root = args.store_dir / f"data_version={args.data_version}"
    score_paths = sorted((version_root / "tier=aggregate").glob("*.parquet"))
    measurement_paths = sorted((version_root / "measurements").glob("family=*/*.parquet"))
    validation = validate_store(
        str(args.store_dir), events_dir=str(args.events_dir), data_version=args.data_version
    )
    result = {
        "events_dir": str(args.events_dir),
        "matrix_dir": str(args.matrix_dir),
        "psite_index": str(args.psite_index),
        "data_version": args.data_version,
        "partition_count": len(partitions),
        "streaming": not args.whole_run,
        "batch_rows": None if args.whole_run else args.batch_rows,
        "elapsed_seconds": elapsed,
        "max_rss_bytes": _max_rss_bytes(),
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
