#!/usr/bin/env python3
"""Benchmark streamed or whole-run BigWig scoring on an existing event store.

This is intentionally a measurement harness, not a workflow wrapper: it does
not delete or modify input events or BigWigs, and it leaves the requested score
store in ``--store-dir``.  Use a fresh store/data version for each run.

Example::

    uv run python scripts/benchmark_bigwig_workflow.py \
        --events-dir /data/events \
        --forward-bigwig sample.forward.bw \
        --reverse-bigwig sample.reverse.bw \
        --store-dir /tmp/ts-bw-stream \
        --data-version benchmark --batch-rows 1000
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
from TranslonScorer.workflows import score_bigwigs_workflow


def _max_rss_bytes() -> int:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return int(value if platform.system() == "Darwin" else value * 1024)


def _parquet_rows(paths: list[Path]) -> int:
    """Count rows without concatenating families that have different schemas."""
    return sum(
        int(pl.scan_parquet(str(path)).select(pl.len()).collect().item()) for path in paths
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--events-dir", type=Path, required=True)
    parser.add_argument("--forward-bigwig", type=Path, required=True)
    parser.add_argument("--reverse-bigwig", type=Path, required=True)
    parser.add_argument("--store-dir", type=Path, required=True)
    parser.add_argument("--data-version", required=True)
    parser.add_argument("--sample-name", default="benchmark")
    parser.add_argument("--batch-rows", type=int, default=1000)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--streaming",
        dest="streaming",
        action="store_true",
        default=True,
        help="Use bounded streaming (default).",
    )
    mode.add_argument(
        "--whole-run",
        dest="streaming",
        action="store_false",
        help="Use the retained whole-run implementation for comparison.",
    )
    parser.add_argument(
        "--registration",
        choices=("enforce", "warn", "skip"),
        default="skip",
        help="Registration pre-flight mode (default: skip for performance runs).",
    )
    parser.add_argument("--out-json", type=Path)
    args = parser.parse_args()
    if args.batch_rows <= 0:
        parser.error("--batch-rows must be positive")
    if not args.events_dir.is_dir():
        parser.error(f"events directory does not exist: {args.events_dir}")
    for path in (args.forward_bigwig, args.reverse_bigwig):
        if not path.is_file():
            parser.error(f"BigWig does not exist: {path}")

    args.store_dir.mkdir(parents=True, exist_ok=True)
    start = time.perf_counter()
    written = score_bigwigs_workflow(
        str(args.events_dir),
        [{"forward": str(args.forward_bigwig), "reverse": str(args.reverse_bigwig)}],
        str(args.store_dir),
        data_version=args.data_version,
        sample_names=[args.sample_name],
        stranded=True,
        registration=args.registration,
        streaming=args.streaming,
        batch_rows=args.batch_rows if args.streaming else None,
    )
    elapsed = time.perf_counter() - start
    scoring_max_rss_bytes = _max_rss_bytes()

    version_root = args.store_dir / f"data_version={args.data_version}"
    score_root = version_root / "tier=aggregate"
    measurement_root = version_root / "measurements"
    score_paths = sorted(score_root.glob("*.parquet"))
    score_rows = _parquet_rows(score_paths)
    measurement_paths = sorted(measurement_root.glob("family=*/*.parquet"))
    measurement_rows = _parquet_rows(measurement_paths)
    validation = validate_store(
        str(args.store_dir), events_dir=str(args.events_dir), data_version=args.data_version
    )
    result = {
        "events_dir": str(args.events_dir),
        "store_dir": str(args.store_dir),
        "data_version": args.data_version,
        "streaming": args.streaming,
        "batch_rows": args.batch_rows if args.streaming else None,
        "elapsed_seconds": elapsed,
        "max_rss_bytes": scoring_max_rss_bytes,
        "score_rows": score_rows,
        "score_shards": len(score_paths),
        "measurement_rows": measurement_rows,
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
