#!/usr/bin/env python3
"""Benchmark bounded event-store scoring without requiring a coverage file.

This harness exercises the same partition iterator, relationship reads, score
shard writes, and provenance path used by the streaming workflows.  The empty
provider makes the benchmark deterministic and isolates event-store/scoring
overhead from BAM or BigWig decoding.  Use a real provider separately when
measuring coverage throughput.

Examples
--------
    uv run python scripts/benchmark_event_streaming.py --n-events 100000
    uv run python scripts/benchmark_event_streaming.py --n-events 50000000 \
        --partition-events 1000000 --batch-rows 50000 --out-dir /tmp/ts-bench
"""

from __future__ import annotations

import argparse
import json
import platform
import resource
import shutil
import time
from pathlib import Path

import numpy as np
import polars as pl

from TranslonScorer.model import MeasurementParams
from TranslonScorer.utils.progress import ProgressReporter
from TranslonScorer.workflows import _event_store_stream_metadata, _score_event_store_streaming


class EmptyCoverageProvider:
    """Deterministic provider used to isolate event/scoring overhead."""

    signal_unit = "raw_count"

    def __init__(self, chromosomes: list[str]):
        self._chromosomes = set(chromosomes)

    def chromosomes(self):
        return self._chromosomes

    def describe(self):
        return {"provider": "benchmark_empty", "chromosomes": sorted(self._chromosomes)}

    def coverage(self, regions, *, site="P", by_sample=False):
        schema = {"strand": pl.Int64, "pos": pl.Int64, "count": pl.Float64}
        if by_sample:
            schema["sample_id"] = pl.Utf8
        return pl.DataFrame(schema=schema)


def _max_rss_bytes() -> int:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    # macOS reports bytes; Linux and most BSDs report KiB.
    return int(value if platform.system() == "Darwin" else value * 1024)


def generate_events(root: Path, n_events: int, partition_events: int) -> list[str]:
    events_dir = root / "events"
    events_dir.mkdir(parents=True, exist_ok=True)
    chromosomes: list[str] = []
    for offset in range(0, n_events, partition_events):
        size = min(partition_events, n_events - offset)
        chrom = f"chr{len(chromosomes):05d}"
        chromosomes.append(chrom)
        ids = np.arange(offset, offset + size, dtype=np.uint64)
        starts = np.arange(size, dtype=np.int64) * 3
        pl.DataFrame(
            {
                "event_id": ids,
                "type": np.repeat("elongation", size),
                "chrom": np.repeat(chrom, size),
                "strand": np.ones(size, dtype=np.int64),
                "start": starts,
                "end": starts + 90,
                "phase": np.zeros(size, dtype=np.int64),
            }
        ).write_parquet(events_dir / f"{chrom}.parquet", compression="zstd")
    return chromosomes


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n-events", type=int, default=100_000)
    parser.add_argument("--partition-events", type=int, default=100_000)
    parser.add_argument("--batch-rows", type=int, default=10_000)
    parser.add_argument("--out-dir", type=Path, default=Path(".benchmark-event-streaming"))
    parser.add_argument(
        "--progress",
        choices=("off", "human", "jsonl"),
        default="off",
        help="Progress mode to include in the benchmark (default: off).",
    )
    parser.add_argument(
        "--progress-file",
        type=Path,
        help="Optional JSONL destination when --progress=jsonl.",
    )
    parser.add_argument("--keep-events", action="store_true")
    args = parser.parse_args()
    if args.n_events <= 0 or args.partition_events <= 0 or args.batch_rows <= 0:
        parser.error("--n-events, --partition-events, and --batch-rows must be positive")
    if args.progress_file is not None and args.progress != "jsonl":
        parser.error("--progress-file requires --progress=jsonl")

    root = args.out_dir
    if root.exists():
        shutil.rmtree(root)
    chromosomes = generate_events(root, args.n_events, args.partition_events)
    provider = EmptyCoverageProvider(chromosomes)
    event_set, metadata_events, _junctions, _references = _event_store_stream_metadata(str(root))
    if metadata_events != args.n_events:
        raise RuntimeError(f"event metadata count mismatch: {metadata_events} != {args.n_events}")
    reporter = ProgressReporter(
        args.progress,
        progress_file=args.progress_file,
        heartbeat_seconds=0,
    )
    with reporter:
        reporter.phase_started("score_evidence")
        start = time.perf_counter()
        written = _score_event_store_streaming(
            str(root),
            provider,
            str(root / "scores"),
            event_set=event_set,
            n_events=args.n_events,
            site="P",
            group="aggregate",
            tier="aggregate",
            params=MeasurementParams(),
            annotation_version="benchmark",
            data_version="benchmark",
            batch_rows=args.batch_rows,
            progress_callback=(
                None
                if reporter.mode == "off"
                else lambda completed, total: reporter.progress(
                    "score_evidence",
                    completed,
                    total,
                    unit="batch",
                    force=completed == total,
                )
            ),
        )
        elapsed = time.perf_counter() - start
        reporter.phase_completed("score_evidence")
    score_shards = list((root / "scores" / "data_version=benchmark" / "tier=aggregate").glob("*.parquet"))
    result = {
        "n_events": args.n_events,
        "partition_events": args.partition_events,
        "batch_rows": args.batch_rows,
        "progress": args.progress,
        "partitions": len(chromosomes),
        "score_shards": len(score_shards),
        "elapsed_seconds": elapsed,
        "events_per_second": args.n_events / elapsed if elapsed else None,
        "max_rss_bytes": _max_rss_bytes(),
        "written": bool(written),
        "out_dir": str(root),
    }
    print(json.dumps(result, indent=2, sort_keys=True))
    if not args.keep_events:
        shutil.rmtree(root / "events", ignore_errors=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
