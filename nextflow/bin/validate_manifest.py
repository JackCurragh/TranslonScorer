#!/usr/bin/env python3
"""Validate the small TSV contract used by the TranslonScorer workflow."""

from __future__ import annotations

import csv
import hashlib
import sys
from pathlib import Path


BASE = {
    "id",
    "species",
    "profile_id",
    "context_gtf",
    "calibration_gtf",
    "forward_bigwig",
    "reverse_bigwig",
    "data_version",
    "annotation_version",
    "sample_name",
}


def digest(path: Path) -> str:
    value = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def main() -> int:
    if len(sys.argv) != 3:
        raise SystemExit("usage: validate_manifest.py MANIFEST.tsv MODE")
    source = Path(sys.argv[1]).resolve()
    mode = sys.argv[2]
    if mode not in {"check", "score", "build", "annotate"}:
        raise SystemExit(f"unsupported workflow mode: {mode}")

    with source.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise SystemExit("manifest has no header")
        missing = sorted(BASE - set(reader.fieldnames))
        if missing:
            raise SystemExit("manifest is missing columns: " + ", ".join(missing))
        rows = list(reader)
    if not rows:
        raise SystemExit("manifest contains no jobs")

    if mode in {"score", "check"} and "events_dir" not in (reader.fieldnames or []):
        raise SystemExit("score/check manifests require events_dir")
    if mode == "build":
        required = {"candidate_source", "candidate_source_type"}
        missing = sorted(required - set(reader.fieldnames or []))
        if missing:
            raise SystemExit("build manifest is missing columns: " + ", ".join(missing))
    if mode == "annotate":
        required = {"events_dir", "store_dir", "strategy"}
        missing = sorted(required - set(reader.fieldnames or []))
        if missing:
            raise SystemExit("annotate manifest is missing columns: " + ", ".join(missing))

    resolved = []
    checksums = [("path", "kind", "sha256")]
    path_columns = {
        name
        for name in (reader.fieldnames or [])
        if name.endswith("_dir") or name.endswith("_gtf") or name.endswith("_bigwig")
        or name.endswith("_source")
    }
    for row in rows:
        if not row.get("id"):
            raise SystemExit("every manifest row needs a non-empty id")
        item = dict(row)
        for column in sorted(path_columns):
            value = (row.get(column) or "").strip()
            if not value:
                if column in {"events_dir", "candidate_source", "store_dir"} and mode not in {"check"}:
                    raise SystemExit(f"row {row['id']} has no {column}")
                continue
            path = Path(value).expanduser().resolve()
            if not path.exists():
                raise SystemExit(f"row {row['id']} points to missing {column}: {path}")
            item[column] = str(path)
            if path.is_file():
                checksums.append((str(path), "file", digest(path)))
            else:
                checksums.append((str(path), "directory", "declared-by-manifest"))
        resolved.append(item)

    fieldnames = list(reader.fieldnames or [])
    with Path("resolved_manifest.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(resolved)
    with Path("input_checksums.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerows(checksums)


if __name__ == "__main__":
    raise SystemExit(main())
