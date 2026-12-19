from __future__ import annotations

"""
I/O helpers for safe writes.

Utilities here avoid common errors where parent directories do not exist
before writing Parquet/CSV outputs.
"""

import os
import uuid
from typing import Any


def ensure_dir_for_file(path: str) -> str:
    """Ensure parent directory exists for a file path and return the path."""
    parent = os.path.dirname(path) or "."
    os.makedirs(parent, exist_ok=True)
    return path


def write_parquet_safe(df: Any, path: str) -> str:
    """Create parent dir then write a Polars DataFrame to Parquet (ZSTD level 6)."""
    ensure_dir_for_file(path)
    df.write_parquet(path, compression="zstd", compression_level=6)
    return path


def write_parquet_atomic(df: Any, path: str) -> str:
    """Write Parquet (ZSTD level 6) through a same-directory atomic rename."""
    ensure_dir_for_file(path)
    tmp = f"{path}.tmp-{uuid.uuid4().hex[:12]}"
    try:
        df.write_parquet(tmp, compression="zstd", compression_level=6)
        os.replace(tmp, path)
    finally:
        try:
            os.unlink(tmp)
        except FileNotFoundError:
            pass
    return path


def write_csv_safe(df: Any, path: str, **kwargs) -> str:
    """Create parent dir then write a Polars/Pandas DataFrame to CSV."""
    ensure_dir_for_file(path)
    df.write_csv(path, **kwargs)
    return path
