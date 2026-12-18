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
    """Create parent dir then write a Polars DataFrame to Parquet."""
    ensure_dir_for_file(path)
    df.write_parquet(path)
    return path


def write_parquet_atomic(df: Any, path: str) -> str:
    """Write Parquet through a same-directory atomic rename.

    The temporary file is deliberately not fsynced: this protects readers from
    partial output without putting a durability barrier in ordinary scoring or
    reporting runs.
    """
    ensure_dir_for_file(path)
    tmp = f"{path}.tmp-{uuid.uuid4().hex[:12]}"
    try:
        df.write_parquet(tmp)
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
