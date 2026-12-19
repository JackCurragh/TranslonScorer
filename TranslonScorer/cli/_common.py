"""Shared Click decorators and helpers for TranslonScorer CLI modules."""

from __future__ import annotations

from functools import wraps
from typing import Optional

import click

from ..utils.progress import ProgressReporter


def progress_options(func):
    """Add the low-overhead progress controls shared by scoring and workflow commands."""
    func = click.option(
        "--progress",
        type=click.Choice(["human", "jsonl", "off"]),
        default="human",
        show_default=True,
        help="Progress output mode; Nextflow remains responsible for task caching and resume.",
    )(func)
    func = click.option(
        "--progress-file",
        type=click.Path(dir_okay=False, writable=True, path_type=str),
        default=None,
        help="JSONL progress destination (requires --progress jsonl).",
    )(func)
    func = click.option(
        "--heartbeat-seconds",
        type=click.FloatRange(min=0.0),
        default=60.0,
        show_default=True,
        help="Minimum interval between progress heartbeat events.",
    )(func)
    return func


def _phase_progress(phase: str):
    """Wrap a command with one cheap, truthful phase interval."""

    def decorate(func):
        @wraps(func)
        def wrapped(*args, **kwargs):
            progress = kwargs.pop("progress", "human")
            progress_file = kwargs.pop("progress_file", None)
            heartbeat_seconds = kwargs.pop("heartbeat_seconds", 60.0)
            try:
                reporter = ProgressReporter(
                    progress,
                    progress_file=progress_file,
                    heartbeat_seconds=heartbeat_seconds,
                )
            except ValueError as exc:
                raise click.BadParameter(str(exc), param_hint="--progress-file") from exc
            with reporter:
                reporter.phase_started(phase)
                result = func(*args, **kwargs)
                reporter.phase_completed(phase)
                return result

        return wrapped

    return decorate


def _progress_callback(reporter: ProgressReporter):
    """Return a callback only when progress is enabled."""
    if reporter.mode == "off":
        return None
    return lambda completed, total: reporter.progress(
        "score_evidence", completed, total, unit="batch", force=completed == total
    )


def _effective_batch_rows(batch_rows: Optional[int], batch_chrom: bool) -> Optional[int]:
    """Resolve mutually exclusive CLI batching controls."""
    if batch_chrom and batch_rows is not None:
        raise click.BadParameter("--batch-chrom and --batch-rows are mutually exclusive")
    return None if batch_chrom else batch_rows
