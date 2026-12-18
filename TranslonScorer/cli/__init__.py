"""Command-line interface for TranslonScorer (v0.5 5-command surface)."""

from __future__ import annotations

import click

from ._common import _effective_batch_rows, _phase_progress, _progress_callback, progress_options
from .annotate import annotate_group
from .events import events_group
from .report import report_group
from .score import score_cmd
from .store import store_group


@click.group()
def cli() -> None:
    """TranslonScorer: evidence-driven translation annotation from Ribo-seq data.

    Commands:
      events    Generate candidates, build GTF indexes, and extract event stores
      score     Measure Ribo-seq evidence (BAM or BigWig) over an event store
      annotate  Apply annotation policies, validate policies, explain competition
      store     Partition event stores; assemble and validate score stores
      report    Compose translon reports, consequentiality, and HTML reports

    Run `translonscorer <command> --help` for details.
    """


cli.add_command(events_group, name="events")
cli.add_command(score_cmd, name="score")
cli.add_command(annotate_group, name="annotate")
cli.add_command(store_group, name="store")
cli.add_command(report_group, name="report")

__all__ = [
    "cli",
    "_effective_batch_rows",
    "_phase_progress",
    "_progress_callback",
    "progress_options",
]
