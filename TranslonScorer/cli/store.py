"""CLI commands for event/score store partitioning, assembly, and validation."""

from __future__ import annotations

import json
from typing import Optional

import click


@click.group("store")
def store_group() -> None:
    """Partition event stores and assemble or validate score stores."""


@store_group.command("partitions")
@click.option(
    "--events-dir",
    required=True,
    type=click.Path(exists=True, file_okay=False, path_type=str),
)
def list_event_partitions_cmd(events_dir: str) -> None:
    """List event-store partitions as a small tab-separated manifest."""
    from ..shards import event_partition_inventory

    click.echo("partition\trows")
    for item in event_partition_inventory(events_dir):
        click.echo(f"{item['partition']}\t{item['rows']}")



@store_group.command("shard")
@click.option(
    "--events-dir",
    required=True,
    type=click.Path(exists=True, file_okay=False, path_type=str),
    help="Complete event-store directory produced by extract-events.",
)
@click.option("--partition", required=True, help="One event-store partition/chromosome name.")
@click.option(
    "--out-dir",
    required=True,
    type=click.Path(file_okay=False, path_type=str),
    help="Fresh output directory for the symlink-only partition view.",
)
def shard_events_cmd(events_dir: str, partition: str, out_dir: str) -> None:
    """Create a one-partition event-store view for independent scoring."""
    from ..shards import write_event_shard_view

    click.echo(
        json.dumps(write_event_shard_view(events_dir, partition, out_dir), indent=2, sort_keys=True)
    )



@store_group.command("assemble")
@click.option(
    "--shard-store",
    multiple=True,
    required=True,
    type=click.Path(exists=True, file_okay=False, path_type=str),
    help="One isolated chromosome score store; repeat once per shard.",
)
@click.option(
    "--out-dir",
    required=True,
    type=click.Path(file_okay=False, path_type=str),
    help="Fresh canonical score-store output directory.",
)
@click.option("--data-version", required=True)
@click.option(
    "--events-dir",
    default=None,
    type=click.Path(exists=True, file_okay=False, path_type=str),
    help="Complete event store used for final referential validation.",
)
def assemble_score_store_cmd(
    shard_store: tuple[str, ...], out_dir: str, data_version: str, events_dir: Optional[str]
) -> None:
    """Assemble isolated score stores and validate the canonical result."""
    from ..shards import assemble_score_stores

    result = assemble_score_stores(
        shard_store,
        out_dir,
        data_version=data_version,
        events_dir=events_dir,
    )
    click.echo(json.dumps(result, indent=2, sort_keys=True))



@store_group.command("validate")
@click.option(
    "--store-dir",
    required=True,
    type=click.Path(exists=True, file_okay=False, path_type=str),
    help="Score store produced by score-matrix, score-bams, or score-bigwig.",
)
@click.option(
    "--events-dir",
    default=None,
    type=click.Path(exists=True, file_okay=False, path_type=str),
    help="Optional extract-events directory for event-ID and shard referential checks.",
)
@click.option(
    "--data-version",
    default=None,
    help="Version to validate; required when the store contains several versions.",
)
def validate_store_cmd(
    store_dir: str, events_dir: Optional[str], data_version: Optional[str]
) -> None:
    """Audit score/measurement shards and report broken or incomplete joins."""
    from ..io.store import validate_store

    result = validate_store(store_dir, data_version=data_version, events_dir=events_dir)
    click.echo(json.dumps(result, indent=2, sort_keys=True))
    if not result["ok"]:
        raise click.exceptions.Exit(1)


