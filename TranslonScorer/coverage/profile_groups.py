"""Cluster profile groups: score each locus on the aggregate and on per-cluster
profiles (docs/evidence_architecture.md §25).

At a locus, runs are clustered on depth-normalised profiles, so a deep library
cannot dominate by depth alone; each accepted cluster's scoring profile is the
RAW sum of its members' profiles there. Normalised values are for clustering
only and never reach the scorer, so every count-based statistic still holds.

A locus is a set of candidates on one strand whose genomic spans overlap
(merged translon spans). Every event of a candidate therefore lies in exactly
one locus, and a candidate's cluster groups are its locus's clusters. Cluster
ids mean nothing outside their locus: a group is ``cluster:<locus_id>:<k>``,
and the membership table records which samples it holds.

Public API
----------
ClusterParams    — explicit thresholds for when and how a locus is clustered
loci_for_events  — events (+ feature_event) → the locus of every event
cluster_locus    — per-sample coverage at one locus → accepted groups with raw profiles
group_id         — identifier of one cluster group
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import List, Optional

import numpy as np
import polars as pl


@dataclass(frozen=True)
class ClusterParams:
    """When and how a locus is clustered.

    min_locus_reads    : a sample needs this many reads at the locus to be clustered.
    min_samples        : clusterable samples needed before a locus is clustered.
    min_cluster_size   : smaller clusters are not scored.
    distance_threshold : cosine-distance cut for hierarchical clustering.
    method             : ``matrix.clustering.cluster_locus_profiles`` method.
    """

    min_locus_reads: float = 50.0
    min_samples: int = 4
    min_cluster_size: int = 2
    distance_threshold: float = 0.25
    method: str = "hierarchical_cosine"


def group_id(locus_id: str, cluster_id: int) -> str:
    """Identifier of one cluster group; cluster ids are local to their locus."""
    return f"cluster:{locus_id}:{cluster_id}"


def loci_for_events(
    events: pl.DataFrame, feature_event: Optional[pl.DataFrame] = None
) -> pl.DataFrame:
    """The locus of every event: (event_id, locus_id, chrom, strand, start, end).

    Loci are merged candidate spans per (chrom, strand) when ``feature_event``
    is given, otherwise merged event spans. Events outside every candidate span
    (context junctions near an ORF) get no locus and are not cluster-scored.
    """
    ev = events.select(pl.col("event_id").cast(pl.UInt64), "chrom", "strand", "start", "end").sort(
        "start"
    )
    if feature_event is not None and not feature_event.is_empty():
        spans = (
            feature_event.select("feature_id", pl.col("event_id").cast(pl.UInt64))
            .join(ev, on="event_id")
            .group_by("feature_id")
            .agg(
                pl.col("chrom").first(),
                pl.col("strand").first(),
                pl.col("start").min(),
                pl.col("end").max(),
            )
        )
    else:
        spans = ev
    rows = []
    for (chrom, strand), grp in spans.group_by(["chrom", "strand"]):
        cur = None
        for start, end in grp.sort("start").select(["start", "end"]).rows():
            if cur and start < cur[1]:
                cur[1] = max(cur[1], end)
            else:
                if cur:
                    rows.append((chrom, strand, cur[0], cur[1]))
                cur = [start, end]
        if cur:
            rows.append((chrom, strand, cur[0], cur[1]))
    schema: dict = {
        "event_id": pl.UInt64,
        "locus_id": pl.Utf8,
        "chrom": pl.Utf8,
        "strand": pl.Int64,
        "start": pl.Int64,
        "end": pl.Int64,
    }
    if not rows:
        return pl.DataFrame(schema=schema)
    loci = (
        pl.DataFrame(
            rows,
            schema={
                "chrom": pl.Utf8,
                "strand": pl.Int64,
                "locus_start": pl.Int64,
                "locus_end": pl.Int64,
            },
            orient="row",
        )
        .with_columns(
            pl.format(
                "{}:{}:{}-{}",
                "chrom",
                pl.when(pl.col("strand") > 0).then(pl.lit("+")).otherwise(pl.lit("-")),
                "locus_start",
                "locus_end",
            ).alias("locus_id")
        )
        .sort("locus_start")
    )
    assigned = ev.join_asof(
        loci,
        left_on="start",
        right_on="locus_start",
        by=["chrom", "strand"],
        strategy="backward",
        check_sortedness=False,  # both sides are sorted by start above
    ).filter(pl.col("locus_id").is_not_null() & (pl.col("start") < pl.col("locus_end")))
    return assigned.select(
        "event_id",
        "locus_id",
        "chrom",
        "strand",
        pl.col("locus_start").alias("start"),
        pl.col("locus_end").alias("end"),
    ).cast(schema)


def _normalise_total_count(matrix: np.ndarray) -> np.ndarray:
    """Normalise each row to reads-per-million; zero rows stay zero."""
    out = matrix.astype(float).copy()
    totals = out.sum(axis=1, keepdims=True)
    nz = totals.ravel() > 0
    out[nz] = out[nz] / totals[nz] * 1e6
    return out


def _cluster_cosine_average(X: np.ndarray, *, distance_threshold: float) -> np.ndarray:
    """Agglomerative average-linkage clustering on pairwise cosine distance."""
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.spatial.distance import squareform

    if X.shape[0] <= 1:
        return np.zeros(X.shape[0], dtype=int)
    norms = np.linalg.norm(X, axis=1, keepdims=True)
    norms[norms == 0] = 1.0
    X_unit = X / norms
    sim = np.clip(X_unit @ X_unit.T, -1.0, 1.0)
    dist = np.clip(1.0 - sim, 0.0, 2.0)
    np.fill_diagonal(dist, 0.0)
    condensed = squareform(dist, checks=False)
    Z = linkage(condensed, method="average")
    return fcluster(Z, t=distance_threshold, criterion="distance").astype(int) - 1


def cluster_locus(per_sample: pl.DataFrame, params: ClusterParams) -> List[dict]:
    """Accepted cluster groups at one locus.

    ``per_sample`` has columns sample, pos, count (raw counts). Returns one dict
    per accepted cluster — ``cluster_id``, ``samples`` (member names), ``profile``
    (DataFrame pos, count: the RAW sum of the members' profiles) and
    ``total_raw_reads`` — or [] when the locus is not clustered: fewer than
    ``min_samples`` samples with ``min_locus_reads``, or only one accepted
    cluster (which would repeat the aggregate).
    """
    if per_sample.is_empty():
        return []
    totals = per_sample.group_by("sample").agg(pl.col("count").sum())
    keep = sorted(
        totals.filter(pl.col("count") >= params.min_locus_reads)["sample"].cast(pl.Utf8).to_list()
    )
    if len(keep) < params.min_samples:
        return []
    sub = per_sample.filter(pl.col("sample").cast(pl.Utf8).is_in(keep))
    positions = np.sort(sub["pos"].unique().to_numpy())
    pos_index = np.searchsorted(positions, sub["pos"].to_numpy())
    sample_index = {s: i for i, s in enumerate(keep)}
    rows = np.array([sample_index[s] for s in sub["sample"].cast(pl.Utf8).to_list()])
    raw = np.zeros((len(keep), len(positions)))
    np.add.at(raw, (rows, pos_index), sub["count"].to_numpy().astype(float))

    labels = _cluster_cosine_average(
        _normalise_total_count(raw),
        distance_threshold=params.distance_threshold,
    )
    groups = []
    for cid in sorted(set(labels[labels >= 0].tolist())):
        members = labels == cid
        if members.sum() < params.min_cluster_size:
            continue
        profile = raw[members].sum(axis=0)
        nonzero = profile > 0
        groups.append(
            {
                "cluster_id": int(cid),
                "samples": [keep[i] for i in np.where(members)[0]],
                "profile": pl.DataFrame(
                    {"pos": positions[nonzero].astype(np.int64), "count": profile[nonzero]}
                ),
                "total_raw_reads": float(profile.sum()),
            }
        )
    return groups if len(groups) >= 2 else []
