"""Cluster profile groups (coverage/profile_groups.py): cluster on normalised
profiles, score on raw sums (docs/evidence_architecture.md §25)."""

from __future__ import annotations

import polars as pl
import pytest

pytest.importorskip("scipy")

from TranslonScorer.coverage.profile_groups import (  # noqa: E402
    ClusterParams,
    cluster_locus,
    group_id,
    loci_for_events,
)
from TranslonScorer.events import extract_events  # noqa: E402
from TranslonScorer.policy import apply_aspect_calls
from TranslonScorer.report import compose_group_consistency  # noqa: E402
from TranslonScorer.scoring.run import DEFAULT_PARAMS  # noqa: E402
from TranslonScorer.workflows import _score_events_over_provider  # noqa: E402

START, END = 3000, 3600  # one + strand ORF; its frame-0 residue is START % 3


def _sample(name, depth, frame_shift):
    """A sample's coverage over the ORF: `depth` reads at every codon position
    `frame_shift` nt into the codon (0 = in frame)."""
    pos = list(range(START + frame_shift, END, 3))
    return pl.DataFrame(
        {"sample": [name] * len(pos), "pos": pos, "count": [float(depth)] * len(pos)}
    )


def _mixed():
    """Three in-frame samples at different depths, three translating another frame."""
    return pl.concat(
        [_sample(f"A{d}", d, 0) for d in (2, 5, 9)] + [_sample(f"B{d}", d, 1) for d in (3, 4, 8)]
    )


def test_two_shapes_give_two_groups_scored_on_raw_sums():
    groups = cluster_locus(_mixed(), ClusterParams())
    members = sorted(tuple(g["samples"]) for g in groups)
    assert members == [("A2", "A5", "A9"), ("B3", "B4", "B8")]
    in_frame = next(g for g in groups if g["samples"][0].startswith("A"))
    codons = (END - START) // 3
    # raw counts, not per-million: depths 2+5+9 at every in-frame codon
    assert in_frame["profile"]["count"].sum() == pytest.approx(16 * codons)
    assert in_frame["total_raw_reads"] == pytest.approx(16 * codons)


def test_a_homogeneous_locus_is_not_clustered():
    same = pl.concat([_sample(f"A{d}", d, 0) for d in (2, 3, 5, 7, 9)])
    assert cluster_locus(same, ClusterParams()) == []  # one cluster = the aggregate


def test_too_few_deep_samples_is_not_clustered():
    assert cluster_locus(_mixed(), ClusterParams(min_samples=10)) == []
    assert cluster_locus(_mixed(), ClusterParams(min_locus_reads=10_000)) == []


def _events():
    translons = pl.DataFrame(
        {
            "translon_id": ["ORF"],
            "bed_chrom": ["chr1"],
            "bed_start": [START],
            "bed_end": [END],
            "seq_region_strand": [1],
        }
    )
    blocks = translons.with_columns(
        pl.lit(1).alias("translation_block_rank"),
        (pl.col("bed_end") - pl.col("bed_start")).alias("block_length_nt"),
    )
    events, fe, _ = extract_events(blocks, translons)
    return events, fe


def test_every_event_of_a_candidate_is_in_one_locus():
    events, fe = _events()
    loci = loci_for_events(events, fe)
    assert loci.height == events.height
    assert loci["locus_id"].unique().to_list() == [f"chr1:+:{START}-{END}"]


class _MultiSample:
    capabilities = frozenset({"coverage", "strand"})

    def __init__(self, per_sample):
        self._ps = per_sample.rename({"sample": "sample_id"}).with_columns(
            pl.lit(1, dtype=pl.Int64).alias("strand")
        )

    def chromosomes(self):
        return {"chr1"}

    def coverage(self, regions, *, site="A", by_sample=False):
        if by_sample:
            return self._ps
        return self._ps.group_by(["pos", "strand"]).agg(pl.col("count").sum())


def test_cluster_groups_are_scored_and_recorded():
    events, fe = _events()
    sink: list = []
    out = _score_events_over_provider(
        events,
        _MultiSample(_mixed()),
        site="A",
        group="aggregate",
        tier="aggregate",
        params=DEFAULT_PARAMS,
        cluster_profiles=True,
        feature_event=fe,
        group_sink=sink,
    )
    clusters = apply_aspect_calls(out).filter(pl.col("tier") == "cluster")
    assert clusters["group"].n_unique() == 2
    assert clusters.height == 2 * events.height  # every event in each group
    assert out.filter(pl.col("tier") == "aggregate").height == events.height
    locus = f"chr1:+:{START}-{END}"
    assert {g["group_id"] for g in sink} == {group_id(locus, 0), group_id(locus, 1)}
    assert sorted(g["sample_count"] for g in sink) == [3, 3]

    elong = clusters.filter(pl.col("aspect") == "elongation")
    calls = dict(zip(elong["group"].to_list(), elong["call"].to_list()))
    in_frame_group = next(g["group_id"] for g in sink if g["samples"][0].startswith("A"))
    assert calls[in_frame_group] == "SUPPORTED"
    assert sorted(calls.values()) == ["SUPPORTED", "UNSUPPORTED"]

    consistency = compose_group_consistency(clusters, fe).row(0, named=True)
    assert consistency["elongation_n_cluster_groups"] == 2
    assert consistency["elongation_n_cluster_groups_testable"] == 2
    assert consistency["elongation_n_cluster_groups_supported"] == 1


def test_scores_reader_ignores_profile_group_tables(tmp_path):
    from TranslonScorer.io.store import (
        persist_profile_groups,
        persist_scores,
        read_profile_groups,
        read_scores,
    )

    events, fe = _events()
    sink: list = []
    out = _score_events_over_provider(
        events,
        _MultiSample(_mixed()),
        site="A",
        group="aggregate",
        tier="aggregate",
        params=DEFAULT_PARAMS,
        cluster_profiles=True,
        feature_event=fe,
        group_sink=sink,
    )
    persist_scores(out, str(tmp_path), data_version="v")
    persist_profile_groups(str(tmp_path), data_version="v", groups=sink)
    assert read_scores(str(tmp_path)).height == out.height
    groups = read_profile_groups(str(tmp_path), data_version="v")
    assert groups.height == 2 and groups["samples"].list.len().to_list() == [3, 3]
