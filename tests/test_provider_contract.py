"""Provider contract: every event gets a score row, read failures are loud.

docs/evidence_architecture.md §4.6 / §34: a provider either supplies the
measurement input or says why it cannot; events never silently disappear.
"""

from __future__ import annotations

from pathlib import Path

import polars as pl
import pytest

from TranslonScorer.coverage.base import CAPABILITIES, ProviderReadError
from TranslonScorer.io.store import persist_scores, read_scores
from TranslonScorer.model import OffsetParams, Region
from TranslonScorer.policy import apply_aspect_calls
from TranslonScorer.scoring.run import DEFAULT_PARAMS
from TranslonScorer.workflows import _score_events_over_provider

_EVENT_SCHEMA = {
    "event_id": pl.UInt64,
    "type": pl.Utf8,
    "chrom": pl.Utf8,
    "strand": pl.Int64,
    "start": pl.Int64,
    "end": pl.Int64,
    "phase": pl.Int64,
}
_COV_SCHEMA = {"pos": pl.Int64, "count": pl.Float64, "strand": pl.Int64}


def _events(rows):
    return pl.DataFrame(rows, schema=_EVENT_SCHEMA, orient="row")


class _Provider:
    """Duck-typed provider that declares its contigs and capabilities."""

    def __init__(self, chroms, cov=None, capabilities=frozenset({"coverage", "strand"})):
        self._chroms = set(chroms)
        self._cov = cov if cov is not None else pl.DataFrame(schema=_COV_SCHEMA)
        self.capabilities = capabilities

    def chromosomes(self):
        return self._chroms

    def coverage(self, regions, *, site="P"):
        return self._cov


def _score(events, provider):
    return _score_events_over_provider(
        events, provider, site="P", group="aggregate", tier="aggregate", params=DEFAULT_PARAMS
    )


def _in_frame_cov(start, end):
    return pl.DataFrame(
        {
            "pos": list(range(start, end)),
            "count": [8.0 if p % 3 == start % 3 else 1.0 for p in range(start, end)],
            "strand": [1] * (end - start),
        },
        schema=_COV_SCHEMA,
    )


def test_events_on_a_missing_chromosome_get_reason_coded_rows():
    events = _events(
        [
            (1, "elongation", "1", 1, 3000, 3300, 0),
            (2, "init", "1", 1, 3000, 3001, None),
            (3, "elongation", "2", 1, 3000, 3300, 0),
            (4, "junction", "2", 1, 3300, 3500, None),
        ]
    )
    provider = _Provider({"chr1"}, cov=_in_frame_cov(2800, 3400))
    out = _score(events, provider).sort("event_id")

    assert out["event_id"].to_list() == [1, 2, 3, 4]  # nothing dropped
    reasons = dict(zip(out["event_id"].to_list(), out["unavailable_reason"].to_list()))
    assert reasons[1] is None and reasons[2] is None  # "1" resolved to "chr1"
    assert reasons[3] == reasons[4] == "chromosome_not_found"
    missing = apply_aspect_calls(out).filter(pl.col("event_id").is_in([3, 4]))
    assert missing["eligibility"].to_list() == ["INSUFFICIENT", "INSUFFICIENT"]
    assert missing["call"].is_null().all()
    assert missing["metric_name"].to_list() == ["elong_in_frame", "junc_confident_spanning"]


def test_empty_coverage_on_a_present_chromosome_is_scored_not_dropped():
    events = _events(
        [(1, "elongation", "chr1", 1, 3000, 3300, 0), (2, "term", "chr1", 1, 3299, 3300, None)]
    )
    out = _score(events, _Provider({"chr1"}))
    assert out.height == 2
    assert out["n_reads"].to_list() == [0.0, 0.0]
    assert apply_aspect_calls(out)["eligibility"].unique().to_list() == ["INSUFFICIENT"]
    assert out["unavailable_reason"].is_null().all()  # measured: zero reads


def test_junctions_from_a_coverage_only_provider_are_unmeasurable_not_zero():
    events = _events(
        [(1, "elongation", "chr1", 1, 3000, 3300, 0), (2, "junction", "chr1", 1, 3300, 3500, None)]
    )
    out = _score(events, _Provider({"chr1"}, cov=_in_frame_cov(2800, 3400))).sort("event_id")
    assert out["unavailable_reason"].to_list() == [None, "provider_cannot_measure"]
    assert out["metric"].to_list()[0] is not None
    assert out["metric"].to_list()[1] is None
    assert apply_aspect_calls(out).filter(pl.col("event_id") == 2)["call"].is_null().all()


def test_stranded_provider_can_mark_one_missing_contig_unavailable():
    class _AsymmetricStrandedProvider(_Provider):
        def chromosomes_for_strand(self, strand):
            return {"chr1"} if strand == 1 else {"chr2"}

        def coverage(self, regions, *, site="P"):
            return pl.DataFrame(
                {
                    "pos": [3000, 3001],
                    "count": [4.0, 4.0],
                    "strand": [1, 1],
                },
                schema=_COV_SCHEMA,
            )

    events = _events(
        [
            (1, "elongation", "chr2", 1, 3000, 3300, 0),
            (2, "elongation", "chr2", -1, 3000, 3300, 0),
        ]
    )
    out = _score(events, _AsymmetricStrandedProvider({"chr1", "chr2"})).sort("event_id")
    assert out["unavailable_reason"].to_list() == ["chromosome_not_found", None]
    assert out["metric"].to_list()[0] is None


def test_legacy_provider_without_declarations_still_works():
    class _Legacy:
        def coverage(self, regions, *, site="P"):
            return pl.DataFrame(schema={"pos": pl.Int64, "count": pl.Float64})

    events = _events(
        [(1, "elongation", "7", 1, 100, 400, 0), (2, "junction", "7", 1, 400, 600, None)]
    )
    out = _score(events, _Legacy()).sort("event_id")
    assert out.height == 2  # no chromosome check without chromosomes()
    assert out["unavailable_reason"].to_list() == [None, "provider_cannot_measure"]


# ---------------------------------------------------------------------------
# Real providers: capabilities, contigs, loud failures
# ---------------------------------------------------------------------------


def _write_bigwig(path: Path, chroms, intervals):
    pyBigWig = pytest.importorskip("pyBigWig")
    bw = pyBigWig.open(str(path), "w")
    bw.addHeader(list(chroms))
    for chrom, start, end, value in intervals:
        bw.addEntries([chrom], [start], ends=[end], values=[value])
    bw.close()


def test_bigwig_provider_declares_capabilities_and_contigs(tmp_path):
    from TranslonScorer.coverage.bigwig import BigwigSetProvider

    fwd, rev = tmp_path / "f.bw", tmp_path / "r.bw"
    _write_bigwig(fwd, [("chr1", 1000)], [("chr1", 10, 20, 2.0)])
    _write_bigwig(rev, [("chr2", 1000)], [("chr2", 10, 20, 2.0)])
    stranded = BigwigSetProvider([{"forward": fwd, "reverse": rev}], stranded=True)
    assert stranded.capabilities == {"coverage", "strand"}
    assert stranded.chromosomes() == {"chr1", "chr2"}
    assert BigwigSetProvider([str(fwd)]).capabilities == {"coverage"}
    assert stranded.capabilities <= CAPABILITIES


def test_bigwig_provider_raises_on_an_unreadable_file(tmp_path):
    pytest.importorskip("pyBigWig")
    from TranslonScorer.coverage.bigwig import BigwigSetProvider

    provider = BigwigSetProvider([str(tmp_path / "missing.bw")])
    with pytest.raises(ProviderReadError, match="missing.bw"):
        provider.coverage([Region("chr1", 0, 100)])
    with pytest.raises(ProviderReadError):
        provider.chromosomes()


def test_bigwig_provider_resolves_chromosome_spelling(tmp_path):
    from TranslonScorer.coverage.bigwig import BigwigSetProvider

    bw = tmp_path / "u.bw"
    _write_bigwig(bw, [("chr12", 1000)], [("chr12", 100, 110, 3.0)])
    cov = BigwigSetProvider([str(bw)]).coverage([Region("12", 0, 200)])
    assert cov.height == 10 and set(cov["count"].to_list()) == {3.0}


def test_bedgraph_provider_declares_capabilities_and_contigs(tmp_path):
    from TranslonScorer.coverage.bedgraph import BedgraphSetProvider

    bg = tmp_path / "a.bedGraph"
    bg.write_text("chr1\t10\t20\t2\nchrM\t0\t5\t1\n")
    provider = BedgraphSetProvider([str(bg)])
    assert provider.capabilities == {"coverage"}
    assert provider.chromosomes() == {"chr1", "chrM"}
    cov = provider.coverage([Region("MT", 0, 10)])  # mitochondrial alias resolves
    assert cov.height == 5


def test_bam_provider_raises_on_an_unreadable_file(tmp_path):
    from TranslonScorer.coverage.bam import BamSetProvider

    provider = BamSetProvider(
        [tmp_path / "missing.bam"], offsets=OffsetParams(method="global", global_offset=12)
    )
    assert provider.capabilities == CAPABILITIES
    with pytest.raises(ProviderReadError, match="missing.bam"):
        provider.coverage([Region("chr1", 0, 100)])
    with pytest.raises(ProviderReadError):
        provider.chromosomes()
    with pytest.raises(ProviderReadError):
        provider.junction_support([("chr1", 100, 200, 1, 7)])


def test_matrix_provider_lists_index_shards(tmp_path):
    from TranslonScorer.matrix.provider import MatrixProvider

    for chrom in ("chr1", "chrX"):
        (tmp_path / f"chrom={chrom}").mkdir()
    provider = MatrixProvider([tmp_path], psite_index_dir=tmp_path)
    assert provider.chromosomes() == {"chr1", "chrX"}
    assert provider.capabilities == CAPABILITIES


def test_store_reads_rows_written_before_new_columns_existed(tmp_path):
    new = _score(
        _events([(1, "elongation", "chr1", 1, 3000, 3300, 0)]),
        _Provider({"chr1"}, cov=_in_frame_cov(2800, 3400)),
    )
    old = new.drop(["unavailable_reason"]).with_columns(
        pl.lit(2, dtype=pl.UInt64).alias("event_id")
    )
    persist_scores(new, str(tmp_path), data_version="v_new")
    persist_scores(old, str(tmp_path), data_version="v_old")
    both = read_scores(str(tmp_path)).sort("event_id")
    assert both["event_id"].to_list() == [1, 2]
    assert both.filter(pl.col("event_id") == 2)["unavailable_reason"].to_list() == [None]
