"""Unit tests for the four-stage v0.1 locus annotation policy layer."""

from __future__ import annotations

import json
from pathlib import Path

import polars as pl

from TranslonScorer.annotation import (
    ANNOTATION_STATUSES,
    DEFERRED_JUNCTION_REASON,
    LocusAnnotationConfig,
    annotate_candidates,
    summarize_loci,
    write_annotation_release,
)


def _cand(
    candidate_id: str,
    *,
    chrom: str = "chr1",
    strand: str = "+",
    start: int = 100,
    stop: int = 400,
    stop_included: bool = True,
    start_codon: str = "ATG",
    isoform_context: str = "default",
    init_observability: str = "testable",
    init_state: str = "init_supported",
    elongation_observability: str = "testable",
    elongation_state: str = "elongation_supported_unique",
    elongation_attribution: str = "unique",
    term_observability: str = "testable",
    term_state: str = "term_supported",
    junction_observability: str = "unassessable",
    junction_state: str = "junction_unassessable",
    junction_reason: str | None = DEFERRED_JUNCTION_REASON,
) -> dict:
    return {
        "candidate_id": candidate_id,
        "chrom": chrom,
        "strand": strand,
        "start": start,
        "stop": stop,
        "stop_included": stop_included,
        "start_codon": start_codon,
        "isoform_context": isoform_context,
        "init_observability": init_observability,
        "init_state": init_state,
        "elongation_observability": elongation_observability,
        "elongation_state": elongation_state,
        "elongation_attribution": elongation_attribution,
        "term_observability": term_observability,
        "term_state": term_state,
        "junction_observability": junction_observability,
        "junction_state": junction_state,
        "junction_reason": junction_reason,
    }


def test_unassessable_vs_not_supported_vs_ambiguous():
    rows = [
        # Unassessable (low depth everywhere)
        _cand(
            "c_unass",
            stop=300,
            init_observability="unassessable",
            init_state="init_unassessable",
            elongation_observability="unassessable",
            elongation_state="elongation_unassessable",
            term_observability="unassessable",
            term_state="term_unassessable",
        ),
        # Contradicted at depth (alt frame dominant)
        _cand(
            "c_notsup",
            stop=600,
            init_state="init_weak",
            elongation_state="elongation_contradicted",
            term_state="term_weak",
        ),
        # Assessable body not called while boundary is supported -> ambiguous
        _cand(
            "c_ambig",
            stop=900,
            init_state="init_supported",
            elongation_observability="testable",
            elongation_state="elongation_weak_low_depth",
            term_state="term_supported",
        ),
    ]
    master, unnorm = annotate_candidates(pl.from_dicts(rows))
    assert unnorm.is_empty()
    by_id = {r["candidate_id"]: r for r in master.to_dicts()}
    assert by_id["c_unass"]["annotation_status"] == "unassessable"
    assert by_id["c_notsup"]["annotation_status"] == "not_supported"
    assert by_id["c_notsup"]["annotation_reason_code"] == "alt_frame_contradicted"
    assert by_id["c_ambig"]["annotation_status"] == "ambiguous"
    assert by_id["c_ambig"]["annotation_reason_code"] == "body_assessable_not_called"
    assert set(master["annotation_status"].to_list()) <= set(ANNOTATION_STATUSES)


def test_shared_stop_plus3bp_shift_normalization_both_strands():
    rows = [
        # Plus strand: stop_included=False with stop=397 shifts to 400
        _cand("p_inc", chrom="1", strand="+", start=100, stop=400, stop_included=True),
        _cand("p_exc", chrom="chr1", strand="+", start=130, stop=397, stop_included=False),
        # Minus strand: stop_included=False with start=103 shifts to 100
        _cand("m_inc", chrom="chr2", strand="-", start=100, stop=400, stop_included=True),
        _cand("m_exc", chrom="2", strand="-", start=103, stop=370, stop_included=False),
    ]
    master, _ = annotate_candidates(pl.from_dicts(rows))
    by_id = {r["candidate_id"]: r for r in master.to_dicts()}
    assert by_id["p_inc"]["terminal_key"] == by_id["p_exc"]["terminal_key"] == "chr1:+:400"
    assert by_id["m_inc"]["terminal_key"] == by_id["m_exc"]["terminal_key"] == "chr2:-:100"
    assert by_id["p_inc"]["model_group_id"] == by_id["p_exc"]["model_group_id"]
    assert by_id["m_inc"]["model_group_id"] == by_id["m_exc"]["model_group_id"]


def test_bigwig_deferred_junctions_never_block_annotated_translon():
    df = pl.from_dicts([_cand("c1", junction_reason=None)])
    master, _ = annotate_candidates(df)
    row = master.row(0, named=True)
    assert row["annotation_status"] == "annotated_translon"
    assert row["model_basis"] == "direct_unique"
    assert row["junction_reason"] == DEFERRED_JUNCTION_REASON


def test_multi_start_dual_call_vs_margin_vs_unobserved_upstream_tiebreak():
    # Case 1: Both starts supported -> call BOTH as annotated_translon
    dual = [
        _cand("d1", start=100, stop=400, init_state="init_supported"),
        _cand("d2", start=130, stop=400, init_state="init_local_supported"),
    ]
    m_dual, _ = annotate_candidates(pl.from_dicts(dual))
    assert all(r["annotation_status"] == "annotated_translon" for r in m_dual.to_dicts())
    assert all(r["model_basis"] == "direct_multi_start" for r in m_dual.to_dicts())

    # Case 2: Clear margin winner
    margin = [
        _cand(
            "w1",
            start=100,
            stop=500,
            init_state="init_supported",
            elongation_state="elongation_supported_unique",
        ),
        _cand(
            "w2",
            start=130,
            stop=500,
            init_state="init_unresolved",
            elongation_state="elongation_supported_shared",
        ),
    ]
    m_mar, _ = annotate_candidates(pl.from_dicts(margin))
    by_id = {r["candidate_id"]: r for r in m_mar.to_dicts()}
    assert by_id["w1"]["annotation_status"] == "annotated_translon"
    assert by_id["w1"]["model_basis"] == "direct_winner_with_margin"

    # Case 3: Both starts unassessable & tied -> upstream scanning prior AUG
    tied = [
        _cand(
            "t_down",
            start=130,
            stop=600,
            init_observability="unassessable",
            init_state="init_unassessable",
            elongation_state="elongation_supported_unique",
        ),
        _cand(
            "t_up",
            start=100,
            stop=600,
            init_observability="unassessable",
            init_state="init_unassessable",
            elongation_state="elongation_supported_unique",
        ),
    ]
    m_tied, _ = annotate_candidates(pl.from_dicts(tied))
    by_id = {r["candidate_id"]: r for r in m_tied.to_dicts()}
    assert by_id["t_up"]["annotation_status"] == "annotated_parsimonious"
    assert by_id["t_up"]["model_basis"] == "parsimonious_upstream_aug_scanning_prior"
    assert by_id["t_up"]["competing_candidates"] == "t_down"


def test_upstream_assessable_uncalled_aug_blocks_only_that_candidate():
    rows = [
        _cand(
            "up_blocked",
            start=100,
            stop=400,
            init_observability="testable",
            init_state="init_weak",
            elongation_state="elongation_supported_unique",
        ),
        _cand(
            "down_supported",
            start=160,
            stop=400,
            init_observability="testable",
            init_state="init_supported",
            elongation_state="elongation_supported_unique",
        ),
    ]
    master, _ = annotate_candidates(pl.from_dicts(rows))
    by_id = {r["candidate_id"]: r for r in master.to_dicts()}
    assert by_id["up_blocked"]["annotation_status"] == "ambiguous"
    assert by_id["up_blocked"]["annotation_reason_code"] == "upstream_aug_assessable_not_called"
    assert by_id["down_supported"]["annotation_status"] == "annotated_translon"


def test_multiframe_and_readthrough_and_deterministic_ordering():
    rows = [
        _cand(
            "z_rt",
            chrom="chr2",
            start=200,
            stop=500,
            term_state="termination_readthrough_or_ambiguous",
        ),
        _cand(
            "a_mf",
            chrom="chr1",
            start=100,
            stop=400,
            elongation_state="elongation_supported_multiframe",
            init_state="init_supported",
        ),
        _cand("bad", chrom="chr1", start=500, stop=400),  # unnormalisable
    ]
    m1, u1 = annotate_candidates(pl.from_dicts(rows))
    m2, u2 = annotate_candidates(pl.from_dicts(list(reversed(rows))))
    assert m1["candidate_id"].to_list() == m2["candidate_id"].to_list() == ["a_mf", "z_rt"]
    assert u1["candidate_id"].to_list() == u2["candidate_id"].to_list() == ["bad"]
    by_id = {r["candidate_id"]: r for r in m1.to_dicts()}
    assert by_id["a_mf"]["model_basis"] == "multiframe_overlapping"
    assert by_id["z_rt"]["annotation_reason_code"] == "readthrough_primary_retained"


def test_write_annotation_release_bundle(tmp_path: Path):
    rows = [
        _cand("c1", chrom="chr1", start=100, stop=400),
        _cand(
            "c2",
            chrom="chr2",
            start=100,
            stop=400,
            init_observability="unassessable",
            init_state="init_unassessable",
        ),
        _cand("bad", chrom="chr1", start=400, stop=100),
    ]
    cfg = LocusAnnotationConfig(source_label="unit", release_label="v0.1-test")
    master, unnorm = annotate_candidates(pl.from_dicts(rows), cfg)
    prov = write_annotation_release(master, unnorm, tmp_path / "release", config=cfg)

    assert (tmp_path / "release/master/chrom=chr1/part.parquet").is_file()
    assert (tmp_path / "release/master/chrom=chr2/part.parquet").is_file()
    assert (tmp_path / "release/locus_summary.parquet").is_file()
    assert (tmp_path / "release/slices/primary.parquet").is_file()
    assert (tmp_path / "release/slices/comprehensive.parquet").is_file()
    assert (tmp_path / "release/slices/primary.bed").is_file()
    assert (tmp_path / "release/slices/triage_ambiguous.parquet").is_file()
    assert (tmp_path / "release/slices/triage_unassessable.parquet").is_file()
    assert (tmp_path / "release/slices/triage_not_supported.parquet").is_file()
    assert (tmp_path / "release/exclusions_unnormalisable.parquet").is_file()
    assert (tmp_path / "release/exclusions_qc_summary.tsv").is_file()
    loaded = json.loads((tmp_path / "release/provenance.json").read_text(encoding="utf-8"))
    assert loaded == prov
    assert prov["n_primary"] == 1
    assert prov["n_comprehensive"] == 2
    assert prov["n_unnormalisable"] == 1
    assert summarize_loci(master).height == 2
