"""The aspect-call policy: calls made from stored evidence by a named, versioned
rule, never by the scorer (docs/evidence_architecture.md §5, §28, §32)."""

from __future__ import annotations

import json

import polars as pl
import pytest

from TranslonScorer.io.store import persist_scores
from TranslonScorer.policy import (
    AspectCallPolicy,
    apply_aspect_calls,
    classify_events,
    decide,
    decide_event,
    fit_library_frame_signature,
)
from TranslonScorer.scoring.evidence import _RECORD_SCHEMA, event_record, unavailable_record
from TranslonScorer.scoring.run import score_events
from TranslonScorer.workflows import report_workflow


def _row(event_id, aspect, n_reads, metric, **evidence):
    raw = {"n_reads": n_reads, "metric": metric, **evidence}
    return event_record(event_id, aspect, "aggregate", "aggregate", raw)


def _frame(rows):
    return pl.from_dicts(rows, schema=_RECORD_SCHEMA)


def _axes(*p_values):
    return {flank: {"periodicity_p": p} for flank, p in zip((9, 18, 30, 60), p_values)}


CASES = [
    # (row, eligibility, call, call_reason)
    (_row(1, "init", 5.0, 3.0), "INSUFFICIENT", None, "below_min_reads"),
    (_row(2, "init", 50.0, 1.0), "ELIGIBLE", "SUPPORTED", "step_at_threshold"),
    (_row(3, "term", 50.0, -0.2), "ELIGIBLE", "UNSUPPORTED", "no_step"),
    (
        _row(4, "init", 50.0, 0.5, boundary_axes_by_flank=_axes(0.01, 0.02, 0.3, None)),
        "ELIGIBLE",
        "SUPPORTED",
        "borderline_step_periodic",
    ),
    (
        _row(5, "term", 50.0, 0.5, boundary_axes_by_flank=_axes(0.01, 0.4, 0.3, None)),
        "ELIGIBLE",
        "AMBIGUOUS",
        "borderline_step",
    ),
    (_row(6, "term", 50.0, 0.5), "ELIGIBLE", "AMBIGUOUS", "borderline_step"),  # nothing tested
    (
        _row(7, "elongation", 50.0, 0.9, breadth=0.6, identifiability=0.3),
        "ELIGIBLE",
        "AMBIGUOUS",
        "contended_attribution",
    ),
    (_row(8, "elongation", 50.0, 0.4, breadth=0.9), "ELIGIBLE", "UNSUPPORTED", "low_in_frame"),
    (_row(9, "elongation", 50.0, 0.9, breadth=0.1), "ELIGIBLE", "UNSUPPORTED", "low_breadth"),
    (
        _row(10, "elongation", 50.0, 0.9, breadth=0.6, identifiability=0.8),
        "ELIGIBLE",
        "SUPPORTED",
        "in_frame_and_broad",
    ),
    (_row(11, "junction", 30.0, 25.0), "ELIGIBLE", "SUPPORTED", "confident_spanning"),
    (_row(12, "junction", 30.0, 5.0), "ELIGIBLE", "AMBIGUOUS", "short_overhang_spanning"),
    (_row(13, "junction", 4.0, 4.0), "INSUFFICIENT", None, "too_few_spanning_reads"),
    (
        unavailable_record(14, "elongation", "aggregate", "aggregate", "chromosome_not_found"),
        "INSUFFICIENT",
        None,
        "unavailable",
    ),
    (_row(15, "novel_aspect", 500.0, 1.0), None, None, "no_rule_for_aspect"),
]


@pytest.mark.parametrize("row,eligibility,call,reason", CASES, ids=[c[3] for c in CASES])
def test_every_branch_says_why(row, eligibility, call, reason):
    out = apply_aspect_calls(_frame([row])).row(0, named=True)
    assert (out["eligibility"], out["call"], out["call_reason"]) == (eligibility, call, reason)
    assert (out["policy"], out["policy_version"]) == ("aspect_calls", "v2")


def test_decide_is_the_same_rule_on_one_scorer_output():
    raw = {"n_reads": 50.0, "metric": 0.9, "breadth": 0.1}
    assert decide("elongation", raw) == {
        "eligibility": "ELIGIBLE",
        "call": "UNSUPPORTED",
        "call_reason": "low_breadth",
    }


def test_a_new_cut_off_changes_calls_without_rescoring():
    events = pl.DataFrame(
        {
            "event_id": pl.Series([1], dtype=pl.UInt64),
            "type": ["elongation"],
            "start": [300],
            "end": [600],
            "strand": [1],
            "phase": [0],
        }
    )
    # in-frame fraction 0.6: over the default 0.5 cut-off, under a strict 0.7
    cov = pl.DataFrame({"pos": list(range(300, 600)), "count": [0.0] * 300}).with_columns(
        pl.when(pl.col("pos") % 3 == 0).then(6.0).otherwise(2.0).alias("count")
    )
    scored = score_events(events, cov)
    assert "call" not in scored.columns
    strict = AspectCallPolicy(version="strict-1", elong_in_frame=0.7)
    assert apply_aspect_calls(scored)["call"].to_list() == ["SUPPORTED"]
    out = apply_aspect_calls(scored, strict).row(0, named=True)
    assert (out["call"], out["call_reason"], out["policy_version"]) == (
        "UNSUPPORTED",
        "low_in_frame",
        "strict-1",
    )


def test_calls_already_on_rows_are_replaced_not_trusted():
    stale = _frame([_row(1, "init", 50.0, 3.0)]).with_columns(
        pl.lit("UNSUPPORTED").alias("call"),
        pl.lit("ELIGIBLE").alias("eligibility"),
        pl.lit(0.2).alias("confidence"),
    )
    out = apply_aspect_calls(stale)
    assert out["call"].to_list() == ["SUPPORTED"]
    assert "confidence" not in out.columns


def test_the_report_names_the_policy_behind_its_calls(tmp_path):
    store = tmp_path / "store"
    persist_scores(
        _frame([_row(1, "elongation", 50.0, 0.9, breadth=0.1)]), str(store), data_version="v"
    )
    fe = tmp_path / "events" / "feature_event"
    fe.mkdir(parents=True)
    pl.DataFrame({"feature_id": ["t"], "event_id": pl.Series([1], dtype=pl.UInt64)}).write_parquet(
        fe / "1.parquet"
    )
    lenient = AspectCallPolicy(version="lenient-1", elong_breadth=0.05)
    rep = report_workflow(
        str(store), str(tmp_path / "events"), str(tmp_path / "r.parquet"), aspect_policy=lenient
    ).row(0, named=True)
    assert rep["elongation_call"] == "SUPPORTED"
    assert (rep["aspect_policy"], rep["aspect_policy_version"]) == ("aspect_calls", "lenient-1")


def test_the_evidence_json_holds_no_decision():
    raw = {"n_reads": 50.0, "metric": 0.9, "breadth": 0.6}
    evidence = json.loads(_row(1, "elongation", **raw)["evidence"])
    assert not {"call", "eligibility", "confidence"} & set(evidence)


# ---------------------------------------------------------------------------
# Multi-axis classification (semantic columns, no rescoring required)
# ---------------------------------------------------------------------------


def test_classify_events_aggregate_only_fallback():
    scores = _frame([_row(1, "init", 50.0, 1.5), _row(2, "init", 3.0, 2.0)])
    out = classify_events(scores)
    assert out["state"].to_list() == ["init_supported", "init_unassessable"]
    assert out["observability"].to_list() == ["testable", "unassessable"]
    assert out["reason"].to_list() == ["step_and_count_test", "low_depth"]
    assert out["policy"].to_list() == ["aspect_calls", "aspect_calls"]


def test_classify_events_caps_short_orf_and_catches_pseudocount():
    scores = _frame([_row(1, "init", 12.0, 1.5), _row(2, "init", 5.0, 2.0)])
    bw = pl.DataFrame(
        {
            "event_id": pl.Series([1, 1, 2, 2], dtype=pl.UInt64),
            "window_side": ["downstream", "upstream", "downstream", "upstream"],
            "window_nt": [9, 9, 18, 18],
            "signal": [25.0, 5.0, 12.0, 0.0],
            "median_codon_signal": [8.0, 1.0, 2.0, 0.0],
        }
    )
    out = classify_events(
        scores,
        boundary_windows=bw,
        event_min_orf_nt={1: 15, 2: 90},
    ).sort("event_id")
    r1, r2 = out.row(0, named=True), out.row(1, named=True)
    assert (r1["state"], r1["observability"], r1["reason"]) == (
        "init_local_supported",
        "limited",
        "short_orf_local_window",
    )
    assert (r2["state"], r2["reason"]) == ("init_weak", "pseudocount_low_depth")


def test_classify_events_term_readthrough():
    scores = _frame(
        [_row(10, "term", 80.0, 0.3, dropoff_after_share=0.72, dropoff_significance_p=0.4)]
    )
    bw = pl.DataFrame(
        {
            "event_id": pl.Series([10, 10], dtype=pl.UInt64),
            "window_side": ["upstream", "downstream"],
            "window_nt": [18, 18],
            "signal": [80.0, 60.0],
            "median_codon_signal": [12.0, 10.0],
        }
    )
    out = classify_events(scores, boundary_windows=bw).row(0, named=True)
    assert (out["state"], out["reason"]) == (
        "termination_readthrough_or_ambiguous",
        "downstream_in_frame_signal",
    )


def test_classify_events_elongation_attribution_and_multiframe():
    scores = _frame(
        [
            _row(1, "elongation", 120.0, 0.75, breadth=0.6, contended_nt=20, span_nt=100),
            _row(2, "elongation", 200.0, 0.39, breadth=0.7, contended_nt=0, span_nt=150),
            _row(3, "elongation", 200.0, 0.15, breadth=0.6, contended_nt=0, span_nt=150),
        ]
    )
    fc = pl.DataFrame(
        {
            "event_id": pl.Series([1, 1, 1, 2, 3], dtype=pl.UInt64),
            "window_side": ["whole", "clean", "contended", "whole", "whole"],
            "n_codons": [33, 26, 7, 50, 50],
            "candidate_frame_reads": [80.0, 75.0, 5.0, 82.0, 24.0],
            "alt_frame_1_reads": [20.0, 10.0, 10.0, 82.0, 150.0],
            "alt_frame_2_reads": [20.0, 10.0, 10.0, 36.0, 26.0],
            "total_reads": [120.0, 95.0, 25.0, 200.0, 200.0],
            "n_competitors": [0, 0, 1, 0, 0],
        }
    )
    out = classify_events(
        scores,
        frame_composition=fc,
        library_signature=(0.75, 0.125, 0.125),
    ).sort("event_id")
    r1, r2, r3 = out.to_dicts()
    assert (r1["state"], r1["attribution"], r1["reason"]) == (
        "elongation_supported_shared",
        "partly_shared",
        "clean_region_supported",
    )
    assert (r2["state"], r2["reason"]) == (
        "elongation_supported_multiframe",
        "unannotated_second_frame",
    )
    assert (r3["state"], r3["reason"]) == ("elongation_contradicted", "alt_frame_dominant")


def test_classify_events_junction_decide_event_and_signature_fallback():
    unavail = unavailable_record(5, "junction", "aggregate", "aggregate", "provider_cannot_measure")
    out = classify_events(_frame([unavail])).row(0, named=True)
    assert (out["observability"], out["state"], out["reason"]) == (
        "unassessable",
        "junction_unassessable",
        "coverage_only_input",
    )
    res = decide_event("elongation", {"n_reads": 5.0, "metric": 0.9, "breadth": 0.5})
    assert (res["observability"], res["state"]) == ("unassessable", "elongation_unassessable")
    assert fit_library_frame_signature(None) == (0.70, 0.15, 0.15)


def test_classify_events_three_codon_feature_ignores_longer_flanks():
    # A 3-codon (9 nt) feature: 18/30/60 nt flanks show negative signal outside
    # the ORF, which MUST be excluded (weight 0) and never downscore it.
    scores = _frame([_row(1, "init", 30.0, -2.0)])
    bw = pl.DataFrame(
        {
            "event_id": pl.Series([1, 1, 1, 1], dtype=pl.UInt64),
            "window_side": ["downstream", "upstream", "downstream", "upstream"],
            "window_nt": [9, 9, 18, 18],
            "signal": [40.0, 5.0, 10.0, 100.0],
            "median_codon_signal": [12.0, 1.0, 2.0, 20.0],
            "top_codon_signal": [15.0, 2.0, 4.0, 30.0],
        }
    )
    out = classify_events(scores, boundary_windows=bw, event_min_orf_nt={1: 9}).row(0, named=True)
    assert out["state"] == "init_local_supported"
    assert out["observability"] == "limited"
    assert out["reason"] == "short_orf_local_window"


def test_classify_events_fractional_track_skips_count_z_test():
    scores = _frame([_row(1, "init", 25.0, 1.5)])
    bw = pl.DataFrame(
        {
            "event_id": pl.Series([1, 1], dtype=pl.UInt64),
            "window_side": ["downstream", "upstream"],
            "window_nt": [18, 18],
            "signal": [25.43, 6.17],
            "median_codon_signal": [4.21, 1.03],
        }
    )
    out = classify_events(scores, boundary_windows=bw).row(0, named=True)
    assert out["state"] == "init_supported"


def test_init_emits_symmetric_riseup_fields():
    from TranslonScorer.scoring.aspects import score_initiation_event

    cov = {p: (10.0 if (p - 100) % 3 == 0 else 1.0) for p in range(100, 160)}
    cov.update({p: 1.0 for p in range(70, 100)})
    res = score_initiation_event(100, 1, cov)
    assert {"riseup_significance_p", "riseup_continuity_p", "riseup_before_share"} <= set(res)
    assert res["riseup_before_share"] is not None


def test_report_workflow_emits_semantic_multi_axis_columns(tmp_path):
    store = tmp_path / "store"
    persist_scores(
        _frame([_row(1, "elongation", 50.0, 0.9, breadth=0.6)]), str(store), data_version="v"
    )
    fe = tmp_path / "events" / "feature_event"
    fe.mkdir(parents=True)
    pl.DataFrame({"feature_id": ["t"], "event_id": pl.Series([1], dtype=pl.UInt64)}).write_parquet(
        fe / "1.parquet"
    )
    rep = report_workflow(str(store), str(tmp_path / "events"), str(tmp_path / "r.parquet")).row(
        0, named=True
    )
    assert rep["elongation_state"] == "elongation_supported_unique"
    assert rep["elongation_attribution"] == "unique"
    assert rep["elongation_observability"] == "testable"
