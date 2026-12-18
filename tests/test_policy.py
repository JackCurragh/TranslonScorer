"""The aspect-call policy: calls made from stored evidence by a named, versioned
rule, never by the scorer (docs/evidence_architecture.md §5, §28, §32)."""

from __future__ import annotations

import json

import polars as pl
import pytest

from TranslonScorer.io.store import persist_scores
from TranslonScorer.policy import AspectCallPolicy, apply_aspect_calls, decide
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
