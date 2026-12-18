"""Small strategy-evaluation helpers kept separate from strategy functions."""

from __future__ import annotations

from collections.abc import Callable, Iterable, Mapping
from typing import Any


def evaluate_strategy(
    strategy: Callable[..., Any],
    cases: Iterable[Mapping[str, Any]],
) -> dict[str, Any]:
    """Evaluate decisions against truth kept outside the strategy input.

    Each case contains ``profile``, ``candidates`` and optionally ``metrics``;
    the truth is supplied separately as ``truth_supported_starts``. Truth never
    enters the strategy function.
    """
    decisions = []
    true_positive = false_positive = false_negative = 0
    exact_sets = 0
    for case in cases:
        result = strategy(case["profile"], case["candidates"], case.get("metrics"))
        truth = set(case["truth_supported_starts"])
        selected = set(result.locus["supported_starts"][0])
        true_positive += len(selected & truth)
        false_positive += len(selected - truth)
        false_negative += len(truth - selected)
        exact_sets += selected == truth
        decisions.append(result)
    return {
        "decisions": decisions,
        "loci": len(decisions),
        "true_positive": true_positive,
        "false_positive": false_positive,
        "false_negative": false_negative,
        "precision": (
            true_positive / (true_positive + false_positive)
            if true_positive + false_positive
            else None
        ),
        "recall": (
            true_positive / (true_positive + false_negative)
            if true_positive + false_negative
            else None
        ),
        "exact_supported_set_rate": exact_sets / len(decisions) if decisions else None,
    }
