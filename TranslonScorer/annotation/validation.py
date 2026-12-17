"""Small, policy-independent checks for final annotation reports."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable


@dataclass(frozen=True)
class ValidationResult:
    passed: bool
    errors: tuple[str, ...] = ()


def validate_report(
    rows: Iterable[dict],
    *,
    feature_id: str = "feature_id",
    category: str = "annotation_category",
) -> ValidationResult:
    """Check the universal report contract without imposing biology.

    Policy-specific category precedence and evidence checks belong to the
    policy runner. These checks guarantee only that a report is one-row-per-
    feature and that every row has an explicit final category.
    """
    materialised = list(rows)
    errors: list[str] = []
    ids = [row.get(feature_id) for row in materialised]
    if any(value in (None, "") for value in ids):
        errors.append(f"missing {feature_id}")
    non_unique = len(ids) != len(set(ids))
    if non_unique:
        errors.append(f"duplicate {feature_id}")
    if any(row.get(category) in (None, "") for row in materialised):
        errors.append(f"missing {category}")
    return ValidationResult(passed=not errors, errors=tuple(errors))
