"""Availability-aware summaries for multi-scale boundary evidence.

The aspect scorers deliberately retain the raw evidence for every flank.  This
module provides a small, policy-facing summary of that evidence without
turning missing flanks into negative observations.  The density direction is
normalised by ``_step_score``: positive means more signal on the body side,
for both initiation and termination.
"""

from __future__ import annotations

import math
from collections.abc import Mapping
from typing import Any


def _finite(value: Any) -> bool:
    return isinstance(value, (int, float)) and math.isfinite(float(value))


def summarize_boundary_evidence(
    raw: Mapping[str, Any],
    *,
    periodicity_alpha: float = 0.05,
    consistency_alpha: float = 0.05,
) -> dict[str, Any]:
    """Summarise usable boundary lenses across the available flank lengths.

    This is intentionally not a biological call.  It reports how much
    evidence is available and whether the observable lenses agree.  A short
    flank can therefore support ``local_supported`` even when longer flanks
    are unavailable.  ``ambiguous`` is reserved for an observed directional
    conflict, not ordinary missingness.
    """

    rises = raw.get("rise_by_flank") or {}
    axes = raw.get("boundary_axes_by_flank") or {}
    scales = sorted(set(rises) | set(axes), key=lambda x: int(x))

    density_tested = density_support = density_contradicted = 0
    periodicity_tested = periodicity_support = 0
    uniformity_tested = uniformity_support = 0
    scale_support = 0

    for scale in scales:
        rise = rises.get(scale, rises.get(str(scale)))
        axis = axes.get(scale, axes.get(str(scale), {})) or {}
        rise_val = float(rise) if isinstance(rise, (int, float)) and _finite(rise) else None
        if rise_val is not None:
            density_tested += 1
            if rise_val > 0:
                density_support += 1
            else:
                density_contradicted += 1

        periodicity_p = axis.get("periodicity_p")
        periodicity_delta = axis.get("periodicity_delta")
        periodicity_p_val = (
            float(periodicity_p)
            if isinstance(periodicity_p, (int, float)) and _finite(periodicity_p)
            else None
        )
        periodicity_delta_val = (
            float(periodicity_delta)
            if isinstance(periodicity_delta, (int, float)) and _finite(periodicity_delta)
            else None
        )
        periodicity_observed = periodicity_p_val is not None and periodicity_delta_val is not None
        if periodicity_p_val is not None and periodicity_delta_val is not None:
            periodicity_tested += 1
            if periodicity_p_val < periodicity_alpha and periodicity_delta_val > 0:
                periodicity_support += 1

        consistency_p = axis.get("body_share_consistency_p")
        consistency_p_val = (
            float(consistency_p)
            if isinstance(consistency_p, (int, float)) and _finite(consistency_p)
            else None
        )
        if consistency_p_val is not None:
            uniformity_tested += 1
            if consistency_p_val >= consistency_alpha:
                uniformity_support += 1

        lens = int(
            (rise_val is not None and rise_val > 0)
            + (
                periodicity_p_val is not None
                and periodicity_delta_val is not None
                and periodicity_p_val < periodicity_alpha
                and periodicity_delta_val > 0
            )
            + (consistency_p_val is not None and consistency_p_val >= consistency_alpha)
        )
        if lens >= 2 or (
            rise_val is not None
            and rise_val > 0
            and not periodicity_observed
            and consistency_p_val is None
        ):
            scale_support += 1

    total_tested = density_tested + periodicity_tested + uniformity_tested
    total_support = density_support + periodicity_support + uniformity_support
    if total_tested == 0:
        state = "unassessable"
    elif density_contradicted and density_support == 0:
        state = "contradicted"
    elif density_contradicted and density_support:
        state = "ambiguous"
    elif (
        scale_support >= 2
        and sum(x > 0 for x in (density_support, periodicity_support, uniformity_support)) >= 2
    ):
        state = "strong"
    elif scale_support >= 1:
        state = "supported" if len(scales) > 1 else "local_supported"
    else:
        state = "ambiguous" if total_support and density_contradicted else "unsupported"

    return {
        "boundary_evidence_state": state,
        "n_flanks_available": len(scales),
        "n_density_tested": density_tested,
        "n_density_support": density_support,
        "n_density_contradicted": density_contradicted,
        "n_periodicity_tested": periodicity_tested,
        "n_periodicity_support": periodicity_support,
        "n_uniformity_tested": uniformity_tested,
        "n_uniformity_support": uniformity_support,
        "n_lens_support": total_support,
        "n_scales_supported": scale_support,
    }
