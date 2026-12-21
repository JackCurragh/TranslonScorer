"""Per-aspect event scorers: initiation, elongation, termination, junction.

Each scorer receives pre-extracted coverage and returns a raw evidence dict,
with its measurement rows under ``measurements``. No scorer makes a call:
eligibility and calls come from ``policy.AspectCallPolicy`` applied to stored
rows (docs/evidence_architecture.md §5, §28).

Public API
----------
score_initiation_event  — P-site coverage step UP at start codon
score_termination_event — A-site coverage step DOWN at stop codon
score_elongation_event  — frame-resolved in-frame fraction + identifiability
elongation_profile_stats — CIF + profile statistics shared by both elongation scorers
score_junction_event    — splice-junction confident-spanning count + psi
"""

from __future__ import annotations

import json
import math
import statistics
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as _np

from TranslonScorer.events import SpliceContext
from TranslonScorer.model import MeasurementParams
from TranslonScorer.scoring.evidence import elongation_evidence
from TranslonScorer.scoring.primitives import (
    abs_frame,
    codon_bins,
    orf_signal_fragment,
    orf_signal_vector,
    project_flank,
)
from TranslonScorer.scoring.signature import (
    _DROPOFF_AFTER,
    _DROPOFF_BEFORE,
    DROPOFF_DOWNSTREAM_NT,
    DROPOFF_UPSTREAM_NT,
    DROPOFF_WINDOW_NT,
    cif,
    cif_codon_contiguity,
    cif_codon_significance,
    dropoff,
    gini,
)

# ---------------------------------------------------------------------------
# Initiation / termination: smoothed, flank-robust step scoring
# ---------------------------------------------------------------------------
# Each flank is binned into codons (3 nt, periodicity-aware) and the MEDIAN
# bin is taken as the robust level.  The step is measured at several flank
# lengths; the consensus (median of log2FCs) is the headline metric.


_SCIPY_MANNWHITNEYU_CACHE: Any = None
_SCIPY_MANNWHITNEYU_LOADED: bool = False
_INV_SQRT2: float = 1.0 / math.sqrt(2.0)


def _get_scipy_mannwhitneyu() -> Any:
    """Lazily import scipy.stats.mannwhitneyu only if needed (avoids ~38 MB import on non-scoring CLI)."""
    global _SCIPY_MANNWHITNEYU_CACHE, _SCIPY_MANNWHITNEYU_LOADED
    if not _SCIPY_MANNWHITNEYU_LOADED:
        try:
            from scipy.stats import mannwhitneyu as _mwu

            _SCIPY_MANNWHITNEYU_CACHE = _mwu
        except ImportError:  # pragma: no cover - optional extra
            _SCIPY_MANNWHITNEYU_CACHE = None
        _SCIPY_MANNWHITNEYU_LOADED = True
    return _SCIPY_MANNWHITNEYU_CACHE


def _fast_median_1d(arr: _np.ndarray) -> float:
    """Fast exact median for 1D float/int arrays without np.median's _ureduce overhead."""
    n = arr.shape[0]
    if n == 0:
        return 0.0
    if n == 1:
        return float(arr[0])
    s = _np.sort(arr)
    mid = n >> 1
    if n & 1:
        return float(s[mid])
    return 0.5 * (float(s[mid - 1]) + float(s[mid]))


def _fast_mannwhitneyu(a: _np.ndarray, b: _np.ndarray, *, alternative: str) -> Optional[float]:
    """Exact Mann-Whitney U p-value matching scipy.stats.mannwhitneyu(..., method='auto').

    Uses pure-NumPy O(n log n) tie-corrected asymptotic normal approximation
    (matching scipy to ~1e-16 whenever ties exist or max(n1, n2) > 8), and only
    falls back to scipy for untied tiny arrays (n1 <= 8 and n2 <= 8).
    """
    n1 = a.shape[0]
    n2 = b.shape[0]
    n = n1 + n2
    if n1 == 0 or n2 == 0:
        return None

    # Fast path for all-equal constant arrays across both groups (always p = 1.0 in scipy)
    a_min = float(a.min())
    if a_min == float(a.max()) == float(b.min()) == float(b.max()):
        return 1.0

    xy = _np.concatenate((a, b))
    order = _np.argsort(xy, kind="mergesort")
    s = xy[order]
    diff = _np.empty(n + 1, dtype=bool)
    diff[0] = True
    diff[1:n] = s[1:] != s[:-1]
    diff[n] = True
    idx = _np.flatnonzero(diff)
    counts = _np.diff(idx)
    has_ties = counts.shape[0] < n

    if not has_ties and n1 <= 8 and n2 <= 8:
        mwu = _get_scipy_mannwhitneyu()
        if mwu is not None:
            try:
                _, p = mwu(a, b, alternative=alternative)
            except ValueError:
                return None
            return float(p) if math.isfinite(p) else None

    if counts.shape[0] == 1:
        return 1.0

    avg_ranks = 0.5 * (idx[:-1] + idx[1:] + 1.0)
    ranks_sorted = _np.repeat(avg_ranks, counts)
    ranks = _np.empty(n, dtype=_np.float64)
    ranks[order] = ranks_sorted
    r1 = float(ranks[:n1].sum())
    u1 = r1 - 0.5 * n1 * (n1 + 1)
    u2 = n1 * n2 - u1

    tie_term = float(_np.sum(counts.astype(_np.float64) ** 3 - counts)) if has_ties else 0.0
    mean_u = 0.5 * n1 * n2
    var_u = (n1 * n2 / 12.0) * ((n + 1.0) - tie_term / (n * (n - 1.0)))
    if var_u <= 0.0:
        return 1.0
    sd = math.sqrt(var_u)
    if alternative == "two-sided":
        u_max = u1 if u1 >= u2 else u2
        z = (u_max - mean_u - 0.5) / sd
        p = math.erfc(z * _INV_SQRT2)
    else:
        z = (u1 - mean_u - 0.5) / sd
        p = 0.5 * math.erfc(z * _INV_SQRT2)
    if not math.isfinite(p):
        return None
    return min(1.0, max(0.0, float(p)))


def _peakiness(total_bins: _np.ndarray) -> float:
    """max/median codon-bin ratio -- the existing flank_peakiness formula,
    generalised to any bin array instead of one fixed reference flank."""
    if len(total_bins) == 0:
        return 0.0
    med = _fast_median_1d(total_bins)
    mx = float(_np.max(total_bins))
    return (mx / med) if med > 0 else (float("inf") if mx > 0 else 0.0)


def _breadth(total_bins: _np.ndarray) -> float:
    """Fraction of codon bins with any signal at all."""
    if len(total_bins) == 0:
        return 0.0
    return float(_np.count_nonzero(total_bins > 0) / len(total_bins))


def _periodicity(total_bins: _np.ndarray, frame0_bins: _np.ndarray) -> Optional[float]:
    """Frame-0 share of this window's total signal -- PIF's definition,
    applied to a boundary flank instead of a whole ORF span. None when the
    window has no signal at all (undefined, not 0)."""
    total = float(_np.sum(total_bins))
    if total <= 0:
        return None
    return float(_np.sum(frame0_bins) / total)


def _periodicity_significance(
    body_total: _np.ndarray,
    body_frame0: _np.ndarray,
    out_total: _np.ndarray,
    out_frame0: _np.ndarray,
    *,
    min_codons: int = 5,
) -> Optional[float]:
    """One-sided Mann-Whitney U p-value: is per-codon frame-0 share higher
    in the body flank's codons than the outer flank's?

    Inspired by RiboCode's use of a nonparametric periodicity test, not a
    reproduction of its method -- this compares per-codon frame-0 SHARE
    (frame0/total) between the two flanks directly, rather than testing one
    side against a fixed null, which is what "is there a change at the
    boundary" actually asks.

    Codons with zero total signal have an undefined share and are dropped
    from both samples. None (not a p-value, and not 0/1) when either side
    has fewer than `min_codons` codons left after dropping, or when scipy
    is unavailable -- a persuasive p-value needs enough codons to rank, and
    fabricating one from a handful of points, or from a hard scipy
    dependency this codebase otherwise keeps optional, is worse than an
    honest "don't know."
    """
    with _np.errstate(divide="ignore", invalid="ignore"):
        body_share = body_frame0 / body_total
        out_share = out_frame0 / out_total
    body_share = body_share[_np.isfinite(body_share)]
    out_share = out_share[_np.isfinite(out_share)]
    if len(body_share) < min_codons or len(out_share) < min_codons:
        return None
    return _fast_mannwhitneyu(body_share, out_share, alternative="greater")


def _share_consistency(
    a_total: _np.ndarray,
    a_frame0: _np.ndarray,
    b_total: _np.ndarray,
    b_frame0: _np.ndarray,
    *,
    min_codons: int = 5,
) -> Optional[float]:
    """Two-sided sibling of `_periodicity_significance`: are two per-codon
    frame-0-share samples statistically indistinguishable?

    Same share computation and codon-floor/scipy-availability honesty
    convention as `_periodicity_significance` -- deliberately NOT
    implemented by calling it, because the alternative hypothesis differs
    (two-sided "are these different" vs one-sided "is A greater than B") and
    scipy's `mannwhitneyu` needs that as an argument, not a post-hoc
    reinterpretation of a one-sided p-value.

    A LARGE p-value is the "consistent" outcome here (fail to reject equal
    distributions) -- used where the question is uniformity/continuity, not
    a directional step (docs/significance_testing_plan.md §2, §4).
    """
    with _np.errstate(divide="ignore", invalid="ignore"):
        a_share = a_frame0 / a_total
        b_share = b_frame0 / b_total
    a_share = a_share[_np.isfinite(a_share)]
    b_share = b_share[_np.isfinite(b_share)]
    if len(a_share) < min_codons or len(b_share) < min_codons:
        return None
    return _fast_mannwhitneyu(a_share, b_share, alternative="two-sided")


def _split_half_consistency(
    total: _np.ndarray, frame0: _np.ndarray, *, min_codons: int
) -> Optional[float]:
    """Split a codon-bin array in half and test frame-0-SHARE consistency
    between the two halves with `_share_consistency` -- the same spatial
    "does this hold up across the window, not just in aggregate" question
    `_elong_body_uniformity` asks of the elongation body and
    `_dropoff_continuity` asks of the termination before-window, applied
    here to a boundary flank's body side (docs/significance_testing_plan.md
    §1).

    Distinct from `gini_body_inframe` on the same flank: Gini measures
    magnitude concentration (is the mass piled into one bin), this measures
    spatial consistency (does the SHARE look the same in the near half vs
    the far half). A flank can score well on one and poorly on the other --
    e.g. broadly spread signal that is nonetheless much more in-frame near
    the boundary than further out would have unremarkable Gini but a small
    `_share_consistency` p-value.
    """
    n = len(total)
    if n < min_codons * 2:
        return None
    mid = n // 2
    return _share_consistency(
        total[:mid], frame0[:mid], total[mid:], frame0[mid:], min_codons=min_codons
    )


def _flank_spliced(positions: Sequence[int], *, anchor: int, body_side: bool, length: int) -> bool:
    """Return True iff the sub-flank of ``length`` nt crossed an intron."""
    if length <= 0 or not positions:
        return False
    if body_side:
        sub = positions[:length]
        for i in range(1, len(sub)):
            if abs(sub[i] - sub[i - 1]) != 1:
                return True
        return False
    sub = positions[-length:]
    if abs(anchor - sub[-1]) != 1:
        return True
    for i in range(1, len(sub)):
        if abs(sub[i] - sub[i - 1]) != 1:
            return True
    return False


def _boundary_axes_from_bins(
    body_total: _np.ndarray,
    body_frame0: _np.ndarray,
    out_total: _np.ndarray,
    out_frame0: _np.ndarray,
    *,
    min_codons: int,
) -> dict:
    """All periodicity/uniformity/breadth/significance axes from pre-binned codon arrays."""
    peri_body = _periodicity(body_total, body_frame0)
    peri_outer = _periodicity(out_total, out_frame0)
    return {
        "periodicity_body": peri_body,
        "periodicity_outer": peri_outer,
        "periodicity_delta": (
            (peri_body - peri_outer) if peri_body is not None and peri_outer is not None else None
        ),
        "peakiness_body": _peakiness(body_total),
        "peakiness_outer": _peakiness(out_total),
        "gini_body": gini(body_total),
        "gini_outer": gini(out_total),
        "gini_body_inframe": gini(body_frame0),
        "gini_outer_inframe": gini(out_frame0),
        "breadth_body": _breadth(body_total),
        "breadth_outer": _breadth(out_total),
        "periodicity_p": _periodicity_significance(
            body_total, body_frame0, out_total, out_frame0, min_codons=min_codons
        ),
        "body_share_consistency_p": _split_half_consistency(
            body_total, body_frame0, min_codons=min_codons
        ),
    }


def _boundary_axes_for_flank(
    coverage: Dict[int, float],
    body_pos: Sequence[int],
    out_pos: Sequence[int],
    *,
    min_codons: int,
) -> dict:
    """All new (periodicity/uniformity/breadth/significance) axes for one
    flank length, both sides. Evidence only -- see _step_score."""
    body_total, body_frame0 = codon_bins(coverage, body_pos)
    out_total, out_frame0 = codon_bins(coverage, out_pos)
    return _boundary_axes_from_bins(
        body_total, body_frame0, out_total, out_frame0, min_codons=min_codons
    )


def _boundary_window_row_from_vals(
    vals: _np.ndarray,
    codon_sums: _np.ndarray,
    codons_3: _np.ndarray,
    side: str,
    window_nt: int,
    spliced: bool,
) -> dict:
    """Build one ``boundary_window`` row from pre-sampled signal and codon arrays."""
    n_codons = int(codon_sums.size)
    total = float(vals.sum()) if vals.size else 0.0
    if n_codons == 0:
        return {
            "feature_family": "boundary_window",
            "window_side": side,
            "window_nt": window_nt,
            "signal": total,
            "median_codon_signal": total,
            "n_codons": 0,
            "n_codons_observable": 0,
            "n_codons_covered": 0,
            "n_codons_frame_testable": 0,
            "frame_0": 0.0,
            "frame_1": 0.0,
            "frame_2": 0.0,
            "n_codons_candidate_frame": 0,
            "top_codon_signal": 0.0,
            "top3_codon_signal": 0.0,
            "longest_zero_signal_gap_codons": 0,
            "codon_signal_sumsq": 0.0,
            "spliced": bool(spliced),
        }
    if total == 0.0:
        return {
            "feature_family": "boundary_window",
            "window_side": side,
            "window_nt": window_nt,
            "signal": 0.0,
            "median_codon_signal": 0.0,
            "n_codons": n_codons,
            "n_codons_observable": 0,
            "n_codons_covered": 0,
            "n_codons_frame_testable": 0,
            "frame_0": 0.0,
            "frame_1": 0.0,
            "frame_2": 0.0,
            "n_codons_candidate_frame": 0,
            "top_codon_signal": 0.0,
            "top3_codon_signal": 0.0,
            "longest_zero_signal_gap_codons": n_codons,
            "codon_signal_sumsq": 0.0,
            "spliced": bool(spliced),
        }
    median = _fast_median_1d(codon_sums)
    ranked = _np.sort(codon_sums)[::-1]
    n_signal = int(_np.count_nonzero(codon_sums > 0))
    return {
        "feature_family": "boundary_window",
        "window_side": side,
        "window_nt": window_nt,
        "signal": total,
        "median_codon_signal": median,
        "n_codons": n_codons,
        "n_codons_observable": n_signal,
        "n_codons_covered": n_signal,
        "n_codons_frame_testable": int(_np.count_nonzero(codon_sums >= 1.0)),
        "frame_0": float(codons_3[:, 0].sum()),
        "frame_1": float(codons_3[:, 1].sum()),
        "frame_2": float(codons_3[:, 2].sum()),
        "n_codons_candidate_frame": int(_np.count_nonzero(codons_3[:, 0] > 0)),
        "top_codon_signal": float(ranked[0]),
        "top3_codon_signal": float(ranked[:3].sum()),
        "longest_zero_signal_gap_codons": _longest_run(codon_sums == 0),
        "codon_signal_sumsq": float(_np.dot(codon_sums, codon_sums)),
        "spliced": bool(spliced),
    }


def _boundary_window_row(
    coverage: Dict[int, float],
    positions: Sequence[int],
    side: str,
    window_nt: int,
    spliced: bool,
) -> dict:
    """One ``boundary_window`` measurement (scoring/registry.py): signal, robust
    level, codon-position composition and profile shape of a codon-aligned
    window whose index 0 is codon position 1."""
    pos_list = list(positions)
    vals = _np.fromiter((coverage.get(p, 0.0) for p in pos_list), dtype=float, count=len(pos_list))
    n_codons = len(pos_list) // 3
    codons_3 = vals[: n_codons * 3].reshape(n_codons, 3) if n_codons else _np.zeros((0, 3))
    codon_sums = codons_3.sum(axis=1) if n_codons else _np.zeros(0, dtype=float)
    return _boundary_window_row_from_vals(vals, codon_sums, codons_3, side, window_nt, spliced)


def site_peak_rows(
    first_base: int,
    strand: int,
    coverage: Dict[int, float],
    flanks: Sequence[int],
    *,
    chrom: Optional[str] = None,
    splice_context: Optional[SpliceContext] = None,
) -> List[dict]:
    """``site_peak`` rows (scoring/registry.py), one per flank: the candidate
    codon — three bases from ``first_base`` in transcript order — against the
    codons within ``flank`` nt either side. How much signal sits on the
    candidate codon, the local background, where the candidate ranks, how far
    the window's peak is from it and how wide that peak is.

    Used for the start codon (P-site coverage: an initiating ribosome), the
    stop codon (A-site coverage: a terminating ribosome), and the start codon
    on initiation-enriched assays (LTM, HARR). Descriptive only: a peak is not
    an initiation or termination call.
    """
    if not flanks:
        return []
    max_L = max(flanks)
    up_full, sp_up_full = project_flank(
        first_base, strand, max_L, body_side=False, chrom=chrom, splice_context=splice_context
    )
    down_all_full, sp_down_full = project_flank(
        first_base, strand, 3 + max_L, body_side=True, chrom=chrom, splice_context=splice_context
    )
    cand_vals = [float(coverage.get(p, 0.0)) for p in down_all_full[:3]]
    c = cand_vals[0] + cand_vals[1] + cand_vals[2]
    up_vals = _np.fromiter((coverage.get(p, 0.0) for p in up_full), dtype=float, count=len(up_full))
    down_vals = _np.fromiter(
        (coverage.get(p, 0.0) for p in down_all_full[3:]),
        dtype=float,
        count=max(len(down_all_full) - 3, 0),
    )
    all_zero = c == 0.0 and not up_vals.any() and not down_vals.any()

    rows: List[dict] = []
    for L in flanks:
        sp_up = (
            _flank_spliced(up_full, anchor=first_base, body_side=False, length=L)
            if sp_up_full
            else False
        )
        sp_down = (
            _flank_spliced(down_all_full, anchor=first_base, body_side=True, length=3 + L)
            if sp_down_full
            else False
        )
        n_up = min(L, len(up_full)) // 3
        n_down = min(L, len(down_vals)) // 3
        if all_zero:
            rows.append(
                {
                    "feature_family": "site_peak",
                    "window_side": "centred",
                    "window_nt": L,
                    "candidate_codon_signal": 0.0,
                    "candidate_frame_0": 0.0,
                    "candidate_frame_1": 0.0,
                    "candidate_frame_2": 0.0,
                    "n_background_codons": n_up + n_down,
                    "background_median_codon_signal": 0.0,
                    "background_mean_codon_signal": 0.0,
                    "window_max_codon_signal": 0.0,
                    "candidate_rank": 1,
                    "max_codon_offset": None,
                    "peak_width_codons": None,
                    "spliced": bool(sp_up or sp_down),
                }
            )
            continue

        u_slice = up_vals[len(up_vals) - L :] if L <= len(up_vals) else up_vals
        up_codons = (
            u_slice[: (len(u_slice) // 3) * 3].reshape(-1, 3).sum(axis=1).tolist()
            if len(u_slice) >= 3
            else []
        )
        d_slice = down_vals[:L]
        down_codons = (
            d_slice[: (len(d_slice) // 3) * 3].reshape(-1, 3).sum(axis=1).tolist()
            if len(d_slice) >= 3
            else []
        )
        window = up_codons + [c] + down_codons
        centre = len(up_codons)
        background = up_codons + down_codons
        top = max(window)
        offset: Optional[int] = None
        width: Optional[int] = None
        if top > 0:
            offset = min(
                (i - centre for i, s in enumerate(window) if s == top), key=lambda d: (abs(d), d)
            )
            lo = hi = centre + offset
            while lo > 0 and window[lo - 1] >= top / 2:
                lo -= 1
            while hi < len(window) - 1 and window[hi + 1] >= top / 2:
                hi += 1
            width = hi - lo + 1
        rows.append(
            {
                "feature_family": "site_peak",
                "window_side": "centred",
                "window_nt": L,
                "candidate_codon_signal": c,
                "candidate_frame_0": cand_vals[0],
                "candidate_frame_1": cand_vals[1],
                "candidate_frame_2": cand_vals[2],
                "n_background_codons": len(background),
                "background_median_codon_signal": (
                    float(statistics.median(background)) if background else 0.0
                ),
                "background_mean_codon_signal": (
                    float(sum(background) / len(background)) if background else 0.0
                ),
                "window_max_codon_signal": float(top),
                "candidate_rank": 1 + sum(1 for s in background if s > c),
                "max_codon_offset": offset,
                "peak_width_codons": width,
                "spliced": bool(sp_up or sp_down),
            }
        )
    return rows


def _step_score(
    pos: int,
    strand: int,
    coverage: Dict[int, float],
    flanks: Sequence[int],
    alpha: float,
    *,
    forward_is_body: bool = True,
    chrom: Optional[str] = None,
    splice_context: Optional[SpliceContext] = None,
    min_codons: int = 5,
) -> dict:
    """Robust step (body_level - outer_level) across `pos`, over several flank
    lengths. Metric = log2 fold-change (body vs outer) with pseudocount α.

    `forward_is_body` picks which side of `pos` plays the "body" role:
    True (initiation) — downstream/into-ORF is body, upstream/leader is outer.
    False (termination) — upstream/into-ORF is body, downstream/UTR is outer.

    When `splice_context`/`chrom` are given, both flanks are built via
    project_flank so a nearby intron is jumped rather than read straight
    through (see project_flank docstring); otherwise this is unchanged flat
    genomic windowing.

    Alongside the depth-only rise (unchanged from before), each flank length
    also gets the frame-resolved axes from `_boundary_axes_for_flank` —
    periodicity, uniformity (peakiness + Gini), breadth, and a periodicity
    significance test, each computed both sides of `pos`. These are
    evidence, exactly like `stability`/`flank_peakiness` already are — they
    do not feed `consensus_rise`.
    """
    rises: Dict[int, float] = {}
    flank_spliced = False
    measurements: List[dict] = []
    body_side, out_side = (
        ("downstream", "upstream") if forward_is_body else ("upstream", "downstream")
    )
    axes_by_flank: Dict[int, dict] = {}
    max_L = max(flanks)
    body_full_pos, sp_body_full = project_flank(
        pos, strand, max_L, body_side=forward_is_body, chrom=chrom, splice_context=splice_context
    )
    out_full_pos, sp_out_full = project_flank(
        pos,
        strand,
        max_L,
        body_side=not forward_is_body,
        chrom=chrom,
        splice_context=splice_context,
    )
    body_full_vals = _np.fromiter(
        (coverage.get(p, 0.0) for p in body_full_pos), dtype=float, count=len(body_full_pos)
    )
    out_full_vals = _np.fromiter(
        (coverage.get(p, 0.0) for p in out_full_pos), dtype=float, count=len(out_full_pos)
    )
    both_zero = not body_full_vals.any() and not out_full_vals.any()
    refL = sorted(flanks)[len(flanks) // 2]
    minL = min(flanks)
    ref_out_med = 0.0
    ref_out_max = 0.0
    min_body_total = 0.0

    for L in flanks:
        sp1 = (
            _flank_spliced(body_full_pos, anchor=pos, body_side=forward_is_body, length=L)
            if sp_body_full
            else False
        )
        sp2 = (
            _flank_spliced(out_full_pos, anchor=pos, body_side=not forward_is_body, length=L)
            if sp_out_full
            else False
        )
        flank_spliced = flank_spliced or sp1 or sp2
        b_vals = (
            body_full_vals[:L] if forward_is_body else body_full_vals[len(body_full_vals) - L :]
        )
        o_vals = out_full_vals[len(out_full_vals) - L :] if forward_is_body else out_full_vals[:L]
        if both_zero:
            rises[L] = 0.0
            axes_by_flank[L] = {
                "periodicity_body": None,
                "periodicity_outer": None,
                "periodicity_delta": None,
                "peakiness_body": 0.0,
                "peakiness_outer": 0.0,
                "gini_body": None,
                "gini_outer": None,
                "gini_body_inframe": None,
                "gini_outer_inframe": None,
                "breadth_body": 0.0,
                "breadth_outer": 0.0,
                "periodicity_p": None,
                "body_share_consistency_p": None,
            }
            continue

        n_b = len(b_vals) // 3
        n_o = len(o_vals) // 3
        b_codons = b_vals[: n_b * 3].reshape(n_b, 3) if n_b else _np.zeros((0, 3))
        o_codons = o_vals[: n_o * 3].reshape(n_o, 3) if n_o else _np.zeros((0, 3))
        b_sums = b_codons.sum(axis=1) if n_b else _np.zeros(0, dtype=float)
        o_sums = o_codons.sum(axis=1) if n_o else _np.zeros(0, dtype=float)
        b_total = float(b_vals.sum())
        o_total = float(o_vals.sum())
        body_med = _fast_median_1d(b_sums) if n_b else b_total
        out_med = _fast_median_1d(o_sums) if n_o else o_total
        out_max = float(o_sums.max()) if n_o else o_total
        if L == refL:
            ref_out_med = out_med
            ref_out_max = out_max
        if L == minL:
            min_body_total = b_total

        measurements.append(
            _boundary_window_row_from_vals(b_vals, b_sums, b_codons, body_side, L, sp1)
        )
        measurements.append(
            _boundary_window_row_from_vals(o_vals, o_sums, o_codons, out_side, L, sp2)
        )
        rises[L] = math.log2((body_med + alpha) / (out_med + alpha))
        axes_by_flank[L] = _boundary_axes_from_bins(
            b_sums, b_codons[:, 0], o_sums, o_codons[:, 0], min_codons=min_codons
        )
    vals = list(rises.values())
    consensus = statistics.median(vals)
    stability = (max(vals) - min(vals)) if len(vals) > 1 else 0.0
    flank_peakiness = (
        (ref_out_max / ref_out_med)
        if ref_out_med > 0
        else (float("inf") if ref_out_max > 0 else 0.0)
    )
    return {
        "rise_by_flank": rises,
        "consensus_rise": consensus,
        "stability": stability,
        "flank_peakiness": flank_peakiness,
        "n_reads": min_body_total,
        "flank_spliced": flank_spliced,
        "boundary_axes_by_flank": axes_by_flank,
        "measurements": measurements,
    }


_DEFAULT_PARAMS = MeasurementParams()


def score_initiation_event(
    start_pos: int,
    strand: int,
    coverage: Dict[int, float],
    *,
    flanks: Optional[Sequence[int]] = None,
    params: MeasurementParams = _DEFAULT_PARAMS,
    chrom: Optional[str] = None,
    splice_context: Optional[SpliceContext] = None,
) -> dict:
    """Initiation = smoothed, flank-robust step UP at the start codon.

    Headline metric: consensus log2 fold-change (body / outer flank).

    `chrom`/`splice_context`: when given, the leader flank is projected
    across a nearby intron instead of read as raw flanking genomic bases —
    see project_flank. Omit for the legacy flat-genomic behaviour.
    """
    flanks = tuple(params.boundary_flanks_nt if flanks is None else flanks)
    s = _step_score(
        start_pos,
        strand,
        coverage,
        flanks,
        params.step_pseudocount,
        forward_is_body=True,
        chrom=chrom,
        splice_context=splice_context,
        min_codons=params.periodicity_min_codons,
    )
    s["metric"] = s["consensus_rise"]
    s["metric_name"] = "init_rise"
    # Symmetric 33-nt frame-locked rise-up window mirroring termination's
    # drop-off window: 5 codons upstream of start_pos vs 6 codons from
    # start_pos into the body.
    before_pos, _ = project_flank(
        start_pos,
        strand,
        15,
        body_side=False,
        chrom=chrom,
        splice_context=splice_context,
    )
    after_pos, _ = project_flank(
        start_pos,
        strand,
        18,
        body_side=True,
        chrom=chrom,
        splice_context=splice_context,
    )
    if (
        len(before_pos) == 15
        and len(after_pos) == 18
        and min(before_pos) >= 0
        and min(after_pos) >= 0
    ):
        before_vals = _np.fromiter(
            (coverage.get(p, 0.0) for p in before_pos),
            dtype=float,
            count=15,
        )
        after_vals = _np.fromiter(
            (coverage.get(p, 0.0) for p in after_pos),
            dtype=float,
            count=18,
        )
        before_codons = before_vals.reshape(5, 3)
        after_codons = after_vals.reshape(6, 3)
        before_total, before_frame0 = before_codons.sum(axis=1), before_codons[:, 0]
        after_total, after_frame0 = after_codons.sum(axis=1), after_codons[:, 0]
        s["riseup_significance_p"] = _periodicity_significance(
            after_total,
            after_frame0,
            before_total,
            before_frame0,
            min_codons=params.periodicity_min_codons,
        )
        far_pos, _ = project_flank(
            after_pos[-1],
            strand,
            18,
            body_side=True,
            chrom=chrom,
            splice_context=splice_context,
        )
        if len(far_pos) == 18:
            far_vals = _np.fromiter((coverage.get(p, 0.0) for p in far_pos), dtype=float, count=18)
            far_codons = far_vals.reshape(6, 3)
            s["riseup_continuity_p"] = _periodicity_significance(
                after_total,
                after_frame0,
                far_codons.sum(axis=1),
                far_codons[:, 0],
                min_codons=params.periodicity_min_codons,
            )
        else:
            s["riseup_continuity_p"] = None
        s["riseup_before_share"] = _periodicity(before_total, before_frame0)
    else:
        s["riseup_significance_p"] = None
        s["riseup_continuity_p"] = None
        s["riseup_before_share"] = None
    if s["n_reads"] > 0.0:
        s["measurements"] += site_peak_rows(
            start_pos, strand, coverage, flanks, chrom=chrom, splice_context=splice_context
        )
    return s


def score_termination_event(
    term_pos: int,
    strand: int,
    coverage: Dict[int, float],
    *,
    flanks: Optional[Sequence[int]] = None,
    params: MeasurementParams = _DEFAULT_PARAMS,
    chrom: Optional[str] = None,
    splice_context: Optional[SpliceContext] = None,
) -> dict:
    """Termination = step DOWN after the stop codon (body before > UTR after).

    Headline metric: consensus log2 fold-change (body / UTR) — positive = drop.

    `chrom`/`splice_context`: when given, the UTR flank is projected across a
    nearby intron instead of read as raw flanking genomic bases — see
    project_flank. Omit for the legacy flat-genomic behaviour.
    """
    flanks = tuple(params.boundary_flanks_nt if flanks is None else flanks)
    # The step is measured across the boundary AFTER the stop codon — the
    # base following term_pos in transcript order — so every window starts
    # on codon position 1 and the stop codon is the last upstream codon.
    # Anchoring at term_pos itself put codon position 3 at index 0 of every
    # window, so the frame-resolved axes read the wrong base.
    boundary = project_flank(
        term_pos, strand, 2, body_side=True, chrom=chrom, splice_context=splice_context
    )[0][1]
    s = _step_score(
        boundary,
        strand,
        coverage,
        flanks,
        params.step_pseudocount,
        forward_is_body=False,
        chrom=chrom,
        splice_context=splice_context,
        min_codons=params.periodicity_min_codons,
    )
    s["metric"] = s["consensus_rise"]
    s["metric_name"] = "term_drop"
    window = _dropoff_window_positions(term_pos, strand, chrom=chrom, splice_context=splice_context)
    if window is None:
        s["dropoff"] = None
        s["dropoff_significance_p"] = None
        s["dropoff_continuity_p"] = None
        s["dropoff_after_share"] = None
        s["measurements"].append(
            {
                "feature_family": "dropoff_window",
                "window_side": "stop",
                "window_nt": DROPOFF_WINDOW_NT,
                "measurable": False,
                "testability_reason": "window_outside_sequence",
            }
        )
    else:
        win_vals = _np.fromiter(
            (coverage.get(p, 0.0) for p in window), dtype=float, count=DROPOFF_WINDOW_NT
        )
        before_codons = win_vals[:18].reshape(6, 3)
        after_codons = win_vals[18:].reshape(5, 3)
        before_total = before_codons.sum(axis=1)
        before_frame0 = before_codons[:, 0]
        after_total = after_codons.sum(axis=1)
        after_frame0 = after_codons[:, 0]
        s["dropoff"] = dropoff(win_vals)
        s["dropoff_significance_p"] = _periodicity_significance(
            before_total,
            before_frame0,
            after_total,
            after_frame0,
            min_codons=params.periodicity_min_codons,
        )
        far_pos, _ = project_flank(
            window[0], strand, 18, body_side=False, chrom=chrom, splice_context=splice_context
        )
        if len(far_pos) == 18:
            far_vals = _np.fromiter((coverage.get(p, 0.0) for p in far_pos), dtype=float, count=18)
            far_codons = far_vals.reshape(6, 3)
            s["dropoff_continuity_p"] = _periodicity_significance(
                before_total,
                before_frame0,
                far_codons.sum(axis=1),
                far_codons[:, 0],
                min_codons=params.periodicity_min_codons,
            )
        else:
            s["dropoff_continuity_p"] = None
        s["dropoff_after_share"] = _periodicity(after_total, after_frame0)
        if float(win_vals.sum()) > 0.0:
            s["measurements"].append(
                {
                    "feature_family": "dropoff_window",
                    "window_side": "stop",
                    "window_nt": DROPOFF_WINDOW_NT,
                    "before_in_frame": float(before_frame0.sum()),
                    "after_in_frame": float(after_frame0.sum()),
                }
            )
    if s["n_reads"] > 0.0:
        stop_codon_first = project_flank(
            term_pos, strand, 2, body_side=False, chrom=chrom, splice_context=splice_context
        )[0][0]
        s["measurements"] += site_peak_rows(
            stop_codon_first, strand, coverage, flanks, chrom=chrom, splice_context=splice_context
        )
    return s


def _dropoff_at(
    term_pos: int,
    strand: int,
    coverage: Dict[int, float],
    *,
    chrom: Optional[str] = None,
    splice_context: Optional[SpliceContext] = None,
) -> Optional[float]:
    """Chothani et al. (2022) ribosome drop-off across the stop, as evidence.

    Rides on the termination aspect rather than elongation because it needs
    positions PAST the ORF end, and this is where the splice-aware flank
    machinery already lives — a flat genomic window would read straight
    through an intron for any stop near a 3' exon boundary.

    Distinct from the headline ``term_drop``, which is a multi-flank consensus
    log2 fold-change over all positions with flanks out to 60 nt. This is a
    bounded [0,1] ratio over a fixed 33-nt window using frame-0 positions only.
    Both answer "does signal fall after the stop?"; they are not
    interconvertible and neither supersedes the other.

    ASSUMPTION, and it is load-bearing: ``term_pos`` is the translon's terminal
    nucleotide in transcript orientation (events.py: ``bed_end - 1`` on +,
    ``bed_start`` on -). The reference's window is frame-locked so that index
    17 is the terminal STOP nucleotide, so the two coincide only if the
    translon span includes its stop codon. If an upstream annotation excludes
    it, every drop-off here is 3 nt out of register — so check it per source.
    Verified on translon_db/translons.sqlite (8,852,481 rows): 99.9%
    terminal_codon_class='stop', 100.0% length_mod3=0.

    None when the window runs off the contig — the reference flags that case
    rather than truncating, and a truncated window would silently change which
    positions are in frame.
    """
    before, _ = project_flank(
        term_pos,
        strand,
        DROPOFF_UPSTREAM_NT,
        body_side=False,
        chrom=chrom,
        splice_context=splice_context,
    )
    after, _ = project_flank(
        term_pos,
        strand,
        DROPOFF_DOWNSTREAM_NT + 1,  # includes term_pos itself at index 0
        body_side=True,
        chrom=chrom,
        splice_context=splice_context,
    )
    window = before + after
    if len(window) != DROPOFF_WINDOW_NT or min(window) < 0:
        return None
    return dropoff(_np.array([coverage.get(p, 0.0) for p in window], dtype=float))


def _dropoff_window_positions(
    term_pos: int,
    strand: int,
    *,
    chrom: Optional[str] = None,
    splice_context: Optional[SpliceContext] = None,
) -> Optional[List[int]]:
    """The same 33-position, frame-locked window `_dropoff_at` builds, as
    positions rather than a coverage-sampled array -- shared by
    `_dropoff_significance`/`_dropoff_continuity` so both stay pinned to the
    reference's exact frame alignment (index 17 == the terminal stop
    nucleotide) instead of re-deriving it from a truncated flank, which is
    not itself codon-boundary-aligned (17 is not a multiple of 3)."""
    before, _ = project_flank(
        term_pos,
        strand,
        DROPOFF_UPSTREAM_NT,
        body_side=False,
        chrom=chrom,
        splice_context=splice_context,
    )
    after, _ = project_flank(
        term_pos,
        strand,
        DROPOFF_DOWNSTREAM_NT + 1,
        body_side=True,
        chrom=chrom,
        splice_context=splice_context,
    )
    window = before + after
    if len(window) != DROPOFF_WINDOW_NT or min(window) < 0:
        return None
    return window


def _dropoff_significance(
    term_pos: int,
    strand: int,
    coverage: Dict[int, float],
    *,
    chrom: Optional[str] = None,
    splice_context: Optional[SpliceContext] = None,
    min_codons: int = 5,
) -> Optional[float]:
    """One-sided significance mirror of `dropoff()`: is per-codon frame-0 share
    higher in the before-stop window than the after-stop window?

    Reuses `_periodicity_significance` itself (docs/significance_testing_plan.md
    §4, "Level" lens) rather than reimplementing the comparison, over the same
    frame-locked window `dropoff()` uses: 6 codons up to and including the
    stop vs. the 5 codons after it. `min_codons` applies per side, so with the
    default of 5 this is already close to running at the floor -- expect
    `None` more often than the boundary-flank version of this test, which has
    more codons to work with at larger flank lengths.
    """
    window = _dropoff_window_positions(term_pos, strand, chrom=chrom, splice_context=splice_context)
    if window is None:
        return None
    before_pos, after_pos = window[:18], window[18:]
    before_total, before_frame0 = codon_bins(coverage, before_pos)
    after_total, after_frame0 = codon_bins(coverage, after_pos)
    return _periodicity_significance(
        before_total, before_frame0, after_total, after_frame0, min_codons=min_codons
    )


def _dropoff_continuity(
    term_pos: int,
    strand: int,
    coverage: Dict[int, float],
    *,
    chrom: Optional[str] = None,
    splice_context: Optional[SpliceContext] = None,
    min_codons: int = 5,
    extend_nt: int = 18,
) -> Optional[float]:
    """Does the before-stop window look like ordinary upstream elongation, or
    an isolated pileup right at the stop (docs/significance_testing_plan.md
    §4, "Continuity" lens)?

    Builds a window immediately upstream of the drop-off's 6-codon before-stop
    window (`extend_nt` nt, default 18 == 6 codons, so it is itself a whole
    number of codons away and stays frame-aligned) and compares per-codon
    frame-0 share between the two with `_periodicity_significance`, "near"
    (closer to the stop) vs "far" (further upstream). A small p-value means
    the near window is significantly MORE frame-0-dominant than ordinary
    upstream elongation looks -- consistent with a stop-proximal pileup
    rather than a genuine continuation of the ORF's own signature. A large
    p-value is the "looks like normal elongation" outcome.
    """
    window = _dropoff_window_positions(term_pos, strand, chrom=chrom, splice_context=splice_context)
    if window is None:
        return None
    near_pos = window[:18]
    far_pos, _ = project_flank(
        near_pos[0], strand, extend_nt, body_side=False, chrom=chrom, splice_context=splice_context
    )
    if len(far_pos) != extend_nt:
        return None
    near_total, near_frame0 = codon_bins(coverage, near_pos)
    far_total, far_frame0 = codon_bins(coverage, far_pos)
    return _periodicity_significance(
        near_total, near_frame0, far_total, far_frame0, min_codons=min_codons
    )


def _dropoff_after_share(
    term_pos: int,
    strand: int,
    coverage: Dict[int, float],
    *,
    chrom: Optional[str] = None,
    splice_context: Optional[SpliceContext] = None,
) -> Optional[float]:
    """In-frame share of the 5-codon after-stop window (docs/
    significance_testing_plan.md §4 "Downstream attribution"). Feeds
    `attribution.classify_termination_downstream`'s clean-drop /
    readthrough / distinct-downstream call: unlike `dropoff_significance_p`
    (which only says whether before beats after), this is a magnitude
    reading of the after side alone, needed because "no signal after the
    stop" and "clear signal after the stop that just isn't statistically
    beaten by before" are different situations for that classification.
    """
    window = _dropoff_window_positions(term_pos, strand, chrom=chrom, splice_context=splice_context)
    if window is None:
        return None
    after_total, after_frame0 = codon_bins(coverage, window[18:])
    return _periodicity(after_total, after_frame0)


def _dropoff_row(
    term_pos: int,
    strand: int,
    coverage: Dict[int, float],
    *,
    chrom: Optional[str] = None,
    splice_context: Optional[SpliceContext] = None,
) -> dict:
    """``dropoff_window`` measurement: in-frame signal before and after the stop
    over the frame-locked 33-nt window (``signature.dropoff``'s two sums)."""
    row = {
        "feature_family": "dropoff_window",
        "window_side": "stop",
        "window_nt": DROPOFF_WINDOW_NT,
    }
    window = _dropoff_window_positions(term_pos, strand, chrom=chrom, splice_context=splice_context)
    if window is None:
        return {**row, "measurable": False, "testability_reason": "window_outside_sequence"}
    return {
        **row,
        "before_in_frame": float(sum(coverage.get(window[i], 0.0) for i in _DROPOFF_BEFORE)),
        "after_in_frame": float(sum(coverage.get(window[i], 0.0) for i in _DROPOFF_AFTER)),
    }


# ---------------------------------------------------------------------------
# Elongation
# ---------------------------------------------------------------------------


def _elong_body_uniformity(vec: _np.ndarray, *, min_codons: int = 5) -> Optional[float]:
    """Split the ORF body into two halves and test whether frame-0
    dominance is consistent along its length (docs/significance_testing_plan.md
    §2, "Uniformity" lens).

    `vec` is the same per-nucleotide, frame-0-at-index-0 signal vector CIF is
    computed from (`orf_signal_vector`) -- reused rather than re-summed. A
    confound that only overlaps part of the ORF shows up as a local patch
    (small p, halves differ); genuine elongation should look similar
    throughout (large p). None when either half has fewer than `min_codons`
    codons after dropping zero-signal ones, or on an odd number of trailing
    nt (dropped, matching `codon_bins`).

    Thin wrapper over `_split_half_consistency` (the same split+test
    initiation's `body_share_consistency_p` uses) after binning `vec` into
    per-codon total/frame0 arrays -- the two were computing the same thing
    from different starting representations (raw per-nt vector here, an
    already-binned array there).
    """
    n = len(vec) - (len(vec) % 3)
    if n <= 0:
        return None
    codons = vec[:n].reshape(-1, 3)
    total, frame0 = codons.sum(axis=1), codons[:, 0]
    return _split_half_consistency(total, frame0, min_codons=min_codons)


def _longest_run(mask: _np.ndarray) -> int:
    arr = _np.asarray(mask, dtype=bool)
    if arr.size == 0 or not arr.any():
        return 0
    if arr.all():
        return int(arr.size)
    padded = _np.empty(arr.size + 2, dtype=_np.int8)
    padded[0] = 0
    padded[1:-1] = arr
    padded[-1] = 0
    diff = _np.diff(padded)
    starts = _np.flatnonzero(diff == 1)
    ends = _np.flatnonzero(diff == -1)
    return int((ends - starts).max()) if starts.size else 0


def _runs(mask: _np.ndarray) -> List[int]:
    arr = _np.asarray(mask, dtype=bool)
    if arr.size == 0 or not arr.any():
        return []
    if arr.all():
        return [int(arr.size)]
    padded = _np.empty(arr.size + 2, dtype=_np.int8)
    padded[0] = 0
    padded[1:-1] = arr
    padded[-1] = 0
    diff = _np.diff(padded)
    starts = _np.flatnonzero(diff == 1)
    ends = _np.flatnonzero(diff == -1)
    return (ends - starts).tolist()


def codon_profile(vec: _np.ndarray, *, long_gap_codons: int = 10) -> dict:
    """Codon-level shape of a transcript-ordered, codon-aligned signal vector:
    how many codons carry any / candidate-frame signal, how concentrated the
    signal is, and the gaps (scoring/registry.py, frame_composition)."""
    n = len(vec) // 3
    if n == 0:
        return {
            "n_codons": 0,
            "n_codons_any": 0,
            "n_codons_candidate_frame": 0,
            "top_codon_reads": 0.0,
            "top3_codon_reads": 0.0,
            "top5pct_codon_reads": 0.0,
            "longest_zero_signal_gap_codons": 0,
            "longest_no_candidate_frame_gap_codons": 0,
            "n_codons_in_long_zero_gaps": 0,
            "active_span_start_frac": None,
            "active_span_end_frac": None,
            "active_span_p05_p95_frac": None,
        }
    codons = vec[: n * 3].reshape(-1, 3)
    totals = codons.sum(axis=1)
    candidate = codons[:, 0]
    ranked = _np.sort(totals)[::-1]
    zero_runs = _runs(totals == 0)
    total_sig = float(totals.sum())
    if total_sig > 0.0:
        cumsum = _np.cumsum(totals)
        i05 = min(int(_np.searchsorted(cumsum, 0.05 * total_sig, side="left")), n - 1)
        i95 = min(int(_np.searchsorted(cumsum, 0.95 * total_sig, side="left")), n - 1)
        active_start: Optional[float] = float(i05 / n)
        active_end: Optional[float] = float((i95 + 1) / n)
        active_span: Optional[float] = float((i95 - i05 + 1) / n)
    else:
        active_start = active_end = active_span = None
    return {
        "n_codons": int(n),
        "n_codons_any": int((totals > 0).sum()),
        "n_codons_candidate_frame": int((candidate > 0).sum()),
        "top_codon_reads": float(ranked[0]),
        "top3_codon_reads": float(ranked[:3].sum()),
        # the highest-signal 5% of codons, at least one
        "top5pct_codon_reads": float(ranked[: max(1, math.ceil(0.05 * n))].sum()),
        "longest_zero_signal_gap_codons": max(zero_runs, default=0),
        "longest_no_candidate_frame_gap_codons": _longest_run(candidate == 0),
        "n_codons_in_long_zero_gaps": int(sum(r for r in zero_runs if r >= long_gap_codons)),
        "active_span_start_frac": active_start,
        "active_span_end_frac": active_end,
        "active_span_p05_p95_frac": active_span,
    }


def frame_window_row(vec: _np.ndarray, window_codons: int) -> dict:
    """``frame_windows`` row: frame composition in consecutive windows of
    ``window_codons`` codons along a block, in transcript order (the last
    window may be shorter). Kept per window, not summarised, so local frame
    stability is a view (``derived.local_frame_stability``)."""
    n = len(vec) // 3
    codons = vec[: n * 3].reshape(-1, 3) if n else _np.zeros((0, 3))
    starts = range(0, n, window_codons)
    return {
        "feature_family": "frame_windows",
        "window_side": "whole",
        "window_nt": 3 * window_codons,
        "n_windows": len(starts),
        "window_n_codons": [int(min(window_codons, n - i)) for i in starts],
        "window_candidate_frame_reads": [
            float(codons[i : i + window_codons, 0].sum()) for i in starts
        ],
        "window_alt_frame_1_reads": [float(codons[i : i + window_codons, 1].sum()) for i in starts],
        "window_alt_frame_2_reads": [float(codons[i : i + window_codons, 2].sum()) for i in starts],
    }


def elongation_measurements(
    frame_totals: Sequence[float],
    contended_frames: Sequence[float],
    a_e: int,
    strand: int,
    *,
    covered: int,
    span_nt: int,
    contended_nt: int,
    profile: dict,
    competitor_frames: Optional[Dict[int, int]] = None,
    vec: Optional[_np.ndarray] = None,
    fragment: Optional[dict] = None,
    window_codons: int = 20,
) -> List[dict]:
    """``frame_composition`` rows for one block — ``whole``, ``clean`` and
    ``contended`` — from per-genomic-residue sums, with frames relative to the
    candidate: alt frame 1 is one nucleotide 3' of its codon position 1 in
    transcript orientation (genomic +1 on the plus strand, -1 on the minus).
    The ``contended`` row also counts the competing candidates in each
    alternative frame (bleed inputs, docs/evidence_architecture.md §17.7);
    ``competitor_frames`` maps competitor event id to its genomic frame.
    With ``vec`` (the block's codon-aligned signal vector) a ``frame_windows``
    row follows."""
    alt1, alt2 = ((a_e + 1) % 3, (a_e + 2) % 3) if strand > 0 else ((a_e + 2) % 3, (a_e + 1) % 3)
    comp = list((competitor_frames or {}).values())

    def relative(frames: Sequence[float]) -> dict:
        f = [float(x) for x in frames]
        return {
            "candidate_frame_reads": f[a_e],
            "alt_frame_1_reads": f[alt1],
            "alt_frame_2_reads": f[alt2],
            "total_reads": sum(f),
        }

    clean = [float(t) - float(c) for t, c in zip(frame_totals, contended_frames)]
    family = {"feature_family": "frame_composition"}
    rows = [
        {
            **family,
            "window_side": "whole",
            "window_nt": span_nt,
            **relative(frame_totals),
            "n_positions_covered": covered,
            **profile,
        },
        {**family, "window_side": "clean", "window_nt": span_nt - contended_nt, **relative(clean)},
        {
            **family,
            "window_side": "contended",
            "window_nt": contended_nt,
            **relative(contended_frames),
            "n_competitors": len(comp),
            "competitors_in_alt_frame_1": sum(1 for f in comp if f == alt1),
            "competitors_in_alt_frame_2": sum(1 for f in comp if f == alt2),
        },
    ]
    if vec is not None:
        rows.append(frame_window_row(vec, window_codons))
    if fragment is not None:
        rows.append(
            {
                "feature_family": "cif_block_fragment",
                "window_side": "whole",
                "window_nt": span_nt,
                "fragment_json": json.dumps(fragment, separators=(",", ":")),
            }
        )
    return rows


def zero_elongation_profile_stats(
    n_codons: int, params: MeasurementParams, *, count_units: bool = True
) -> dict:
    """Exact :func:`elongation_profile_stats` for an all-zero codon vector."""
    nc = max(int(n_codons), 0)
    if nc == 0:
        profile = {
            "n_codons": 0,
            "n_codons_any": 0,
            "n_codons_candidate_frame": 0,
            "top_codon_reads": 0.0,
            "top3_codon_reads": 0.0,
            "top5pct_codon_reads": 0.0,
            "longest_zero_signal_gap_codons": 0,
            "longest_no_candidate_frame_gap_codons": 0,
            "n_codons_in_long_zero_gaps": 0,
            "active_span_start_frac": None,
            "active_span_end_frac": None,
            "active_span_p05_p95_frac": None,
        }
        return {
            "cif_value": None,
            "n_codons": None,
            "cif_significance": None,
            "cif_contiguity": None,
            "body_uniformity_p": None,
            "codon_profile": profile,
            "count_statistics_unavailable": None if count_units else "non_count_units",
        }
    sig_mask = [False] * nc
    sig: Optional[dict] = (
        {
            "frac_significant": None,
            "n_testable": 0,
            "n_codons": nc,
            "sig_mask": sig_mask,
        }
        if count_units
        else None
    )
    profile = {
        "n_codons": nc,
        "n_codons_any": 0,
        "n_codons_candidate_frame": 0,
        "top_codon_reads": 0.0,
        "top3_codon_reads": 0.0,
        "top5pct_codon_reads": 0.0,
        "longest_zero_signal_gap_codons": nc,
        "longest_no_candidate_frame_gap_codons": nc,
        "n_codons_in_long_zero_gaps": nc if nc >= params.long_gap_codons else 0,
        "active_span_start_frac": None,
        "active_span_end_frac": None,
        "active_span_p05_p95_frac": None,
    }
    return {
        "cif_value": 0.0,
        "n_codons": nc,
        "cif_significance": sig,
        "cif_contiguity": cif_codon_contiguity(sig_mask) if sig is not None else None,
        "body_uniformity_p": None,
        "codon_profile": profile,
        "count_statistics_unavailable": None if count_units else "non_count_units",
    }


def zero_frame_window_row(n_codons: int, window_codons: int) -> dict:
    """Exact :func:`frame_window_row` for an all-zero codon vector."""
    nc = max(int(n_codons), 0)
    starts = range(0, nc, window_codons)
    n_win = len(starts)
    zeros = [0.0] * n_win
    return {
        "feature_family": "frame_windows",
        "window_side": "whole",
        "window_nt": 3 * window_codons,
        "n_windows": n_win,
        "window_n_codons": [int(min(window_codons, nc - i)) for i in starts],
        "window_candidate_frame_reads": list(zeros),
        "window_alt_frame_1_reads": list(zeros),
        "window_alt_frame_2_reads": list(zeros),
    }


def elongation_profile_stats(
    vec: _np.ndarray, params: MeasurementParams, *, count_units: bool = True
) -> dict:
    """Profile-derived elongation evidence, shared by the scalar and batch scorers.

    ``vec`` is the event's transcript-ordered, codon-aligned signal vector
    (``primitives.orf_signal_vector``). Returns the keyword arguments
    ``evidence.elongation_evidence`` takes for CIF, its per-codon significance
    and contiguity and the body-uniformity test, so both scorers compute them
    in one place.

    The per-codon binomial test needs read counts. On other units (bigWig and
    bedGraph track values, ``count_units=False``) it is not computed and
    ``count_statistics_unavailable`` says why (docs/evidence_architecture.md
    §7); rank-based and descriptive statistics are unit-free and always kept.
    Whole-block frame significance is a view over stored frame counts
    (``derived.frame_fractions``' ``candidate_vs_best_decoy_p``).
    """
    sig = (
        cif_codon_significance(
            vec, min_reads=params.codon_test_min_reads, alpha=params.codon_test_alpha
        )
        if count_units
        else None
    )
    return {
        "cif_value": cif(vec),
        "n_codons": (len(vec) // 3) if len(vec) else None,
        "cif_significance": sig,
        "cif_contiguity": cif_codon_contiguity(sig["sig_mask"]) if sig else None,
        "body_uniformity_p": _elong_body_uniformity(
            vec, min_codons=params.elong_uniformity_min_codons
        ),
        "codon_profile": codon_profile(vec, long_gap_codons=params.long_gap_codons),
        "count_statistics_unavailable": None if count_units else "non_count_units",
    }


def score_elongation_event(
    start: int,
    end: int,
    phase: int,
    strand: int,
    coverage: Dict[int, float],
    overlaps: Optional[List[Tuple[int, int, int, int]]] = None,
    *,
    params: MeasurementParams = _DEFAULT_PARAMS,
    count_units: bool = True,
) -> dict:
    """Score one elongation event.

    overlaps: [(overlap_start, overlap_end, competitor_phase, competitor_event_id)]
    for every competing event sharing genomic span in a different frame.

    Returns clean vs contended in-frame fractions, per-overlap identifiability,
    and per-competitor signal shares via elongation_evidence.
    """
    overlaps = overlaps or []
    a_e = abs_frame(phase, strand)

    contended: Dict[int, None] = {}
    comp_frame: Dict[int, int] = {}
    for os, oe, cph, cid in overlaps:
        for p in range(max(os, start), min(oe, end)):
            contended[p] = None
        comp_frame[cid] = abs_frame(cph, strand)

    n = clean_tot = clean_inf = cont_tot = 0.0
    cont_by_frame = [0.0, 0.0, 0.0]
    full_by_frame = [0.0, 0.0, 0.0]
    covered = 0
    for p in range(start, end):
        c = coverage.get(p, 0.0)
        if c <= 0:
            continue
        covered += 1
        n += c
        full_by_frame[p % 3] += c
        if p in contended:
            cont_tot += c
            cont_by_frame[p % 3] += c
        else:
            clean_tot += c
            if p % 3 == a_e:
                clean_inf += c

    # CIF needs the per-codon vector, which the frame sums above cannot give.
    # Built from the same coverage map, in transcript order.
    _cov_pos = _np.array([p for p in range(start, end) if coverage.get(p)], dtype=_np.int64)
    _cov_cnt = _np.array([float(coverage[int(p)]) for p in _cov_pos], dtype=float)
    _vec = orf_signal_vector(_cov_pos, _cov_cnt, start, end, a_e, strand)
    _fragment = orf_signal_fragment(_cov_pos, _cov_cnt, start, end, a_e, strand)

    ev = elongation_evidence(
        n,
        covered,
        clean_tot,
        clean_inf,
        cont_tot,
        cont_by_frame,
        a_e,
        comp_frame,
        len(contended),
        end - start,
        **elongation_profile_stats(_vec, params, count_units=count_units),
    )
    ev["measurements"] = elongation_measurements(
        full_by_frame,
        cont_by_frame,
        a_e,
        strand,
        covered=covered,
        span_nt=end - start,
        contended_nt=len(contended),
        profile=ev["codon_profile"],
        competitor_frames=comp_frame,
        vec=_vec,
        fragment=_fragment,
        window_codons=params.frame_window_codons,
    )
    return ev


# ---------------------------------------------------------------------------
# Junction
# ---------------------------------------------------------------------------


def _frame_total_and_hits(
    coverage: Dict[int, float], positions: Sequence[int], target_frame: int
) -> Tuple[float, float]:
    """(total signal, signal at genomic positions with p % 3 == target_frame)
    over an arbitrary position list -- no codon-boundary alignment required,
    unlike `codon_bins`. Used where the target frame is already known from
    annotation (a block's own `phase`) rather than inferred from where a
    window happens to start."""
    total = hits = 0.0
    for p in positions:
        c = coverage.get(p, 0.0)
        total += c
        if p % 3 == target_frame:
            hits += c
    return total, hits


def _two_proportion_p(
    a_hits: float, a_total: float, b_hits: float, b_total: float
) -> Optional[float]:
    """Two-sided chi-square test of two proportions (2x2 contingency:
    in-frame vs off-frame, side A vs side B). None when either side has no
    signal or scipy is unavailable -- same honesty convention used
    throughout this module."""
    if a_total <= 0 or b_total <= 0:
        return None
    try:
        from scipy.stats import chi2_contingency
    except ImportError:
        return None
    table = [[a_hits, a_total - a_hits], [b_hits, b_total - b_hits]]
    try:
        _, p, _, _ = chi2_contingency(table)
    except ValueError:
        return None
    if not math.isfinite(p):
        return None
    return float(p)


def junction_internal_consistency(
    donor_pos: int,
    acceptor_pos: int,
    strand: int,
    donor_phase: int,
    acceptor_phase: int,
    coverage: Dict[int, float],
    *,
    near_nt: int = 18,
    sensitivity_exclude_nt: int = 6,
    chrom: Optional[str] = None,
    splice_context: Optional[SpliceContext] = None,
) -> dict:
    """Junction internal-consistency checks (docs/significance_testing_plan.md
    §5) -- no reference distribution needed (that approach stays blocked on
    open_questions.md §7), just whether the two sides of the splice agree
    with each other.

    `donor_phase`/`acceptor_phase` are the upstream/downstream blocks' own
    CDS-relative phase for the translon using this junction (events.py's
    per-block `phase`, carried through `feature_event` -- see the comment
    there). A junction event can in principle be shared by translons that
    reach it at different phases; the caller picks one (see run.py), same
    "follows exactly one path" precedent as `project_flank`'s own splice
    handling for an ambiguous/shared route.

    Two lenses:
      frame_match_p        two-sided test of whether the donor-side and
                            acceptor-side in-frame shares are comparable
                            (`near_nt` nt immediately either side of the
                            splice). Large p = comparable = consistent with
                            one continuous ORF through the junction.
      spanning_sensitivity_p  the same comparison, but recomputed using only
                            positions `sensitivity_exclude_nt` nt or further
                            from the splice site on each side. Proxy for
                            "does the call hold up without the junction-
                            spanning reads" -- true read-level exclusion
                            needs per-read alignment data this layer
                            doesn't have (coverage here is already
                            position-aggregated); positions immediately at
                            the splice site are the ones most likely to
                            carry spanning-read-specific coverage, so
                            excluding them is a proxy, not an exact
                            reproduction of "reads that don't span".
    Either p is None when a side has no signal at all.
    """
    d_frame = abs_frame(donor_phase, strand)
    a_frame = abs_frame(acceptor_phase, strand)

    donor_near, _ = project_flank(
        donor_pos, strand, near_nt, body_side=False, chrom=chrom, splice_context=splice_context
    )
    acceptor_near, _ = project_flank(
        acceptor_pos, strand, near_nt, body_side=True, chrom=chrom, splice_context=splice_context
    )
    d_total, d_hits = _frame_total_and_hits(coverage, donor_near, d_frame)
    a_total, a_hits = _frame_total_and_hits(coverage, acceptor_near, a_frame)
    frame_match_p = _two_proportion_p(d_hits, d_total, a_hits, a_total)

    ex = min(sensitivity_exclude_nt, near_nt)
    d_far = donor_near[: near_nt - ex]
    a_far = acceptor_near[ex:]
    d_total2, d_hits2 = _frame_total_and_hits(coverage, d_far, d_frame)
    a_total2, a_hits2 = _frame_total_and_hits(coverage, a_far, a_frame)
    spanning_sensitivity_p = _two_proportion_p(d_hits2, d_total2, a_hits2, a_total2)

    return {
        "donor_frame_share": (d_hits / d_total) if d_total > 0 else None,
        "acceptor_frame_share": (a_hits / a_total) if a_total > 0 else None,
        "frame_match_p": frame_match_p,
        "spanning_sensitivity_p": spanning_sensitivity_p,
    }


def score_junction_event(
    support: dict,
    *,
    donor_pos: Optional[int] = None,
    acceptor_pos: Optional[int] = None,
    strand: Optional[int] = None,
    donor_phase: Optional[int] = None,
    acceptor_phase: Optional[int] = None,
    coverage: Optional[Dict[int, float]] = None,
    chrom: Optional[str] = None,
    splice_context: Optional[SpliceContext] = None,
) -> dict:
    """Splice support with an overhang-confidence (identifiability) layer.

    support keys: span_conf, span_short, unspliced (weighted read counts).
      span_conf  — intron matches with ≥6 nt aligned both sides (confident)
      span_short — matches with short overhang (~ambiguous)
      unspliced  — aligned straight through the donor (intron retention)

    Headline metric: confident spanning count. psi = spliced-in ratio.

    The `donor_pos`/`acceptor_pos`/.../`coverage` kwargs are all optional and
    all-or-nothing: when every one of `donor_pos, acceptor_pos, strand,
    donor_phase, acceptor_phase, coverage` is given, this also runs
    `junction_internal_consistency` (§5) and folds its fields into evidence.
    Omit them (the default) for the pre-existing spanning-count-only
    behaviour -- e.g. a junction with no phase available for any translon
    (a pure context junction, see events.py) has nothing to anchor a frame
    to, so the internal-consistency check cannot run for it.
    """
    conf = float(support.get("span_conf", 0.0))
    short = float(support.get("span_short", 0.0))
    unspl = float(support.get("unspliced", 0.0))
    spanning = conf + short
    psi = (spanning / (spanning + unspl)) if (spanning + unspl) > 0 else None
    out = {
        "n_reads": spanning,
        "metric": conf,
        "metric_name": "junc_confident_spanning",
        "measurements": [
            {
                "feature_family": "junction_reads",
                "window_side": "junction",
                "span_conf": conf,
                "span_short": short,
                "unspliced": unspl,
            }
        ],
        "confident_spanning": conf,
        "short_spanning": short,
        "unspliced": unspl,
        "psi": psi,
    }
    # Explicit per-name checks rather than `None not in (...)`: the tuple form
    # reads well but tells a type checker nothing, so every argument below stays
    # Optional at the call site.
    if (
        donor_pos is not None
        and acceptor_pos is not None
        and strand is not None
        and donor_phase is not None
        and acceptor_phase is not None
        and coverage is not None
    ):
        out.update(
            junction_internal_consistency(
                donor_pos,
                acceptor_pos,
                strand,
                donor_phase,
                acceptor_phase,
                coverage,
                chrom=chrom,
                splice_context=splice_context,
            )
        )
    return out
