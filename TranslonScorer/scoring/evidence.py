"""Evidence records: the scorer's output, with no decision in it.

These are pure builders that turn pre-computed frame sums and per-position
coverage tallies into structured evidence dicts and long-form score rows. No
eligibility, call or confidence is made here (docs/evidence_architecture.md §5,
§9, §28): calls come from a versioned policy applied to stored rows
(``policy.apply_aspect_calls``), so a cut-off can change without rescoring.

Public API
----------
_RECORD_SCHEMA       — Polars schema for the long-form score table
_jsonable            — JSON-safe value coercion (inf → string)
elongation_evidence  — frame-sum tallies → elongation evidence dict
event_record         — raw evidence dict → one long-form record dict
unavailable_record   — a record for an event that could not be measured
"""

from __future__ import annotations

import json as _json
import math as _math
from typing import Dict, Optional

import polars as pl

# ---------------------------------------------------------------------------
# Long-form record schema (the single source of truth for a score row)
# ---------------------------------------------------------------------------

_RECORD_SCHEMA = {
    "event_id": pl.UInt64,
    "aspect": pl.Utf8,
    "group": pl.Utf8,
    "tier": pl.Utf8,
    "n_reads": pl.Float64,
    "metric": pl.Float64,
    "metric_name": pl.Utf8,
    "evidence": pl.Utf8,
    # MeasurementParams.version: how the measurements were made.
    "method_version": pl.Utf8,
    # Region-context annotation, NOT the BAM-NH-tag SupportsMappability/
    # mappability_ledger concept (coverage/base.py) — distinct prefix
    # deliberately avoids conflating the two. Whether it is "low" is a policy
    # question (policy.AspectCallPolicy.mappability_low), not stored here.
    "map_track_mean": pl.Float64,
    # Elongation only; null on init/term/junction rows. First-class (not
    # evidence-JSON-only) so translon-level composition can weight by codon
    # count instead of read count — see report.compose_block_detail and
    # _compose_per_translon's elongation_cif_approx.
    "cif": pl.Float64,
    "n_codons": pl.Int64,
    # Why no measurement could be made for this event (docs/
    # evidence_architecture.md §4.6, §10): e.g. "chromosome_not_found",
    # "provider_cannot_measure". Null when the event was measured — including
    # when it was measured and had zero reads, which is evidence, not absence.
    "unavailable_reason": pl.Utf8,
}


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _jsonable(v):
    """Coerce a value to JSON-safe form (replaces inf/nan with strings)."""
    if isinstance(v, dict):
        return {str(k): _jsonable(x) for k, x in v.items()}
    if isinstance(v, float) and (_math.isinf(v) or _math.isnan(v)):
        return "inf" if v > 0 else "-inf"
    return v


# ---------------------------------------------------------------------------
# Elongation evidence
# ---------------------------------------------------------------------------


def elongation_evidence(
    n: float,
    covered: int,
    clean_tot: float,
    clean_inf: float,
    cont_tot: float,
    cont_by_frame,  # list/array of length 3
    a_e: int,
    comp_frame: Dict[int, int],
    contended_nt: int,
    span_nt: int,
    cif_value: Optional[float] = None,
    n_codons: Optional[int] = None,
    cif_significance: Optional[dict] = None,
    cif_contiguity: Optional[dict] = None,
    body_uniformity_p: Optional[float] = None,
    codon_profile: Optional[dict] = None,
    count_statistics_unavailable: Optional[str] = None,
) -> dict:
    """Turn per-event frame sums into an elongation evidence dict.

    Shared by the scalar (score_elongation_event) and vectorised
    (score_elongation_batch) scorers so both produce identical evidence.

    Two of the Chothani et al. (2022) signature scores ride along here as
    evidence rather than as headline metrics, because the record schema
    carries exactly one metric per event and `elong_in_frame` already owns it:

    * ``overall_in_frame`` IS their PIF — frame-0 signal over total signal,
      across every position in the span. It is not a separate field because it
      would be a duplicate one; see docs and the CHANGELOG.
    * ``cif`` is their CIF, supplied by the caller (it needs the per-codon
      vector, which neither the prefix-sum kernel nor this function has).
      None when the span is not a whole number of codons or no vector was
      built. ``n_codons`` is the codon count that CIF was actually computed
      over (the caller's trimmed vector length // 3, not ``span_nt // 3`` —
      they differ whenever ``orf_signal_vector`` trims a partial codon at the
      phase-offset boundary), promoted alongside `cif` so translon-level
      composition can weight by codon count rather than read count.

    Note the headline ``metric`` stays ``clean_in_frame`` where available —
    PIF's uncontended-only sibling. The two differ exactly where events
    overlap in different frames, which is the case PIF cannot express.
    """
    cont_e = cont_by_frame[a_e]
    clean_in_frame = (clean_inf / clean_tot) if clean_tot else None
    identifiability = (cont_e / cont_tot) if cont_tot else None
    overall_in_frame = ((clean_inf + cont_e) / n) if n else 0.0
    # Breadth over codons carrying candidate-frame signal. The nucleotide
    # version (covered positions / span, kept as covered_nt_fraction) is
    # capped at 1/3 by precise P-site assignment — only one position per
    # codon is ever covered — so it rejected well-translated blocks. Without
    # a codon profile (direct callers) the nucleotide version is used.
    nt_breadth = (covered / span_nt) if span_nt else 0.0
    if codon_profile is not None:
        n_cod = codon_profile.get("n_codons") or 0
        breadth = (codon_profile["n_codons_candidate_frame"] / n_cod) if n_cod else 0.0
    else:
        breadth = nt_breadth

    competitor_share: Dict[int, float] = {
        cid: ((cont_by_frame[af] / cont_tot) if cont_tot else 0.0) for cid, af in comp_frame.items()
    }
    noise_frame = {0, 1, 2} - {a_e} - set(comp_frame.values())
    noise_share = (sum(cont_by_frame[f] for f in noise_frame) / cont_tot) if cont_tot else 0.0

    effective_in_frame = clean_in_frame if clean_in_frame is not None else overall_in_frame
    return {
        "n_reads": n,
        "covered_nt": covered,
        "metric": effective_in_frame,
        "metric_name": "elong_in_frame",
        "overall_in_frame": overall_in_frame,  # == Chothani PIF
        "cif": cif_value,
        "n_codons": n_codons,
        # Per-codon significance (low-depth-aware companion to `cif`) and its
        # contiguity/run-length summary. JSON-only (not schema columns). Null
        # on non-count signal units, with the reason below.
        "cif_significance": cif_significance,
        "count_statistics_unavailable": count_statistics_unavailable,
        "cif_contiguity": cif_contiguity,
        # Large p means frame-0 dominance is consistent across the body's two
        # halves, small p flags a local patch.
        "body_uniformity_p": body_uniformity_p,
        "breadth": breadth,
        "covered_nt_fraction": nt_breadth,
        "codon_profile": codon_profile,
        "span_nt": span_nt,
        "clean_in_frame": clean_in_frame,
        "contended_nt": contended_nt,
        "identifiability": identifiability,
        "competitor_share": competitor_share,
        "noise_share": noise_share,
    }


# ---------------------------------------------------------------------------
# Record serialisation
# ---------------------------------------------------------------------------


def event_record(
    event_id: int,
    aspect: str,
    group: str,
    tier: str,
    raw: dict,
    method_version: str = "v0",
) -> dict:
    """Serialise a raw evidence dict into one long-form record dict."""
    drop = {
        "metric",
        "metric_name",
        "n_reads",
        "map_track_mean",
        "cif",
        "n_codons",
        "unavailable_reason",
        "measurements",
        "codon_profile",
    }
    n_reads = float(raw.get("n_reads", 0.0) or 0.0)
    if n_reads == 0.0 and raw.get("unavailable_reason") is None:
        evidence_json = "{}"
    else:
        evidence = {k: _jsonable(v) for k, v in raw.items() if k not in drop}
        cif_sig = evidence.get("cif_significance")
        if isinstance(cif_sig, dict) and "sig_mask" in cif_sig:
            evidence["cif_significance"] = {k: v for k, v in cif_sig.items() if k != "sig_mask"}
        evidence_json = _json.dumps(evidence, separators=(",", ":"))
    m = raw.get("metric")
    mtm = raw.get("map_track_mean")
    cif_val = raw.get("cif")
    n_codons = raw.get("n_codons")
    return {
        "event_id": int(event_id),
        "aspect": aspect,
        "group": group,
        "tier": tier,
        "n_reads": n_reads,
        "metric": (None if m is None else float(m)),
        "metric_name": raw.get("metric_name"),
        "evidence": evidence_json,
        "method_version": method_version,
        "map_track_mean": (None if mtm is None else float(mtm)),
        "cif": (None if cif_val is None else float(cif_val)),
        "n_codons": (None if n_codons is None else int(n_codons)),
        "unavailable_reason": raw.get("unavailable_reason"),
    }


# ---------------------------------------------------------------------------
# Events that could not be measured
# ---------------------------------------------------------------------------

# Headline metric name per aspect, so an unmeasured row still says what it
# would have held.
METRIC_NAMES = {
    "init": "init_rise",
    "elongation": "elong_in_frame",
    "term": "term_drop",
    "junction": "junc_confident_spanning",
}


def unavailable_record(
    event_id: int,
    aspect: str,
    group: str,
    tier: str,
    reason: str,
    method_version: str = "v0",
) -> dict:
    """A record for an event whose measurement could not be made at all.

    Every event gets a row: an unmeasured event is reported as such, with the
    reason, instead of disappearing (docs/evidence_architecture.md §4.6).
    """
    raw = {
        "n_reads": 0.0,
        "metric": None,
        "metric_name": METRIC_NAMES[aspect],
        "unavailable_reason": reason,
    }
    return event_record(event_id, aspect, group, tier, raw, method_version)
