"""Four-stage locus annotation engine built on 0.5.3 multi-axis event outputs.

Implements the TranslonScorer Annotation Policy v0.1 contract without modifying
event stores or 0.5.3 scoring math.  Consumes the semantic per-axis columns
produced by :func:`TranslonScorer.policy.classify_events` /
:func:`TranslonScorer.workflows.report_workflow` and produces a stratified,
auditable annotation release:

* Stage 1 — separate locus-level ``translation_evidence_status`` from
  candidate-model proof (no ad-hoc standalone p-value / z-score cutoffs).
* Stage 2 — normalize chromosome names, strand, and stop-codon convention
  (shifting stop-excluded coordinates by 3 nt in transcript orientation), then
  evaluate compatibility, observability, and contradictions before selection.
* Stage 3 — resolve competing models deterministically inside each normalized
  ``(chrom, strand, terminal_key, isoform_context)`` group (multi-start
  retention, upstream scanning prior, multiframe frame-specific support,
  shared-body single representative, and readthrough primary retention).
* Stage 4 — emit ``annotation_status``, ``model_basis``,
  ``annotation_reason_code``, ``model_group_id``, ``competing_candidates``, and
  provenance, plus stratified release slices and exclusion sidecars.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Mapping, Optional

import polars as pl

POLICY_NAME = "translon_annotation"
POLICY_VERSION = "v0.1"

ANNOTATION_STATUSES: tuple[str, ...] = (
    "annotated_translon",
    "annotated_parsimonious",
    "ambiguous",
    "unassessable",
    "not_supported",
)

TRANSLATION_EVIDENCE_STATUSES: tuple[str, ...] = (
    "strong",
    "supported",
    "multiframe_supported",
    "local_supported",
    "weak",
    "contradicted",
    "unassessable",
)

MODEL_BASES: tuple[str, ...] = (
    "direct_unique",
    "direct_multi_start",
    "direct_winner_with_margin",
    "multiframe_overlapping",
    "parsimonious_upstream_aug_scanning_prior",
    "parsimonious_upstream_tiebreak",
    "parsimonious_near_cognate_onset",
    "parsimonious_shared_body",
    "parsimonious_partial_body_unassessable",
    "none",
)

ANNOTATION_REASON_CODES: tuple[str, ...] = (
    "direct_unique_model",
    "direct_multi_start_supported",
    "direct_winner_with_margin",
    "multiframe_frame_supported",
    "scanning_prior_upstream_aug",
    "upstream_tiebreak_unobserved_starts",
    "near_cognate_onset_fallback",
    "shared_body_unresolved",
    "partial_body_unassessable_inferred",
    "upstream_aug_assessable_not_called",
    "body_assessable_not_called",
    "readthrough_primary_retained",
    "insufficient_observability",
    "alt_frame_contradicted",
    "coverage_only_input",
    "unnormalisable_coordinates",
)

DEFERRED_JUNCTION_REASON = "coverage_only_input"

_CANONICAL_STARTS = frozenset({"ATG", "AUG"})
_NEAR_COGNATE_STARTS = frozenset({"CTG", "CUG", "GTG", "GUG", "TTG", "UUG", "ACG", "ATT", "AUU"})

_SUPPORTED_INIT_STATES = frozenset({"init_supported", "init_local_supported"})
_SUPPORTED_TERM_STATES = frozenset({"term_supported", "term_local_supported"})
_READTHROUGH_TERM_STATES = frozenset({"termination_readthrough_or_ambiguous"})
_SUPPORTED_ELONG_STATES = frozenset(
    {
        "elongation_supported_unique",
        "elongation_supported_shared",
        "elongation_supported_multiframe",
        "elongation_local_supported",
    }
)


@dataclass(frozen=True)
class LocusAnnotationConfig:
    """Versioned parameters for the v0.1 locus annotation layer."""

    policy_name: str = POLICY_NAME
    policy_version: str = POLICY_VERSION
    start_margin: float = 0.5
    mappability_available: bool = False
    defer_coverage_only_junctions: bool = True
    source_label: str = ""
    release_label: str = ""


def _normalize_chrom(value: Any) -> Optional[str]:
    if value is None:
        return None
    s = str(value).strip()
    if not s:
        return None
    if s in ("MT", "chrMT"):
        return "chrM"
    if s.startswith("chr"):
        return s
    return f"chr{s}"


def _normalize_strand(value: Any) -> Optional[str]:
    if value is None:
        return None
    s = str(value).strip()
    if s in ("+", "1", "+1"):
        return "+"
    if s in ("-", "-1"):
        return "-"
    return None


def _normalize_stop_coord(
    start: Optional[int],
    stop: Optional[int],
    strand: str,
    stop_included: bool,
) -> tuple[Optional[int], Optional[int]]:
    """Normalize coordinates to stop-included convention.

    When ``stop_included`` is ``False``, shift the 3' terminal coordinate by
    3 nt in transcript orientation (+3 on ``+``, -3 on ``-``) so stop-excluded
    and stop-included caller models share the same ``terminal_key``.
    """
    if start is None or stop is None:
        return (None, None)
    if stop_included:
        return (int(start), int(stop))
    if strand == "+":
        return (int(start), int(stop) + 3)
    return (int(start) - 3, int(stop))


def _is_unassessable_state(state: Optional[str], obs: Optional[str]) -> bool:
    if obs == "unassessable":
        return True
    if state is None:
        return True
    return state.endswith("_unassessable")


def _stage1_translation_evidence(row: Mapping[str, Any]) -> str:
    """Stage 1: derive locus-level translation evidence from 0.5.3 states."""
    elong_state = row.get("elongation_state")
    init_state = row.get("init_state")
    term_state = row.get("term_state")
    elong_obs = row.get("elongation_observability")

    if elong_state == "elongation_supported_unique":
        if init_state == "init_supported" and term_state in _SUPPORTED_TERM_STATES:
            return "strong"
        return "supported"
    if elong_state == "elongation_supported_shared":
        return "supported"
    if elong_state == "elongation_supported_multiframe":
        return "multiframe_supported"
    if elong_state == "elongation_local_supported":
        return "local_supported"
    if elong_state == "elongation_contradicted":
        return "contradicted"
    if init_state == "init_supported" or term_state == "term_supported":
        return "local_supported"
    if elong_state == "elongation_weak_low_depth" and elong_obs != "unassessable":
        return "weak"
    return "unassessable"


def _candidate_evidence_rank(row: Mapping[str, Any]) -> float:
    """Deterministic evidence score derived strictly from 0.5.3 states."""
    init_state = row.get("init_state")
    elong_state = row.get("elongation_state")
    term_state = row.get("term_state")
    score = 0.0
    if init_state == "init_supported":
        score += 3.0
    elif init_state == "init_local_supported":
        score += 2.0
    elif init_state == "init_unresolved":
        score += 0.5
    if elong_state == "elongation_supported_unique":
        score += 3.0
    elif elong_state == "elongation_supported_shared":
        score += 2.0
    elif elong_state == "elongation_supported_multiframe":
        score += 2.0
    elif elong_state == "elongation_local_supported":
        score += 1.0
    if term_state in _SUPPORTED_TERM_STATES:
        score += 1.0
    elif term_state in _READTHROUGH_TERM_STATES:
        score += 0.5
    return score


def _start_5p_sort_key(strand: str, start: int, stop: int) -> int:
    """Smaller key = closer to TSS (5'-most in transcript orientation)."""
    return int(start) if strand == "+" else -int(stop)


def annotate_candidates(
    candidates: pl.DataFrame,
    config: LocusAnnotationConfig = LocusAnnotationConfig(),
) -> tuple[pl.DataFrame, pl.DataFrame]:
    """Run the 4-stage v0.1 annotation policy on a candidate DataFrame.

    Returns ``(master_table, excluded_unnormalisable)``.  The output order is
    deterministic and completely independent of input row order.
    """
    if candidates.is_empty():
        empty_master = candidates.with_columns(
            pl.lit(None, dtype=pl.Utf8).alias("norm_chrom"),
            pl.lit(None, dtype=pl.Utf8).alias("norm_strand"),
            pl.lit(None, dtype=pl.Int64).alias("norm_start"),
            pl.lit(None, dtype=pl.Int64).alias("norm_stop"),
            pl.lit(None, dtype=pl.Utf8).alias("terminal_key"),
            pl.lit(None, dtype=pl.Utf8).alias("model_group_id"),
            pl.lit(None, dtype=pl.Utf8).alias("translation_evidence_status"),
            pl.lit(None, dtype=pl.Utf8).alias("annotation_status"),
            pl.lit(None, dtype=pl.Utf8).alias("model_basis"),
            pl.lit(None, dtype=pl.Utf8).alias("annotation_reason_code"),
            pl.lit(None, dtype=pl.Utf8).alias("competing_candidates"),
            pl.lit(config.mappability_available).alias("mappability_available"),
            pl.lit(config.policy_name).alias("annotation_policy"),
            pl.lit(config.policy_version).alias("annotation_policy_version"),
        )
        return (empty_master, empty_master.clear())

    # Stage 2a: normalize chrom, strand, and stop-codon convention
    normalized_rows: list[dict[str, Any]] = []
    unnorm_rows: list[dict[str, Any]] = []

    for idx, raw in enumerate(candidates.iter_rows(named=True)):
        cid = str(raw.get("candidate_id") if raw.get("candidate_id") is not None else f"row_{idx}")
        n_chrom = _normalize_chrom(raw.get("chrom"))
        n_strand = _normalize_strand(raw.get("strand"))
        stop_inc = bool(True if raw.get("stop_included") is None else raw.get("stop_included"))
        raw_start = raw.get("start")
        raw_stop = raw.get("stop")
        s_int = int(raw_start) if isinstance(raw_start, (int, float)) else None
        e_int = int(raw_stop) if isinstance(raw_stop, (int, float)) else None
        n_start, n_stop = (
            _normalize_stop_coord(s_int, e_int, n_strand, stop_inc)
            if n_strand is not None
            else (None, None)
        )
        if (
            n_chrom is None
            or n_strand is None
            or n_start is None
            or n_stop is None
            or n_stop <= n_start
        ):
            rec = dict(raw)
            rec.update(
                {
                    "candidate_id": cid,
                    "norm_chrom": n_chrom,
                    "norm_strand": n_strand,
                    "norm_start": n_start,
                    "norm_stop": n_stop,
                    "terminal_key": None,
                    "model_group_id": None,
                    "translation_evidence_status": "unassessable",
                    "annotation_status": "unassessable",
                    "model_basis": "none",
                    "annotation_reason_code": "unnormalisable_coordinates",
                    "competing_candidates": None,
                    "mappability_available": config.mappability_available,
                    "annotation_policy": config.policy_name,
                    "annotation_policy_version": config.policy_version,
                }
            )
            unnorm_rows.append(rec)
            continue

        term_pos = n_stop if n_strand == "+" else n_start
        term_key = f"{n_chrom}:{n_strand}:{term_pos}"
        iso_ctx = str(raw.get("isoform_context") or "default")
        group_id = f"{term_key}|{iso_ctx}"

        rec = dict(raw)
        rec["candidate_id"] = cid
        rec["norm_chrom"] = n_chrom
        rec["norm_strand"] = n_strand
        rec["norm_start"] = n_start
        rec["norm_stop"] = n_stop
        rec["terminal_key"] = term_key
        rec["model_group_id"] = group_id
        rec["mappability_available"] = config.mappability_available
        rec["annotation_policy"] = config.policy_name
        rec["annotation_policy_version"] = config.policy_version
        # Stage 1: translation evidence separated from model proof
        rec["translation_evidence_status"] = _stage1_translation_evidence(raw)
        rec["_ev_score"] = _candidate_evidence_rank(raw)
        rec["_start_5p"] = _start_5p_sort_key(n_strand, n_start, n_stop)
        rec["_stop_included_orig"] = stop_inc
        # Preserve deferred BigWig-only junction reason cleanly
        if (
            config.defer_coverage_only_junctions
            and raw.get("junction_observability") == "unassessable"
            and not raw.get("junction_reason")
        ):
            rec["junction_reason"] = DEFERRED_JUNCTION_REASON
        normalized_rows.append(rec)

    # Group deterministically by model_group_id
    groups: dict[str, list[dict[str, Any]]] = {}
    for rec in normalized_rows:
        groups.setdefault(str(rec["model_group_id"]), []).append(rec)

    resolved_rows: list[dict[str, Any]] = []
    for group_id in sorted(groups):
        members = sorted(groups[group_id], key=lambda r: (r["_start_5p"], r["candidate_id"]))
        all_ids = [str(r["candidate_id"]) for r in members]

        # Check which members have supported starts, positive translation evidence,
        # or assessable-but-uncalled upstream AUGs (which block only that candidate).
        supported_start_ids = {
            r["candidate_id"] for r in members if r.get("init_state") in _SUPPORTED_INIT_STATES
        }
        any_body_supported = any(
            r.get("elongation_state") in _SUPPORTED_ELONG_STATES for r in members
        )
        any_term_supported = any(r.get("term_state") in _SUPPORTED_TERM_STATES for r in members)
        any_ev = any_body_supported or any_term_supported or bool(supported_start_ids)

        # Deterministic ranking by evidence score (tie-break: 5'-most, candidate_id)
        ranked = sorted(members, key=lambda r: (-r["_ev_score"], r["_start_5p"], r["candidate_id"]))
        top_score = ranked[0]["_ev_score"]
        second_score = ranked[1]["_ev_score"] if len(ranked) > 1 else -1.0
        has_clear_margin = len(ranked) > 1 and (top_score - second_score) >= config.start_margin

        # Check whether the group is purely shared-body with no distinct start proof
        shared_body_only = (
            len(members) > 1
            and not supported_start_ids
            and not has_clear_margin
            and any(r.get("elongation_state") == "elongation_supported_shared" for r in members)
        )

        # Find the 5'-most compatible unassessable upstream AUG (scanning prior)
        unassessable_augs = [
            r
            for r in members
            if str(r.get("start_codon") or "").upper() in _CANONICAL_STARTS
            and _is_unassessable_state(r.get("init_state"), r.get("init_observability"))
        ]
        scanning_prior_id = (
            sorted(unassessable_augs, key=lambda r: (r["_start_5p"], r["candidate_id"]))[0][
                "candidate_id"
            ]
            if unassessable_augs
            else None
        )

        # Track upstream assessable-not-called AUGs — they block THAT candidate only
        # (never downstream compatible models).
        upstream_blocked_ids = {
            r["candidate_id"]
            for r in members
            if str(r.get("start_codon") or "").upper() in _CANONICAL_STARTS
            and r.get("init_observability") in ("testable", "limited")
            and r.get("init_state") in ("init_contradicted", "init_weak")
            and any_body_supported
        }

        for r in members:
            cid = str(r["candidate_id"])
            others = [x for x in all_ids if x != cid]
            competing = ",".join(others) if others else None
            ev_status = r["translation_evidence_status"]
            init_state = r.get("init_state")
            elong_state = r.get("elongation_state")
            elong_obs = r.get("elongation_observability")
            term_state = r.get("term_state")
            codon = str(r.get("start_codon") or "").upper()

            status: str
            basis: str
            reason: str

            # Stage 2b: contradictions & observability checked before selection
            if ev_status == "contradicted":
                status, basis, reason = "not_supported", "none", "alt_frame_contradicted"
            elif cid in upstream_blocked_ids and cid not in supported_start_ids:
                status, basis, reason = (
                    "ambiguous",
                    "none",
                    "upstream_aug_assessable_not_called",
                )
            elif (
                elong_obs in ("testable", "limited")
                and elong_state in ("elongation_weak_low_depth", "elongation_ambiguous")
                and (init_state in _SUPPORTED_INIT_STATES or term_state in _SUPPORTED_TERM_STATES)
            ):
                status, basis, reason = "ambiguous", "none", "body_assessable_not_called"
            elif not any_ev and ev_status in ("unassessable", "weak"):
                status, basis, reason = "unassessable", "none", "insufficient_observability"
            # Stage 3 & 4: model resolution with explicit basis
            elif elong_state == "elongation_supported_multiframe":
                if cid in supported_start_ids:
                    status, basis, reason = (
                        "annotated_translon",
                        "multiframe_overlapping",
                        "multiframe_frame_supported",
                    )
                else:
                    status, basis, reason = (
                        "annotated_parsimonious",
                        "multiframe_overlapping",
                        "multiframe_frame_supported",
                    )
            elif term_state in _READTHROUGH_TERM_STATES and elong_state in _SUPPORTED_ELONG_STATES:
                status = (
                    "annotated_translon"
                    if (
                        len(members) == 1
                        or cid in supported_start_ids
                        or (has_clear_margin and cid == ranked[0]["candidate_id"])
                    )
                    else "annotated_parsimonious"
                )
                basis = "direct_unique" if len(members) == 1 else "direct_winner_with_margin"
                reason = "readthrough_primary_retained"
            elif len(members) == 1 and elong_state in _SUPPORTED_ELONG_STATES:
                if init_state in _SUPPORTED_INIT_STATES and r.get("elongation_attribution") in (
                    "unique",
                    None,
                ):
                    status, basis, reason = (
                        "annotated_translon",
                        "direct_unique",
                        "direct_unique_model",
                    )
                elif init_state in _SUPPORTED_INIT_STATES:
                    status, basis, reason = (
                        "annotated_parsimonious",
                        "parsimonious_shared_body",
                        "shared_body_unresolved",
                    )
                elif codon in _CANONICAL_STARTS and _is_unassessable_state(
                    init_state, r.get("init_observability")
                ):
                    status, basis, reason = (
                        "annotated_parsimonious",
                        "parsimonious_upstream_aug_scanning_prior",
                        "scanning_prior_upstream_aug",
                    )
                elif codon in _NEAR_COGNATE_STARTS and _is_unassessable_state(
                    init_state, r.get("init_observability")
                ):
                    status, basis, reason = (
                        "annotated_parsimonious",
                        "parsimonious_near_cognate_onset",
                        "near_cognate_onset_fallback",
                    )
                else:
                    status, basis, reason = (
                        "annotated_parsimonious",
                        "parsimonious_partial_body_unassessable",
                        "partial_body_unassessable_inferred",
                    )
            elif len(supported_start_ids) >= 2 and cid in supported_start_ids:
                status, basis, reason = (
                    "annotated_translon",
                    "direct_multi_start",
                    "direct_multi_start_supported",
                )
            elif has_clear_margin and cid == ranked[0]["candidate_id"]:
                status, basis, reason = (
                    "annotated_translon",
                    "direct_winner_with_margin",
                    "direct_winner_with_margin",
                )
            elif cid in supported_start_ids and (
                elong_state in _SUPPORTED_ELONG_STATES
                or _is_unassessable_state(elong_state, elong_obs)
            ):
                if elong_state in _SUPPORTED_ELONG_STATES:
                    status, basis, reason = (
                        "annotated_translon",
                        "direct_multi_start",
                        "direct_multi_start_supported",
                    )
                else:
                    status, basis, reason = (
                        "annotated_parsimonious",
                        "parsimonious_partial_body_unassessable",
                        "partial_body_unassessable_inferred",
                    )
            elif shared_body_only and cid == ranked[0]["candidate_id"]:
                # Emit one unresolved representative unit for shared body signal
                status, basis, reason = (
                    "annotated_parsimonious",
                    "parsimonious_shared_body",
                    "shared_body_unresolved",
                )
            elif any_ev and cid == scanning_prior_id:
                status, basis, reason = (
                    "annotated_parsimonious",
                    "parsimonious_upstream_aug_scanning_prior",
                    "scanning_prior_upstream_aug",
                )
            elif (
                any_ev
                and not supported_start_ids
                and not has_clear_margin
                and cid == members[0]["candidate_id"]
            ):
                status, basis, reason = (
                    "annotated_parsimonious",
                    "parsimonious_upstream_tiebreak",
                    "upstream_tiebreak_unobserved_starts",
                )
            elif ev_status == "unassessable" or elong_obs == "unassessable":
                status, basis, reason = "unassessable", "none", "insufficient_observability"
            else:
                status, basis, reason = "ambiguous", "none", "shared_body_unresolved"

            out_rec = {k: v for k, v in r.items() if not k.startswith("_")}
            out_rec["annotation_status"] = status
            out_rec["model_basis"] = basis
            out_rec["annotation_reason_code"] = reason
            out_rec["competing_candidates"] = competing
            resolved_rows.append(out_rec)

    # Deterministic final ordering independent of input row order
    resolved_rows.sort(
        key=lambda r: (
            str(r["norm_chrom"]),
            str(r["norm_strand"]),
            str(r["terminal_key"]),
            _start_5p_sort_key(str(r["norm_strand"]), int(r["norm_start"]), int(r["norm_stop"])),
            str(r["candidate_id"]),
        )
    )
    unnorm_rows.sort(key=lambda r: str(r["candidate_id"]))

    master_df = (
        pl.from_dicts(resolved_rows, infer_schema_length=None) if resolved_rows else pl.DataFrame()
    )
    unnorm_df = (
        pl.from_dicts(unnorm_rows, infer_schema_length=None) if unnorm_rows else pl.DataFrame()
    )
    return (master_df, unnorm_df)


def summarize_loci(master: pl.DataFrame) -> pl.DataFrame:
    """Roll up annotated candidates by normalized ``model_group_id``."""
    if master.is_empty():
        return pl.DataFrame()
    return (
        master.group_by(["model_group_id", "norm_chrom", "norm_strand", "terminal_key"])
        .agg(
            pl.len().alias("n_candidates"),
            (pl.col("annotation_status") == "annotated_translon")
            .sum()
            .alias("n_annotated_translon"),
            (pl.col("annotation_status") == "annotated_parsimonious")
            .sum()
            .alias("n_annotated_parsimonious"),
            (pl.col("annotation_status") == "ambiguous").sum().alias("n_ambiguous"),
            (pl.col("annotation_status") == "unassessable").sum().alias("n_unassessable"),
            (pl.col("annotation_status") == "not_supported").sum().alias("n_not_supported"),
        )
        .sort(["norm_chrom", "norm_strand", "terminal_key", "model_group_id"])
    )


def _write_bed_slice(df: pl.DataFrame, path: Path) -> None:
    """Write a BED6/BED12 view preserving normalized coordinates and strand."""
    if df.is_empty():
        path.write_text("", encoding="utf-8")
        return
    lines: list[str] = []
    for r in df.iter_rows(named=True):
        chrom = r["norm_chrom"]
        start = int(r["norm_start"])
        end = int(r["norm_stop"])
        name = f"{r['candidate_id']}|{r['annotation_status']}|{r['model_basis']}"
        score = 1000 if r["annotation_status"] == "annotated_translon" else 500
        strand = r["norm_strand"]
        lines.append(f"{chrom}\t{start}\t{end}\t{name}\t{score}\t{strand}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_annotation_release(
    master: pl.DataFrame,
    unnormalisable: pl.DataFrame,
    out_dir: str | Path,
    *,
    config: LocusAnnotationConfig = LocusAnnotationConfig(),
) -> dict[str, Any]:
    """Write the stratified v0.1 annotation release and audit bundle."""
    root = Path(out_dir)
    root.mkdir(parents=True, exist_ok=True)
    master_dir = root / "master"
    slices_dir = root / "slices"
    master_dir.mkdir(exist_ok=True)
    slices_dir.mkdir(exist_ok=True)

    # 1. Master table partitioned by chrom
    if not master.is_empty():
        for chrom in sorted(master["norm_chrom"].unique().to_list()):
            part = master.filter(pl.col("norm_chrom") == chrom)
            cdir = master_dir / f"chrom={chrom}"
            cdir.mkdir(parents=True, exist_ok=True)
            part.write_parquet(cdir / "part.parquet")

    # 2. Locus / group summary table
    loci = summarize_loci(master)
    loci.write_parquet(root / "locus_summary.parquet")
    if not loci.is_empty():
        loci.write_csv(root / "locus_summary.tsv", separator="\t")

    # 3. Named slices (materialized from master, never hard-dropped in scoring)
    primary = (
        master.filter(pl.col("annotation_status") == "annotated_translon")
        if not master.is_empty()
        else master
    )
    comprehensive = (
        master.filter(
            pl.col("annotation_status").is_in(["annotated_translon", "annotated_parsimonious"])
        )
        if not master.is_empty()
        else master
    )
    triage_ambig = (
        master.filter(pl.col("annotation_status") == "ambiguous")
        if not master.is_empty()
        else master
    )
    triage_unass = (
        master.filter(pl.col("annotation_status") == "unassessable")
        if not master.is_empty()
        else master
    )
    triage_notsup = (
        master.filter(pl.col("annotation_status") == "not_supported")
        if not master.is_empty()
        else master
    )

    primary.write_parquet(slices_dir / "primary.parquet")
    comprehensive.write_parquet(slices_dir / "comprehensive.parquet")
    triage_ambig.write_parquet(slices_dir / "triage_ambiguous.parquet")
    triage_unass.write_parquet(slices_dir / "triage_unassessable.parquet")
    triage_notsup.write_parquet(slices_dir / "triage_not_supported.parquet")
    _write_bed_slice(primary, slices_dir / "primary.bed")
    _write_bed_slice(comprehensive, slices_dir / "comprehensive.bed")

    # 4. Provenance & exclusion sidecars
    unnormalisable.write_parquet(root / "exclusions_unnormalisable.parquet")
    qc_rows = [
        {"category": "annotated_translon", "count": int(primary.height)},
        {
            "category": "annotated_parsimonious",
            "count": int(comprehensive.height - primary.height),
        },
        {"category": "ambiguous", "count": int(triage_ambig.height)},
        {"category": "unassessable", "count": int(triage_unass.height)},
        {"category": "not_supported", "count": int(triage_notsup.height)},
        {"category": "unnormalisable_excluded", "count": int(unnormalisable.height)},
    ]
    pl.from_dicts(qc_rows).write_csv(root / "exclusions_qc_summary.tsv", separator="\t")

    n_deferred_junc = (
        int(master.filter(pl.col("junction_reason") == DEFERRED_JUNCTION_REASON).height)
        if (not master.is_empty() and "junction_reason" in master.columns)
        else 0
    )
    provenance = {
        "policy_name": config.policy_name,
        "policy_version": config.policy_version,
        "source_label": config.source_label,
        "release_label": config.release_label,
        "mappability_available": config.mappability_available,
        "defer_coverage_only_junctions": config.defer_coverage_only_junctions,
        "n_master": int(master.height),
        "n_loci": int(loci.height),
        "n_primary": int(primary.height),
        "n_comprehensive": int(comprehensive.height),
        "n_ambiguous": int(triage_ambig.height),
        "n_unassessable": int(triage_unass.height),
        "n_not_supported": int(triage_notsup.height),
        "n_unnormalisable": int(unnormalisable.height),
        "n_deferred_junction_coverage_only": n_deferred_junc,
        "stop_convention": "normalized_stop_included (+3bp shift on +, -3bp on - when stop_included=False)",
    }
    (root / "provenance.json").write_text(json.dumps(provenance, indent=2), encoding="utf-8")
    return provenance
