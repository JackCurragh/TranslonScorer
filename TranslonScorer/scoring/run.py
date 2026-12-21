"""End-to-end event scoring.

One scorer for every coverage source. Elongation is batched through prefix
sums; init/term/junction are a per-event loop. An independent scalar
implementation is kept in ``tests/reference_scorer.py`` and diffed against
this one — deliberately outside product code, so there is only ever one
scoring path shipping.

Public API
----------
DEFAULT_PARAMS          — default MeasurementParams instance
measure_initiation_sites — start-codon peak rows on an initiation-enriched assay (LTM, HARR)
score_elongation_batch  — batched elongation: prefix sums → {event_id: dict}
score_events            — score an event table against coverage → pl.DataFrame
"""

from __future__ import annotations

from typing import Dict, List, Optional, Sequence

import numpy as _np
import polars as pl

from TranslonScorer.events import SpliceContext
from TranslonScorer.model import MeasurementParams
from TranslonScorer.scoring.aspects import (
    elongation_measurements,
    elongation_profile_stats,
    score_initiation_event,
    score_junction_event,
    score_termination_event,
    site_peak_rows,
    zero_elongation_profile_stats,
    zero_frame_window_row,
)
from TranslonScorer.scoring.evidence import (
    _RECORD_SCHEMA,
    elongation_evidence,
    event_record,
)
from TranslonScorer.scoring.primitives import (
    orf_signal_vector_and_fragment,
    prefix_sums,
    range_sums,
    zero_signal_fragment,
)
from TranslonScorer.scoring.registry import FAMILIES

DEFAULT_PARAMS = MeasurementParams()


# ---------------------------------------------------------------------------
# Vectorised elongation kernel
# ---------------------------------------------------------------------------


def _accumulate_contended_coverage(
    overlaps_df: Optional[pl.DataFrame],
    elong: pl.DataFrame,
    row_of_event: Dict[int, int],
    strand: "_np.ndarray",
    pos_sorted: "_np.ndarray",
    cum_total: "_np.ndarray",
    cum_by_frame: List,
    n_events: int,
):
    """Sum competitor (overlapping-event) coverage per elongation event.

    For each elongation event, the coverage contributed by other events that
    overlap it (its "competitors") must be subtracted before scoring, so
    contended reads aren't double-counted. Returns four aligned outputs:

      contended_total[n_events]        competitor read total per event
      contended_frame[n_events, 3]     competitor reads per frame per event
      contended_nt[n_events]           competitor-covered nt per event
      competitor_frames{row: {comp_id: comp_a_site_frame}}
    """
    contended_total = _np.zeros(n_events)
    contended_frame = _np.zeros((n_events, 3))
    contended_nt = _np.zeros(n_events)
    competitor_frames: Dict[int, dict] = {}
    if overlaps_df is None or overlaps_df.is_empty():
        return contended_total, contended_frame, contended_nt, competitor_frames

    overlaps = (
        overlaps_df.with_columns(
            [
                pl.col("event_id").cast(pl.UInt64),
                pl.col("other_event_id").cast(pl.UInt64),
            ]
        )
        .filter(pl.col("event_id").is_in(elong["event_id"].cast(pl.UInt64).implode()))
        .sort(["event_id", "overlap_start"])
    )
    if overlaps.is_empty():
        return contended_total, contended_frame, contended_nt, competitor_frames

    # Merge each event's overlap intervals, collecting flat (start, end, row)
    # segments to sum in one vectorised range_sums call.
    seg_starts: List[int] = []
    seg_ends: List[int] = []
    seg_rows: List[int] = []
    for event_id, grp in overlaps.group_by("event_id", maintain_order=True):
        row = row_of_event[int(event_id[0] if isinstance(event_id, tuple) else event_id)]
        intervals = sorted(zip(grp["overlap_start"].to_list(), grp["overlap_end"].to_list()))
        cur_start, cur_end = intervals[0]
        merged = []
        for start, end in intervals[1:]:
            if start <= cur_end:
                cur_end = max(cur_end, end)
            else:
                merged.append((cur_start, cur_end))
                cur_start, cur_end = start, end
        merged.append((cur_start, cur_end))
        for start, end in merged:
            seg_starts.append(start)
            seg_ends.append(end)
            seg_rows.append(row)
        for comp_id, comp_phase in zip(
            grp["other_event_id"].to_list(), grp["comp_phase"].to_list()
        ):
            comp_frame = (-comp_phase) % 3 if strand[row] > 0 else comp_phase % 3
            competitor_frames.setdefault(row, {})[int(comp_id)] = int(comp_frame)

    seg_start = _np.array(seg_starts, dtype=_np.int64)
    seg_end = _np.array(seg_ends, dtype=_np.int64)
    seg_row = _np.array(seg_rows)
    seg_total, seg_frame, _ = range_sums(pos_sorted, cum_total, cum_by_frame, seg_start, seg_end)
    _np.add.at(contended_total, seg_row, seg_total)
    _np.add.at(contended_frame, seg_row, seg_frame)
    _np.add.at(contended_nt, seg_row, (seg_end - seg_start))
    return contended_total, contended_frame, contended_nt, competitor_frames


def score_elongation_batch(
    elong: pl.DataFrame,
    overlaps_df: Optional[pl.DataFrame],
    cov_pos: "_np.ndarray",
    cov_cnt: "_np.ndarray",
    params: MeasurementParams = DEFAULT_PARAMS,
    *,
    count_units: bool = True,
) -> Dict[int, dict]:
    """Vectorised elongation: per-event per-frame sums via coverage prefix sums,
    then shared elongation_evidence. Identical evidence to the scalar path;
    only the summation is vectorised."""
    if elong.is_empty():
        return {}
    pos_sorted, cum_total, cum_by_frame = prefix_sums(cov_pos, cov_cnt)
    # cum_total is a prefix array (len n+1, [0] = 0), so this recovers the
    # sorted counts without a second argsort. Needed because CIF is per-codon
    # and cannot be derived from event-level frame sums.
    cnt_sorted = _np.diff(cum_total)
    event_ids = elong["event_id"].to_numpy()
    starts = elong["start"].to_numpy().astype(_np.int64)
    ends = elong["end"].to_numpy().astype(_np.int64)
    phase = elong["phase"].to_numpy().astype(_np.int64)
    strand = elong["strand"].to_numpy().astype(_np.int64)
    expected_frame = _np.where(strand > 0, _np.mod(-phase, 3), _np.mod(phase, 3))

    lo_idx = _np.searchsorted(pos_sorted, starts, side="left")
    hi_idx = _np.searchsorted(pos_sorted, ends, side="left")
    total_reads = cum_total[hi_idx] - cum_total[lo_idx]
    frame_reads = _np.stack(
        [cum_by_frame[f][hi_idx] - cum_by_frame[f][lo_idx] for f in range(3)], axis=-1
    )
    covered_positions = hi_idx - lo_idx
    row_of_event = {int(e): i for i, e in enumerate(event_ids)}

    (
        contended_total,
        contended_frame,
        contended_nt,
        competitor_frames,
    ) = _accumulate_contended_coverage(
        overlaps_df,
        elong,
        row_of_event,
        strand,
        pos_sorted,
        cum_total,
        cum_by_frame,
        len(event_ids),
    )

    out: Dict[int, dict] = {}
    for row, event_id in enumerate(event_ids):
        s_i = int(starts[row])
        e_i = int(ends[row])
        ef_i = int(expected_frame[row])
        st_i = int(strand[row])
        lo_i = int(lo_idx[row])
        hi_i = int(hi_idx[row])
        span_nt = e_i - s_i
        clean_total = float(total_reads[row] - contended_total[row])
        clean_in_frame = float(frame_reads[row][ef_i] - contended_frame[row][ef_i])
        if hi_i <= lo_i:
            frame_offset = (e_i - 1 - ef_i) % 3 if st_i < 0 else (ef_i - s_i) % 3
            n_cod = max(span_nt - frame_offset, 0) // 3 if span_nt > 0 else 0
            fragment = zero_signal_fragment(span_nt, frame_offset)
            profile_stats = zero_elongation_profile_stats(n_cod, params, count_units=count_units)
            ev = elongation_evidence(
                float(total_reads[row]),
                int(covered_positions[row]),
                clean_total,
                clean_in_frame,
                float(contended_total[row]),
                list(map(float, contended_frame[row])),
                ef_i,
                competitor_frames.get(row, {}),
                int(contended_nt[row]),
                span_nt,
                **profile_stats,
            )
            meas = elongation_measurements(
                frame_reads[row].tolist(),
                list(map(float, contended_frame[row])),
                ef_i,
                st_i,
                covered=int(covered_positions[row]),
                span_nt=span_nt,
                contended_nt=int(contended_nt[row]),
                profile=ev["codon_profile"],
                competitor_frames=competitor_frames.get(row, {}),
                vec=None,
                fragment=fragment,
                window_codons=params.frame_window_codons,
            )
            # Insert exact frame_windows row right before cif_block_fragment to match vec!=None order
            meas.insert(-1, zero_frame_window_row(n_cod, params.frame_window_codons))
            ev["measurements"] = meas
            out[int(event_id)] = ev
            continue

        vec, fragment = orf_signal_vector_and_fragment(
            pos_sorted,
            cnt_sorted,
            s_i,
            e_i,
            ef_i,
            st_i,
            lo=lo_i,
            hi=hi_i,
        )
        ev = elongation_evidence(
            float(total_reads[row]),
            int(covered_positions[row]),
            clean_total,
            clean_in_frame,
            float(contended_total[row]),
            list(map(float, contended_frame[row])),
            ef_i,
            competitor_frames.get(row, {}),
            int(contended_nt[row]),
            span_nt,
            **elongation_profile_stats(vec, params, count_units=count_units),
        )
        ev["measurements"] = elongation_measurements(
            frame_reads[row].tolist(),
            list(map(float, contended_frame[row])),
            ef_i,
            st_i,
            covered=int(covered_positions[row]),
            span_nt=span_nt,
            contended_nt=int(contended_nt[row]),
            profile=ev["codon_profile"],
            competitor_frames=competitor_frames.get(row, {}),
            vec=vec,
            fragment=fragment,
            window_codons=params.frame_window_codons,
        )
        out[int(event_id)] = ev
    return out


# ---------------------------------------------------------------------------
# Sites
# ---------------------------------------------------------------------------

# Which ribosomal site each aspect reads (docs/evidence_architecture.md §39,
# Phase 3): an initiating ribosome has the start codon in its P-site, a
# terminating one the stop codon in its A-site, and elongation is read at the
# A-site with termination so the block and its stop agree.
ASPECT_SITE = {"init": "P", "elongation": "A", "term": "A"}

# A-site = P-site + one codon, 3' in transcript orientation.
_SITE_SHIFT = {("P", "A"): 3, ("A", "P"): -3}


def site_coverage(cov_df: pl.DataFrame, coverage_site: str, site: str, strand: int) -> pl.DataFrame:
    """``cov_df`` (recorded at ``coverage_site``) moved to ``site`` for events
    on ``strand``: one codon along the transcript, genomic +3 on the plus
    strand and -3 on the minus strand for P → A. The shift is genomic, as the
    BAM provider's own A-site is: a P-site within the last three bases of an
    exon puts its A-site in the intron."""
    nt = _SITE_SHIFT.get((coverage_site, site), 0)
    if not nt:
        return cov_df
    return cov_df.with_columns(pl.col("pos") + (nt if strand > 0 else -nt))


# ---------------------------------------------------------------------------
# Main entry points
# ---------------------------------------------------------------------------


def score_events(
    events: pl.DataFrame,
    cov_df: pl.DataFrame,
    *,
    overlaps_df: Optional[pl.DataFrame] = None,
    junction_support: Optional[Dict[int, dict]] = None,
    group: str = "aggregate",
    tier: str = "aggregate",
    params: MeasurementParams = DEFAULT_PARAMS,
    splice_context: Optional[SpliceContext] = None,
    map_track: Optional[Dict[int, dict]] = None,
    measurement_sink: Optional[List[dict]] = None,
    junctions_measurable: bool = True,
    signal_unit: str = "raw_count",
    coverage_site: str = "P",
    assay: str = "elongating_riboseq",
) -> pl.DataFrame:
    """Score every event in `events` → granular long-form table of evidence.

    No calls: apply ``policy.apply_aspect_calls`` to the result for those.

    The one scorer. Elongation is batched through prefix sums (where the volume
    is); init/term/junction are a plain per-event loop (far fewer point events,
    and clearer than a fiddly vectorisation).

    events columns: event_id, type, start, end, strand, phase[, chrom].
    cov_df: per-position coverage — pos (Int64), count (Float64).
    overlaps_df: event_id, other_event_id, overlap_start, overlap_end, comp_phase.
    junction_support: {junction event_id → spanning count}.
    splice_context: optional {(chrom, strand) → [(donor, acceptor), ...]} (see
        events.build_splice_context). When given (and events carries a
        `chrom` column), init/term leader/UTR flanks are projected across
        nearby introns instead of read as raw flanking genomic bases.
    measurement_sink: when given, every measurement row (scoring/registry.py)
        is appended to it, stamped with event, group, tier and aspect.
    junctions_measurable: False when the coverage source cannot count
        junction reads; junction rows then say so instead of scoring zero.
    signal_unit: ``raw_count`` or ``track_units``; count-based tests run on
        raw counts only.
    coverage_site: the site ``cov_df`` records, ``P`` or ``A``. Each aspect
        reads its own site (``ASPECT_SITE``): initiation at the P-site,
        elongation and termination at the A-site, derived one codon away.
    map_track: optional {event_id → {"map_track_mean": float}} (see
        workflows._map_track_for_chrom) — a region-context
        mappability annotation, merged into every event type uniformly.

    An independent scalar implementation lives in ``tests/reference_scorer.py``
    and is diffed against this one on every run; it is not product code.
    """
    if coverage_site not in ("P", "A"):
        raise ValueError(f"coverage_site must be 'P' or 'A', got {coverage_site!r}")
    junction_support = junction_support or {}
    map_track = map_track or {}
    count_units = signal_unit == "raw_count"
    frames: Dict[tuple, pl.DataFrame] = {}
    dicts: Dict[tuple, Dict[int, float]] = {}

    def view(site: str, strand: int) -> pl.DataFrame:
        key = (site, 1 if strand > 0 else -1)
        if key not in frames:
            frames[key] = site_coverage(cov_df, coverage_site, site, key[1])
        return frames[key]

    def lookup(site: str, strand: int) -> Dict[int, float]:
        key = (site, 1 if strand > 0 else -1)
        if key not in dicts:
            df = view(site, strand)
            dicts[key] = dict(zip(df["pos"].to_list(), df["count"].to_list()))
        return dicts[key]

    elong = events.filter(pl.col("type") == "elongation")
    elong_raw: Dict[int, dict] = {}
    for strand_val in elong["strand"].unique().to_list():
        a_cov = view(ASPECT_SITE["elongation"], strand_val)
        elong_raw.update(
            score_elongation_batch(
                elong.filter(pl.col("strand") == strand_val),
                overlaps_df,
                a_cov["pos"].to_numpy(),
                a_cov["count"].to_numpy(),
                params,
                count_units=count_units,
            )
        )

    rows: List[dict] = []
    for r in events.iter_rows(named=True):
        t, eid = r["type"], r["event_id"]
        if t == "elongation":
            raw = elong_raw.get(eid)
            if raw is None:
                continue
        elif t == "init":
            raw = score_initiation_event(
                r["start"],
                r["strand"],
                lookup(ASPECT_SITE["init"], r["strand"]),
                params=params,
                chrom=r.get("chrom"),
                splice_context=splice_context,
            )
        elif t == "term":
            raw = score_termination_event(
                r["start"],
                r["strand"],
                lookup(ASPECT_SITE["term"], r["strand"]),
                params=params,
                chrom=r.get("chrom"),
                splice_context=splice_context,
            )
        elif t == "junction":
            d_phase = r.get("donor_phase")
            a_phase = r.get("acceptor_phase")
            if junctions_measurable and d_phase is not None and a_phase is not None:
                raw = score_junction_event(
                    junction_support.get(eid, {}),
                    donor_pos=r["start"],
                    acceptor_pos=r["end"],
                    strand=r["strand"],
                    donor_phase=int(d_phase),
                    acceptor_phase=int(a_phase),
                    coverage=lookup(ASPECT_SITE["elongation"], r["strand"]),
                    chrom=r.get("chrom"),
                    splice_context=splice_context,
                )
            else:
                raw = score_junction_event(junction_support.get(eid, {}))
        else:
            continue
        unmeasured = t == "junction" and not junctions_measurable
        if unmeasured:
            raw = {**raw, "unavailable_reason": "provider_cannot_measure"}
        measurements = raw.pop("measurements", [])
        if measurement_sink is not None:
            for m in measurements:
                row = {
                    "event_id": int(eid),
                    "group": group,
                    "tier": tier,
                    "aspect": t,
                    "family_version": FAMILIES[m["feature_family"]].version,
                    "assay": assay,
                    "signal_unit": signal_unit,
                    "site": ASPECT_SITE.get(t),
                    "measurable": True,
                    "testability_reason": None,
                    **m,
                }
                if unmeasured:
                    row["measurable"] = False
                    row["testability_reason"] = "provider_cannot_measure"
                measurement_sink.append(row)
        if eid in map_track:
            raw = {**raw, **map_track[eid]}
        rows.append(event_record(eid, t, group, tier, raw, params.version))
    return (
        pl.from_dicts(rows, schema=_RECORD_SCHEMA) if rows else pl.DataFrame(schema=_RECORD_SCHEMA)
    )


def measure_initiation_sites(
    events: pl.DataFrame,
    cov_df: pl.DataFrame,
    *,
    assay: str,
    group: str = "aggregate",
    tier: str = "aggregate",
    coverage_site: str = "P",
    flanks: Sequence[int] = (6, 9, 18, 30, 60),
    splice_context: Optional[SpliceContext] = None,
    signal_unit: str = "raw_count",
) -> List[dict]:
    """``site_peak`` rows for every start (``init`` event) on an
    initiation-enriched assay — lactimidomycin (LTM) or harringtonine (HARR),
    docs/evidence_architecture.md §16.5 — read at the P-site, where
    drug-arrested initiating ribosomes sit: candidate-codon signal, local
    background, rank, displacement to the local peak and its width, and the
    candidate codon's frame composition, at each window size.

    Every row carries ``assay``. LTM and HARR rows are never pooled with each
    other or with elongating evidence, and nothing here feeds a shared
    initiation score. Elongation, stop and junction events are not measured:
    these assays do not inform them.
    """
    if coverage_site not in ("P", "A"):
        raise ValueError(f"coverage_site must be 'P' or 'A', got {coverage_site!r}")
    version = FAMILIES["site_peak"].version
    rows: List[dict] = []
    starts = events.filter(pl.col("type") == "init")
    for strand_val in starts["strand"].unique().to_list():
        p_cov = site_coverage(cov_df, coverage_site, "P", strand_val)
        lookup = dict(zip(p_cov["pos"].to_list(), p_cov["count"].to_list()))
        for r in starts.filter(pl.col("strand") == strand_val).iter_rows(named=True):
            for m in site_peak_rows(
                r["start"],
                r["strand"],
                lookup,
                flanks,
                chrom=r.get("chrom"),
                splice_context=splice_context,
            ):
                rows.append(
                    {
                        "event_id": int(r["event_id"]),
                        "group": group,
                        "tier": tier,
                        "aspect": "init",
                        "assay": assay,
                        "family_version": version,
                        "signal_unit": signal_unit,
                        "site": "P",
                        "measurable": True,
                        "testability_reason": None,
                        **m,
                    }
                )
    return rows
