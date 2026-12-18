"""Orchestration layer — the imperative shell that wires the functional core.

These functions compose the pure pieces (events extraction, coverage providers,
the event scorer, the consequentiality policy, the score store) into end-to-end
runs. They own *all* the I/O and sequencing; the modules they call stay pure.

Public API
----------
extract_events_workflow  — annotation sqlite → genomic event Parquet store
score_matrix_workflow    — events + sparse matrix partitions → score store
score_bams_workflow      — events + genome BAMs → score store
report_workflow          — score store + events → per-translon report + policy
consequential_workflow   — per-translon report → consequentiality labels
pipeline_workflow        — one-shot extract → score → report (matrix or BAMs)

Scoring contract (shared by score_matrix/score_bams, mirrors the golden gate):
a single per-position P-site coverage table per chromosome and strand is fed
to score_events, which reads initiation at the P-site and elongation and
termination at the A-site, one codon 3' of it. Coverage is queried per chromosome so genomic positions never collide
across chromosomes.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import asdict
from pathlib import Path
from typing import Callable, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
import polars as pl

from TranslonScorer.consequential import apply_policy
from TranslonScorer.events import SpliceContext, build_splice_context, run_extract
from TranslonScorer.io.store import (
    ScoreStoreConflict,
    iter_event_batches,
    iter_event_partitions,
    list_data_versions,
    persist_measurements,
    persist_profile_groups,
    persist_provenance,
    persist_scores,
    read_event_overlap,
    read_events,
    read_feature_event,
    read_measurements,
    read_scores,
)
from TranslonScorer.model import (
    ConsequentialityPolicy,
    MeasurementParams,
    OffsetParams,
    Region,
)
from TranslonScorer.policy import AspectCallPolicy, apply_aspect_calls
from TranslonScorer.report import compose_group_consistency, compose_report
from TranslonScorer.scoring.evidence import (
    _RECORD_SCHEMA,
    METRIC_NAMES,
    unavailable_record,
)
from TranslonScorer.scoring.run import DEFAULT_PARAMS, measure_initiation_sites, score_events
from TranslonScorer.utils.chrom import resolve_chrom
from TranslonScorer.utils.logging import log_info, log_warning

# ---------------------------------------------------------------------------
# extract-events
# ---------------------------------------------------------------------------


def extract_events_workflow(
    out_dir: str,
    *,
    sqlite_path: Optional[str] = None,
    gtf_path: Optional[str] = None,
    feature_type: str = "CDS",
    bed12_path: Optional[str] = None,
    bigbed_path: Optional[str] = None,
    fasta_path: Optional[str] = None,
    feature_set_dir: Optional[str] = None,
    candidates_dir: Optional[str] = None,
    start_codons: Optional[List[str]] = None,
    stop_codons: Optional[List[str]] = None,
    min_len: int = 0,
    max_len: int = 1_000_000,
    annotation_version: str = "",
    chroms: Optional[List[str]] = None,
    context_gtf: Optional[str] = None,
    splice_context_json: Optional[str] = None,
    context_flank: int = 200,
    scoring_only: bool = False,
    include_overlap: bool = True,
) -> dict:
    """Extract deduplicated genomic events from any feature source.

    Exactly one source must be given: ``sqlite_path`` (annotation DB),
    ``gtf_path`` (GTF/GFF, scoring ``feature_type``), ``bed12_path``,
    ``bigbed_path``, ``fasta_path`` (de-novo ORF finding), ``feature_set_dir``
    (canonical ``translons.parquet`` + ``blocks.parquet``), or
    ``candidates_dir`` (chunked sequence-derived candidate store from
    ``generate-candidates``). Writes events/, feature_event/, event_overlap/
    Parquet trees under ``out_dir``.
    """
    from TranslonScorer.events import write_events
    from TranslonScorer.io import feature_sources as fs

    sources = [
        sqlite_path,
        gtf_path,
        bed12_path,
        bigbed_path,
        fasta_path,
        feature_set_dir,
        candidates_dir,
    ]
    if sum(s is not None for s in sources) != 1:
        raise ValueError(
            "provide exactly one feature source: sqlite_path | gtf_path | "
            "bed12_path | bigbed_path | fasta_path | feature_set_dir | candidates_dir"
        )

    if candidates_dir is not None:
        from TranslonScorer.candidates.events import extract_events_from_candidates

        return extract_events_from_candidates(
            candidates_dir,
            out_dir,
            annotation_version=annotation_version,
            context_gtf=context_gtf,
            splice_context_json=splice_context_json,
            chroms=chroms,
            context_flank=context_flank,
            include_overlap=include_overlap and not scoring_only,
        )

    # sqlite keeps its streaming per-chrom reader (the 8.85M-translon scale).
    if sqlite_path is not None:
        return run_extract(
            sqlite_path, out_dir, annotation_version=annotation_version, chroms=chroms
        )

    if gtf_path is not None:
        blocks, translons = fs.from_gtf(gtf_path, feature_type=feature_type)
    elif bed12_path is not None:
        blocks, translons = fs.from_bed12(bed12_path)
    elif bigbed_path is not None:
        blocks, translons = fs.from_bigbed(bigbed_path)
    elif fasta_path is not None:
        blocks, translons = fs.from_fasta(
            fasta_path,
            start_codons=start_codons,
            stop_codons=stop_codons,
            min_len=min_len,
            max_len=max_len,
        )
    elif feature_set_dir is not None:
        blocks, translons = fs.from_feature_set(feature_set_dir)
    else:
        raise ValueError(
            "extract_events_workflow: provide exactly one feature source "
            "(sqlite/gtf/bed12/bigbed/fasta)"
        )
    return write_events(
        blocks,
        translons,
        out_dir,
        annotation_version=annotation_version,
        chroms=chroms,
        context_gtf=context_gtf,
        context_flank=context_flank,
        scoring_only=scoring_only,
    )


# ---------------------------------------------------------------------------
# shared scoring helper
# ---------------------------------------------------------------------------


# Flank pad (nt) around each event when fetching coverage. The init/term
# scorers read at most ±60 nt (review flanks 6/9/18/30/60); 128 covers that plus the
# P/A-site offset with margin, so scores are identical to a whole-chromosome
# fetch while pulling only reads near events.
_EVENT_FLANK_PAD = 128


def _merge_event_regions(
    chrom: str, starts: List[int], ends: List[int], pad: int = _EVENT_FLANK_PAD
) -> List[Region]:
    """Padded, merged genomic intervals covering every event's scoring window.

    Querying these instead of one chromosome-spanning region pulls only reads
    near events — orders of magnitude less on a sparse event set over a deep
    matrix — without changing any score (scorers read within ±60 nt of an event).
    """
    ivs = sorted((max(0, s - pad), e + pad) for s, e in zip(starts, ends))
    merged: List[Region] = []
    for s, e in ivs:
        if merged and s <= merged[-1].end:
            merged[-1] = Region(chrom, merged[-1].start, max(merged[-1].end, e))
        else:
            merged.append(Region(chrom, s, e))
    return merged


def _event_coverage_regions(
    chrom: str,
    ev_chrom: pl.DataFrame,
    *,
    pad: int = _EVENT_FLANK_PAD,
    splice_context: Optional[SpliceContext] = None,
    params: Optional[MeasurementParams] = None,
) -> List[Region]:
    """Padded, merged genomic intervals covering every event's scoring window.

    When ``splice_context`` is supplied, ``init`` and ``term`` flanks can jump
    across introns longer than ``pad`` nt.  Adding the projected flank spans
    keeps coverage fetches invariant to ``batch_rows`` and ensures spliced
    leader/UTR exons are fetched even when no event sits on the flanking exon.
    """
    starts = ev_chrom["start"].to_list()
    ends = ev_chrom["end"].to_list()
    if splice_context and "type" in ev_chrom.columns and "strand" in ev_chrom.columns:
        has_introns = bool(splice_context.get((chrom, "+")) or splice_context.get((chrom, "-")))
        if has_introns:
            from TranslonScorer.scoring.primitives import project_flank

            flank_len = (
                max(
                    (params.boundary_flanks_nt if params else DEFAULT_PARAMS.boundary_flanks_nt),
                    default=60,
                )
                + 3
            )
            boundary_ev = ev_chrom.filter(pl.col("type").is_in(["init", "term"]))
            for pos, strand_val in zip(
                boundary_ev["start"].to_list(), boundary_ev["strand"].to_list()
            ):
                if not splice_context.get((chrom, "+" if strand_val > 0 else "-")):
                    continue
                for body_side in (True, False):
                    positions, spliced = project_flank(
                        int(pos),
                        int(strand_val),
                        flank_len,
                        body_side=body_side,
                        chrom=chrom,
                        splice_context=splice_context,
                    )
                    if spliced and positions:
                        # Group contiguous/near-contiguous projected segments (pad by 4 nt for P<->A shift)
                        lo_p = min(positions)
                        hi_p = max(positions)
                        if hi_p - lo_p <= 2 * pad:
                            starts.append(max(0, lo_p - 4))
                            ends.append(hi_p + 5)
                        else:
                            # Emit separate intervals for each exonic run across the intron
                            sorted_p = sorted(positions)
                            seg_s = seg_e = sorted_p[0]
                            for p in sorted_p[1:]:
                                if p <= seg_e + 8:
                                    seg_e = p
                                else:
                                    starts.append(max(0, seg_s - 4))
                                    ends.append(seg_e + 5)
                                    seg_s = seg_e = p
                            starts.append(max(0, seg_s - 4))
                            ends.append(seg_e + 5)
    return _merge_event_regions(chrom, starts, ends, pad=pad)


def _junction_support_for_chrom(provider, ev_chrom: pl.DataFrame) -> Optional[Dict[int, dict]]:
    """Spanning-read support for every junction event on one chromosome.

    Was previously never called: score_matrix_workflow/score_bams_workflow
    always scored junction events against an empty support dict (every
    junction event fell out as INSUFFICIENT/n_reads=0), even though both
    MatrixProvider.junction_support() and BamSetProvider.junction_support()
    are fully implemented — this was a pure wiring gap, not a missing
    capability.

    Capability is duck-typed: a provider is asked for junction support only if
    it exposes a `junction_support` method. That alone isn't sufficient —
    BigwigSetProvider defines one that always raises NotImplementedError (bigwigs
    have no CIGAR) — so NotImplementedError is also caught explicitly below.

    Returns {junction_event_id: {"span_conf": n, "span_short": n, "unspliced": n}},
    or None when the provider cannot measure junctions at all — so the caller
    records ``provider_cannot_measure`` rather than a silent zero.
    """
    if not _provider_measures_junctions(provider):
        return None
    junc_ev = ev_chrom.filter(pl.col("type") == "junction")
    if junc_ev.is_empty():
        return {}

    junctions = list(
        zip(
            junc_ev["chrom"].to_list(),
            junc_ev["start"].to_list(),
            junc_ev["end"].to_list(),
            junc_ev["strand"].to_list(),
            junc_ev["event_id"].to_list(),
        )
    )
    try:
        supp_df = provider.junction_support(junctions)
    except NotImplementedError:
        return None
    out: Dict[int, dict] = {}
    if supp_df is None or supp_df.is_empty():
        return out
    for row in supp_df.iter_rows(named=True):
        d = out.setdefault(int(row["junction_id"]), {})
        d[row["kind"]] = d.get(row["kind"], 0.0) + float(row["count"])
    return out


def _map_track_for_chrom(map_provider, ev_chrom: pl.DataFrame) -> Dict[int, dict]:
    """Region-context mappability annotation for every event on one chromosome.

    Not the BAM-NH-tag SupportsMappability/mappability_ledger concept
    (coverage/base.py) — that's per-read unique-vs-multimapper accounting.
    This is a precomputed mappability TRACK (e.g. Umap/GEM-mappability
    bigwig, values ~0..1) read via the same padded per-event windows as
    coverage, purely diagnostic: never affects eligibility/call (same
    "review flag, not a gate" precedent as flank_peakiness/stability).

    map_provider is a BigwigSetProvider (or anything with a matching
    .coverage(regions, include_zero=True) method) reading the mappability
    bigwig; None disables this entirely (the common case).

    A position with no interval in the mappability bigwig (wrong chrom name,
    off-contig, an assembly gap) is unknown, not confirmed-unmappable — those
    are different claims, and folding the first into the second silently
    turns a data gap into evidence against a call. `include_zero=True` is
    what lets an explicit 0.0 (genuinely unmappable) survive alongside a true
    gap (absent from the result either way) so this function can tell them
    apart: a position's mean only pools over known values, and an event with
    NO known value in its window gets `map_track_mean=None` rather than being
    scored as low mappability. Whether a mean is "low" is policy
    (``policy.AspectCallPolicy.mappability_low``).

    Returns {event_id: {"map_track_mean": Optional[float]}}.
    """
    if map_provider is None or ev_chrom.is_empty():
        return {}

    regions = _merge_event_regions(
        str(ev_chrom["chrom"][0]),
        ev_chrom["start"].to_list(),
        ev_chrom["end"].to_list(),
    )
    map_cov = map_provider.coverage(regions, include_zero=True)
    if map_cov.is_empty():
        vals: Dict[int, float] = {}
    else:
        vals = dict(zip(map_cov["pos"].to_list(), map_cov["count"].to_list()))

    out: Dict[int, dict] = {}
    for eid, start, end in zip(
        ev_chrom["event_id"].to_list(), ev_chrom["start"].to_list(), ev_chrom["end"].to_list()
    ):
        # Each event's OWN padded window (not the merged query regions, which
        # can span several nearby events) — same pad as the coverage fetch,
        # so init/term (single-nt events) get the flank actually read by the
        # step scorers, not just the start/stop codon's own position.
        span = range(max(0, start - _EVENT_FLANK_PAD), end + _EVENT_FLANK_PAD)
        known = [vals[p] for p in span if p in vals]
        out[int(eid)] = {"map_track_mean": (sum(known) / len(known)) if known else None}
    return out


def _provider_chromosomes(provider, strand: Optional[int] = None) -> Optional[set]:
    """The contigs a provider carries, optionally for one strand.

    Providers with asymmetric stranded inputs can expose
    ``chromosomes_for_strand`` so a missing forward/reverse track is recorded
    as unavailable for only that strand.  Legacy providers retain the union
    ``chromosomes()`` behaviour.
    """
    if strand is not None:
        by_strand = getattr(provider, "chromosomes_for_strand", None)
        if callable(by_strand):
            return set(by_strand(strand))
    fn = getattr(provider, "chromosomes", None)
    return set(fn()) if callable(fn) else None


def _provider_measures_junctions(provider) -> bool:
    """Declared capability when present; otherwise the legacy method check."""
    caps = getattr(provider, "capabilities", None)
    if caps is not None:
        return "junctions" in caps
    return hasattr(provider, "junction_support")


def _unavailable_rows(
    events: pl.DataFrame, reason: str, *, group: str, tier: str, params: MeasurementParams
) -> pl.DataFrame:
    """One record per scoreable event, carrying ``reason`` and no measurement."""
    rows = [
        unavailable_record(int(eid), typ, group, tier, reason, params.version)
        for eid, typ in zip(events["event_id"].to_list(), events["type"].to_list())
        if typ in METRIC_NAMES
    ]
    return (
        pl.from_dicts(rows, schema=_RECORD_SCHEMA) if rows else pl.DataFrame(schema=_RECORD_SCHEMA)
    )


_PRIMARY_FAMILY = {
    "init": "boundary_window",
    "term": "boundary_window",
    "elongation": "frame_composition",
    "junction": "junction_reads",
}


def _unavailable_measurements(
    events: pl.DataFrame, reason: str, *, group: str, tier: str
) -> List[dict]:
    """One not-measurable row per event, in its aspect's main family."""
    from TranslonScorer.scoring.registry import FAMILIES

    return [
        {
            "event_id": int(eid),
            "group": group,
            "tier": tier,
            "aspect": typ,
            "feature_family": _PRIMARY_FAMILY[typ],
            "family_version": FAMILIES[_PRIMARY_FAMILY[typ]].version,
            "assay": "elongating_riboseq",
            "measurable": False,
            "testability_reason": reason,
        }
        for eid, typ in zip(events["event_id"].to_list(), events["type"].to_list())
        if typ in _PRIMARY_FAMILY
    ]


def _mark_unmeasurable(scored: pl.DataFrame, aspect: str, reason: str) -> pl.DataFrame:
    """Mark provider-unavailable rows without manufacturing negative evidence.

    A coverage-only provider can still run the common scorer for all event
    types, but it cannot produce a junction measurement without read-level
    CIGARs.  The event scorer therefore emits the ordinary zero-valued
    junction payload first and this helper converts only the affected aspect
    to the unavailable contract: ``metric`` is null and the reason is
    explicit.  A present contig with zero coverage never reaches this helper
    and remains a measured zero.
    """
    return scored.with_columns(
        [
            pl.when((pl.col("aspect") == aspect) & pl.col("unavailable_reason").is_null())
            .then(pl.lit(reason))
            .otherwise(pl.col("unavailable_reason"))
            .alias("unavailable_reason"),
            pl.when(pl.col("aspect") == aspect)
            .then(None)
            .otherwise(pl.col("metric"))
            .alias("metric"),
        ]
    )


def _overlaps_df_for_scoring(events_dir: str, events: pl.DataFrame) -> Optional[pl.DataFrame]:
    """Load ``event_overlap`` and join ``comp_phase`` back onto it from
    ``events``, in the shape ``scoring.run.score_events`` expects
    (event_id, other_event_id, overlap_start, overlap_end, comp_phase).

    Closes the gap flagged in docs/significance_testing_plan.md's addendum
    and docs/significance_testing_results.md: ``extract_events_workflow``
    writes ``event_overlap`` (via ``events._contention``) but no
    ``score_*_workflow`` read it back in, so every elongation event scored
    via the standard CLI path had ``competitor_share={}`` regardless of real
    overlaps on disk — this is the same manual join the validation scripts
    for that work built by hand, promoted into the production path.

    Returns None (not an empty DataFrame) when there is no overlap table at
    all, so callers can pass it straight through as ``score_events``'s
    ``overlaps_df=None`` default with no special-casing.
    """
    overlap = read_event_overlap(events_dir)
    if overlap.is_empty():
        return None
    phase_map = events.select(["event_id", "phase"]).rename({"phase": "comp_phase"})
    return overlap.join(phase_map, left_on="other_event_id", right_on="event_id", how="inner")


def _preflight_registration(
    provider,
    events: pl.DataFrame,
    *,
    site: str,
    calibration_gtf: Optional[str],
    mode: str,
    store_dir: str,
    data_version: str,
    reference_blocks: Optional[pl.DataFrame] = None,
) -> Optional[dict]:
    """Frame-registration pre-flight (coverage/registration.py) before scoring.

    ``mode``: "enforce" raises RegistrationError when the coverage is clearly
    periodic in the wrong frame; "warn" records the failure and scores anyway;
    "skip" does not check. The result is written to the store as provenance in
    every mode, so a scored run always says whether its frames were checked.

    Reference: the annotated CDS of ``calibration_gtf`` (calibration input only,
    never scoring context) when given, else the longest candidate elongation
    events (docs/evidence_architecture.md §36).
    """
    if mode not in {"enforce", "warn", "skip"}:
        raise ValueError(f"registration mode must be enforce, warn or skip; got {mode!r}")
    if mode == "skip":
        persist_provenance(
            store_dir, data_version=data_version, name="registration", payload={"status": "skipped"}
        )
        return None
    from TranslonScorer.coverage.registration import (
        RegistrationError,
        check_registration,
        reference_blocks_from_events,
        reference_blocks_from_gtf,
    )

    if calibration_gtf:
        blocks, reference = reference_blocks_from_gtf(calibration_gtf), "annotated_cds"
    elif reference_blocks is not None:
        blocks, reference = reference_blocks, "candidate_events"
    else:
        blocks, reference = reference_blocks_from_events(events), "candidate_events"
    result = check_registration(provider, blocks, site=site, reference=reference)
    persist_provenance(store_dir, data_version=data_version, name="registration", payload=result)
    detail = "; ".join(
        f"{strand} strand: best shift {v.get('best_shift', '-')}, "
        f"{v['n_informative']} informative blocks"
        for strand, v in result["strands"].items()
    )
    if result["status"] == "fail":
        message = (
            f"frame registration check failed against {reference} ({detail}). The coverage "
            f"is periodic in a frame the reference does not predict, so every frame-resolved "
            f"score would be wrong. Check the P-site offsets or how the track was generated; "
            f"pass --registration warn to score anyway."
        )
        if mode == "enforce":
            raise RegistrationError(message)
        log_warning(message)
    elif result["status"] == "inconclusive":
        log_warning(
            f"frame registration check inconclusive against {reference} ({detail}); "
            f"scoring proceeds unchecked"
        )
    else:
        log_info(f"frame registration check passed against {reference} ({detail})")
    return result


def _competition_status(events_dir: str) -> dict:
    """Describe event-overlap input without loading the relationship table.

    This is provenance, not orchestration state. It makes an absent or
    malformed competition source visible in the run record while keeping the
    scoring path bounded and cheap.
    """
    root = Path(events_dir) / "event_overlap"
    paths = sorted(root.glob("*.parquet")) if root.is_dir() else []
    if not paths:
        return {"status": "unavailable", "reason": "event_overlap_missing"}
    required = {"event_id", "other_event_id", "overlap_start", "overlap_end"}
    try:
        schema = pl.scan_parquet(paths).collect_schema()
        missing = sorted(required - set(schema.names()))
        if missing:
            return {"status": "invalid", "reason": "missing_columns", "columns": missing}
        n_rows = int(pl.scan_parquet(paths).select(pl.len()).collect().item())
    except Exception as exc:
        return {"status": "invalid", "reason": "unreadable", "detail": str(exc)}
    if n_rows == 0:
        return {"status": "empty_valid", "n_rows": 0, "partitions": len(paths)}
    return {"status": "present", "n_rows": n_rows, "partitions": len(paths)}


def _run_manifest(
    provider,
    events: Optional[pl.DataFrame],
    *,
    site: str,
    params: MeasurementParams,
    annotation_version: str,
    data_version: str,
    initiation_sources: Optional[dict] = None,
    competition_status: Optional[dict] = None,
    event_set: Optional[str] = None,
    n_events: Optional[int] = None,
) -> Tuple[str, dict]:
    """(run_id, manifest) for one scoring run — see alignments.provenance.ScoreRunKey."""
    from TranslonScorer import __version__
    from TranslonScorer.alignments.provenance import ScoreRunKey, fingerprint_payload

    describe = getattr(provider, "describe", None)
    coverage = describe() if callable(describe) else {"provider": type(provider).__name__}
    measurement_params = asdict(params)
    if event_set is None:
        if events is None:
            raise ValueError("events or event_set is required for a score run manifest")
        ids = (
            np.sort(events["event_id"].cast(pl.UInt64).to_numpy())
            if events.height
            else np.zeros(0, dtype=np.uint64)
        )
        event_set = hashlib.sha256(ids.tobytes()).hexdigest()[:12]
    if n_events is None:
        n_events = events.height if events is not None else 0
    key = ScoreRunKey(
        software_version=__version__,
        method_version=params.version,
        measurement_params=fingerprint_payload(measurement_params),
        event_set=event_set,
        coverage_source=fingerprint_payload(coverage),
        site=site,
        annotation_version=annotation_version,
        data_version=data_version,
        initiation_sources=fingerprint_payload(initiation_sources) if initiation_sources else "",
    )
    competition = competition_status or {"status": "not_checked"}
    competition_state = competition.get("status")
    scientific_status = (
        "complete_with_warnings" if competition_state in {"unavailable", "invalid"} else "complete"
    )
    run_id = key.fingerprint()
    manifest = {
        "run_id": run_id,
        "key": key.as_dict(),
        "measurement_params": measurement_params,
        "coverage_source": coverage,
        "initiation_sources": initiation_sources or {},
        "competition": competition,
        # This is scientific completeness, not a workflow lifecycle state.
        # Nextflow still owns task success/failure and resume semantics.
        "scientific_status": scientific_status,
        "warnings": (
            [f"competition_{competition_state}"]
            if competition_state in {"unavailable", "invalid"}
            else []
        ),
        "n_events": n_events,
    }
    return run_id, manifest


def _persist_with_provenance(
    scored: pl.DataFrame,
    provider,
    events: pl.DataFrame,
    *,
    store_dir: str,
    site: str,
    params: MeasurementParams,
    annotation_version: str,
    data_version: str,
    measurements: Optional[List[dict]] = None,
    initiation_sources: Optional[dict] = None,
    competition_status: Optional[dict] = None,
) -> str:
    """Persist scores stamped with their run_id, and the run manifest beside them."""
    run_id, manifest = _run_manifest(
        provider,
        events,
        site=site,
        params=params,
        annotation_version=annotation_version,
        data_version=data_version,
        initiation_sources=initiation_sources,
        competition_status=competition_status,
    )
    written = persist_scores(
        scored,
        store_dir,
        data_version=data_version,
        annotation_version=annotation_version,
        run_id=run_id,
    )
    persist_measurements(
        store_dir, data_version=data_version, rows=measurements or [], run_id=run_id
    )
    persist_provenance(store_dir, data_version=data_version, name=f"run-{run_id}", payload=manifest)
    return written


def _resolve_report_version(store_dir: str, data_version: Optional[str]) -> Optional[str]:
    """The one data version a report is built from. A report never mixes
    versions: with several in the store, one must be named."""
    versions = list_data_versions(store_dir)
    if data_version is not None:
        if versions and data_version not in versions:
            raise ValueError(
                f"data_version {data_version!r} is not in {store_dir} "
                f"(present: {', '.join(versions)})"
            )
        return data_version
    if len(versions) > 1:
        raise ValueError(
            f"{store_dir} holds {len(versions)} data versions ({', '.join(versions)}); pass "
            f"--data-version: a report never mixes versions"
        )
    return versions[0] if versions else None


def _junction_support_by_sample(provider, ev_chrom: pl.DataFrame):
    """{sample: {junction_id: {kind: count}}} for the chromosome's junction
    events, or None when the provider cannot measure junctions per sample."""
    if not _provider_measures_junctions(provider):
        return None
    junc_ev = ev_chrom.filter(pl.col("type") == "junction")
    if junc_ev.is_empty():
        return {}
    junctions = list(
        zip(
            junc_ev["chrom"].to_list(),
            junc_ev["start"].to_list(),
            junc_ev["end"].to_list(),
            junc_ev["strand"].to_list(),
            junc_ev["event_id"].to_list(),
        )
    )
    try:
        df = provider.junction_support(junctions, by_sample=True)
    except (NotImplementedError, TypeError):
        return None
    out: Dict[str, Dict[int, dict]] = {}
    if df is None or df.is_empty():
        return out
    sample_col = "sample_id" if "sample_id" in df.columns else "group"
    for row in df.iter_rows(named=True):
        d = out.setdefault(str(row[sample_col]), {}).setdefault(int(row["junction_id"]), {})
        d[row["kind"]] = d.get(row["kind"], 0.0) + float(row["count"])
    return out


def _score_cluster_groups(
    provider,
    ev_chrom: pl.DataFrame,
    regions: List[Region],
    *,
    site: str,
    params: MeasurementParams,
    splice_context: Optional[SpliceContext],
    map_track: Dict[int, dict],
    overlaps_df: Optional[pl.DataFrame],
    feature_event: Optional[pl.DataFrame],
    cluster_params,
    group_sink: Optional[List[dict]],
    measurement_sink: Optional[List[dict]] = None,
) -> List[pl.DataFrame]:
    """Score one chromosome's events on every accepted cluster's raw profile
    (docs/evidence_architecture.md §25), tier "cluster", one group per cluster."""
    from TranslonScorer.alignments.provenance import fingerprint_payload
    from TranslonScorer.coverage.profile_groups import cluster_locus, group_id, loci_for_events

    try:
        per_sample = provider.coverage(regions, site=site, by_sample=True)
    except TypeError:
        log_warning(
            f"{type(provider).__name__} cannot report per-sample coverage; "
            f"cluster profiles skipped"
        )
        return []
    sample_col = next((c for c in ("sample_id", "sample_name") if c in per_sample.columns), None)
    if sample_col is None or per_sample.is_empty():
        return []
    per_sample = per_sample.rename({sample_col: "sample"})
    has_strand = "strand" in per_sample.columns
    junctions = _junction_support_by_sample(provider, ev_chrom)
    loci = loci_for_events(ev_chrom, feature_event)
    parts: List[pl.DataFrame] = []
    for (locus_id,), locus_events in loci.group_by(["locus_id"], maintain_order=True):
        first = locus_events.row(0, named=True)
        lo, hi = first["start"] - _EVENT_FLANK_PAD, first["end"] + _EVENT_FLANK_PAD
        cov = per_sample.filter((pl.col("pos") >= lo) & (pl.col("pos") < hi))
        if has_strand:
            cov = cov.filter(pl.col("strand") == first["strand"])
        groups = cluster_locus(cov.select(["sample", "pos", "count"]), cluster_params)
        if not groups:
            continue
        ev_locus = ev_chrom.filter(pl.col("event_id").is_in(locus_events["event_id"].implode()))
        clustering_id = fingerprint_payload(
            {"params": asdict(cluster_params), "samples": sorted(set(cov["sample"].cast(pl.Utf8)))}
        )
        for g in groups:
            gid = group_id(str(locus_id), g["cluster_id"])
            support: Optional[Dict[int, dict]] = None
            if junctions is not None:
                support = {}
                for sample in g["samples"]:
                    for jid, kinds in junctions.get(sample, {}).items():
                        d = support.setdefault(jid, {})
                        for kind, n in kinds.items():
                            d[kind] = d.get(kind, 0.0) + n
            scored = score_events(
                ev_locus,
                g["profile"],
                overlaps_df=overlaps_df,
                group=gid,
                tier="cluster",
                params=params,
                splice_context=splice_context,
                junction_support=support or {},
                map_track=map_track,
                measurement_sink=measurement_sink,
                junctions_measurable=support is not None,
                signal_unit=getattr(provider, "signal_unit", "raw_count"),
                coverage_site=site,
            )
            if support is None:
                scored = _mark_unmeasurable(scored, "junction", "provider_cannot_measure")
            parts.append(scored)
            if group_sink is not None:
                group_sink.append(
                    {
                        "group_id": gid,
                        "locus_id": str(locus_id),
                        "chrom": first["chrom"],
                        "strand": first["strand"],
                        "start": first["start"],
                        "end": first["end"],
                        "cluster_id": g["cluster_id"],
                        "samples": g["samples"],
                        "sample_count": len(g["samples"]),
                        "total_raw_reads": g["total_raw_reads"],
                        "clustering_id": clustering_id,
                        "assay": "elongating_riboseq",
                    }
                )
    return parts


# ---------------------------------------------------------------------------
# Initiation-enriched assays (LTM, HARR)
# ---------------------------------------------------------------------------

INITIATION_ASSAYS = ("initiation_ltm", "initiation_harr")


def _initiation_cluster_rows(
    provider,
    ev_chrom: pl.DataFrame,
    regions: List[Region],
    *,
    assay: str,
    site: str,
    splice_context: Optional[SpliceContext],
    feature_event: Optional[pl.DataFrame],
    cluster_params,
    group_sink: Optional[List[dict]],
) -> List[dict]:
    """``site_peak`` rows for one chromosome's starts on each accepted cluster of
    an initiation assay's runs (clustered on that assay's own profiles, scored
    on the raw sum of each cluster's members; docs/evidence_architecture.md §25)."""
    from TranslonScorer.alignments.provenance import fingerprint_payload
    from TranslonScorer.coverage.profile_groups import cluster_locus, group_id, loci_for_events

    try:
        per_sample = provider.coverage(regions, site=site, by_sample=True)
    except TypeError:
        log_warning(f"{assay}: provider cannot report per-sample coverage; clusters skipped")
        return []
    sample_col = next((c for c in ("sample_id", "sample_name") if c in per_sample.columns), None)
    if sample_col is None or per_sample.is_empty():
        return []
    per_sample = per_sample.rename({sample_col: "sample"})
    has_strand = "strand" in per_sample.columns
    unit = getattr(provider, "signal_unit", "raw_count")
    rows: List[dict] = []
    loci = loci_for_events(ev_chrom, feature_event)
    for (locus_id,), locus_events in loci.group_by(["locus_id"], maintain_order=True):
        first = locus_events.row(0, named=True)
        lo, hi = first["start"] - _EVENT_FLANK_PAD, first["end"] + _EVENT_FLANK_PAD
        cov = per_sample.filter((pl.col("pos") >= lo) & (pl.col("pos") < hi))
        if has_strand:
            cov = cov.filter(pl.col("strand") == first["strand"])
        groups = cluster_locus(cov.select(["sample", "pos", "count"]), cluster_params)
        if not groups:
            continue
        ev_locus = ev_chrom.filter(pl.col("event_id").is_in(locus_events["event_id"].implode()))
        clustering_id = fingerprint_payload(
            {
                "params": asdict(cluster_params),
                "samples": sorted(set(cov["sample"].cast(pl.Utf8))),
                "assay": assay,
            }
        )
        for g in groups:
            gid = group_id(str(locus_id), g["cluster_id"])
            rows += measure_initiation_sites(
                ev_locus,
                g["profile"],
                assay=assay,
                group=gid,
                tier="cluster",
                coverage_site=site,
                splice_context=splice_context,
                signal_unit=unit,
            )
            if group_sink is not None:
                group_sink.append(
                    {
                        "group_id": gid,
                        "locus_id": str(locus_id),
                        "chrom": first["chrom"],
                        "strand": first["strand"],
                        "start": first["start"],
                        "end": first["end"],
                        "cluster_id": g["cluster_id"],
                        "samples": g["samples"],
                        "sample_count": len(g["samples"]),
                        "total_raw_reads": g["total_raw_reads"],
                        "clustering_id": clustering_id,
                        "assay": assay,
                    }
                )
    return rows


def _measure_initiation_assay(
    events: pl.DataFrame,
    provider,
    *,
    assay: str,
    site: str = "P",
    splice_context: Optional[SpliceContext] = None,
    cluster_profiles: bool = False,
    feature_event: Optional[pl.DataFrame] = None,
    cluster_params=None,
    group_sink: Optional[List[dict]] = None,
) -> List[dict]:
    """``site_peak`` rows for every start on one initiation-enriched assay:
    the aggregate of its runs, and each accepted cluster of them when
    ``cluster_profiles``. A start on a chromosome the input lacks gets a
    not-measurable row with its reason, never silence (§4.6)."""
    from TranslonScorer.coverage.profile_groups import ClusterParams
    from TranslonScorer.scoring.registry import FAMILIES

    if assay not in INITIATION_ASSAYS:
        raise ValueError(f"initiation assay must be one of {INITIATION_ASSAYS}, got {assay!r}")
    starts = events.filter(pl.col("type") == "init")
    available = _provider_chromosomes(provider)
    unit = getattr(provider, "signal_unit", "raw_count")
    rows: List[dict] = []
    for chrom in starts["chrom"].unique().sort().to_list():
        ev_chrom = starts.filter(pl.col("chrom") == chrom)
        if available is not None and resolve_chrom(str(chrom), available) is None:
            log_warning(
                f"{assay}: {ev_chrom.height} start(s) on chromosome {chrom!r} recorded as "
                f"chromosome_not_found"
            )
            rows += [
                {
                    "event_id": int(eid),
                    "group": "aggregate",
                    "tier": "aggregate",
                    "aspect": "init",
                    "assay": assay,
                    "feature_family": "site_peak",
                    "family_version": FAMILIES["site_peak"].version,
                    "site": "P",
                    "signal_unit": unit,
                    "measurable": False,
                    "testability_reason": "chromosome_not_found",
                }
                for eid in ev_chrom["event_id"].to_list()
            ]
            continue
        regions = _merge_event_regions(
            str(chrom), ev_chrom["start"].to_list(), ev_chrom["end"].to_list()
        )
        cov_df = provider.coverage(regions, site=site)
        has_strand = "strand" in cov_df.columns
        for strand_val in (1, -1):
            ev_s = ev_chrom.filter(pl.col("strand") == strand_val)
            if ev_s.is_empty():
                continue
            cov_s = (
                cov_df.filter(pl.col("strand") == strand_val) if has_strand else cov_df
            ).select(["pos", "count"])
            cov_s = cov_s.group_by("pos").agg(pl.col("count").sum()).sort("pos")
            rows += measure_initiation_sites(
                ev_s,
                cov_s,
                assay=assay,
                coverage_site=site,
                splice_context=splice_context,
                signal_unit=unit,
            )
        if cluster_profiles:
            rows += _initiation_cluster_rows(
                provider,
                ev_chrom,
                regions,
                assay=assay,
                site=site,
                splice_context=splice_context,
                feature_event=feature_event,
                cluster_params=cluster_params or ClusterParams(),
                group_sink=group_sink,
            )
    return rows


def _initiation_provenance(
    providers: Dict[str, object], site: str, store_dir: str, data_version: str
):
    """Record every initiation-assay input as provenance and return the
    sources for the run manifest. Frame registration does not apply: these
    assays enrich start codons and carry little elongation periodicity."""
    sources = {}
    for assay, prov in providers.items():
        describe = getattr(prov, "describe", None)
        sources[assay] = describe() if callable(describe) else {"provider": type(prov).__name__}
        report = getattr(prov, "offset_report", None)
        if callable(report):
            persist_provenance(
                store_dir, data_version=data_version, name=f"offsets-{assay}", payload=report()
            )
    persist_provenance(
        store_dir,
        data_version=data_version,
        name="initiation_assays",
        payload={
            assay: {
                "coverage_source": src,
                "site": site,
                "registration": "not_applicable_initiation_assay",
            }
            for assay, src in sources.items()
        },
    )
    return sources


def _score_events_over_provider(
    events: pl.DataFrame,
    provider,
    *,
    site: str,
    group: str,
    tier: str,
    params: MeasurementParams,
    splice_context: Optional[SpliceContext] = None,
    map_provider=None,
    overlaps_df: Optional[pl.DataFrame] = None,
    cluster_profiles: bool = False,
    feature_event: Optional[pl.DataFrame] = None,
    cluster_params=None,
    group_sink: Optional[List[dict]] = None,
    measurement_sink: Optional[List[dict]] = None,
    progress_callback: Optional[Callable[[int, int], None]] = None,
    chrom_filter: Optional[str] = None,
) -> pl.DataFrame:
    """Score every event by querying ``provider`` per chromosome.

    ``site`` is the site the provider's coverage is recorded at: providers that
    place sites themselves (BAM, matrix) are asked for ``P``; a track declares
    its own. Each aspect then reads its own site (``scoring.run.ASPECT_SITE``).

    Coverage is fetched as padded per-event windows (merged), not one
    chromosome-spanning region: identical scores, but only reads near events are
    pulled — critical on a deep matrix where a whole-chromosome span is enormous.

    ``splice_context``, if given, is forwarded to score_events so
    init/term leader/UTR flanks near a splice site are projected across the
    intron instead of read as raw flanking genomic bases.

    ``map_provider``, if given, is a coverage-shaped provider (typically
    BigwigSetProvider reading a mappability track) queried once per
    chromosome via _map_track_for_chrom for a diagnostic map_track_mean/
    map_track_mean annotation — see that function's docstring.

    ``overlaps_df``, if given (see ``_overlaps_df_for_scoring``), is
    forwarded to ``score_events`` so elongation contention/competitor_share
    and this session's attribution machinery run by default rather than
    only when a caller builds it manually. ``score_events`` already filters
    it down to the current event batch internally, so the whole table is
    safe to pass through unfiltered on every chromosome/strand slice.
    """
    if events.is_empty():
        from TranslonScorer.scoring.evidence import _RECORD_SCHEMA

        return pl.DataFrame(schema=_RECORD_SCHEMA)

    # Every event gets a row. Events on a contig the source does not carry
    # are recorded as chromosome_not_found; a contig that is present but has
    # no reads near the events is scored (zero reads is a measurement).
    available = _provider_chromosomes(provider)
    available_by_strand: Dict[int, Optional[set]] = {}
    parts: List[pl.DataFrame] = []
    if chrom_filter is not None:
        events = events.filter(pl.col("chrom") == chrom_filter)
    chroms = events["chrom"].unique().sort().to_list()
    for completed, chrom in enumerate(chroms, start=1):
        ev_chrom = events.filter(pl.col("chrom") == chrom)
        if available is not None and resolve_chrom(str(chrom), available) is None:
            log_warning(
                f"{ev_chrom.height} event(s) on chromosome {chrom!r} recorded as "
                f"chromosome_not_found: the coverage source has no equivalent contig"
            )
            parts.append(
                _unavailable_rows(
                    ev_chrom, "chromosome_not_found", group=group, tier=tier, params=params
                )
            )
            if measurement_sink is not None:
                measurement_sink.extend(
                    _unavailable_measurements(
                        ev_chrom, "chromosome_not_found", group=group, tier=tier
                    )
                )
            if progress_callback is not None:
                progress_callback(completed, len(chroms))
            continue
        regions = _event_coverage_regions(
            str(chrom), ev_chrom, splice_context=splice_context, params=params
        )
        cov_df = provider.coverage(regions, site=site)
        junction_support = _junction_support_for_chrom(provider, ev_chrom)
        map_track = _map_track_for_chrom(map_provider, ev_chrom)
        # Score each strand against its OWN coverage. Ribo-seq is stranded: a
        # + event must see only + reads. Collapsing strands (and building a
        # pos->count dict) would let +/- coverage at the same genomic position
        # overwrite each other — wrong, and order-dependent (nondeterministic).
        has_strand = "strand" in cov_df.columns
        for strand_val in (1, -1):
            ev_s = ev_chrom.filter(pl.col("strand") == strand_val)
            if ev_s.is_empty():
                continue
            if has_strand:
                if strand_val not in available_by_strand:
                    available_by_strand[strand_val] = _provider_chromosomes(provider, strand_val)
                available_for_strand = available_by_strand[strand_val]
            else:
                available_for_strand = available
            if (
                available_for_strand is not None
                and resolve_chrom(str(chrom), available_for_strand) is None
            ):
                log_warning(
                    f"{ev_s.height} event(s) on chromosome {chrom!r}, strand {strand_val}, "
                    "recorded as chromosome_not_found: the strand-specific coverage "
                    "source has no equivalent contig"
                )
                parts.append(
                    _unavailable_rows(
                        ev_s, "chromosome_not_found", group=group, tier=tier, params=params
                    )
                )
                if measurement_sink is not None:
                    measurement_sink.extend(
                        _unavailable_measurements(
                            ev_s, "chromosome_not_found", group=group, tier=tier
                        )
                    )
                continue
            cov_s = (
                cov_df.filter(pl.col("strand") == strand_val) if has_strand else cov_df
            ).select(["pos", "count"])
            # collapse any duplicate positions deterministically, skipping the
            # expensive group_by+sort when already strictly sorted and unique
            if cov_s.height > 1 and not bool((cov_s["pos"].diff().drop_nulls() > 0).all()):
                cov_s = cov_s.group_by("pos").agg(pl.col("count").sum()).sort("pos")
            scored = score_events(
                ev_s,
                cov_s,
                overlaps_df=overlaps_df,
                group=group,
                tier=tier,
                params=params,
                splice_context=splice_context,
                junction_support=junction_support or {},
                map_track=map_track,
                measurement_sink=measurement_sink,
                junctions_measurable=junction_support is not None,
                signal_unit=getattr(provider, "signal_unit", "raw_count"),
                coverage_site=site,
            )
            if junction_support is None:
                scored = _mark_unmeasurable(scored, "junction", "provider_cannot_measure")
            if not scored.is_empty():
                parts.append(scored)
        if cluster_profiles:
            from TranslonScorer.coverage.profile_groups import ClusterParams

            parts.extend(
                _score_cluster_groups(
                    provider,
                    ev_chrom,
                    regions,
                    site=site,
                    params=params,
                    splice_context=splice_context,
                    map_track=map_track,
                    overlaps_df=overlaps_df,
                    feature_event=feature_event,
                    cluster_params=cluster_params or ClusterParams(),
                    group_sink=group_sink,
                    measurement_sink=measurement_sink,
                )
            )
        if progress_callback is not None:
            progress_callback(completed, len(chroms))

    if not parts:
        from TranslonScorer.scoring.evidence import _RECORD_SCHEMA

        return pl.DataFrame(schema=_RECORD_SCHEMA)
    return pl.concat(parts)


# ---------------------------------------------------------------------------
# score-matrix
# ---------------------------------------------------------------------------


def score_matrix_workflow(
    events_dir: str,
    partition_dirs,
    store_dir: str,
    *,
    data_version: str,
    psite_index_dir: str,
    sample_names: Optional[List[str]] = None,
    n_workers: Optional[int] = None,
    group: str = "aggregate",
    tier: str = "aggregate",
    annotation_version: str = "",
    params: MeasurementParams = DEFAULT_PARAMS,
    context_gtf: Optional[str] = None,
    mappability_bigwig: Optional[str] = None,
    calibration_gtf: Optional[str] = None,
    registration: str = "enforce",
    cluster_profiles: bool = False,
    progress_callback: Optional[Callable[[int, int], None]] = None,
    streaming: bool = True,
    batch_rows: Optional[int] = None,
) -> str:
    """Score events against the sparse annotation-scale matrix; persist results.

    Elongation contention (``competitor_share``/attribution) runs
    automatically when ``events_dir`` has an ``event_overlap`` table on disk
    (written by ``extract_events_workflow``) — see
    ``_overlaps_df_for_scoring``. No opt-in needed; a run with no
    overlapping candidates on disk behaves exactly as before.

    ``psite_index_dir`` (a directory produced by ``build-psite-index``) is
    required: coverage is read as per-(sample, length) offset-corrected genomic
    positions. A single flat offset across all read lengths smears the P-site
    across frames and collapses ``elong_in_frame`` to the ~0.33 random floor,
    so there is no flat-offset mode — the index is the only matrix coverage
    strategy. See MatrixProvider and psite_index.query_genomic_coverage.

    ``context_gtf``, if given, provides the host-transcript exon models used to
    project init/term leader/UTR flanks across nearby introns (see
    _score_events_over_provider). Same GTF you'd pass to extract-events'
    ``context_gtf`` for context junction events.

    ``mappability_bigwig``, if given, is a precomputed mappability track
    (Umap/GEM-mappability style) used to annotate every scored event with a
    diagnostic map_track_mean — see _map_track_for_chrom.

    Returns the written store path(s) (semicolon-joined), as ``persist_scores``.
    """
    from TranslonScorer.coverage.bigwig import BigwigSetProvider
    from TranslonScorer.matrix.provider import MatrixProvider

    site = "P"  # the index places P-sites; each aspect derives its own site
    if batch_rows is not None and batch_rows <= 0:
        raise ValueError("batch_rows must be a positive integer")
    use_streaming = streaming and any((Path(events_dir) / "events").glob("*.parquet"))
    if use_streaming:
        event_set, n_events, _n_junctions, reference_blocks = _event_store_stream_metadata(
            events_dir
        )
        events = None
    else:
        event_set = None
        n_events = None
        reference_blocks = None
        events = read_events(events_dir)
    overlaps_df = _overlaps_df_for_scoring(events_dir, events) if events is not None else None
    competition_status = _competition_status(events_dir)
    provider = MatrixProvider(
        partition_dirs,
        psite_index_dir=psite_index_dir,
        sample_names=sample_names,
        n_workers=n_workers,
    )
    splice_context = build_splice_context(context_gtf) if context_gtf else None
    map_provider = BigwigSetProvider([mappability_bigwig]) if mappability_bigwig else None
    group_sink: List[dict] = []
    measurement_sink: List[dict] = []
    _preflight_registration(
        provider,
        events if events is not None else pl.DataFrame(),
        site=site,
        calibration_gtf=calibration_gtf,
        mode=registration,
        store_dir=store_dir,
        data_version=data_version,
        reference_blocks=reference_blocks if use_streaming and not calibration_gtf else None,
    )
    if use_streaming:
        assert event_set is not None and n_events is not None
        return _score_event_store_streaming(
            events_dir,
            provider,
            store_dir,
            event_set=event_set,
            n_events=n_events,
            site=site,
            group=group,
            tier=tier,
            params=params,
            annotation_version=annotation_version,
            data_version=data_version,
            context_gtf=context_gtf,
            map_provider=map_provider,
            cluster_profiles=cluster_profiles,
            batch_rows=batch_rows,
            progress_callback=progress_callback,
            competition_status=competition_status,
        )
    assert events is not None
    scored = _score_events_over_provider(
        events,
        provider,
        site=site,
        group=group,
        tier=tier,
        params=params,
        splice_context=splice_context,
        map_provider=map_provider,
        overlaps_df=overlaps_df,
        cluster_profiles=cluster_profiles,
        feature_event=read_feature_event(events_dir) if cluster_profiles else None,
        group_sink=group_sink,
        measurement_sink=measurement_sink,
        progress_callback=progress_callback,
    )
    persist_profile_groups(store_dir, data_version=data_version, groups=group_sink)
    return _persist_with_provenance(
        scored,
        provider,
        events,
        measurements=measurement_sink,
        store_dir=store_dir,
        site=site,
        params=params,
        annotation_version=annotation_version,
        data_version=data_version,
        competition_status=competition_status,
    )


# ---------------------------------------------------------------------------
# score-bams
# ---------------------------------------------------------------------------


def _offset_calibration_inputs(
    offsets: OffsetParams,
    events: Optional[pl.DataFrame],
    *,
    calibration_gtf: Optional[str],
    transcriptome: bool,
    reference_blocks: Optional[pl.DataFrame] = None,
):
    """(start_codons, calibration_blocks) for BamSetProvider's calibration.

    With ``calibration_gtf`` the annotated CDS are the reference — calibration
    input only, never scoring context (docs/evidence_architecture.md §36):
    metagene offsets from their start codons, per-length QC over their blocks.
    Without it the longest candidate elongation events are the frame reference
    and there are no start codons: the candidate starts under test are never
    calibration truth. Transcriptome BAMs get no reference (calibration fetches
    genome-aligned reads), so their offsets must be passed explicitly.
    """
    if transcriptome:
        return None, None
    from TranslonScorer.coverage.registration import (
        reference_blocks_from_events,
        reference_blocks_from_gtf,
    )

    if not calibration_gtf:
        if reference_blocks is not None:
            return None, reference_blocks
        if events is None:
            raise ValueError("events or reference_blocks is required for BAM offset calibration")
        return None, reference_blocks_from_events(events)
    starts = None
    if offsets.method == "metagene":
        from TranslonScorer.io import feature_sources as fs

        _, translons = fs.from_gtf(calibration_gtf, feature_type="CDS")
        t = translons.with_columns(pl.col("seq_region_strand").cast(pl.Int64).alias("_strand"))
        first_base = (
            pl.when(pl.col("_strand") > 0)
            .then(pl.col("bed_start"))
            .otherwise(pl.col("bed_end") - 1)
            .cast(pl.Int64)
        )
        starts = list(
            zip(
                t["bed_chrom"].cast(pl.Utf8).to_list(),
                t.select(first_base).to_series().to_list(),
                t["_strand"].to_list(),
            )
        )
    return starts, reference_blocks_from_gtf(calibration_gtf)


def _persist_offset_report(provider, store_dir: str, data_version: str) -> None:
    """Write the provider's offset calibration (table + per-length QC) as provenance."""
    report = getattr(provider, "offset_report", None)
    if callable(report):
        persist_provenance(store_dir, data_version=data_version, name="offsets", payload=report())


def score_bams_workflow(
    events_dir: str,
    bams: Sequence[Union[str, Path]],
    store_dir: str,
    *,
    data_version: str,
    offsets: OffsetParams = OffsetParams(),
    sample_names: Optional[List[str]] = None,
    multimap: str = "unique",
    group: str = "aggregate",
    tier: str = "aggregate",
    annotation_version: str = "",
    transcriptome: bool = False,
    exon_df: Optional[pl.DataFrame] = None,
    params: MeasurementParams = DEFAULT_PARAMS,
    context_gtf: Optional[str] = None,
    mappability_bigwig: Optional[str] = None,
    calibration_gtf: Optional[str] = None,
    registration: str = "enforce",
    cluster_profiles: bool = False,
    initiation_bams: Optional[Dict[str, Sequence[Union[str, Path]]]] = None,
    progress_callback: Optional[Callable[[int, int], None]] = None,
    streaming: bool = True,
    batch_rows: Optional[int] = None,
) -> str:
    """Score events against a set of genome- (or transcriptome-) aligned BAMs.

    Elongation contention (``competitor_share``/attribution) runs
    automatically when ``events_dir`` has an ``event_overlap`` table on disk
    — see ``_overlaps_df_for_scoring``. No opt-in needed.

    Offsets are calibrated once per BAM/read-length before any locus query
    (handled inside BamSetProvider). When ``transcriptome=True`` reads are
    projected to genome coordinates via ``exon_df`` (required). ``context_gtf``
    projects init/term leader/UTR flanks across nearby introns — see
    score_matrix_workflow. Returns the written store path(s).

    Offsets (docs/evidence_architecture.md §4.8, §36): with ``calibration_gtf``
    the annotated CDS are the calibration reference — metagene offsets from
    reads around their start codons, and every read length is QC'd for frame
    over their blocks. Without it the reference is the longest candidate
    elongation events (frame-consistency calibration, offset fixed modulo 3).
    The candidate starts under test are never calibration truth. Metagene
    calibration needs genome-aligned BAMs; transcriptome BAMs must pass offsets
    explicitly (``file`` or ``global``). The calibrated table and per-length QC
    are written to the store as provenance (``offsets.json``).

    ``mappability_bigwig`` — see score_matrix_workflow.

    ``initiation_bams``: ``{assay: [bam, ...]}`` for initiation-enriched runs
    (``initiation_ltm``, ``initiation_harr``), measured at every start with the
    ``site_peak`` family and stamped with their assay (§16.5). Their offsets
    come from reads on the annotated start codons of ``calibration_gtf`` with
    no per-length frame QC (these assays carry little elongation periodicity),
    and are written as ``offsets-<assay>.json``.
    """
    from TranslonScorer.coverage.bam import BamSetProvider
    from TranslonScorer.coverage.bigwig import BigwigSetProvider

    site = "P"  # offsets place P-sites; each aspect derives its own site
    if batch_rows is not None and batch_rows <= 0:
        raise ValueError("batch_rows must be a positive integer")
    use_streaming = streaming and any((Path(events_dir) / "events").glob("*.parquet"))
    if use_streaming:
        event_set, n_events, _n_junctions, reference_blocks = _event_store_stream_metadata(
            events_dir
        )
        events = None
    else:
        event_set = None
        n_events = None
        reference_blocks = None
        events = read_events(events_dir)
    overlaps_df = _overlaps_df_for_scoring(events_dir, events) if events is not None else None
    competition_status = _competition_status(events_dir)
    start_codons, calibration_blocks = _offset_calibration_inputs(
        offsets,
        events,
        calibration_gtf=calibration_gtf,
        transcriptome=transcriptome,
        reference_blocks=reference_blocks if use_streaming else None,
    )
    provider = BamSetProvider(
        list(bams),
        offsets=offsets,
        multimap=multimap,
        sample_names=sample_names,
        transcriptome=transcriptome,
        exon_df=exon_df,
        start_codons=start_codons,
        calibration_blocks=calibration_blocks,
    )
    _persist_offset_report(provider, store_dir, data_version)
    splice_context = build_splice_context(context_gtf) if context_gtf else None
    map_provider = BigwigSetProvider([mappability_bigwig]) if mappability_bigwig else None
    group_sink: List[dict] = []
    measurement_sink: List[dict] = []
    initiation_providers: Dict[str, object] = {}
    for assay, assay_bams in (initiation_bams or {}).items():
        if offsets.method == "metagene" and not (start_codons and calibration_gtf):
            raise ValueError(
                f"{assay} BAMs are calibrated on annotated start codons: pass calibration_gtf "
                f"(or file/global offsets)"
            )
        initiation_providers[assay] = BamSetProvider(
            list(assay_bams),
            offsets=offsets,
            multimap=multimap,
            transcriptome=transcriptome,
            exon_df=exon_df,
            start_codons=start_codons,
            calibration_blocks=None,
        )
    initiation_sources = (
        _initiation_provenance(initiation_providers, site, store_dir, data_version)
        if initiation_providers
        else None
    )
    _preflight_registration(
        provider,
        events if events is not None else pl.DataFrame(),
        site=site,
        calibration_gtf=calibration_gtf,
        mode=registration,
        store_dir=store_dir,
        data_version=data_version,
        reference_blocks=reference_blocks if use_streaming and not calibration_gtf else None,
    )
    if use_streaming:
        assert event_set is not None and n_events is not None
        return _score_event_store_streaming(
            events_dir,
            provider,
            store_dir,
            event_set=event_set,
            n_events=n_events,
            site=site,
            group=group,
            tier=tier,
            params=params,
            annotation_version=annotation_version,
            data_version=data_version,
            context_gtf=context_gtf,
            map_provider=map_provider,
            cluster_profiles=cluster_profiles,
            batch_rows=batch_rows,
            progress_callback=progress_callback,
            initiation_providers=initiation_providers,
            initiation_sources=initiation_sources,
            competition_status=competition_status,
        )
    assert events is not None
    scored = _score_events_over_provider(
        events,
        provider,
        site=site,
        group=group,
        tier=tier,
        params=params,
        splice_context=splice_context,
        map_provider=map_provider,
        overlaps_df=overlaps_df,
        cluster_profiles=cluster_profiles,
        feature_event=read_feature_event(events_dir) if cluster_profiles else None,
        group_sink=group_sink,
        measurement_sink=measurement_sink,
        progress_callback=progress_callback,
    )
    for assay, initiation_provider in initiation_providers.items():
        measurement_sink.extend(
            _measure_initiation_assay(
                events,
                initiation_provider,
                assay=assay,
                site=site,
                splice_context=splice_context,
                cluster_profiles=cluster_profiles,
                feature_event=read_feature_event(events_dir) if cluster_profiles else None,
                group_sink=group_sink,
            )
        )
    persist_profile_groups(store_dir, data_version=data_version, groups=group_sink)
    return _persist_with_provenance(
        scored,
        provider,
        events,
        measurements=measurement_sink,
        store_dir=store_dir,
        site=site,
        params=params,
        annotation_version=annotation_version,
        data_version=data_version,
        initiation_sources=initiation_sources,
        competition_status=competition_status,
    )


# ---------------------------------------------------------------------------
# score-bigwig
# ---------------------------------------------------------------------------


def _warn_bigwig_cannot_score_junctions(events: pl.DataFrame) -> int:
    """Say out loud that junction events are unassessable from bigwig coverage.

    A bigwig carries per-base depth and nothing else — there is no CIGAR, so no
    way to count reads spanning a donor/acceptor pair.  Those events come back
    INSUFFICIENT with a null call, which is correct (absent, not unsupported)
    but is easy to mistake for "no junction support found" when it is really
    "this coverage source cannot answer the question".  Returns the count.
    """
    if "type" not in events.columns:
        return 0
    n_junction = int(events.filter(pl.col("type") == "junction").height)
    if n_junction:
        log_warning(
            f"bigwig coverage cannot score junctions: {n_junction} junction event(s) "
            f"will be recorded INSUFFICIENT with call=null (unassessable, NOT "
            f"unsupported). A bigwig is per-base depth with no read-level splice "
            f"information, so reads spanning a donor/acceptor pair cannot be counted. "
            f"Score junctions with --bam or matrix mode."
        )
    return n_junction


def _event_store_stream_metadata(
    events_dir: str,
) -> Tuple[str, int, int, pl.DataFrame]:
    """Return event identity/counts and bounded registration references.

    The event-set fingerprint is deliberately computed partition by partition.
    Earlier code concatenated and globally sorted every event ID, which made the
    metadata pass itself scale linearly in peak memory for very large stores.
    Partition names and sorted per-partition IDs provide a deterministic,
    bounded-memory fingerprint for the persisted event store.
    """
    event_set_hash = hashlib.sha256()
    n_events = 0
    n_junctions = 0
    reference_parts: List[pl.DataFrame] = []
    for _chrom, part in iter_event_partitions(events_dir, "events"):
        n_events += part.height
        if "type" in part.columns:
            n_junctions += int((part["type"] == "junction").sum())
        if part.height:
            part_ids = np.sort(part["event_id"].cast(pl.UInt64).to_numpy())
            name_bytes = _chrom.encode("utf-8")
            event_set_hash.update(len(name_bytes).to_bytes(4, "big"))
            event_set_hash.update(name_bytes)
            event_set_hash.update(part_ids.size.to_bytes(8, "big"))
            event_set_hash.update(part_ids.tobytes())
        if "type" in part.columns:
            candidate = (
                part.filter(pl.col("type") == "elongation")
                .select(["chrom", "start", "end", "strand", "phase"])
                .with_columns((pl.col("end") - pl.col("start")).alias("_len"))
                .sort("_len", descending=True)
                .head(2000)
                .drop("_len")
            )
            if not candidate.is_empty():
                reference_parts.append(candidate)
    references = (
        pl.concat(reference_parts)
        .with_columns((pl.col("end") - pl.col("start")).alias("_len"))
        .sort("_len", descending=True)
        .head(2000)
        .drop("_len")
        if reference_parts
        else pl.DataFrame(
            schema={
                "chrom": pl.Utf8,
                "start": pl.Int64,
                "end": pl.Int64,
                "strand": pl.Int64,
                "phase": pl.Int64,
            }
        )
    )
    return event_set_hash.hexdigest()[:12], n_events, n_junctions, references


def _event_store_partition(events_dir: str, subdir: str, chrom: str) -> pl.DataFrame:
    """Read one event-store partition, returning an empty frame when absent."""
    for name, part in iter_event_partitions(events_dir, subdir):
        if name == chrom:
            return part
    return pl.DataFrame()


def _event_store_partition_filtered(
    events_dir: str, subdir: str, chrom: str, event_ids: Sequence[int]
) -> pl.DataFrame:
    """Read only rows for one score batch from a relationship partition."""
    root = Path(events_dir) / subdir / f"{chrom}.parquet"
    if not root.is_file() or not event_ids:
        return pl.DataFrame()
    # Older event stores written by Polars used Int128 event IDs.  Comparing
    # that physical type directly with the UInt64 batch IDs triggers a panic in
    # the lazy Parquet statistics reader.  Cast the key columns inside the
    # lazy plan before applying the predicate; this keeps the legacy path
    # bounded instead of materialising a whole relationship partition.
    schema = pl.read_parquet_schema(root)
    if schema.get("event_id") == pl.Int128:
        return (
            pl.scan_parquet(root, use_statistics=False)
            .with_columns(
                pl.col("event_id").cast(pl.UInt64).alias("event_id"),
                pl.col("other_event_id").cast(pl.UInt64).alias("other_event_id"),
            )
            .filter(pl.col("event_id").is_in(list(event_ids)))
            .collect()
        )
    return pl.scan_parquet(root).filter(pl.col("event_id").is_in(list(event_ids))).collect()


def _overlaps_for_event_partition(
    events_dir: str, events: pl.DataFrame, chrom: str
) -> Optional[pl.DataFrame]:
    overlap = _event_store_partition(events_dir, "event_overlap", chrom)
    if overlap.is_empty():
        return None
    phase_map = events.select(["event_id", "phase"]).rename({"phase": "comp_phase"})
    return overlap.join(phase_map, left_on="other_event_id", right_on="event_id", how="inner")


def _partition_phase_map(events_dir: str, partition_name: str) -> Optional[pl.DataFrame]:
    """Read (event_id, phase) for one event partition so cross-batch overlaps resolve."""
    path = Path(events_dir) / "events" / f"{partition_name}.parquet"
    if not path.is_file():
        return None
    schema = pl.read_parquet_schema(path)
    if "event_id" not in schema or "phase" not in schema:
        return None
    lf = pl.scan_parquet(path, use_statistics=schema.get("event_id") != pl.Int128)
    return lf.select(
        pl.col("event_id").cast(pl.UInt64).alias("event_id"),
        pl.col("phase").alias("comp_phase"),
    ).collect()


def _overlaps_for_event_batch(
    events_dir: str,
    events: pl.DataFrame,
    partition_name: str,
    *,
    partition_phase_map: Optional[pl.DataFrame] = None,
) -> Optional[pl.DataFrame]:
    """Load only overlap rows whose primary event is in the active batch.

    Competitor phases are resolved against the full chromosome partition rather
    than only the active batch so overlapping events split across ``batch_rows``
    boundaries produce identical contention measurements to unbatched runs.
    """
    if events.is_empty():
        return None
    overlap = _event_store_partition_filtered(
        events_dir, "event_overlap", partition_name, events["event_id"].to_list()
    )
    if overlap.is_empty():
        return None
    overlap = overlap.with_columns(
        pl.col("event_id").cast(pl.UInt64),
        pl.col("other_event_id").cast(pl.UInt64),
    )
    phase_map = partition_phase_map
    if phase_map is None:
        phase_map = _partition_phase_map(events_dir, partition_name)
    if phase_map is None:
        phase_map = events.select(
            pl.col("event_id").cast(pl.UInt64).alias("event_id"),
            pl.col("phase").alias("comp_phase"),
        )
    return overlap.join(phase_map, left_on="other_event_id", right_on="event_id", how="inner")


def _discard_uncommitted_shard(store_dir: str, data_version: str, shard: str) -> None:
    """Remove only artifacts for a shard that was not checkpoint-committed.

    Score, measurement, and profile-group files are published independently,
    so a process can stop between those publishes and the checkpoint write.
    Resume is allowed to recompute that exact shard; no other shard is touched.
    """
    root = Path(store_dir) / f"data_version={data_version}"
    paths = list(root.glob(f"tier=*/{shard}.parquet"))
    paths.extend(root.glob(f"measurements/family=*/{shard}.parquet"))
    paths.extend(root.glob(f"profile_groups/{shard}.parquet"))
    for path in paths:
        path.unlink(missing_ok=True)


def _checkpoint_shard_is_published(
    store_dir: str,
    data_version: str,
    shard: str,
    run_id: str,
    expected_artifacts: Optional[Sequence[str]] = None,
) -> bool:
    """Verify every published artifact behind a checkpoint before skipping it."""
    root = Path(store_dir) / f"data_version={data_version}"
    if expected_artifacts is None:
        paths = list(root.glob(f"tier=*/{shard}.parquet"))
    else:
        paths = [root / relative for relative in expected_artifacts]
    if not paths:
        return False
    try:
        for path in paths:
            if not path.is_file():
                return False
            frame = pl.read_parquet(path)
            if frame.is_empty():
                return False
            if "run_id" in frame.columns:
                if frame["run_id"].null_count():
                    return False
                if frame["run_id"].n_unique() != 1 or str(frame["run_id"][0]) != run_id:
                    return False
            if "data_version" in frame.columns and (
                frame["data_version"].n_unique() != 1
                or str(frame["data_version"][0]) != data_version
            ):
                return False
    except Exception:
        # A corrupt or partially published artifact is recomputed; the scoring
        # command will surface any persistent write/read failure normally.
        return False
    return True


def _checkpoint_artifact_names(version_root: Path, paths: Sequence[str]) -> list[str]:
    """Store checkpoint artifact paths relative to the version directory."""
    root = version_root.resolve()
    return [str(Path(path).resolve().relative_to(root)) for path in paths]


def _score_event_store_streaming(
    events_dir: str,
    provider,
    store_dir: str,
    *,
    event_set: str,
    n_events: int,
    site: str,
    group: str,
    tier: str,
    params: MeasurementParams,
    annotation_version: str,
    data_version: str,
    context_gtf: Optional[str] = None,
    map_provider=None,
    cluster_profiles: bool = False,
    batch_rows: Optional[int] = None,
    progress_callback: Optional[Callable[[int, int], None]] = None,
    initiation_providers: Optional[Dict[str, object]] = None,
    initiation_sources: Optional[dict] = None,
    competition_status: Optional[dict] = None,
) -> str:
    """Score a partitioned event store and commit one shard per event batch.

    This is the shared bounded-memory path for BAM and matrix providers. The
    provider remains alive across batches, while event/relationship/coverage
    frames are released at each iteration. It has no checkpointing or extra
    metadata writes: orchestration remains external, and the caller can opt
    into progress callbacks without changing the scoring work.
    """
    run_id, manifest = _run_manifest(
        provider,
        None,
        site=site,
        params=params,
        annotation_version=annotation_version,
        data_version=data_version,
        event_set=event_set,
        n_events=n_events,
        initiation_sources=initiation_sources,
        competition_status=competition_status,
    )
    partition_info = []
    for event_path in sorted((Path(events_dir) / "events").glob("*.parquet")):
        height = int(pl.scan_parquet(event_path).select(pl.len()).collect().item())
        partition_info.append((event_path.stem, height))
    total_batches = sum(
        ((height + batch_rows - 1) // batch_rows if batch_rows else (1 if height else 0))
        for _, height in partition_info
    )
    splice_context = build_splice_context(context_gtf) if context_gtf else None
    written: List[str] = []
    completed = 0
    cached_phase_partition: Optional[str] = None
    cached_phase_map: Optional[pl.DataFrame] = None
    for partition_name, event_batch in iter_event_batches(
        events_dir, "events", batch_rows=batch_rows
    ):
        if batch_rows is not None and cached_phase_partition != partition_name:
            cached_phase_map = _partition_phase_map(events_dir, partition_name)
            cached_phase_partition = partition_name
        batch_groups: List[dict] = []
        batch_measurements: List[dict] = []
        feature_batch = (
            _event_store_partition_filtered(
                events_dir,
                "feature_event",
                partition_name,
                event_batch["event_id"].to_list(),
            )
            if cluster_profiles
            else None
        )
        scored = _score_events_over_provider(
            event_batch,
            provider,
            site=site,
            group=group,
            tier=tier,
            params=params,
            splice_context=splice_context,
            map_provider=map_provider,
            overlaps_df=_overlaps_for_event_batch(
                events_dir,
                event_batch,
                partition_name,
                partition_phase_map=cached_phase_map if batch_rows is not None else None,
            ),
            cluster_profiles=cluster_profiles,
            feature_event=feature_batch,
            group_sink=batch_groups,
            measurement_sink=batch_measurements,
        )
        for assay, initiation_provider in (initiation_providers or {}).items():
            batch_measurements.extend(
                _measure_initiation_assay(
                    event_batch,
                    initiation_provider,
                    assay=assay,
                    site=site,
                    splice_context=splice_context,
                    cluster_profiles=cluster_profiles,
                    feature_event=feature_batch,
                    group_sink=batch_groups,
                )
            )
        completed += 1
        shard_name = f"chrom-{partition_name.replace('/', '_')}"
        if batch_rows is not None:
            shard_name += f"-batch-{completed:06d}"
        if not scored.is_empty():
            written.append(
                persist_scores(
                    scored,
                    store_dir,
                    data_version=data_version,
                    annotation_version=annotation_version,
                    run_id=run_id,
                    shard=shard_name,
                    check_conflicts=False,
                )
            )
        persist_measurements(
            store_dir,
            data_version=data_version,
            rows=batch_measurements,
            run_id=run_id,
            shard=shard_name,
        )
        persist_profile_groups(
            store_dir, data_version=data_version, groups=batch_groups, shard=shard_name
        )
        if progress_callback is not None:
            # Report only after the complete batch has been published. This
            # keeps the callback out of the per-chromosome/per-event scoring
            # loop and makes the count describe committed work.
            progress_callback(completed, total_batches)
    persist_provenance(store_dir, data_version=data_version, name=f"run-{run_id}", payload=manifest)
    return ";".join(written)


def score_bigwigs_workflow(
    events_dir: str,
    bigwigs: Sequence[Union[str, Path, dict]],
    store_dir: str,
    *,
    data_version: str,
    sample_names: Optional[List[str]] = None,
    stranded: bool = False,
    track_site: str = "P",
    group: str = "aggregate",
    tier: str = "aggregate",
    annotation_version: str = "",
    params: MeasurementParams = DEFAULT_PARAMS,
    context_gtf: Optional[str] = None,
    mappability_bigwig: Optional[str] = None,
    calibration_gtf: Optional[str] = None,
    registration: str = "enforce",
    cluster_profiles: bool = False,
    initiation_bigwigs: Optional[Dict[str, Sequence[Union[str, Path, dict]]]] = None,
    progress_callback: Optional[Callable[[int, int], None]] = None,
    streaming: bool = True,
    batch_rows: Optional[int] = None,
    resume: bool = False,
) -> str:
    """Score events against 1-N genomic bigwig coverage tracks.

    Elongation contention (``competitor_share``/attribution) runs
    automatically when ``events_dir`` has an ``event_overlap`` table on disk
    — see ``_overlaps_df_for_scoring``. No opt-in needed.

    Bigwig is a LOSSY coverage source (see coverage/bigwig.py): the track
    records one site, declared by ``track_site`` (``P`` by default), and the
    other is derived one codon away; no junction spanning, no multimapper
    resolution — init/term/elongation only, junction events are recorded as
    ``provider_cannot_measure`` (BigwigSetProvider has no CIGAR).

    ``bigwigs``: each entry is a path (unstranded) or, when ``stranded=True``,
    a ``{'forward': path, 'reverse': path}`` dict — REQUIRED for correct
    scoring, since Ribo-seq is stranded and an unstranded bigwig silently
    mixes +/- signal at every position. ``context_gtf`` projects init/term
    leader/UTR flanks across nearby introns — see score_matrix_workflow.
    ``mappability_bigwig`` — see score_matrix_workflow; independent of
    ``bigwigs`` (a separate, always-unstranded track). Returns the written
    store path(s).

    ``initiation_bigwigs``: ``{assay: [track, ...]}`` for initiation-enriched
    runs (``initiation_ltm``, ``initiation_harr``; forward/reverse dicts or
    paths, recording ``track_site``), measured at every start with the
    ``site_peak`` family and stamped with their assay (§16.5).

    ``resume`` is an opt-in checkpoint mode for the partitioned BigWig path.
    Normal runs do no checkpoint I/O; resumed runs skip only batches recorded as
    fully committed after their score, measurement, and profile-group writes.
    """
    from TranslonScorer.coverage.bigwig import BigwigSetProvider

    if track_site not in ("P", "A"):
        raise ValueError(f"track_site must be 'P' or 'A', got {track_site!r}")
    if batch_rows is not None and batch_rows <= 0:
        raise ValueError("batch_rows must be a positive integer")
    site = track_site
    # Keep the legacy in-memory path available for callers that supply an
    # abstract/monkeypatched event reader rather than a partitioned store.
    event_root = Path(events_dir) / "events"
    use_streaming = streaming and any(event_root.glob("*.parquet"))
    if resume and not use_streaming:
        raise ValueError("resume is supported only for partitioned BigWig scoring")
    if use_streaming:
        event_set, n_events, n_junctions, reference_blocks = _event_store_stream_metadata(
            events_dir
        )
        events = None
        overlaps_df = None
        if n_junctions:
            log_warning(
                f"bigwig coverage cannot score junctions: {n_junctions} junction event(s) "
                "will be recorded INSUFFICIENT with call=null (unassessable, NOT "
                "unsupported). Score junctions with --bam or matrix mode."
            )
    else:
        events = read_events(events_dir)
        overlaps_df = _overlaps_df_for_scoring(events_dir, events)
        _warn_bigwig_cannot_score_junctions(events)
    competition_status = _competition_status(events_dir)
    provider = BigwigSetProvider(
        list(bigwigs),
        sample_names=sample_names,
        stranded=stranded,
    )
    splice_context = build_splice_context(context_gtf) if context_gtf else None
    map_provider = BigwigSetProvider([mappability_bigwig]) if mappability_bigwig else None
    group_sink: List[dict] = []
    measurement_sink: List[dict] = []
    initiation_providers: Dict[str, object] = {}
    for assay, entries in (initiation_bigwigs or {}).items():
        entries = list(entries)
        initiation_providers[assay] = BigwigSetProvider(
            entries, stranded=all(isinstance(entry, dict) for entry in entries)
        )
    initiation_sources = (
        _initiation_provenance(initiation_providers, site, store_dir, data_version)
        if initiation_providers
        else None
    )
    _preflight_registration(
        provider,
        events if events is not None else pl.DataFrame(),
        site=site,
        calibration_gtf=calibration_gtf,
        mode=registration,
        store_dir=store_dir,
        data_version=data_version,
        reference_blocks=reference_blocks if use_streaming and not calibration_gtf else None,
    )
    if use_streaming:
        assert event_set is not None and n_events is not None
        run_id, run_manifest = _run_manifest(
            provider,
            None,
            site=site,
            params=params,
            annotation_version=annotation_version,
            data_version=data_version,
            event_set=event_set,
            n_events=n_events,
            initiation_sources=initiation_sources,
            competition_status=competition_status,
        )
        partition_info = []
        for event_path in sorted((Path(events_dir) / "events").glob("*.parquet")):
            height = int(pl.scan_parquet(event_path).select(pl.len()).collect().item())
            partition_info.append((event_path.stem, height))
        total_batches = sum(
            ((height + batch_rows - 1) // batch_rows if batch_rows else (1 if height else 0))
            for _, height in partition_info
        )
        expected_shards = [
            (
                f"chrom-{name.replace('/', '_')}"
                if batch_rows is None
                else f"chrom-{name.replace('/', '_')}-batch-{index:06d}"
            )
            for name, height in partition_info
            for index in range(
                1,
                ((height + batch_rows - 1) // batch_rows if batch_rows else (1 if height else 0))
                + 1,
            )
        ]
        version_root = Path(store_dir) / f"data_version={data_version}"
        preexisting_scores = any(version_root.glob("tier=*/*.parquet"))
        checkpoint_path = version_root / "provenance" / f"checkpoint-{run_id}.json"
        completed_shards: set[str] = set()
        published_artifacts: Dict[str, list[str]] = {}
        if preexisting_scores and not resume:
            raise ScoreStoreConflict(
                "score store already contains score shards for this data version; "
                "use a new data version or resume the matching checkpointed run"
            )
        if resume:
            if checkpoint_path.is_file():
                try:
                    checkpoint = json.loads(checkpoint_path.read_text())
                except Exception as exc:
                    raise ValueError(
                        f"cannot read BigWig resume checkpoint {checkpoint_path}: {exc}"
                    ) from exc
                expected = {
                    "run_id": run_id,
                    "event_set": event_set,
                    "n_events": n_events,
                    "data_version": data_version,
                    "batch_rows": batch_rows,
                    "expected_shards": expected_shards,
                }
                mismatches = [
                    key for key, value in expected.items() if checkpoint.get(key) != value
                ]
                if mismatches:
                    raise ValueError(
                        "BigWig resume checkpoint does not match this run for: "
                        + ", ".join(mismatches)
                    )
                has_artifact_map = "published_artifacts" in checkpoint
                checkpoint_artifacts = checkpoint.get("published_artifacts", {})
                completed_shards = {
                    shard
                    for shard in checkpoint.get("completed_shards", [])
                    if _checkpoint_shard_is_published(
                        store_dir,
                        data_version,
                        shard,
                        run_id,
                        checkpoint_artifacts.get(shard) if has_artifact_map else None,
                    )
                }
                published_artifacts = {
                    shard: list(checkpoint_artifacts[shard])
                    for shard in completed_shards
                    if shard in checkpoint_artifacts
                }
            elif preexisting_scores:
                raise ValueError(
                    "--resume requested but existing score shards have no matching checkpoint; "
                    "use a new data version or validate the store before resuming"
                )
            else:
                persist_provenance(
                    store_dir,
                    data_version=data_version,
                    name=f"checkpoint-{run_id}",
                    payload={
                        "schema_version": 1,
                        "status": "running",
                        "run_id": run_id,
                        "event_set": event_set,
                        "n_events": n_events,
                        "data_version": data_version,
                        "batch_rows": batch_rows,
                        "expected_shards": expected_shards,
                        "completed_shards": [],
                        "published_artifacts": {},
                    },
                )
        written_parts: List[str] = []
        completed = 0
        batch_numbers: Dict[str, int] = {}
        cached_phase_partition: Optional[str] = None
        cached_phase_map: Optional[pl.DataFrame] = None
        for partition_name, event_batch in iter_event_batches(
            events_dir, "events", batch_rows=batch_rows
        ):
            batch_numbers[partition_name] = batch_numbers.get(partition_name, 0) + 1
            shard_name = (
                f"chrom-{partition_name.replace('/', '_')}"
                if batch_rows is None
                else f"chrom-{partition_name.replace('/', '_')}-batch-{batch_numbers[partition_name]:06d}"
            )
            completed += 1
            if resume and shard_name in completed_shards:
                if progress_callback is not None:
                    progress_callback(completed, total_batches)
                continue
            if resume:
                _discard_uncommitted_shard(store_dir, data_version, shard_name)
            if batch_rows is not None and cached_phase_partition != partition_name:
                cached_phase_map = _partition_phase_map(events_dir, partition_name)
                cached_phase_partition = partition_name
            batch_groups: List[dict] = []
            batch_measurements: List[dict] = []
            batch_feature = (
                _event_store_partition_filtered(
                    events_dir,
                    "feature_event",
                    partition_name,
                    event_batch["event_id"].to_list(),
                )
                if cluster_profiles
                else None
            )
            overlap_partition = _overlaps_for_event_batch(
                events_dir,
                event_batch,
                partition_name,
                partition_phase_map=cached_phase_map if batch_rows is not None else None,
            )
            scored_batch = _score_events_over_provider(
                event_batch,
                provider,
                site=site,
                group=group,
                tier=tier,
                params=params,
                splice_context=splice_context,
                map_provider=map_provider,
                overlaps_df=overlap_partition,
                cluster_profiles=cluster_profiles,
                feature_event=batch_feature,
                group_sink=batch_groups,
                measurement_sink=batch_measurements,
            )
            for assay, initiation_provider in initiation_providers.items():
                batch_measurements.extend(
                    _measure_initiation_assay(
                        event_batch,
                        initiation_provider,
                        assay=assay,
                        site=site,
                        splice_context=splice_context,
                        cluster_profiles=cluster_profiles,
                        feature_event=batch_feature,
                        group_sink=batch_groups,
                    )
                )
            artifact_paths: list[str] = []
            if not scored_batch.is_empty():
                score_paths = persist_scores(
                    scored_batch,
                    store_dir,
                    data_version=data_version,
                    annotation_version=annotation_version,
                    run_id=run_id,
                    shard=shard_name,
                    # Shard names are deterministic and pre-existing score
                    # stores are rejected above.  Do not rescan the whole
                    # store for every batch.
                    check_conflicts=False,
                )
                written_parts.append(score_paths)
                artifact_paths.extend(score_paths.split(";"))
            measurement_paths = persist_measurements(
                store_dir,
                data_version=data_version,
                rows=batch_measurements,
                run_id=run_id,
                shard=shard_name,
            )
            artifact_paths.extend(measurement_paths)
            profile_path = persist_profile_groups(
                store_dir, data_version=data_version, groups=batch_groups, shard=shard_name
            )
            if profile_path:
                artifact_paths.append(profile_path)
            if resume:
                completed_shards.add(shard_name)
                published_artifacts[shard_name] = _checkpoint_artifact_names(
                    version_root, artifact_paths
                )
                persist_provenance(
                    store_dir,
                    data_version=data_version,
                    name=f"checkpoint-{run_id}",
                    payload={
                        "schema_version": 1,
                        "status": "running",
                        "run_id": run_id,
                        "event_set": event_set,
                        "n_events": n_events,
                        "data_version": data_version,
                        "batch_rows": batch_rows,
                        "expected_shards": expected_shards,
                        "completed_shards": sorted(completed_shards),
                        "published_artifacts": published_artifacts,
                    },
                )
            if progress_callback is not None:
                progress_callback(completed, total_batches)
        if resume:
            persist_provenance(
                store_dir,
                data_version=data_version,
                name=f"checkpoint-{run_id}",
                payload={
                    "schema_version": 1,
                    "status": "complete",
                    "run_id": run_id,
                    "event_set": event_set,
                    "n_events": n_events,
                    "data_version": data_version,
                    "batch_rows": batch_rows,
                    "expected_shards": expected_shards,
                    "completed_shards": sorted(completed_shards),
                    "published_artifacts": published_artifacts,
                },
            )
        persist_provenance(
            store_dir,
            data_version=data_version,
            name=f"run-{run_id}",
            payload=run_manifest,
        )
        return ";".join(p for p in written_parts if p)

    # Legacy fallback for callers without a partitioned event store.
    feature_event = read_feature_event(events_dir) if cluster_profiles else None

    assert events is not None
    scored = _score_events_over_provider(
        events,
        provider,
        site=site,
        group=group,
        tier=tier,
        params=params,
        splice_context=splice_context,
        map_provider=map_provider,
        overlaps_df=overlaps_df,
        cluster_profiles=cluster_profiles,
        feature_event=feature_event,
        group_sink=group_sink,
        measurement_sink=measurement_sink,
        progress_callback=progress_callback,
    )
    for assay, initiation_provider in initiation_providers.items():
        measurement_sink.extend(
            _measure_initiation_assay(
                events,
                initiation_provider,
                assay=assay,
                site=site,
                splice_context=splice_context,
                cluster_profiles=cluster_profiles,
                feature_event=feature_event,
                group_sink=group_sink,
            )
        )
    persist_profile_groups(store_dir, data_version=data_version, groups=group_sink)
    return _persist_with_provenance(
        scored,
        provider,
        events,
        measurements=measurement_sink,
        store_dir=store_dir,
        site=site,
        params=params,
        annotation_version=annotation_version,
        data_version=data_version,
        initiation_sources=initiation_sources,
        competition_status=competition_status,
    )


# ---------------------------------------------------------------------------
# consequential
# ---------------------------------------------------------------------------


def consequential_workflow(
    report: pl.DataFrame,
    policy: ConsequentialityPolicy = ConsequentialityPolicy(),
) -> pl.DataFrame:
    """Apply a consequentiality policy to a per-translon report (pure pass-through
    over ``consequential.apply_policy``; kept here so the CLI has one import
    surface for orchestration)."""
    return apply_policy(report, policy)


# ---------------------------------------------------------------------------
# report  (scores store + events → per-translon report [+ consequentiality])
# ---------------------------------------------------------------------------


def report_workflow(
    store_dir: str,
    events_dir: str,
    out_path: str,
    *,
    data_version: Optional[str] = None,
    tier: Optional[str] = None,
    policy: Optional[ConsequentialityPolicy] = None,
    aspect_policy: AspectCallPolicy = AspectCallPolicy(),
) -> pl.DataFrame:
    """Compose a per-translon report from the score store and event membership.

    Reads scores (optionally filtered by data_version/tier) and the
    ``feature_event`` mapping, makes per-event calls with ``aspect_policy``
    (the store holds evidence, never calls), composes one row per translon,
    applies the consequentiality policy, writes Parquet, and returns the
    report. Every row names the aspect-call policy and version behind its
    calls (``aspect_policy``, ``aspect_policy_version``).
    """
    data_version = _resolve_report_version(store_dir, data_version)
    if data_version is None:
        raise ValueError(f"no score data versions found in {store_dir}")
    scores = read_scores(store_dir, data_version=data_version, tier=tier)
    if tier is None and "tier" in scores.columns and scores["tier"].n_unique() > 1:
        # Several tiers (e.g. aggregate + per-cluster) are different profiles of
        # the same events; composing them together would double-count.
        if "aggregate" not in scores["tier"].unique().to_list():
            raise ValueError(
                f"scores hold several tiers {sorted(scores['tier'].unique().to_list())}; "
                f"pass --tier"
            )
        cluster_scores = scores.filter(pl.col("tier") == "cluster")
        scores = scores.filter(pl.col("tier") == "aggregate")
    else:
        cluster_scores = scores.clear()
    feature_event = read_feature_event(events_dir)
    cif_fragments = read_measurements(
        store_dir, data_version=data_version, family="cif_block_fragment"
    )
    report = compose_report(
        apply_aspect_calls(scores, aspect_policy),
        feature_event,
        cif_fragments=cif_fragments,
    )
    if not cluster_scores.is_empty():
        report = report.join(
            compose_group_consistency(
                apply_aspect_calls(cluster_scores, aspect_policy), feature_event
            ),
            on="feature_id",
            how="left",
        )
    report = report.with_columns(
        pl.lit(aspect_policy.name).alias("aspect_policy"),
        pl.lit(aspect_policy.version).alias("aspect_policy_version"),
    )
    report = apply_policy(report, policy or ConsequentialityPolicy())
    from TranslonScorer.utils.io import write_parquet_atomic

    write_parquet_atomic(report, out_path)
    return report


# ---------------------------------------------------------------------------
# pipeline  (one-shot: extract-events -> score -> report)
# ---------------------------------------------------------------------------


def pipeline_workflow(
    out_dir: str,
    *,
    partition_dirs: Optional[Sequence[Union[str, Path]]] = None,
    bams: Optional[Sequence[Union[str, Path]]] = None,
    bigwigs: Optional[Sequence[Union[str, Path, dict]]] = None,
    stranded: bool = False,
    data_version: str = "run",
    chroms: Optional[List[str]] = None,
    annotation_version: str = "",
    offsets: OffsetParams = OffsetParams(),
    sample_names: Optional[List[str]] = None,
    multimap: str = "unique",
    track_site: str = "P",
    transcriptome: bool = False,
    exon_df: Optional[pl.DataFrame] = None,
    policy: Optional[ConsequentialityPolicy] = None,
    aspect_policy: AspectCallPolicy = AspectCallPolicy(),
    n_workers: Optional[int] = None,
    context_gtf: Optional[str] = None,
    context_flank: int = 200,
    mappability_bigwig: Optional[str] = None,
    psite_index_dir: Optional[str] = None,
    calibration_gtf: Optional[str] = None,
    registration: str = "enforce",
    cluster_profiles: bool = False,
    batch_rows: Optional[int] = None,
    progress_callback: Optional[Callable[[int, int], None]] = None,
    # feature source for extract-events (exactly one; forwarded verbatim)
    **source_kwargs,
) -> Dict[str, str]:
    """Run the whole event-scoring path in one call.

    extract-events → score (matrix, BAMs *or* bigwigs) → report. Writes
    ``out_dir/{events,scores}`` and ``out_dir/report.parquet``; returns the
    paths produced. Exactly one of ``partition_dirs`` (matrix), ``bams`` or
    ``bigwigs`` is the coverage source; ``source_kwargs`` selects the feature
    source for extract-events (sqlite_path | gtf_path | bed12_path |
    bigbed_path | fasta_path).

    bigwigs: the simplest coverage source — per-base depth, no offsets to
    calibrate and no index to build. It is also the most lossy: one site per
    track (``track_site``) and **no junction scoring at all** (see
    ``score_bigwigs_workflow``), so junction events come back untestable.
    Pass ``stranded=True`` with ``{'forward': path, 'reverse': path}`` entries
    — Ribo-seq is stranded and an unstranded bigwig mixes +/- signal.

    psite_index_dir: directory from ``build-psite-index``; required in matrix
    mode, where it supplies the per-(sample, length) offset-corrected genomic
    coverage (see score_matrix_workflow, MatrixProvider).

    context_gtf: host-transcript exon models, forwarded to BOTH extract-events
    (adds context junction events near ORF boundaries) and scoring (projects
    init/term leader/UTR flanks across nearby introns). Previously this was
    only reachable via the standalone extract-events command — pipeline had
    no way to supply it at all.
    """
    if sum(bool(x) for x in (partition_dirs, bams, bigwigs)) != 1:
        raise ValueError(
            "provide exactly one coverage source: partition_dirs (matrix), bams, or bigwigs"
        )

    out = Path(out_dir)
    events_dir = str(out / "events")
    store_dir = str(out / "scores")
    report_path = str(out / "report.parquet")

    extract_events_workflow(
        events_dir,
        annotation_version=annotation_version,
        chroms=chroms,
        context_gtf=context_gtf,
        context_flank=context_flank,
        **source_kwargs,
    )
    if partition_dirs:
        if not psite_index_dir:
            raise ValueError(
                "matrix mode requires psite_index_dir (build it with "
                "`translonscorer build-psite-index`)"
            )
        score_matrix_workflow(
            events_dir,
            list(partition_dirs),
            store_dir,
            data_version=data_version,
            sample_names=sample_names,
            annotation_version=annotation_version,
            context_gtf=context_gtf,
            mappability_bigwig=mappability_bigwig,
            psite_index_dir=psite_index_dir,
            calibration_gtf=calibration_gtf,
            registration=registration,
            cluster_profiles=cluster_profiles,
            batch_rows=batch_rows,
            progress_callback=progress_callback,
        )
    elif bigwigs:
        score_bigwigs_workflow(
            events_dir,
            list(bigwigs),
            store_dir,
            data_version=data_version,
            sample_names=sample_names,
            stranded=stranded,
            track_site=track_site,
            annotation_version=annotation_version,
            context_gtf=context_gtf,
            mappability_bigwig=mappability_bigwig,
            calibration_gtf=calibration_gtf,
            registration=registration,
            cluster_profiles=cluster_profiles,
            batch_rows=batch_rows,
            progress_callback=progress_callback,
        )
    else:
        score_bams_workflow(
            events_dir,
            list(bams or []),
            store_dir,
            data_version=data_version,
            offsets=offsets,
            sample_names=sample_names,
            multimap=multimap,
            annotation_version=annotation_version,
            transcriptome=transcriptome,
            mappability_bigwig=mappability_bigwig,
            context_gtf=context_gtf,
            exon_df=exon_df,
            calibration_gtf=calibration_gtf,
            registration=registration,
            cluster_profiles=cluster_profiles,
            batch_rows=batch_rows,
            progress_callback=progress_callback,
        )
    report_workflow(
        store_dir,
        events_dir,
        report_path,
        data_version=data_version,
        policy=policy,
        aspect_policy=aspect_policy,
    )
    return {"events": events_dir, "scores": store_dir, "report": report_path}
