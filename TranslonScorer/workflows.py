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
from dataclasses import asdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
import polars as pl

from TranslonScorer.consequential import apply_policy
from TranslonScorer.events import SpliceContext, build_splice_context, run_extract
from TranslonScorer.io.store import (
    list_data_versions,
    persist_measurements,
    persist_profile_groups,
    persist_provenance,
    persist_scores,
    read_event_overlap,
    read_events,
    read_feature_event,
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
from TranslonScorer.scoring.run import DEFAULT_PARAMS, score_events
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
    start_codons: Optional[List[str]] = None,
    stop_codons: Optional[List[str]] = None,
    min_len: int = 0,
    max_len: int = 1_000_000,
    annotation_version: str = "",
    chroms: Optional[List[str]] = None,
    context_gtf: Optional[str] = None,
    context_flank: int = 200,
) -> dict:
    """Extract deduplicated genomic events from any feature source.

    Exactly one source must be given: ``sqlite_path`` (annotation DB),
    ``gtf_path`` (GTF/GFF, scoring ``feature_type``), ``bed12_path``,
    ``bigbed_path``, or ``fasta_path`` (de-novo ORF finding). Writes events/,
    feature_event/, event_overlap/ Parquet trees under ``out_dir``.
    """
    from TranslonScorer.events import write_events
    from TranslonScorer.io import feature_sources as fs

    sources = [sqlite_path, gtf_path, bed12_path, bigbed_path, fasta_path]
    if sum(s is not None for s in sources) != 1:
        raise ValueError(
            "provide exactly one feature source: sqlite_path | gtf_path | "
            "bed12_path | bigbed_path | fasta_path"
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
    )


# ---------------------------------------------------------------------------
# shared scoring helper
# ---------------------------------------------------------------------------


# Flank pad (nt) around each event when fetching coverage. The init/term
# scorers read at most ±60 nt (flanks 9/18/30/60); 128 covers that plus the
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


def _provider_chromosomes(provider) -> Optional[set]:
    """The contigs a provider carries, or None if it does not say (duck-typed
    test doubles), in which case no chromosome is treated as missing."""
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
            "measurable": False,
            "testability_reason": reason,
        }
        for eid, typ in zip(events["event_id"].to_list(), events["type"].to_list())
        if typ in _PRIMARY_FAMILY
    ]


def _mark_unmeasurable(scored: pl.DataFrame, aspect: str, reason: str) -> pl.DataFrame:
    """Record ``reason`` on every ``aspect`` row the provider could not measure."""
    return scored.with_columns(
        pl.when((pl.col("aspect") == aspect) & pl.col("unavailable_reason").is_null())
        .then(pl.lit(reason))
        .otherwise(pl.col("unavailable_reason"))
        .alias("unavailable_reason")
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


def _run_manifest(
    provider,
    events: pl.DataFrame,
    *,
    site: str,
    params: MeasurementParams,
    annotation_version: str,
    data_version: str,
) -> Tuple[str, dict]:
    """(run_id, manifest) for one scoring run — see alignments.provenance.ScoreRunKey."""
    from TranslonScorer import __version__
    from TranslonScorer.alignments.provenance import ScoreRunKey, fingerprint_payload

    describe = getattr(provider, "describe", None)
    coverage = describe() if callable(describe) else {"provider": type(provider).__name__}
    measurement_params = asdict(params)
    ids = (
        np.sort(events["event_id"].cast(pl.UInt64).to_numpy())
        if events.height
        else np.zeros(0, dtype=np.uint64)
    )
    key = ScoreRunKey(
        software_version=__version__,
        method_version=params.version,
        measurement_params=fingerprint_payload(measurement_params),
        event_set=hashlib.sha256(ids.tobytes()).hexdigest()[:12],
        coverage_source=fingerprint_payload(coverage),
        site=site,
        annotation_version=annotation_version,
        data_version=data_version,
    )
    run_id = key.fingerprint()
    manifest = {
        "run_id": run_id,
        "key": key.as_dict(),
        "measurement_params": measurement_params,
        "coverage_source": coverage,
        "n_events": events.height,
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
) -> str:
    """Persist scores stamped with their run_id, and the run manifest beside them."""
    run_id, manifest = _run_manifest(
        provider,
        events,
        site=site,
        params=params,
        annotation_version=annotation_version,
        data_version=data_version,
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
                    }
                )
    return parts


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
    parts: List[pl.DataFrame] = []
    for chrom in events["chrom"].unique().sort().to_list():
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
            continue
        regions = _merge_event_regions(
            str(chrom),
            ev_chrom["start"].to_list(),
            ev_chrom["end"].to_list(),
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
            cov_s = (
                cov_df.filter(pl.col("strand") == strand_val) if has_strand else cov_df
            ).select(["pos", "count"])
            # collapse any duplicate positions deterministically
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
    events = read_events(events_dir)
    overlaps_df = _overlaps_df_for_scoring(events_dir, events)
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
        events,
        site=site,
        calibration_gtf=calibration_gtf,
        mode=registration,
        store_dir=store_dir,
        data_version=data_version,
    )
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
    )


# ---------------------------------------------------------------------------
# score-bams
# ---------------------------------------------------------------------------


def _offset_calibration_inputs(
    offsets: OffsetParams,
    events: pl.DataFrame,
    *,
    calibration_gtf: Optional[str],
    transcriptome: bool,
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
    """
    from TranslonScorer.coverage.bam import BamSetProvider
    from TranslonScorer.coverage.bigwig import BigwigSetProvider

    site = "P"  # offsets place P-sites; each aspect derives its own site
    events = read_events(events_dir)
    overlaps_df = _overlaps_df_for_scoring(events_dir, events)
    start_codons, calibration_blocks = _offset_calibration_inputs(
        offsets, events, calibration_gtf=calibration_gtf, transcriptome=transcriptome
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
    _preflight_registration(
        provider,
        events,
        site=site,
        calibration_gtf=calibration_gtf,
        mode=registration,
        store_dir=store_dir,
        data_version=data_version,
    )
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
    """
    from TranslonScorer.coverage.bigwig import BigwigSetProvider

    if track_site not in ("P", "A"):
        raise ValueError(f"track_site must be 'P' or 'A', got {track_site!r}")
    site = track_site
    events = read_events(events_dir)
    overlaps_df = _overlaps_df_for_scoring(events_dir, events)
    _warn_bigwig_cannot_score_junctions(events)
    provider = BigwigSetProvider(
        list(bigwigs),
        sample_names=sample_names,
        stranded=stranded,
    )
    splice_context = build_splice_context(context_gtf) if context_gtf else None
    map_provider = BigwigSetProvider([mappability_bigwig]) if mappability_bigwig else None
    group_sink: List[dict] = []
    measurement_sink: List[dict] = []
    _preflight_registration(
        provider,
        events,
        site=site,
        calibration_gtf=calibration_gtf,
        mode=registration,
        store_dir=store_dir,
        data_version=data_version,
    )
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
    report = compose_report(apply_aspect_calls(scores, aspect_policy), feature_event)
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
    report.write_parquet(out_path)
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
