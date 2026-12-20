"""Evidence-feature registry (docs/evidence_architecture.md §22).

One entry per measurement family stored under ``measurements/family=<name>/``.
Each says which aspect and assay it serves, which windows it is measured over,
which columns it stores, which features are derived from it (see
``scoring/derived.py``), what else can produce the same observation, and what
it does not establish. The entries are rendered to docs/evidence_features.md by
:func:`render_markdown`; a test keeps the two in step. Adding a family is an
entry here plus the code that measures it — no change to the store or report.

Public API
----------
FeatureFamily   — one measurement family's definition
COMMON_COLUMNS  — columns every measurement row carries
FAMILIES        — name → FeatureFamily
render_markdown — the registry as a Markdown document
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Tuple

Pairs = Tuple[Tuple[str, str], ...]


@dataclass(frozen=True)
class FeatureFamily:
    name: str
    version: int
    aspects: Tuple[str, ...]
    # count_derivable: every derived feature is a function of the stored
    # columns (recomputable without rescoring); profile_derived: some stored
    # columns needed the per-position profile at scoring time.
    kind: str
    question: str
    assays: Tuple[str, ...]
    windows: str
    measurements: Pairs
    derived: Pairs
    known_confounds: Tuple[str, ...]
    does_not_establish: Tuple[str, ...]


COMMON_COLUMNS: Pairs = (
    ("event_id", "deduplicated genomic event measured"),
    ("group", "profile group: `aggregate`, or `cluster:<locus>:<k>`"),
    ("tier", "`aggregate` or `cluster`"),
    ("aspect", "init, elongation, term or junction"),
    ("feature_family", "the family below"),
    (
        "assay",
        "`elongating_riboseq`, `initiation_ltm` or `initiation_harr`; assays are never pooled",
    ),
    ("family_version", "version of the family definition"),
    ("window_side", "which window of the event the row describes"),
    ("window_nt", "window length in nucleotides"),
    (
        "site",
        "ribosomal site the coverage was read at: `P` for start windows, `A` for "
        "elongation and stop windows (null for junction reads)",
    ),
    ("signal_unit", "`raw_count` (BAM, matrix) or `track_units` (bigWig, bedGraph)"),
    ("measurable", "false when the input could not provide this measurement"),
    ("testability_reason", "why not, when `measurable` is false"),
    ("run_id", "run identity; leads to provenance/run-<run_id>.json"),
    ("data_version", "the store partition"),
)

_ELONGATING = ("elongating_riboseq",)
INITIATION_ASSAYS = ("initiation_ltm", "initiation_harr")

FAMILIES: Dict[str, FeatureFamily] = {
    f.name: f
    for f in (
        FeatureFamily(
            name="cif_block_fragment",
            version=1,
            aspects=("elongation",),
            kind="profile_derived",
            question=(
                "What compact block evidence is needed to compose exact CIF across "
                "transcript blocks without retaining full nucleotide vectors?"
            ),
            assays=_ELONGATING,
            windows="The complete elongation block, retaining only edge signal and phase summaries.",
            measurements=(
                ("fragment_json", "edge nucleotide signal and per-phase codon summaries"),
            ),
            derived=(
                (
                    "exact_transcript_cif",
                    "report-stage CIF after joining complete ranked block fragments in transcript order; not a headline call",
                ),
            ),
            known_confounds=(
                "incorrect first-block phase",
                "incomplete feature_event block membership",
                "coverage-provider offset or strand errors",
            ),
            does_not_establish=(
                "that the feature is translated",
                "that exact transcript-level CIF has been composed by this row alone",
            ),
        ),
        FeatureFamily(
            name="boundary_window",
            version=4,
            aspects=("init", "term"),
            kind="count_derivable",
            question=(
                "Does ribosome density, and its frame composition, change across the "
                "candidate's start or stop?"
            ),
            assays=_ELONGATING,
            windows=(
                "`upstream` and `downstream` of the boundary at 6, 9, 18, 30 and 60 nt, "
                "codon-aligned so index 0 of each window is codon position 1. The start "
                "boundary is the start codon's first base; the stop boundary is the base "
                "after the stop codon, so the stop codon is the last codon upstream. "
                "Start windows read P-site coverage (an initiating ribosome's P-site is "
                "on the start codon); stop windows read A-site coverage (a terminating "
                "ribosome's A-site is on the stop codon). Windows walk across annotated "
                "introns when a context GTF is given. Version 2: stop windows at the "
                "A-site (were at whichever site the input supplied). Version 3: "
                "profile-shape columns. The 6-nt window is descriptive only: it is "
                "too short for the normal periodicity/uniformity tests."
            ),
            measurements=(
                ("signal", "total signal in the window"),
                ("median_codon_signal", "median of per-codon sums (a level robust to spikes)"),
                ("n_codons", "codons in the window"),
                (
                    "n_codons_observable",
                    "codons with non-zero signal available to assess in a sparse profile",
                ),
                ("n_codons_covered", "codons with any signal"),
                (
                    "n_codons_frame_testable",
                    "codons with at least the configured signal floor for frame assessment",
                ),
                ("frame_0", "signal on codon position 1 (the candidate's frame)"),
                ("frame_1", "signal on codon position 2"),
                ("frame_2", "signal on codon position 3"),
                ("n_codons_candidate_frame", "codons with signal on codon position 1"),
                ("top_codon_signal", "signal in the highest codon"),
                ("top3_codon_signal", "signal in the three highest codons"),
                ("longest_zero_signal_gap_codons", "longest run of empty codons"),
                ("codon_signal_sumsq", "sum of squared per-codon signal (for dispersion)"),
                ("spliced", "the window crossed an annotated intron"),
            ),
            derived=(
                (
                    "log_density_change",
                    "log2((downstream + α) / (upstream + α)) of `median_codon_signal`, per "
                    "window size; `init_rise` is its median over sizes, `term_drop` minus it",
                ),
                (
                    "candidate_frame_fraction_upstream / _downstream",
                    "frame_0 / (frame_0 + frame_1 + frame_2) on each side",
                ),
                ("candidate_frame_change", "downstream minus upstream candidate-frame fraction"),
                (
                    "log_candidate_frame_density_change",
                    "the density change restricted to codon position 1: log2((downstream + α) / "
                    "(upstream + α)) of frame_0 per codon",
                ),
                (
                    "log_candidate_frame_density_change_observable",
                    "the same candidate-frame density change using observable codons as the "
                    "denominator; retained separately from the all-codon version",
                ),
                (
                    "frame_entropy_bits, best_decoy_fraction, candidate_vs_best_decoy_p",
                    "per window: spread of signal over the three codon positions, the stronger "
                    "alternative position, and the one-sided test that the candidate beats it "
                    "(raw counts only) — `derived.boundary_profile`",
                ),
                (
                    "codon_breadth_candidate_frame, codon_breadth_candidate_frame_observable, "
                    "top_codon_fraction, codon_dispersion",
                    "profile shape per window: candidate-frame codon breadth over all codons "
                    "and over observable codons, share of the top codon(s), variance / mean "
                    "of codon signal",
                ),
                (
                    "candidate_frame_persistence",
                    "stops: candidate-frame density downstream / upstream, with the downstream "
                    "candidate-frame fraction and breadth — possible readthrough "
                    "(`derived.readthrough`)",
                ),
            ),
            known_confounds=(
                "transcript 5′ or 3′ end inside the window",
                "an upstream or overlapping ORF",
                "a nearby candidate start or stop",
                "an unannotated splice site",
                "a pause site or stop-codon peak",
                "a mappability drop",
            ),
            does_not_establish=(
                "that initiation or termination happens here",
                "which of several nearby candidates the change belongs to",
            ),
        ),
        FeatureFamily(
            name="frame_composition",
            version=3,
            aspects=("elongation",),
            kind="profile_derived",
            question=(
                "Is the footprint profile over this block consistent with sustained "
                "translation in the candidate's frame?"
            ),
            assays=_ELONGATING,
            windows=(
                "`whole` block; `clean`, the part no other candidate claims in another "
                "frame; `contended`, the part another candidate claims in another frame. "
                "Read at the A-site. Version 2: A-site (was whichever site the input "
                "supplied). Version 3: concentration, long gaps and competitor frames"
            ),
            measurements=(
                ("candidate_frame_reads", "signal on the candidate's codon position 1"),
                ("alt_frame_1_reads", "signal one nucleotide 3′ of it (transcript orientation)"),
                ("alt_frame_2_reads", "signal two nucleotides 3′ of it"),
                ("total_reads", "all signal in the window"),
                ("n_positions_covered", "positions with any signal (`whole` only)"),
                ("n_codons", "whole codons in the block (`whole` only)"),
                ("n_codons_any", "codons with any signal (`whole` only)"),
                ("n_codons_candidate_frame", "codons with candidate-frame signal (`whole` only)"),
                ("top_codon_reads", "signal in the highest codon (`whole` only)"),
                ("top3_codon_reads", "signal in the three highest codons (`whole` only)"),
                ("longest_zero_signal_gap_codons", "longest run of empty codons (`whole` only)"),
                (
                    "longest_no_candidate_frame_gap_codons",
                    "longest run of codons without candidate-frame signal (`whole` only)",
                ),
                (
                    "top5pct_codon_reads",
                    "signal in the highest 5% of codons, at least one (`whole`)",
                ),
                (
                    "n_codons_in_long_zero_gaps",
                    "codons in empty runs of at least `long_gap_codons` (10) codons (`whole`)",
                ),
                (
                    "active_span_start_frac / _end_frac / _p05_p95_frac",
                    "5th–95th percentile read-span start, end and width as fractions of block codons (`whole`)",
                ),
                (
                    "n_competitors",
                    "competing candidates overlapping in another frame (`contended`)",
                ),
                (
                    "competitors_in_alt_frame_1 / _2",
                    "how many of them sit in each alternative frame (`contended`): bleed inputs",
                ),
            ),
            derived=(
                ("candidate_frame_fraction", "candidate / total (on `whole` this is PIF)"),
                (
                    "frame decoys",
                    "the two alternative frames on the same coverage: best decoy fraction and "
                    "the candidate's margin over it",
                ),
                (
                    "candidate_vs_best_decoy_p",
                    "one-sided binomial p that the candidate frame out-reads the stronger "
                    "alternative frame (raw counts only; null on track units)",
                ),
                ("codon_breadth_candidate_frame", "n_codons_candidate_frame / n_codons"),
                (
                    "expected_codon_breadth / obs_exp_breadth_ratio",
                    "uniform-occupancy expected breadth `1 - (1 - 1/L)^N` and observed / expected ratio (`derived.codon_breadth`)",
                ),
                ("codon_breadth_any", "n_codons_any / n_codons"),
                ("top_codon_fraction", "top_codon_reads / total"),
                ("top_5_percent_codons_fraction", "top5pct_codon_reads / total"),
                ("fraction_body_in_long_gaps", "n_codons_in_long_zero_gaps / n_codons"),
                (
                    "alt_frame_1_bleed / _2_bleed",
                    "per profile group: median alternative-frame fractions among the most "
                    "candidate-frame-dominant blocks (`derived.bleed_baseline`)",
                ),
                (
                    "expected_bleed_reads / bleed_adjusted_in_frame_reads / bleed_adjusted_pif",
                    "empirical +1/+2 competitor bleed subtracted in contended spans (`derived.bleed_adjusted_signal`)",
                ),
                (
                    "n_candidate_dominant_groups",
                    "per event: profile groups where the candidate frame out-reads both "
                    "alternatives, with median and spread (`derived.group_consistency`)",
                ),
            ),
            known_confounds=(
                "frame bleed from an overlapping translated feature",
                "P-site registration and offsets",
                "non-ribosomal footprints (small RNAs, RNPs)",
                "multimapping reads and paralogs",
            ),
            does_not_establish=(
                "whether a weaker overlapping frame is translated below bleed level",
            ),
        ),
        FeatureFamily(
            name="frame_windows",
            version=1,
            aspects=("elongation",),
            kind="profile_derived",
            question=(
                "Does the candidate frame dominate all along the block, or only in one stretch?"
            ),
            assays=_ELONGATING,
            windows=(
                "consecutive windows of 20 codons (`MeasurementParams.frame_window_codons`) "
                "along the block in transcript order, the last possibly shorter; A-site"
            ),
            measurements=(
                ("n_windows", "windows along the block"),
                ("window_n_codons", "codons per window (list)"),
                ("window_candidate_frame_reads", "candidate-frame signal per window (list)"),
                ("window_alt_frame_1_reads", "alternative frame 1 signal per window (list)"),
                ("window_alt_frame_2_reads", "alternative frame 2 signal per window (list)"),
            ),
            derived=(
                (
                    "fraction_candidate_dominant",
                    "informative windows where the candidate frame out-reads both alternatives, "
                    "over informative windows (`derived.local_frame_stability`)",
                ),
                (
                    "candidate_fraction_mean / _variance",
                    "candidate-frame fraction across informative windows",
                ),
            ),
            known_confounds=(
                "an overlapping feature covering part of the block",
                "local pausing",
                "mappability gaps",
            ),
            does_not_establish=("which feature a locally dominant alternative frame belongs to",),
        ),
        FeatureFamily(
            name="junction_reads",
            version=1,
            aspects=("junction",),
            kind="count_derivable",
            question="Do ribosome footprints use this splice junction?",
            assays=_ELONGATING,
            windows="reads overlapping the donor, classified by `io.junctions`",
            measurements=(
                ("span_conf", "reads with this intron and ≥6 nt aligned on both sides"),
                ("span_short", "reads with this intron and a shorter overhang"),
                ("unspliced", "reads aligned straight through the donor"),
            ),
            derived=(("psi", "(span_conf + span_short) / (span_conf + span_short + unspliced)"),),
            known_confounds=(
                "the junction is shared with candidates in other frames",
                "short overhangs map ambiguously",
                "the provider's multimapper policy",
            ),
            does_not_establish=("anything about the candidate's frame or its translation",),
        ),
        FeatureFamily(
            name="dropoff_window",
            version=2,
            aspects=("term",),
            kind="count_derivable",
            question=(
                "Does in-frame signal stop at the stop codon (Chothani et al. 2022 drop-off)?"
            ),
            assays=_ELONGATING,
            windows=(
                "33 nt frame-locked on the stop: 6 codons up to and including it, 5 after. "
                "Read at the A-site, so the terminating ribosome is on the stop codon. "
                "Version 2: A-site (was whichever site the input supplied)"
            ),
            measurements=(
                ("before_in_frame", "in-frame signal over the 6 codons up to the stop"),
                ("after_in_frame", "in-frame signal over the 5 codons after it"),
            ),
            derived=(("dropoff", "before / (before + after)"),),
            known_confounds=(
                "stop-codon readthrough",
                "a downstream ORF",
                "stop-codon pausing",
                "the transcript 3′ end",
            ),
            does_not_establish=("canonical termination rather than readthrough",),
        ),
        FeatureFamily(
            name="site_peak",
            version=1,
            aspects=("init", "term"),
            kind="profile_derived",
            question=(
                "Does signal peak on the candidate start or stop codon itself, compared with "
                "the codons around it?"
            ),
            assays=_ELONGATING + INITIATION_ASSAYS,
            windows=(
                "the candidate codon and the codons within 9, 18, 30 and 60 nt either side; "
                "the start codon at the P-site (an initiating ribosome), the stop codon at "
                "the A-site (a terminating ribosome). On initiation-enriched assays (LTM, "
                "HARR) only starts are measured, each assay separately: their rows never "
                "pool with each other or with elongating rows, and feed no shared "
                "initiation score (§16.5)"
            ),
            measurements=(
                ("candidate_codon_signal", "signal on the candidate codon"),
                ("candidate_frame_0 / _1 / _2", "the candidate codon's three positions"),
                ("n_background_codons", "codons around it in the window"),
                ("background_median_codon_signal", "median codon signal around it"),
                ("background_mean_codon_signal", "mean codon signal around it"),
                ("window_max_codon_signal", "highest codon in the window, candidate included"),
                ("candidate_rank", "1 + codons around it with more signal"),
                (
                    "max_codon_offset",
                    "codons from the candidate to the window's highest codon (negative = 5′; "
                    "the nearest when tied)",
                ),
                (
                    "peak_width_codons",
                    "contiguous codons around that peak with at least half its signal",
                ),
                ("spliced", "the window crossed an annotated intron"),
            ),
            derived=(
                (
                    "log2_enrichment_over_median / _mean",
                    "log2((candidate + α) / (background + α)) (`derived.site_peak_enrichment`)",
                ),
                ("candidate_is_window_max", "candidate_rank == 1"),
                ("candidate_codon_frame_0_fraction", "candidate_frame_0 over the codon's signal"),
                (
                    "n_groups_with_candidate_peak",
                    "per start and assay: profile groups where the start codon is the window's "
                    "highest codon, with informative groups and median enrichment "
                    "(`derived.initiation_group_consistency`)",
                ),
            ),
            known_confounds=(
                "a pause at a nearby codon",
                "a nearby candidate start or stop",
                "drug-induced accumulation on start codons",
                "LTM and HARR also arrest ribosomes at upstream and internal starts",
                "ligation and sequence bias",
            ),
            does_not_establish=("that initiation or termination happens at this codon",),
        ),
    )
}


def _table(rows: Pairs, header: Tuple[str, str]) -> str:
    lines = [f"| {header[0]} | {header[1]} |", "|---|---|"]
    lines += [f"| `{a}` | {b} |" if not a.startswith("`") else f"| {a} | {b} |" for a, b in rows]
    return "\n".join(lines)


def render_markdown() -> str:
    """The registry as a Markdown document (docs/evidence_features.md)."""
    parts = [
        "# Evidence features",
        "",
        "Generated from `TranslonScorer/scoring/registry.py` — edit the registry, then",
        "regenerate this file with",
        "`python -c 'from TranslonScorer.scoring.registry import render_markdown; "
        'print(render_markdown(), end="")\' > docs/evidence_features.md`.',
        "",
        "Measurements are stored under `<store>/data_version=<v>/measurements/family=<name>/`,",
        "one row per event, profile group and window. Derived features are views over them",
        "(`TranslonScorer/scoring/derived.py`). See docs/evidence_architecture.md §6–§8, §22.",
        "",
        "## Columns on every row",
        "",
        _table(COMMON_COLUMNS, ("column", "meaning")),
    ]
    for f in FAMILIES.values():
        parts += [
            "",
            f"## `{f.name}` (version {f.version})",
            "",
            f"**Question.** {f.question}",
            "",
            f"**Aspects:** {', '.join(f.aspects)}. **Assays:** {', '.join(f.assays)}. "
            f"**Kind:** {f.kind.replace('_', ' ')}.",
            "",
            f"**Windows.** {f.windows}",
            "",
            _table(f.measurements, ("measurement", "meaning")),
            "",
            _table(f.derived, ("derived feature", "definition")),
            "",
            "**Other explanations of the same observation:** " + "; ".join(f.known_confounds) + ".",
            "",
            "**Does not establish:** " + "; ".join(f.does_not_establish) + ".",
        ]
    return "\n".join(parts) + "\n"
