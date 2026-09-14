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

FAMILIES: Dict[str, FeatureFamily] = {
    f.name: f
    for f in (
        FeatureFamily(
            name="boundary_window",
            version=2,
            aspects=("init", "term"),
            kind="count_derivable",
            question=(
                "Does ribosome density, and its frame composition, change across the "
                "candidate's start or stop?"
            ),
            assays=_ELONGATING,
            windows=(
                "`upstream` and `downstream` of the boundary at 9, 18, 30 and 60 nt, "
                "codon-aligned so index 0 of each window is codon position 1. The start "
                "boundary is the start codon's first base; the stop boundary is the base "
                "after the stop codon, so the stop codon is the last codon upstream. "
                "Start windows read P-site coverage (an initiating ribosome's P-site is "
                "on the start codon); stop windows read A-site coverage (a terminating "
                "ribosome's A-site is on the stop codon). Windows walk across annotated "
                "introns when a context GTF is given. Version 2: stop windows at the "
                "A-site (were at whichever site the input supplied)."
            ),
            measurements=(
                ("signal", "total signal in the window"),
                ("median_codon_signal", "median of per-codon sums (a level robust to spikes)"),
                ("n_codons", "codons in the window"),
                ("n_codons_covered", "codons with any signal"),
                ("frame_0", "signal on codon position 1 (the candidate's frame)"),
                ("frame_1", "signal on codon position 2"),
                ("frame_2", "signal on codon position 3"),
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
            version=2,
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
                "supplied)"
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
                ("codon_breadth_any", "n_codons_any / n_codons"),
                ("top_codon_fraction", "top_codon_reads / total"),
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
