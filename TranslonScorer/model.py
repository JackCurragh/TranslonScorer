"""Central dataclasses: zero runtime dependencies, importable from anywhere.

All config and immutable records live here so the rest of the codebase has a
single, dep-free place to import shared types.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional, Tuple

# ---------------------------------------------------------------------------
# Coverage / offset config
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Region:
    chrom: str
    start: int
    end: int


@dataclass(frozen=True)
class OffsetParams:
    offset_min: int = 8
    offset_max: int = 20
    max_frac: float = 0.6667  # offset ≤ ⌊read_len × max_frac⌋
    min_read_len: int = 25
    max_read_len: int = 35
    method: str = "metagene"  # "metagene" | "file" | "global"
    global_offset: int = 12  # used when method == "global" (P-site)
    offsets_file: Optional[str] = None
    # Per-read-length QC (docs/evidence_architecture.md §4.8): a length is kept
    # only if this fraction of its reads land in frame over the reference blocks.
    min_length_frame_fraction: float = 0.5
    min_length_reads: int = 100  # reads per length needed to calibrate or judge it
    max_calibration_blocks: int = 500  # longest reference blocks used
    # A start-codon peak fixes a read length's codon register only when it beats
    # the next in-frame candidate at this one-sided binomial level.
    register_alpha: float = 0.05


# ---------------------------------------------------------------------------
# Scoring config
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class ScoreThresholds:
    version: str = "v2"  # v2: codon breadth; stop windows codon-aligned
    min_reads: float = 20.0  # eligibility floor (all aspects)
    init_rise: float = 1.00  # log2 fold-change (body vs leader) for SUPPORTED start
    term_drop: float = 1.00  # log2 fold-change (body vs UTR) for SUPPORTED stop
    step_pseudocount: float = 1.0  # density floor α in log2FC — de-saturates
    flank_peakiness: float = 6.0  # evidence-only review flag
    instability: float = 0.40  # evidence-only review flag
    elong_in_frame: float = 0.50  # in-frame fraction for SUPPORTED elongation
    elong_breadth: float = 0.20  # fraction of codons with candidate-frame signal
    elong_identifiability: float = 0.50  # contended attribution below this → AMBIGUOUS
    junc_min_spanning: float = 20.0  # spanning reads for SUPPORTED junction
    mappability_low: float = 0.50  # map_track_mean below this -> map_track_low=True (evidence-only)
    periodicity_min_codons: int = 5  # per-side codon floor for the boundary significance test
    periodicity_significance_alpha: float = 0.05  # periodicity_p below this counts as "significant"
    periodicity_min_agree_frac: float = 0.5  # fraction of flank lengths that must agree to
    # resolve an AMBIGUOUS init/term call to SUPPORTED via periodicity (see _decide_step)

    # --- significance_testing_plan.md: per-aspect lens batteries (first-pass,
    # unvalidated against a real cohort -- see docs/significance_testing_results.md) ---
    cif_codon_min_reads: int = 10  # per-codon reads floor for cif_codon_significance
    lens_agree_frac: float = 0.5  # fraction of an aspect's lenses that must agree for
    # "battery passed" in attribution (2 of 3 default; junction uses all-of-2, see
    # ATTRIBUTION_MIN_AGREE_FRAC overrides in scoring/attribution.py)
    elong_uniformity_min_codons: int = 5  # per-half codon floor, elongation body-split test
    init_uniformity_gini_max: float = 0.6  # gini_body_inframe below this counts as "uniform"
    cif_level_min_frac: float = 0.5  # cif_significance.frac_significant floor for CIF "Level" lens
    cif_contiguity_max_run_frac: float = 0.7  # cif_contiguity.max_run_frac below this
    # counts as "scattered" (not clustered) for CIF's Uniformity lens
    mappability_confidence_penalty: float = 0.7  # elongation confidence multiplier when
    # map_track_low is set -- downweight, never gate (significance_testing_plan.md §2/item 8)


# ---------------------------------------------------------------------------
# Frame support config
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class FrameSupportParams:
    frame_method: str = "none"  # "none"|"linear"|"linear+hmm"|"deblur+linear+hmm"|"latent"
    frame_by_length: bool = False
    frame_background: str = "uniform"
    frame_hmm_lambda: float = 1.0


# ---------------------------------------------------------------------------
# Consequentiality policy (weights for tier × confidence × expression × context)
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class ConsequentialityPolicy:
    min_tier_confidence: float = 0.0
    min_expression_percentile: float = 0.0
    context_weight: float = 1.0
    # consequentiality = tier_confidence
    #                    * (expression_floor + expression_weight * expression_pct)
    #                    * context_weight
    # floor=0.5/weight=0.5 means expression can at most double a translon's rank
    # and never drives it to zero on its own.
    expression_floor: float = 0.5
    expression_weight: float = 0.5
    # Which aspects count towards tier_confidence.  None = every aspect present
    # in the report.  Defaults to the linear translation chain, so a translon is
    # not penalised in confidence for an unsupported junction unless asked.
    chain_aspects: Optional[Tuple[str, ...]] = ("init", "elongation", "term")
