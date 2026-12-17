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
class MeasurementParams:
    """How measurements are made — method parameters versioned with the scorer
    (docs/evidence_architecture.md §23). Never a cut-off on a result: calls and
    their cut-offs live in ``policy.AspectCallPolicy``."""

    # v2: codon breadth; stop windows codon-aligned. v3: starts read at the P-site,
    # elongation and stops at the A-site; no count tests on track units. v4: window
    # profile shape, local frame windows, stop/start-local peaks, bleed inputs.
    # v5: every row names its assay; initiation-enriched assays (LTM, HARR).
    # v6: configurable boundary scales, including a short descriptive window,
    # observable/testable codon denominators, and explicit frame-shape evidence.
    version: str = "v6"
    # Six nt is deliberately retained for local start behaviour only: it is two
    # codons and cannot support the normal periodicity/uniformity tests.
    boundary_flanks_nt: Tuple[int, ...] = (6, 9, 18, 30, 60)
    step_pseudocount: float = 1.0  # density floor α in the boundary log2 change
    periodicity_min_codons: int = 5  # per-side codon floor for the boundary share tests
    codon_test_min_reads: int = 10  # reads a codon needs before its frame is tested
    codon_test_alpha: float = 0.05  # per-codon level behind cif_significance
    elong_uniformity_min_codons: int = 5  # per-half codon floor, elongation body-split test
    frame_window_codons: int = 20  # codons per local frame window along a block
    long_gap_codons: int = 10  # a run of empty codons at least this long is a "long gap"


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
