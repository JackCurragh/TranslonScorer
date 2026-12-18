"""Sequence-derived candidate enumeration and chunked event-store construction.

Builds profile-independent, immutable candidate universes from a transcript-model
GTF and indexed genome FASTA, and converts them into chromosome-complete
TranslonScorer event stores without materialising genome-scale BED12 files in memory.
"""

from .events import (
    SPLICE_CONTEXT_SCHEMA,
    build_splice_context_index,
    extract_events_from_candidates,
    load_splice_context_index,
)
from .sequence import (
    CANDIDATE_SCHEMA,
    START_DEFAULT,
    STOP_DEFAULT,
    build_transcript_model_index,
    candidate_class,
    candidate_id,
    enumerate_model,
    generate_sequence_candidates,
    reference_coordinates,
)

__all__ = [
    "CANDIDATE_SCHEMA",
    "SPLICE_CONTEXT_SCHEMA",
    "START_DEFAULT",
    "STOP_DEFAULT",
    "build_splice_context_index",
    "build_transcript_model_index",
    "candidate_class",
    "candidate_id",
    "enumerate_model",
    "extract_events_from_candidates",
    "generate_sequence_candidates",
    "load_splice_context_index",
    "reference_coordinates",
]
