# Translon annotation

This directory contains versioned annotation policy artifacts for
TranslonScorer. It is deliberately separate from `TranslonScorer/annotation/`,
which contains reusable implementation code.

Policies are complete snapshots: changing decision logic, thresholds,
category semantics, input assumptions, or the output contract requires a new
policy version. Large inputs and run outputs are not stored here; manifests
refer to immutable files in the relevant analysis storage location.

The first concrete policy is scoped to the TransCODE v45 comprehensive
candidate set. That scope describes the data and calibration panel, not the
software architecture.
