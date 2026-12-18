"""Shared fixtures."""

from __future__ import annotations

import pytest


@pytest.fixture(scope="session")
def synthetic_dataset(tmp_path_factory):
    """The bundled Ribo-seq-like dataset (tests/synthetic_riboseq.py), built
    once per test session (once per xdist worker)."""
    pytest.importorskip("pysam")
    pytest.importorskip("pyBigWig")
    from tests.synthetic_riboseq import build_dataset

    return build_dataset(tmp_path_factory.mktemp("synthetic_riboseq"))
