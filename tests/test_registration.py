"""Frame-registration pre-flight (coverage/registration.py) on the synthetic dataset."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from tests.synthetic_riboseq import CHROM
from TranslonScorer.coverage.bam import BamSetProvider
from TranslonScorer.coverage.bigwig import BigwigSetProvider
from TranslonScorer.coverage.registration import (
    RegistrationError,
    RegistrationParams,
    check_registration,
    reference_blocks_from_events,
    reference_blocks_from_gtf,
)
from TranslonScorer.io.store import read_events
from TranslonScorer.model import OffsetParams
from TranslonScorer.workflows import extract_events_workflow, score_bigwigs_workflow


def _track(ds, name):
    return BigwigSetProvider([{k: str(v) for k, v in ds.bigwigs[name].items()}], stranded=True)


def _track_entries(ds, name):
    return [{k: str(v) for k, v in ds.bigwigs[name].items()}]


@pytest.fixture(scope="module")
def cds_blocks(synthetic_dataset):
    return reference_blocks_from_gtf(str(synthetic_dataset.gtf))


@pytest.fixture(scope="module")
def events_dir(synthetic_dataset, tmp_path_factory):
    out = tmp_path_factory.mktemp("events")
    extract_events_workflow(str(out), gtf_path=str(synthetic_dataset.gtf))
    return str(out)


def test_correctly_registered_track_passes(synthetic_dataset, cds_blocks):
    result = check_registration(_track(synthetic_dataset, "correct"), cds_blocks)
    assert result["status"] == "pass"
    assert result["reference"] == "annotated_cds"
    for strand in ("+", "-"):
        s = result["strands"][strand]
        assert s["status"] == "pass" and s["best_shift"] == 0
        assert s["n_informative"] >= RegistrationParams().min_informative
        assert s["agreement_by_shift"][0] == 1.0


def test_one_nt_slip_fails_with_its_strand_specific_shift(synthetic_dataset, cds_blocks):
    """The track is moved 1 nt downstream on both strands: +1 genomic on the
    plus strand, -1 genomic (= shift 2) on the minus strand."""
    result = check_registration(_track(synthetic_dataset, "shifted"), cds_blocks)
    assert result["status"] == "fail"
    assert result["strands"]["+"]["best_shift"] == 1
    assert result["strands"]["-"]["best_shift"] == 2


def test_bam_provider_with_calibrated_offsets_passes(synthetic_dataset, cds_blocks):
    ds = synthetic_dataset
    starts = [(CHROM, t.start_codon, t.strand) for t in ds.transcripts]
    provider = BamSetProvider(ds.bams, offsets=OffsetParams(method="metagene"), start_codons=starts)
    assert check_registration(provider, cds_blocks)["status"] == "pass"


def test_fallback_reference_is_the_candidate_events(synthetic_dataset, events_dir):
    blocks = reference_blocks_from_events(read_events(events_dir))
    result = check_registration(
        _track(synthetic_dataset, "correct"), blocks, reference="candidate_events"
    )
    assert result["status"] == "pass" and result["reference"] == "candidate_events"


def test_too_few_informative_blocks_is_inconclusive(synthetic_dataset, cds_blocks):
    strict = RegistrationParams(min_informative=1_000)
    result = check_registration(_track(synthetic_dataset, "shifted"), cds_blocks, params=strict)
    assert result["status"] == "inconclusive"


def _provenance(store: Path, version: str) -> dict:
    path = store / f"data_version={version}" / "provenance" / "registration.json"
    return json.loads(path.read_text())


def test_enforce_stops_a_misregistered_run(synthetic_dataset, events_dir, tmp_path):
    with pytest.raises(RegistrationError, match="best shift"):
        score_bigwigs_workflow(
            events_dir,
            _track_entries(synthetic_dataset, "shifted"),
            str(tmp_path),
            data_version="v",
            stranded=True,
            calibration_gtf=str(synthetic_dataset.gtf),
        )
    assert _provenance(tmp_path, "v")["status"] == "fail"  # recorded even when stopped
    assert not list(tmp_path.rglob("*.parquet"))  # nothing scored


def test_warn_scores_anyway_and_records_the_failure(synthetic_dataset, events_dir, tmp_path):
    written = score_bigwigs_workflow(
        events_dir,
        _track_entries(synthetic_dataset, "shifted"),
        str(tmp_path),
        data_version="v",
        stranded=True,
        registration="warn",
    )
    assert written
    prov = _provenance(tmp_path, "v")
    assert prov["status"] == "fail" and prov["reference"] == "candidate_events"


def test_skip_records_that_no_check_ran(synthetic_dataset, events_dir, tmp_path):
    score_bigwigs_workflow(
        events_dir,
        _track_entries(synthetic_dataset, "shifted"),
        str(tmp_path),
        data_version="v",
        stranded=True,
        registration="skip",
    )
    assert _provenance(tmp_path, "v") == {"status": "skipped"}


@pytest.mark.parametrize("command", ["score-bams", "score-bigwig", "score-matrix", "pipeline"])
def test_cli_exposes_the_preflight(command):
    from TranslonScorer.cli import cli

    help_text = CliRunner().invoke(cli, [command, "--help"]).output
    assert "--registration" in help_text and "--calibration-gtf" in help_text
