from pathlib import Path

from TranslonScorer.annotation import build_manifest, load_policy, validate_report

ROOT = Path(__file__).parents[2]
POLICY = ROOT / "translon_annotation/policies/transcode_v45/v1"


def test_v1_policy_is_complete():
    policy = load_policy(POLICY)
    assert policy.architecture_version == "v1"
    assert "Input feature" in policy.decision_tree
    assert policy.thresholds["body"]["min_reads_per_block"] == 20


def test_manifest_records_policy_and_input_checksum(tmp_path):
    input_file = tmp_path / "input.tsv"
    input_file.write_text("feature_id\nTX001\n", encoding="utf-8")
    manifest = build_manifest(load_policy(POLICY), [input_file])
    assert manifest.policy_files["policy.yaml"]
    assert manifest.input_checksums[str(input_file.resolve())]


def test_report_contract_rejects_duplicates_and_missing_categories():
    result = validate_report(
        [
            {"feature_id": "TX001", "annotation_category": "resolved"},
            {"feature_id": "TX001", "annotation_category": "resolved"},
            {"feature_id": "TX002"},
        ]
    )
    assert not result.passed
    assert "duplicate feature_id" in result.errors
    assert "missing annotation_category" in result.errors
