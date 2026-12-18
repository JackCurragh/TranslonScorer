from TranslonScorer.scoring.boundary import summarize_boundary_evidence


def _axes(*p_values):
    return {
        flank: {
            "periodicity_p": p,
            "periodicity_delta": 0.2 if p is not None else None,
            "body_share_consistency_p": 0.8 if p is not None else None,
        }
        for flank, p in zip((9, 18, 30, 60), p_values)
    }


def test_short_scale_support_is_retained_when_long_scales_are_unavailable():
    out = summarize_boundary_evidence(
        {
            "rise_by_flank": {9: 0.4, 18: 0.2, 30: None, 60: None},
            "boundary_axes_by_flank": _axes(0.01, 0.02, None, None),
        }
    )
    assert out["boundary_evidence_state"] == "strong"
    assert out["n_flanks_available"] == 4
    assert out["n_periodicity_tested"] == 2


def test_one_short_flank_can_be_local_support():
    out = summarize_boundary_evidence(
        {"rise_by_flank": {9: 0.3}, "boundary_axes_by_flank": {9: {}}}
    )
    assert out["boundary_evidence_state"] == "local_supported"


def test_missing_evidence_is_not_contradiction():
    out = summarize_boundary_evidence(
        {"rise_by_flank": {9: None, 18: None}, "boundary_axes_by_flank": {}}
    )
    assert out["boundary_evidence_state"] == "unassessable"


def test_observed_density_conflict_is_not_hidden_by_missing_scales():
    out = summarize_boundary_evidence(
        {"rise_by_flank": {9: 0.4, 18: -0.2}, "boundary_axes_by_flank": {}}
    )
    assert out["boundary_evidence_state"] == "ambiguous"
