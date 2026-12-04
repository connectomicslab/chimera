"""Tests of the checks and corrections applied before saving a Chimera parcellation."""

import pytest

from chimera.validation import check_parcellation, validate_parcellation


def _codes(parc) -> dict:
    return dict(zip(parc.name, parc.index, strict=True))


CORRECT = {
    "ctx-rh-a": 1,
    "ctx-rh-b": 2,
    "subc-rh-x": 3,
    "ctx-lh-a": 4,
    "ctx-lh-b": 5,
    "subc-lh-x": 6,
    "wm-brain-whitematter": 3000,
    "wm-rh-a": 3001,
    "wm-rh-b": 3002,
    "wm-lh-a": 3004,
    "wm-lh-b": 3005,
}


def test_correct_parcellation_has_no_problems(make_parcellation):
    parc = make_parcellation(CORRECT)
    assert check_parcellation(parc) == []


def test_check_parcellation_finds_shifted_wm_codes(make_parcellation):
    shifted = dict(CORRECT, **{"wm-lh-a": 3005, "wm-lh-b": 3006})
    problems = check_parcellation(make_parcellation(shifted))
    assert len(problems) == 1 and "wm-lh-" in problems[0]


def test_check_parcellation_finds_problems(make_parcellation):
    parc = make_parcellation(dict(CORRECT, **{"wm-lh-z": 3099}))
    parc.data[15, 7, 3] = 77  # Code without a color table entry
    parc.name[parc.name.index("subc-lh-x")] = "subc-rh-x"  # Repeated name
    problems = "\n".join(check_parcellation(parc))
    assert "without a color table entry: [77]" in problems
    assert "Repeated region names: ['subc-rh-x']" in problems
    assert "wm-lh-X region(s) without a ctx-lh-X region: ['wm-lh-z']" in problems

    parc.color = parc.color[:-1]
    assert "different lengths" in check_parcellation(parc)[0]


def test_validate_parcellation_message(make_parcellation):
    parc = make_parcellation(dict(CORRECT, **{"wm-rh-a": 3050}))
    with pytest.raises(ValueError, match=r"sub-01_dseg\.nii\.gz is not consistent"):
        validate_parcellation(parc, label="sub-01_dseg.nii.gz")
