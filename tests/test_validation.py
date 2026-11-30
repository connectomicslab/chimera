"""Tests of the checks and corrections applied before saving a Chimera parcellation."""

import numpy as np
import pytest
from clabtoolkit.parcellationtools import Parcellation

from chimera.validation import check_parcellation, validate_parcellation


def _parc(regions: dict, row: int = 0, shape=(16, 8, 4)) -> Parcellation:
    """
    Parcellation with the given {name: code} regions. Region k fills voxels of
    data[k, row, :], so parcellations built with different rows do not overlap.
    """
    data = np.zeros(shape, dtype=np.int32)
    for k, code in enumerate(regions.values()):
        data[k, row, : 1 + k % 3] = code
    n = len(regions)
    return Parcellation(
        data,
        color_table={
            "index": list(regions.values()),
            "name": list(regions.keys()),
            "color": [f"#00{k:02x}00" for k in range(n)],
            "opacity": [1.0] * n,
        },
    )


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


def test_correct_parcellation_has_no_problems():
    parc = _parc(CORRECT)
    assert check_parcellation(parc) == []


def test_check_parcellation_finds_shifted_wm_codes():
    shifted = dict(CORRECT, **{"wm-lh-a": 3005, "wm-lh-b": 3006})
    problems = check_parcellation(_parc(shifted))
    assert len(problems) == 1 and "wm-lh-" in problems[0]


def test_check_parcellation_finds_problems():
    parc = _parc(dict(CORRECT, **{"wm-lh-z": 3099}))
    parc.data[15, 7, 3] = 77  # Code without a color table entry
    parc.name[parc.name.index("subc-lh-x")] = "subc-rh-x"  # Repeated name
    problems = "\n".join(check_parcellation(parc))
    assert "without a color table entry: [77]" in problems
    assert "Repeated region names: ['subc-rh-x']" in problems
    assert "wm-lh-X region(s) without a ctx-lh-X region: ['wm-lh-z']" in problems

    parc.color = parc.color[:-1]
    assert "different lengths" in check_parcellation(parc)[0]


def test_validate_parcellation_message():
    parc = _parc(dict(CORRECT, **{"wm-rh-a": 3050}))
    with pytest.raises(ValueError, match=r"sub-01_dseg\.nii\.gz is not consistent"):
        validate_parcellation(parc, label="sub-01_dseg.nii.gz")
