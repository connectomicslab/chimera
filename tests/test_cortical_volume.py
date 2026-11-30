"""When the cortical volume made by surf2vol is reused, and when it is made again."""

import nibabel as nib
import numpy as np
import pytest

from chimera.parcellation_builder import cortical_volume_problems
from chimera.reference_table import write_color_table

CTX = {"lh": {"name": ["ctx-lh-a", "ctx-lh-b"]}, "rh": {"name": ["ctx-rh-a"]}}
TABLE: dict[str, list] = {
    "index": [2, 1001, 1002, 2001],
    "name": ["Left-Cerebral-White-Matter", "ctx-lh-a", "ctx-lh-b", "ctx-rh-a"],
    "color": ["#ffffff", "#100000", "#200000", "#300000"],
    "opacity": [1.0] * 4,
}


@pytest.fixture
def vol(tmp_path):
    vol_file = tmp_path / "sub-01_atlas-X_desc-grow1mm_dseg.nii.gz"
    nib.save(nib.Nifti1Image(np.zeros((2, 2, 2), dtype=np.int32), np.eye(4)), vol_file)
    write_color_table(TABLE, str(tmp_path / "sub-01_atlas-X_desc-grow1mm_dseg"))
    return vol_file


def test_complete_volume_is_reused(vol):
    assert cortical_volume_problems(str(vol), CTX) == []


def test_missing_volume(tmp_path):
    assert cortical_volume_problems(str(tmp_path / "none_dseg.nii.gz"), CTX) == [
        "the volume does not exist"
    ]


@pytest.mark.parametrize("ext", [".lut", ".tsv"])
def test_missing_color_table(vol, ext):
    vol.with_name(vol.name.replace(".nii.gz", ext)).unlink()
    (problem,) = cortical_volume_problems(str(vol), CTX)
    assert problem.endswith(ext + " does not exist")


def test_placeholder_color_table(vol):
    # What a failed --mergectx run leaves: a .lut without the cortical names
    placeholder = dict(TABLE, name=[f"auto-roi-{c:06d}" for c in TABLE["index"]])
    write_color_table(placeholder, str(vol).replace(".nii.gz", ""), lut_type="lut")
    (problem,) = cortical_volume_problems(str(vol), CTX)
    assert ".lut lacks 3 cortical region(s)" in problem
