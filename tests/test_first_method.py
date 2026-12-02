"""The FSL FIRST (code R) branch of the supra-regions without a method."""

import os
from types import SimpleNamespace
from typing import Any

import clabtoolkit.parcellationtools as cltparc
import nibabel as nib
import numpy as np
import pytest

from chimera.parcellation_builder import ParcellationBuilder

SUPRA = "Subcortical"
R_DICT = {
    "lh": {
        "index": [10, 11],
        "name": ["Left-Thalamus", "Left-Caudate"],
        "color": ["#00760e", "#7abadc"],
        "opacity": [1.0, 0.5],
    },
    "rh": {
        "index": [49, 50],
        "name": ["Right-Thalamus", "Right-Caudate"],
        "color": ["#00760e", "#7abadc"],
        "opacity": [1.0, 0.5],
    },
}


@pytest.fixture
def builder(tmp_path):
    first_file = tmp_path / "first_dseg.nii.gz"
    data = np.array([0, 10, 11, 49, 50, 0, 0, 0], dtype=np.int32).reshape(2, 2, 2)
    nib.save(nib.Nifti1Image(data, np.eye(4)), first_file)

    # Skip __init__: only the attributes this branch reads are set, and
    # first_parc is given so FSL FIRST is not launched.
    b: Any = object.__new__(ParcellationBuilder)
    b.deriv_dir = str(tmp_path)
    b.path_cad = os.path.join("sub-01", "ses-01")
    b.fullid = "sub-01_ses-01"
    b.t1 = str(tmp_path / "sub-01_ses-01_T1w.nii.gz")
    b.overwrite = False
    b.cont_tech_fsl = "local"
    b.cont_image_fsl = None
    b.chim = SimpleNamespace(supra_dict={SUPRA: {SUPRA: {"R": R_DICT}}})
    b.first_parc = cltparc.Parcellation(parc_file=str(first_file))

    # Made by the FIRST run that the preset first_parc stands for
    (tmp_path / "fsl-first" / b.path_cad / "anat").mkdir(parents=True)
    return b


def test_first_branch_builds_sides_and_color_tables(builder, tmp_path):
    builder._process_method_none(SUPRA, "R", "FIRST", "fsl-first")

    assert sorted(builder.lh_supra_parc.index) == [10, 11]
    assert sorted(builder.rh_supra_parc.index) == [49, 50]

    out = tmp_path / "fsl-first" / "sub-01" / "ses-01" / "anat"
    stem = "sub-01_ses-01_atlas-FIRST_dseg"
    assert (out / f"{stem}.lut").is_file()
    assert (out / f"{stem}.tsv").is_file()


def test_first_branch_keeps_the_opacity(builder):
    builder._process_method_none(SUPRA, "R", "FIRST", "fsl-first")

    opacity = dict(
        zip(builder.lh_supra_parc.index, builder.lh_supra_parc.opacity, strict=True)
    )
    assert opacity == {10: 1.0, 11: 0.5}
