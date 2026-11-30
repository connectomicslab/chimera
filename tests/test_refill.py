"""Which supra-regions give the voxels they leave unlabeled to the white matter."""

import pytest

from chimera.core import Chimera
from chimera.parcellation_builder import ParcellationBuilder


@pytest.fixture(scope="module")
def builder():
    # Only the configuration is needed: no image is processed
    return ParcellationBuilder(Chimera(parc_code="HFIIHFSIFN"), t1="", bids_dir="")


@pytest.mark.parametrize(
    "supra", ["Subcortical", "Thalamus", "Amygdala", "Hippocampus", "Cerebellum"]
)
def test_subdivided_aseg_structures_refill_white_matter(builder, supra):
    assert builder._refills_white_matter(supra)


def test_hypothalamus_does_not_refill_white_matter(builder):
    # Its "F" codes (1, 2) are not aseg codes: in the aseg, 2 is the whole left
    # cerebral white matter. What it leaves of the ventral DC is the ventral DC.
    assert builder.supra_dict["Hypothalamus"]["Hypothalamus"]["F"]["rh"]["index"] == [2]
    assert not builder._refills_white_matter("Hypothalamus")
