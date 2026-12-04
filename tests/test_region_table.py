"""Tests of the region table, which must be the table the builder gives every subject."""

import pandas as pd
import pytest

from chimera.atlas_files import natural_key as _natural_key
from chimera.core import Chimera
from chimera.validation import check_parcellation


@pytest.fixture(scope="module")
def hcp_table():
    # HCP-MMP1 is a local annotation, so no FreeSurfer or download is needed
    chim = Chimera(parc_code="HFIIHISIFN")
    chim.create_table()
    return chim


def test_table_with_cortex(hcp_table):
    assert hcp_table.regtable["parc_id"] == ["atlas-chimeraHFIIHISIFN"]
    tab = hcp_table.regtable["table"][0]
    assert list(tab.columns) == ["index", "name", "color", "opacity"]
    code = dict(zip(tab["name"], tab["index"], strict=True))

    # Regions without voxels in some subjects keep their place
    assert code["ctx-rh-H"] == 120 and code["ctx-lh-H"] == 362
    assert code["wm-lh-H"] == code["ctx-lh-H"] + 3000
    assert code["wm-brain-whitematter"] == 3000
    assert code["vent-rh-lateral-ventricle"] == 5001
    # The ventral DC is gray matter: after the hypothalamus, before the cerebellum
    assert code["vdc-rh-ventraldc"] == code["hypo-rh-tubular-superior"] + 1
    assert code["cer-rh-i-iv"] == code["vdc-rh-ventraldc"] + 1
    assert code["vdc-lh-ventraldc"] < 3000
    assert not [n for n in code if "medialwall" in n or "unknown" in n]

    # Same checks as an output parcellation; codes below 3000 are consecutive
    class _Tab:
        index, name = tab["index"].tolist(), tab["name"].tolist()
        color, opacity = tab["color"].tolist(), tab["opacity"].tolist()
        data = pd.Series(index).to_numpy()

    assert check_parcellation(_Tab) == []
    low = [c for c in _Tab.index if c < 3000]
    assert low == list(range(1, len(low) + 1))


def test_table_without_gyral_wm():
    chim = Chimera(parc_code="HFIIHISIFN")
    chim.create_table(gyral_wm=False)
    names = chim.regtable["table"][0]["name"].tolist()
    assert not [n for n in names if n.startswith(("wm-lh-", "wm-rh-"))]


def test_table_without_cortex():
    chim = Chimera(parc_code="NFIIHISIFN")
    chim.create_table()
    tab = chim.regtable["table"][0]
    assert chim.regtable["parc_id"] == ["atlas-chimeraNFIIHISIFN"]
    assert tab["index"].tolist() == list(range(1, len(tab) + 1))
    assert not tab["name"].str.startswith(("ctx-", "wm-", "vent-")).any()
    assert {"vdc-lh-ventraldc", "vdc-rh-ventraldc"} <= set(tab["name"])


def test_export_table(hcp_table, tmp_path):
    hcp_table.export_table(str(tmp_path / "chimera"), format=["tsv", "lut"])
    tsv = pd.read_csv(tmp_path / "chimera_atlas-chimeraHFIIHISIFN.tsv", sep="\t")
    pd.testing.assert_frame_equal(
        tsv, hcp_table.regtable["table"][0], check_dtype=False
    )
    lut = (tmp_path / "chimera_atlas-chimeraHFIIHISIFN.lut").read_text()
    assert lut.startswith("# Parcellation code: HFIIHISIFN")
    assert "ctx-lh-H" in lut


def test_natural_key():
    files = ["a_scale-1000_x", "a_scale-100_x", "a_scale-200_x"]
    assert sorted(files, key=_natural_key) == [
        "a_scale-100_x",
        "a_scale-200_x",
        "a_scale-1000_x",
    ]
