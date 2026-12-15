"""Tests of the fixed color table shared by every subject of a Chimera parcellation."""

from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd
import pytest
from clabtoolkit.colorstools import invert_colors

import chimera
from chimera.reference_table import (
    apply_reference_table,
    assembly_blocks,
    build_reference_table,
    cortical_regions,
    save_parcellation,
    sides_from_table,
)
from chimera.validation import check_parcellation


def _side(regions: dict) -> dict:
    """Side of a supra-region TSV from {name: code}, in the given (file) order."""
    return {
        "index": list(regions.values()),
        "name": list(regions.keys()),
        "color": [f"#0000{k:02x}" for k in range(len(regions))],
        "opacity": [1.0] * len(regions),
    }


CTX = {
    "rh": {"name": ["ctx-rh-a", "ctx-rh-b"], "color": ["#100000", "#200000"]},
    "lh": {"name": ["ctx-lh-a", "ctx-lh-b"], "color": ["#300000", "#400000"]},
}
# Two supra-regions; the codes of the TSV are not in file order
SUPRA = [
    {"lh": _side({"subc-lh-y": 12, "subc-lh-x": 11}), "rh": _side({"subc-rh-x": 50})},
    {"mid": _side({"bstem-mid-bs": 16})},
]
EXTRA = {
    "lh": _side({"vent-lh-v": 4}),
    "rh": _side({"vent-rh-v": 43}),
    "mid": _side({"vent-mid-3": 14}),
}

EXPECTED = {
    "ctx-rh-a": 1,
    "ctx-rh-b": 2,
    "subc-rh-x": 3,
    "ctx-lh-a": 4,
    "ctx-lh-b": 5,
    "subc-lh-x": 6,  # ordered by their TSV code (11 before 12)
    "subc-lh-y": 7,
    "bstem-mid-bs": 8,
    "wm-brain-whitematter": 3000,
    "wm-rh-a": 3001,
    "wm-rh-b": 3002,
    "wm-lh-a": 3004,
    "wm-lh-b": 3005,
    "vent-rh-v": 5001,
    "vent-lh-v": 5002,
    "vent-mid-3": 5003,
}


def _ref():
    return build_reference_table(SUPRA, ctx=CTX, gyral_wm=True, extra_sides=EXTRA)


def test_reference_codes_and_order():
    ref = _ref()
    assert dict(zip(ref["name"], ref["index"], strict=True)) == EXPECTED
    assert ref["index"] == sorted(ref["index"])
    color = dict(zip(ref["name"], ref["color"], strict=True))
    assert color["wm-lh-a"] == invert_colors(["#300000"])[0]
    assert color["subc-lh-y"] == SUPRA[0]["lh"]["color"][0]


def test_reference_without_cortex_has_no_white_matter_or_extras():
    ref = build_reference_table(SUPRA, extra_sides=EXTRA)
    assert ref["name"] == ["subc-rh-x", "subc-lh-x", "subc-lh-y", "bstem-mid-bs"]
    assert ref["index"] == [1, 2, 3, 4]


def test_reference_without_gyral_wm():
    ref = build_reference_table(SUPRA, ctx=CTX)
    assert not [n for n in ref["name"] if n.startswith(("wm-lh-", "wm-rh-"))]
    assert "wm-brain-whitematter" in ref["name"]


def test_reference_refuses_repeated_names():
    supra = SUPRA + [{"lh": _side({"subc-lh-x": 99})}]
    with pytest.raises(ValueError, match="repeats names"):
        build_reference_table(supra, ctx=CTX)


def test_missing_regions_keep_codes_and_table_entries(make_parcellation):
    """
    The subject has no voxels in ctx-lh-a (as ctx-lh-H of HCP-MMP1, which lies
    on the medial wall) nor in subc-rh-x, but has wm-lh-a. The provisional codes
    are consecutive over the regions present, as the builder assembles them.
    """
    present = [n for n in EXPECTED if n not in ("ctx-lh-a", "subc-rh-x")]
    parc = make_parcellation({name: k + 1 for k, name in enumerate(present)})
    voxels = {
        n: int((parc.data == c).sum())
        for n, c in zip(parc.name, parc.index, strict=True)
    }

    ref = _ref()
    apply_reference_table(parc, ref)

    assert parc.name == ref["name"] and parc.index == ref["index"]
    for name, n in voxels.items():
        assert (parc.data == EXPECTED[name]).sum() == n
    assert not (parc.data == EXPECTED["ctx-lh-a"]).any()
    assert check_parcellation(parc) == []


def test_apply_does_not_cascade_swapped_codes(make_parcellation):
    parc = make_parcellation({"ctx-rh-a": 2, "ctx-rh-b": 1})
    a, b = (parc.data == 2).sum(), (parc.data == 1).sum()
    apply_reference_table(parc, _ref())
    assert (parc.data == 1).sum() == a and (parc.data == 2).sum() == b


def test_apply_refuses_unknown_regions(make_parcellation):
    parc = make_parcellation({"ctx-rh-a": 1, "ctx-rh-zzz": 2})
    before = parc.data.copy()
    with pytest.raises(ValueError, match="ctx-rh-zzz"):
        apply_reference_table(parc, _ref())
    assert np.array_equal(parc.data, before)


def test_save_writes_regions_without_voxels(tmp_path, make_parcellation):
    parc = make_parcellation({"ctx-rh-b": 1})
    apply_reference_table(parc, _ref())
    out = tmp_path / "sub-01_atlas-chimera_dseg.nii.gz"
    save_parcellation(parc, str(out), affine=np.eye(4), headerlines=["# test"])

    tsv = pd.read_csv(tmp_path / "sub-01_atlas-chimera_dseg.tsv", sep="\t")
    assert tsv["name"].tolist() == list(EXPECTED_SORTED)
    lut = (tmp_path / "sub-01_atlas-chimera_dseg.lut").read_text()
    assert "ctx-lh-a" in lut and "# test" in lut
    img = nib.load(out)
    assert isinstance(img, nib.Nifti1Image)
    saved = np.asarray(img.dataobj)
    assert set(np.unique(saved)) == {0, EXPECTED["ctx-rh-b"]}


EXPECTED_SORTED = sorted(EXPECTED, key=lambda name: EXPECTED[name])


def test_cortical_regions_from_annotation(tmp_path):
    names = ["unknown", "a", "medialwall", "b"]
    ctab = np.array(
        [[25, 5, 25, 0, 0], [16, 0, 0, 0, 0], [255, 255, 255, 0, 0], [32, 0, 0, 0, 0]]
    )
    annot = tmp_path / "lh.test.annot"
    nib.freesurfer.write_annot(str(annot), np.array([0, 1, 3, 3]), ctab, names)

    ctx = cortical_regions(str(annot), "lh")
    assert ctx["name"] == ["ctx-lh-a", "ctx-lh-b"]
    assert [c.lower() for c in ctx["color"]] == ["#100000", "#200000"]


def test_cortical_regions_drop_yeo_medial_wall(tmp_path):
    # The Yeo 2011 annotations name their medial wall with an underscore
    names = ["FreeSurfer_Defined_Medial_Wall", "7Networks_1", "7Networks_2"]
    ctab = np.array([[1, 1, 1, 0, 0], [16, 0, 0, 0, 0], [32, 0, 0, 0, 0]])
    annot = tmp_path / "lh.yeo.annot"
    nib.freesurfer.write_annot(str(annot), np.array([0, 1, 2, 2]), ctab, names)

    ctx = cortical_regions(str(annot), "lh")
    assert ctx["name"] == ["ctx-lh-7Networks_1", "ctx-lh-7Networks_2"]


def test_cortical_regions_drop_bundled_yeo_medial_wall():
    annot_dir = Path(chimera.__file__).parent / "data" / "annot_atlases"
    for seg, n in (("7n", 7), ("17n", 17)):
        annot = annot_dir / (
            f"tpl-fsaverage_hemi-L_den-164k_atlas-Yeo2011_seg-{seg}_dseg.label.annot"
        )
        names = cortical_regions(str(annot), "lh")["name"]
        assert names == [f"ctx-lh-{n}Networks_{i}" for i in range(1, n + 1)]


def test_sides_from_table():
    df = pd.DataFrame(
        {
            "hemi": ["lh", "rh", "mid"],
            "index": [4, 43, 14],
            "name": ["vent-lh-v", "vent-rh-v", "vent-mid-3"],
            "color": ["#000001", "#000002", "#000003"],
            "opacity": [1, 1, 1],
        }
    )
    sides = sides_from_table(df)
    assert set(sides) == {"lh", "rh", "mid"}
    assert sides["rh"] == {
        "index": [43],
        "name": ["vent-rh-v"],
        "color": ["#000002"],
        "opacity": [1.0],
    }


def _aux_df():
    return pd.DataFrame(
        {
            "supraregion": ["Hypothalamus", "Hypothalamus", "Ventricle", "WhiteMatter"],
            "method": ["F"] * 4,
            "hemi": ["lh", "rh", "mid", "mid"],
            "index": [28, 60, 14, 251],
            "name": ["vdc-lh-ventraldc", "vdc-rh-ventraldc", "vent-mid-3", "wm-mid-cc"],
            "color": ["#a52a2a", "#a52a2a", "#000001", "#000002"],
            "opacity": [1, 1, 1, 1],
        }
    )


ORDER = ["Cortical", "Subcortical", "Hypothalamus", "Cerebellum", "WhiteMatter"]
SUPRA_DICT = {
    "Subcortical": {"Subcortical": {"F": {"lh": _side({"subc-lh-x": 11})}}},
    "Hypothalamus": {"Hypothalamus": {"I": {"lh": _side({"hypo-lh-a": 801})}}},
    "Cerebellum": {"Cerebellum": {"S": {"lh": _side({"cer-lh-a": 1})}}},
}


def _names(blocks, hemi="lh"):
    ref = build_reference_table(blocks)
    return [n for n in ref["name"] if f"-{hemi}-" in n]


def test_ventral_dc_follows_the_hypothalamus():
    parc = {"Subcortical": {"code": "F"}, "Hypothalamus": {"code": "I"}}
    parc["Cerebellum"] = {"code": "S"}
    blocks, extra = assembly_blocks(parc, SUPRA_DICT, ORDER, _aux_df())
    assert _names(blocks) == ["subc-lh-x", "hypo-lh-a", "vdc-lh-ventraldc", "cer-lh-a"]
    # Ventricles and the corpus callosum (tagged WhiteMatter) stay in the 5000s
    assert extra is not None
    assert extra["mid"]["name"] == ["vent-mid-3", "wm-mid-cc"]
    assert "lh" not in extra and "rh" not in extra


def test_ventral_dc_keeps_its_slot_without_hypothalamus():
    parc = {"Subcortical": {"code": "F"}, "Cerebellum": {"code": "S"}}
    blocks, _ = assembly_blocks(parc, SUPRA_DICT, ORDER, _aux_df())
    assert _names(blocks) == ["subc-lh-x", "vdc-lh-ventraldc", "cer-lh-a"]


def test_assembly_blocks_without_auxiliary_regions():
    parc = {"Subcortical": {"code": "F"}}
    blocks, extra = assembly_blocks(parc, SUPRA_DICT, ORDER)
    assert _names(blocks) == ["subc-lh-x"] and extra is None


def test_assembly_blocks_refuses_unknown_supra_regions():
    with pytest.raises(ValueError, match="Thalamus"):
        assembly_blocks({"Thalamus": {"code": "I"}}, SUPRA_DICT, ORDER)
