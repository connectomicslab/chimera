"""Tests of the atlas lookup: a parcel must take its own files and no other."""

import os

import pytest

from chimera.atlas_files import (
    cortical_atlas_files,
    filter_by_parcels,
    filter_parcels_by_entity,
    parcels_in_name,
    volumetric_atlas_files,
)
from chimera.config_manager import _pipeline_info, load_parcellation_dictionary
from chimera.core import Chimera

SCHAEFER = [
    f"atlas-Schaefer2018_seg-{seg}_scale-{scale}"
    for seg in ("7n", "17n", "kong17n")
    for scale in (100, 200, 1000)
]


@pytest.mark.parametrize(
    "name, expected",
    [
        # GIFTI from TemplateFlow and the annotation it is converted to
        (
            "tpl-fsaverage_hemi-L_den-164k_atlas-Schaefer2018_seg-7n_scale-100"
            "_dseg.label.gii",
            ["atlas-Schaefer2018_seg-7n_scale-100"],
        ),
        ("lh.atlas-Schaefer2018_seg-7n_scale-100.annot", SCHAEFER[:1]),
        # scale-1000 is not scale-100, and seg-17n is not seg-7n
        ("lh.atlas-Schaefer2018_seg-7n_scale-1000.annot", [SCHAEFER[2]]),
        ("lh.atlas-Schaefer2018_seg-17n_scale-100.annot", [SCHAEFER[3]]),
        ("lh.atlas-Schaefer2018_seg-kong17n_scale-200.annot", [SCHAEFER[7]]),
        ("/dir/atlas-Schaefer2018_seg-7n_scale-100/lh.other.annot", []),
    ],
)
def test_parcels_in_name(name, expected):
    assert parcels_in_name(name, SCHAEFER) == expected


def test_filter_by_parcels_is_case_insensitive():
    files = ["a/lh.ATLAS-X_scale-1.annot", "a/lh.atlas-X_scale-10.annot"]
    assert filter_by_parcels(files, ["atlas-x_scale-1"]) == files[:1]


@pytest.mark.parametrize("value", ["100", "scale-100", "_scale-100", ["100"]])
def test_filter_by_scale(value):
    kept = filter_parcels_by_entity(SCHAEFER, "scale", value)
    assert kept == [p for p in SCHAEFER if p.endswith("_scale-100")]


def test_filter_by_seg_and_scale():
    kept = filter_parcels_by_entity(SCHAEFER, "seg", ["7n", "kong17n"])
    kept = filter_parcels_by_entity(kept, "scale", "1000")
    assert kept == [
        "atlas-Schaefer2018_seg-7n_scale-1000",
        "atlas-Schaefer2018_seg-kong17n_scale-1000",
    ]


def test_filter_without_the_entity_keeps_everything():
    parcels = ["atlas-HCPMM1"]
    assert filter_parcels_by_entity(parcels, "scale", "100") == parcels
    assert filter_parcels_by_entity(SCHAEFER, "scale", None) == SCHAEFER


def test_chimera_scale_selection():
    chim = Chimera(parc_code="SFIIHISIFN", scale=["100"], seg=["7n"])
    assert chim.parc_dict["Cortical"]["parcels"] == [
        "atlas-Schaefer2018_seg-7n_scale-100"
    ]


def _local_cortical_atlases():
    parc_dict = load_parcellation_dictionary()
    return [
        (code, entry)
        for code, entry in parc_dict["Cortical"].items()
        if entry["source"] == "local" and entry["type"] in ("annot", "gcs")
    ]


@pytest.mark.parametrize(
    "code, entry", _local_cortical_atlases(), ids=lambda x: x if len(x) == 1 else ""
)
def test_every_local_cortical_atlas_is_bundled(code, entry):
    """Each parcel of a local atlas has exactly one file per hemisphere."""
    lh, rh = cortical_atlas_files(entry, _pipeline_info())
    assert len(lh) == len(rh) == len(entry["parcels"])
    for parcel, lh_file, rh_file in zip(entry["parcels"], lh, rh, strict=True):
        assert parcels_in_name(lh_file, [parcel]) == [parcel]
        assert "_hemi-L_" in os.path.basename(lh_file)
        assert os.path.basename(rh_file) == os.path.basename(lh_file).replace(
            "_hemi-L_", "_hemi-R_"
        )


def test_unsupported_types_are_reported():
    entry = {"source": "local", "type": "freesurfer", "parcels": ["aparc"]}
    with pytest.raises(ValueError, match="annot or gcs"):
        cortical_atlas_files(entry, _pipeline_info())
    entry = {"source": "local", "atlas": "X", "reference": "R", "type": "other"}
    with pytest.raises(ValueError, match="spam or maxprob"):
        volumetric_atlas_files(entry, _pipeline_info())


def test_freesurfer_atlas_needs_no_template(tmp_path):
    """Destrieux (X) is the subject's own aparc.a2009s, computed by recon-all."""
    from chimera.template_preparation import _prepare_cortical_templates

    chim = Chimera(parc_code="XFIIHISIFN")
    proc = _prepare_cortical_templates(chim, "Cortical", str(tmp_path), {})
    assert proc == {
        "method": "native",
        "reference": "native",
        "fs_annot": "aparc.a2009s",
        "labels": {"lh": ["atlas-Destrieux2009"], "rh": ["atlas-Destrieux2009"]},
    }
    # The builder names the outputs after the parcel found in the label
    assert parcels_in_name(proc["labels"]["lh"][0], ["atlas-Destrieux2009"])


def test_freesurfer_atlas_regions_come_from_fsaverage(tmp_path, monkeypatch):
    label = tmp_path / "subjects" / "fsaverage" / "label"
    label.mkdir(parents=True)
    for hemi in ("lh", "rh"):
        (label / f"{hemi}.aparc.a2009s.annot").touch()
    monkeypatch.setenv("FREESURFER_HOME", str(tmp_path))

    entry = load_parcellation_dictionary()["Cortical"]["X"]
    lh, rh = cortical_atlas_files(entry, _pipeline_info())
    assert lh == [str(label / "lh.aparc.a2009s.annot")]
    assert rh == [str(label / "rh.aparc.a2009s.annot")]

    monkeypatch.delenv("FREESURFER_HOME")
    with pytest.raises(FileNotFoundError, match="FREESURFER_HOME"):
        cortical_atlas_files(entry, _pipeline_info())
