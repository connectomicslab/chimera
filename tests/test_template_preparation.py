"""Tests of the preparation of the reference subject for the cortical atlases."""

import logging
import os

import pytest

from chimera.core import Chimera
from chimera.template_preparation import _repair_reference_link, prepare_templates


@pytest.fixture
def fs_home(tmp_path, monkeypatch):
    """A FreeSurfer home with its own fsaverage, as in the Chimera container."""
    home = tmp_path / "freesurfer"
    (home / "subjects" / "fsaverage" / "label").mkdir(parents=True)
    monkeypatch.setenv("FREESURFER_HOME", str(home))
    return home


@pytest.fixture
def subjects_dir(tmp_path, monkeypatch):
    """A FreeSurfer subjects directory; SUBJECTS_DIR is restored afterwards."""
    subjs = tmp_path / "derivatives" / "freesurfer"
    subjs.mkdir(parents=True)
    monkeypatch.setenv("SUBJECTS_DIR", str(subjs))
    return subjs


def _target(link) -> str:
    r"""Target of a link, without the extended-length prefix that Windows
    may add to it (the same folder, written as ``\\?\C:\...``)."""
    target = os.readlink(link)
    return target[4:] if target.startswith("\\\\?\\") else target


def _broken_link(subjects_dir):
    """fsaverage linked to the FreeSurfer of another machine, as recon-all leaves it."""
    link = subjects_dir / "fsaverage"
    os.symlink("/nonexistent/freesurfer/7.4.1/subjects/fsaverage", link)
    return link


def test_broken_link_is_pointed_at_this_freesurfer(fs_home, subjects_dir, caplog):
    link = _broken_link(subjects_dir)

    with caplog.at_level(logging.WARNING, logger="chimera.template_preparation"):
        _repair_reference_link(str(subjects_dir), "fsaverage")

    assert link.is_symlink()
    assert _target(link) == str(fs_home / "subjects" / "fsaverage")
    assert "/nonexistent/freesurfer" in caplog.text
    # The atlases can now be written where the builder expects them
    (link / "label" / "lh.atlas-Lausanne2018_scale-1.annot").write_bytes(b"")
    assert not [p for p in subjects_dir.iterdir() if ".chimera-" in p.name]


def test_working_link_is_left_alone(fs_home, subjects_dir, tmp_path):
    other = tmp_path / "elsewhere" / "fsaverage"
    other.mkdir(parents=True)
    link = subjects_dir / "fsaverage"
    os.symlink(other, link)

    _repair_reference_link(str(subjects_dir), "fsaverage")
    assert _target(link) == str(other)


def test_folder_is_left_alone(fs_home, subjects_dir):
    folder = subjects_dir / "fsaverage"
    (folder / "label").mkdir(parents=True)

    _repair_reference_link(str(subjects_dir), "fsaverage")
    assert folder.is_dir() and not folder.is_symlink()


def test_missing_reference_is_left_to_be_created(fs_home, subjects_dir):
    _repair_reference_link(str(subjects_dir), "fsaverage")
    assert not os.path.lexists(subjects_dir / "fsaverage")


def test_broken_link_without_a_replacement_is_reported(
    tmp_path, subjects_dir, monkeypatch
):
    link = _broken_link(subjects_dir)
    monkeypatch.setenv("FREESURFER_HOME", str(tmp_path / "no-freesurfer"))

    with pytest.raises(FileNotFoundError, match="/nonexistent/freesurfer"):
        _repair_reference_link(str(subjects_dir), "fsaverage")
    # The link is not touched when there is nothing to point it at
    assert os.readlink(link) == "/nonexistent/freesurfer/7.4.1/subjects/fsaverage"

    monkeypatch.delenv("FREESURFER_HOME")
    with pytest.raises(FileNotFoundError, match="FREESURFER_HOME"):
        _repair_reference_link(str(subjects_dir), "fsaverage")


def test_prepare_templates_repairs_the_link(fs_home, subjects_dir):
    link = _broken_link(subjects_dir)
    # Destrieux (X) is a FreeSurfer atlas: it needs no TemplateFlow download
    chim = Chimera(parc_code="XFIIHISIFN")
    chim.parc_dict = {"Cortical": chim.parc_dict["Cortical"]}

    prepare_templates(chim, fssubj_dir=str(subjects_dir), pipe_dict={})

    assert _target(link) == str(fs_home / "subjects" / "fsaverage")
    assert chim.parc_dict["Cortical"]["processing"]["method"] == "native"


def test_prepare_templates_defaults_to_subjects_dir(fs_home, subjects_dir):
    """Without fssubj_dir, the FreeSurfer folder is SUBJECTS_DIR."""
    link = _broken_link(subjects_dir)
    chim = Chimera(parc_code="XFIIHISIFN")
    chim.parc_dict = {"Cortical": chim.parc_dict["Cortical"]}

    prepare_templates(chim, pipe_dict={})

    assert _target(link) == str(fs_home / "subjects" / "fsaverage")
