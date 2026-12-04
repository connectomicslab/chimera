"""Locate the atlas files of a parcellation and match them to its parcels.

A parcel of the parcellation dictionary, such as
``atlas-Schaefer2018_seg-7n_scale-100``, names a run of BIDS entities. A file
belongs to the parcel when its name holds that run as whole entities: plain
substring matching would also take ``..._scale-1000_...`` for ``scale-100``.
"""

import os
import re
from collections.abc import Iterable
from glob import glob
from os import PathLike

from templateflow import api as tflow

from .config_manager import _set_templateflow_home

# Package directory, which holds data/annot_atlases and data/gcs_atlases
_CHIM_DIR = os.path.dirname(os.path.abspath(__file__))

# Folder and extension of the bundled cortical atlases, by atlas type
_LOCAL_CORTICAL = {
    "annot": ("annot_atlases", ".annot"),
    "gcs": ("gcs_atlases", ".gcs"),
}


def _parcel_pattern(parcel: str) -> re.Pattern:
    # The parcel must start at the beginning of the name or after a "_" or "."
    # (as in "lh.atlas-X.annot"), and end at the end of the name or before one.
    return re.compile(r"(?:^|[._])" + re.escape(parcel) + r"(?:$|[._])", re.I)


def parcels_in_name(path: str | PathLike, parcels: Iterable[str]) -> list[str]:
    """Return the parcels whose entities appear, whole, in the file name.

    Parameters
    ----------
    path : str or PathLike
        File path; only its base name is examined.
    parcels : iterable of str
        Parcel names, such as ``atlas-Schaefer2018_seg-7n_scale-100``.

    Returns
    -------
    list of str
        The matching parcels, in the order given.

    Examples
    --------
    >>> parcels_in_name("lh.atlas-X_scale-1000.annot", ["atlas-X_scale-100"])
    []
    >>> parcels_in_name("lh.atlas-X_scale-100.annot", ["atlas-X_scale-100"])
    ['atlas-X_scale-100']
    """
    name = os.path.basename(str(path))
    return [p for p in parcels if _parcel_pattern(p).search(name)]


def filter_by_parcels(paths: Iterable[str | PathLike], parcels: Iterable[str]):
    """Keep the paths whose file name holds one of the parcels (see
    :func:`parcels_in_name`)."""
    parcels = list(parcels)
    return [str(p) for p in paths if parcels_in_name(p, parcels)]


def _entities(name: str) -> dict:
    """BIDS entities of a parcel name: ``atlas-X_scale-100`` -> {atlas, scale}."""
    return dict(e.split("-", 1) for e in name.split("_") if "-" in e)


def filter_parcels_by_entity(
    parcels: list[str], key: str, values: str | list[str] | None
) -> list[str]:
    """Keep the parcels whose ``key`` entity has one of the given values.

    Parameters
    ----------
    parcels : list of str
        Parcel names, such as ``atlas-Schaefer2018_seg-7n_scale-100``.
    key : str
        Entity to filter by, such as ``scale`` or ``seg``.
    values : str, list of str or None
        Wanted values, with or without the ``_<key>-`` prefix (``"100"``,
        ``"scale-100"`` and ``"_scale-100"`` are the same). ``None`` keeps
        every parcel.

    Returns
    -------
    list of str
        The parcels kept, in the order given. When no parcel has the entity
        there is nothing to choose from and all of them are kept.

    Examples
    --------
    >>> filter_parcels_by_entity(["a-X_scale-100", "a-X_scale-1000"], "scale", "100")
    ['a-X_scale-100']
    """
    if values is None:
        return list(parcels)
    if isinstance(values, str):
        values = [values]

    wanted = set()
    for v in values:
        v = v.strip().lstrip("_")
        if v.lower().startswith(key.lower() + "-"):
            v = v[len(key) + 1 :]
        if v:
            wanted.add(v.lower())

    if not wanted or not any(key in _entities(p) for p in parcels):
        return list(parcels)
    return [p for p in parcels if _entities(p).get(key, "").lower() in wanted]


def natural_key(path: str) -> list:
    """Sort key that orders the numbers in a name by value (scale-100 < scale-1000)."""
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", path)]


def _as_path_list(found) -> list[str]:
    """``tflow.get`` returns a path, a list of paths, or an empty list."""
    if isinstance(found, (list, tuple)):
        return [str(x) for x in found]
    if isinstance(found, (str, PathLike)):
        return [str(found)]
    return []


def cortical_atlas_files(atlas_entry: dict, pipe_dict: dict):
    """Return the left and right files of the parcels of a cortical atlas.

    Parameters
    ----------
    atlas_entry : dict
        Entry of the parcellation dictionary for the cortical atlas, with the
        keys ``source`` (``templateflow``, ``local`` or ``freesurfer``),
        ``atlas``, ``reference``, ``type`` and ``parcels``. A ``freesurfer``
        atlas is an annotation recon-all computes for every subject, named by
        ``fs_annot`` (such as ``aparc.a2009s``), and has a single parcel.
    pipe_dict : dict
        Pipeline configuration dictionary, for the TemplateFlow home.

    Returns
    -------
    lh_files, rh_files : list of str
        The files of each hemisphere, one per parcel found, in natural order so
        that the two lists pair up: GIFTI files (``.label.gii``) for
        TemplateFlow atlases, ``.annot`` or ``.gcs`` files for local ones, and
        FreeSurfer's own ``fsaverage`` annotations for FreeSurfer ones.

    Raises
    ------
    ValueError
        If the source or, for a local atlas, the type is not supported.
    FileNotFoundError
        If FreeSurfer's ``fsaverage`` annotation of a FreeSurfer atlas is
        missing.
    """
    atlas_src = atlas_entry["source"]
    parcels = atlas_entry["parcels"]

    if atlas_src == "freesurfer":
        # The subjects have their own annotation; FreeSurfer's fsaverage has
        # the same color table, which is all the region table needs.
        return tuple(
            [fsaverage_annot(atlas_entry["fs_annot"], hemi)] for hemi in ("lh", "rh")
        )

    if atlas_src == "templateflow":
        _set_templateflow_home(pipe_dict["packages"]["templateflow"]["home_dir"])
        found = {
            hemi: _as_path_list(
                tflow.get(
                    template=atlas_entry["reference"],
                    atlas=atlas_entry["atlas"],
                    hemi=hemi,
                    suffix="dseg",
                    extension=".label.gii",
                )
            )
            for hemi in ("L", "R")
        }

    elif atlas_src == "local":
        if atlas_entry["type"] not in _LOCAL_CORTICAL:
            raise ValueError(
                f"The type of the cortical atlas is not valid: "
                f"{atlas_entry['type']!r}. Please supply a valid type "
                f"({' or '.join(_LOCAL_CORTICAL)})."
            )
        folder, ext = _LOCAL_CORTICAL[atlas_entry["type"]]
        atlas_dir = os.path.join(_CHIM_DIR, "data", folder)
        found = {
            hemi: glob(os.path.join(atlas_dir, f"*_hemi-{hemi}_*{ext}"))
            for hemi in ("L", "R")
        }

    else:
        raise ValueError(
            f"Cortical atlases can come from templateflow, local or freesurfer, "
            f"not {atlas_src!r}."
        )

    lh = sorted(filter_by_parcels(found["L"], parcels), key=natural_key)
    rh = sorted(filter_by_parcels(found["R"], parcels), key=natural_key)
    return lh, rh


def fsaverage_annot(fs_annot: str, hemi: str) -> str:
    """Path of a FreeSurfer annotation of the fsaverage of ``$FREESURFER_HOME``.

    Parameters
    ----------
    fs_annot : str
        Annotation name, such as ``aparc.a2009s``.
    hemi : str
        ``lh`` or ``rh``.

    Raises
    ------
    FileNotFoundError
        If ``FREESURFER_HOME`` is not set or the annotation is not there.
    """
    fs_home = os.environ.get("FREESURFER_HOME")
    if not fs_home:
        raise FileNotFoundError(
            f"FREESURFER_HOME is not set: it is needed to read the regions of "
            f"the FreeSurfer annotation {fs_annot}."
        )
    path = os.path.join(
        fs_home, "subjects", "fsaverage", "label", f"{hemi}.{fs_annot}.annot"
    )
    if not os.path.isfile(path):
        raise FileNotFoundError(f"FreeSurfer annotation not found: {path}")
    return path


def volumetric_atlas_files(atlas_entry: dict, pipe_dict: dict):
    """Return the reference T1w template and the atlas file of a volumetric atlas.

    Parameters
    ----------
    atlas_entry : dict
        Entry of the parcellation dictionary, with the keys ``source``
        (``templateflow`` or ``local``), ``atlas``, ``reference`` and ``type``
        (``spam`` or ``maxprob``).
    pipe_dict : dict
        Pipeline configuration dictionary, for the TemplateFlow home.

    Returns
    -------
    t1_files, atlas_files : list of str
        Every file found for the template and for the atlas. Callers check
        that exactly one of each was found.
    """
    atlas_src = atlas_entry["source"]
    atlas = atlas_entry["atlas"]
    ref = atlas_entry["reference"]
    suffix = {"spam": "probseg", "maxprob": "dseg"}.get(atlas_entry["type"])
    if suffix is None:
        raise ValueError(
            f"The type of the atlas is not valid: {atlas_entry['type']!r}. "
            "Please supply a valid type (spam or maxprob)."
        )

    if atlas_src == "templateflow":
        _set_templateflow_home(pipe_dict["packages"]["templateflow"]["home_dir"])
        query = {"desc": None, "resolution": [None, 1], "extension": "nii.gz"}
        t1 = _as_path_list(tflow.get(ref, suffix="T1w", **query))
        labels = _as_path_list(tflow.get(ref, atlas=atlas, suffix=suffix, **query))

    elif atlas_src == "local":
        atlas_dir = os.path.join(_CHIM_DIR, "data", "vol_atlases")
        # The template is named after the reference space, not after the atlas
        t1 = glob(os.path.join(atlas_dir, f"tpl-{ref}_*T1w.nii.gz"))
        labels = glob(
            os.path.join(atlas_dir, f"tpl-{ref}_*atlas-{atlas}_*{suffix}.nii.gz")
        )

    else:
        raise ValueError(
            f"Volumetric atlases can come from templateflow or local, "
            f"not {atlas_src!r}."
        )

    return sorted(t1), sorted(labels)
