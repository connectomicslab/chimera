#!/usr/bin/env python3
"""Template preparation for the Chimera parcellation.

This module decomposes the original ``Chimera.prepare_templates`` monolith into
small, named functions.  The behaviour is preserved exactly; the only structural
change is that ``pipe_dict`` is threaded explicitly instead of being read from a
module-level global.

The public entry point is :func:`prepare_templates`, which mutates
``chim.parc_dict[supra]["processing"]`` for every supra-region, exactly like the
original method did.
"""

import logging
import os

import clabtoolkit.freesurfertools as cltfree

from .atlas_files import cortical_atlas_files, parcels_in_name, volumetric_atlas_files
from .config_manager import _pipeline_info

logger = logging.getLogger(__name__)


def _repair_reference_link(fssubj_dir: str, refsubj_name: str) -> None:
    """Point a broken link to the reference subject at this FreeSurfer's copy.

    recon-all links ``<fssubj_dir>/fsaverage`` to the ``fsaverage`` of the
    FreeSurfer that ran it. Seen from another installation, such as the Chimera
    container, that link can point nowhere, and writing the cortical atlases
    into its ``label`` folder fails. A link that does not resolve is replaced
    with one to ``$FREESURFER_HOME/subjects/<refsubj_name>``. Folders, and
    links that resolve, are left as they are.

    Parameters
    ----------
    fssubj_dir : str
        FreeSurfer subjects directory.
    refsubj_name : str
        Name of the reference subject, such as ``fsaverage``.

    Raises
    ------
    FileNotFoundError
        If the link is broken and this FreeSurfer has no such reference
        subject to point it at.
    """
    link = os.path.join(fssubj_dir, refsubj_name)
    if not os.path.islink(link) or os.path.exists(link):
        return

    broken_target = os.readlink(link)
    fs_home = os.environ.get("FREESURFER_HOME")
    target = os.path.join(fs_home, "subjects", refsubj_name) if fs_home else None
    if target is None or not os.path.isdir(target):
        raise FileNotFoundError(
            f"{link} is a link to {broken_target}, which does not exist, and "
            f"there is no {refsubj_name} in $FREESURFER_HOME/subjects to replace "
            f"it with. Point the link at a {refsubj_name} folder, or replace it "
            f"with a copy of one."
        )

    logger.warning(
        "%s pointed to %s, which does not exist here; it now points to %s",
        link,
        broken_target,
        target,
    )
    # Swap the link in one step, so that nothing ever sees it missing
    tmp_link = f"{link}.chimera-{os.getpid()}"
    if os.path.lexists(tmp_link):
        os.unlink(tmp_link)
    os.symlink(target, tmp_link, target_is_directory=True)
    os.replace(tmp_link, link)


def _single_file(found, description: str) -> str:
    """Return the one path in a glob or TemplateFlow result.

    ``glob`` returns a list, and ``tflow.get`` returns a single path or a list
    (empty when nothing matches). Writing either straight into the processing
    dictionary with ``str()`` would store the text of a list, such as
    ``"['/path/file.nii.gz']"``, which is not a usable path.

    Raises
    ------
    FileNotFoundError
        If nothing matched.
    ValueError
        If more than one file matched.
    """
    if isinstance(found, (list, tuple)):
        if not found:
            raise FileNotFoundError(f"No file found for the {description}.")
        if len(found) > 1:
            listed = "\n  ".join(str(f) for f in found)
            raise ValueError(
                f"Expected one file for the {description}, found {len(found)}:"
                f"\n  {listed}"
            )
        found = found[0]
    return str(found)


def prepare_templates(
    chim, fssubj_dir: str | None = None, pipe_dict: dict | None = None
):
    """Prepare the templates for the Chimera parcellation.

    Based on the parcellation code, this downloads the necessary templates from
    the TemplateFlow repository or sets up the templates directory for each
    supra-region.  It also creates the necessary symlinks to the FreeSurfer
    directory if the cortical parcellation is selected.

    Parameters
    ----------
    chim : Chimera
        The Chimera object whose ``parc_dict`` will be populated with a
        ``processing`` entry per supra-region.

    fssubj_dir : str
        FreeSurfer directory.

    pipe_dict : dict
        Pipeline configuration dictionary.  If ``None`` it is resolved with
        :func:`_pipeline_info`.
    """

    if pipe_dict is None:
        pipe_dict = _pipeline_info()

    # Setting up the FreeSurfer directory. Without one, it is SUBJECTS_DIR,
    # which set_freesurfer_directory requires.
    cltfree.FreeSurferSubject.set_freesurfer_directory(fssubj_dir)
    if fssubj_dir is None:
        fssubj_dir = os.environ["SUBJECTS_DIR"]

    # Create the simlink to the FreeSurfer directory
    if "Cortical" in chim.parc_dict.keys():
        _repair_reference_link(fssubj_dir, chim.parc_dict["Cortical"]["reference"])
        cltfree.create_fsaverage_links(
            fssubj_dir,
            fsavg_dir=None,
            refsubj_name=chim.parc_dict["Cortical"]["reference"],
        )

    # Reading the names of the supra-regions
    supra_names = list(chim.parc_dict.keys())

    for supra in supra_names:
        if supra == "Cortical":
            meth_dict = _prepare_cortical_templates(chim, supra, fssubj_dir, pipe_dict)
        else:
            meth_dict = _prepare_volumetric_templates(chim, supra, pipe_dict)

        chim.parc_dict[supra]["processing"] = meth_dict


def _prepare_cortical_templates(chim, supra, fssubj_dir, pipe_dict):
    """Prepare the cortical surface templates for a supra-region."""

    atlas_entry = chim.parc_dict[supra]
    atlas_src = atlas_entry["source"]
    atlas_ref = atlas_entry["reference"]
    atlas_names = atlas_entry["parcels"]

    if atlas_src == "freesurfer":
        # recon-all already computed the annotation of every subject
        # (label/<hemi>.<fs_annot>.annot): nothing to prepare. The labels are
        # the parcel names, which name the outputs.
        return {
            "method": "native",
            "reference": "native",
            "fs_annot": atlas_entry["fs_annot"],
            "labels": {"lh": list(atlas_names), "rh": list(atlas_names)},
        }

    ctx_parc_lh, ctx_parc_rh = cortical_atlas_files(atlas_entry, pipe_dict)

    if atlas_src == "templateflow":
        # The GIFTI files are converted to annotations in the reference subject
        # of the FreeSurfer directory, named after the parcel they hold.
        ctx_parc_lh_annot: list[str] = []
        ctx_parc_rh_annot: list[str] = []
        for lh_file, rh_file in zip(ctx_parc_lh, ctx_parc_rh, strict=True):
            at_name = parcels_in_name(lh_file, atlas_names)
            if not at_name:
                continue

            for hemi, gii_file, annots in (
                ("lh", lh_file, ctx_parc_lh_annot),
                ("rh", rh_file, ctx_parc_rh_annot),
            ):
                annot_file = os.path.join(
                    fssubj_dir, atlas_ref, "label", f"{hemi}.{at_name[0]}.annot"
                )
                cltfree.AnnotParcellation.gii2annot(
                    gii_file=gii_file, annot_file=annot_file
                )
                annots.append(annot_file)

        ctx_parc_lh, ctx_parc_rh = ctx_parc_lh_annot, ctx_parc_rh_annot
        method = "annot2indiv"
    else:
        method = "gcs2indiv" if atlas_entry["type"] == "gcs" else "annot2indiv"

    if not ctx_parc_lh or not ctx_parc_rh:
        raise ValueError(
            "Cortical parcellations should be supplied for both hemispheres."
        )

    return {
        "method": method,
        "reference": atlas_ref,
        "labels": {"lh": ctx_parc_lh, "rh": ctx_parc_rh},
    }


def _prepare_volumetric_templates(chim, supra, pipe_dict):
    """Prepare the volumetric templates for a (non-cortical) supra-region."""

    atlas_entry = chim.parc_dict[supra]
    atlas_src = atlas_entry["source"]
    atlas_cad = atlas_entry["atlas"]
    type_cad = atlas_entry["type"]
    atlas_ref = atlas_entry["reference"]

    if atlas_src in ("templateflow", "local"):
        t1_temp, atlas_file = volumetric_atlas_files(atlas_entry, pipe_dict)
        meth_dict = {
            "method": "atlasbased",
            "type": type_cad,
            "reference": _single_file(t1_temp, f"{atlas_ref} T1w template"),
            "labels": _single_file(atlas_file, f"{atlas_cad} {type_cad} atlas"),
        }

    elif atlas_src == "freesurfer":

        meth_dict = {
            "method": "comform2native",
            "type": None,
            "reference": "native",
            "labels": None,
        }

    elif atlas_src == "freesurferextra":
        meth_dict = {
            "method": "comform2native",
            "type": None,
            "reference": "native",
            "labels": atlas_src.lower(),
        }
    else:
        meth_dict = {
            "method": None,
            "type": None,
            "reference": "native",
            "labels": None,
        }

    return meth_dict
