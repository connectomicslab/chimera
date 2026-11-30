#!/usr/bin/env python3
"""Region-table construction and export for the Chimera parcellation.

The tables are the reference color tables that the parcellation builder gives
every subject (:func:`chimera.reference_table.build_reference_table`), built
here from the template files of the cortical atlas, so they need no subject.
"""

import json
import os
import re
from glob import glob
from os import PathLike
from pathlib import Path

import clabtoolkit.misctools as cltmisc
import pandas as pd
from templateflow import api as tflow

from .config_manager import _pipeline_info, _set_templateflow_home
from .parcellation import read_extra_regions
from .reference_table import (
    CTX_REG2REM,
    assembly_blocks,
    build_reference_table,
    cortical_regions,
    write_color_table,
)


def build_region_table(
    chim,
    wm_index_offset: int = 3000,
    reg2rem: list | str | None = None,
    pipe_dict: dict = None,
    gyral_wm: bool | None = None,
):
    """Create the table of regions produced by the Chimera parcellation.

    The tables are the ones the parcellation builder writes for every subject:
    every region of the chosen methods, with fixed codes. They are stored on
    ``chim.regtable`` as ``{"parc_id": [...], "desc": [...], "table": [...]}``,
    with one entry per cortical parcellation file (scale or segmentation), or
    a single entry when the parcellation has no cortex. Each table is a
    DataFrame with the columns index, name, color and opacity.

    Parameters
    ----------
    chim : Chimera
        The Chimera object.

    wm_index_offset : int
        Code of the brain white matter, and difference between the codes of
        ``wm-<hemi>-X`` and ``ctx-<hemi>-X`` (default = 3000).

    reg2rem : list or str, optional
        Cortical regions to leave out: a region is left out when its name
        contains one of these strings, ignoring case. Default is
        ["unknown", "medialwall", "corpuscallosum"], the regions the builder
        removes.

    pipe_dict : dict
        Pipeline configuration dictionary.  If ``None`` it is resolved with
        :func:`_pipeline_info`.

    gyral_wm : bool, optional
        Include the white matter grown from the cortex (``wm-<hemi>-X``). The
        builder adds it when the parcellation is computed with ``growwm``
        other than 0 and without mixing it into the cortex. Default is True
        when the parcellation code selects a GyralWM method.
    """
    if reg2rem is None:
        reg2rem = list(CTX_REG2REM)
    elif isinstance(reg2rem, str):
        reg2rem = [reg2rem]

    if pipe_dict is None:
        pipe_dict = _pipeline_info()

    if gyral_wm is None:
        gyral_wm = "GyralWM" in chim.parc_dict

    # Regions of the non-cortical supra-regions, with the ventral DC after the
    # hypothalamus, and the auxiliary regions that take the codes from 5001
    sides, extra_sides = assembly_blocks(
        chim.parc_dict, chim.supra_dict, chim.supra_order, read_extra_regions()
    )

    # Descriptions of the supra-regions, used as header of the LUT files
    supra_desc = [chim.parc_dict[s]["description"] for s in chim.parc_dict]
    parc_id = "atlas-chimera" + chim.parc_code
    code_line = "# Parcellation code: " + chim.parc_code

    parc_id_list, desc_list, tab_list = [], [], []

    if "Cortical" not in chim.parc_dict:
        ref = build_reference_table(sides, wm_offset=wm_index_offset)
        parc_id_list.append(parc_id)
        desc_list.append([code_line] + supra_desc)
        tab_list.append(pd.DataFrame(ref))

    else:
        # The package directory, which holds data/annot_atlases and data/gcs_atlases
        chim_dir = os.path.dirname(os.path.abspath(__file__))

        ctx_dict = chim.parc_dict["Cortical"]
        ctx_parc_lh, ctx_parc_rh = _load_cortical_table_files(
            chim,
            "Cortical",
            ctx_dict["source"],
            ctx_dict["atlas"],
            ctx_dict["reference"],
            chim_dir,
            pipe_dict,
        )

        for lh_file, rh_file in zip(ctx_parc_lh, ctx_parc_rh, strict=True):
            # Scale and segmentation of the cortical parcellation file
            entities = dict(
                e.split("-", 1)
                for e in os.path.basename(lh_file).split("_")[:-1]
                if "-" in e
            )
            file_id, file_line = parc_id, code_line
            if "scale" in entities:
                file_id += "_scale-" + entities["scale"]
                file_line += ". Scale: " + entities["scale"]
            if "seg" in entities:
                file_id += "_seg-" + entities["seg"]
                file_line += ". Segmentation: " + entities["seg"]

            ctx = {
                "lh": cortical_regions(lh_file, "lh", reg2rem),
                "rh": cortical_regions(rh_file, "rh", reg2rem),
            }
            ref = build_reference_table(
                sides,
                ctx=ctx,
                gyral_wm=gyral_wm,
                extra_sides=extra_sides,
                wm_offset=wm_index_offset,
            )
            parc_id_list.append(file_id)
            desc_list.append([file_line] + supra_desc)
            tab_list.append(pd.DataFrame(ref))

    # Add the tab_list as an attribute of the class
    chim.regtable = {"parc_id": parc_id_list, "desc": desc_list, "table": tab_list}


def _load_cortical_table_files(
    chim, supra, atlas_src, atlas_str, atlas_ref, chim_dir, pipe_dict
):
    """Locate the cortical parcellation files used to build the region table."""

    # Atributes for the cortical parcellation
    atlas_type = chim.parc_dict[supra]["type"]
    atlas_names = chim.parc_dict[supra]["parcels"]

    ctx_parc_lh = []
    ctx_parc_rh = []

    # Selecting the source and downloading the parcellation
    if atlas_src == "templateflow":
        tflow_home = _set_templateflow_home(
            pipe_dict["packages"]["templateflow"]["home_dir"]
        )
        ctx_parc_lh = tflow.get(
            template=atlas_ref,
            atlas=atlas_str,
            hemi="L",
            suffix="dseg",
            extension=".label.gii",
        )
        ctx_parc_rh = tflow.get(
            template=atlas_ref,
            atlas=atlas_str,
            hemi="R",
            suffix="dseg",
            extension=".label.gii",
        )

        # Convert the list of PosfixPath to strings
        if isinstance(ctx_parc_lh, list):
            ctx_parc_lh = [str(x) for x in ctx_parc_lh]

        elif isinstance(ctx_parc_lh, PathLike):
            ctx_parc_lh = [str(ctx_parc_lh)]

        if isinstance(ctx_parc_rh, list):
            ctx_parc_rh = [str(x) for x in ctx_parc_rh]

        elif isinstance(ctx_parc_rh, PathLike):
            ctx_parc_rh = [str(ctx_parc_rh)]

        # Select the files that contain the atlas names
        ctx_parc_lh = cltmisc.filter_by_substring(
            ctx_parc_lh, or_filter=atlas_names, bool_case=False
        )
        ctx_parc_rh = cltmisc.filter_by_substring(
            ctx_parc_rh, or_filter=atlas_names, bool_case=False
        )

    elif atlas_src == "local":

        if atlas_type == "annot":
            atlas_dir = os.path.join(chim_dir, "data", "annot_atlases")
            atlas_ext = ".annot"

        elif atlas_type == "gcs":
            atlas_dir = os.path.join(chim_dir, "data", "gcs_atlases")
            atlas_ext = ".gcs"
        else:
            raise ValueError(
                "The type of the cortical atlas is not valid. Please supply a valid type (annot or gcs)."
            )

        ctx_parc_lh = glob(os.path.join(atlas_dir, "*-L_*" + atlas_ext))
        ctx_parc_rh = glob(os.path.join(atlas_dir, "*-R_*" + atlas_ext))

        # Filtering for selecting the correct cortical parcellation
        ctx_parc_lh = cltmisc.filter_by_substring(
            ctx_parc_lh, or_filter=atlas_names, bool_case=False
        )
        ctx_parc_rh = cltmisc.filter_by_substring(
            ctx_parc_rh, or_filter=atlas_names, bool_case=False
        )

    # Sorted, so the files of both hemispheres pair up and the order is stable
    return sorted(ctx_parc_lh, key=_natural_key), sorted(ctx_parc_rh, key=_natural_key)


def _natural_key(path: str) -> list:
    """Sort key that orders the numbers in a name by value (scale-100 < scale-1000)."""
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", path)]


def export_table(chim, out_basename: str = None, format: list | str = "tsv"):
    """Export the table of regions to a TSV or a LUT file.

    One file per table and format is written, named
    ``<out_basename>_<parc_id>.<format>``.

    Parameters
    ----------
    chim : Chimera
        The Chimera object holding the ``regtable`` attribute.

    out_basename : str
        Output basename for the TSV or LUT file.

    format : str or list
        Format of the output file. It can be 'tsv', 'lut' or ['tsv, lut'].
    """

    if out_basename is None:
        # Exit if the output basename is not provided
        raise ValueError("Please provide an output basename for the TSV or LUT file.")

    formats = [format] if isinstance(format, str) else list(format)
    formats = [f for f in formats if f in ("tsv", "lut")]

    out_name = os.path.basename(out_basename)
    out_dir = Path(os.path.dirname(out_basename))

    # Create the output directory if it does not exist
    out_dir.mkdir(parents=True, exist_ok=True)

    for parc_id, desc, tab_df in zip(
        chim.regtable["parc_id"],
        chim.regtable["desc"],
        chim.regtable["table"],
        strict=True,
    ):
        write_color_table(
            tab_df.to_dict(orient="list"),
            os.path.join(str(out_dir), out_name + "_" + parc_id),
            lut_type=formats,
            headerlines=desc,
        )


def build_lut_header(chim):
    """Build the header of the LUT file.

    Parameters
    ----------
    chim : Chimera
        The Chimera object.

    Returns
    -------
    list of str
        The header lines for the LUT file.
    """

    # Detecting the base directory
    chim_dir = os.path.dirname(os.path.abspath(__file__))

    # Get the absolute of this file
    parc_json = os.path.join(chim_dir, "config", "supraregions_dictionary.json")

    # Reading the parcellation dictionary
    with open(parc_json) as f:
        parc_dict = json.load(f)

    # Reading the names of the supra-regions
    supra_names = list(parc_dict.keys())

    # Reading the parcellation code
    chim_code = chim.parc_code

    # Creating the header lines
    headerlines = [f" # Chimera parcellation code: {chim.parc_code}"]
    for i, supra in enumerate(supra_names):
        tmp_dict = parc_dict[supra]

        # Check if the parcellation code is in the dictionary
        if chim_code[i] in tmp_dict.keys():
            tmp_dict = tmp_dict[chim_code[i]]

            if tmp_dict["description"].endswith("."):
                tmp_dict["description"] = tmp_dict["description"][:-1]

            cite = "{} {}.".format(tmp_dict["atlas"], tmp_dict["citation"])
            glob_desc = tmp_dict["description"] + ". Name: " + cite
            headerlines.append("    " + glob_desc)
        else:
            headerlines.append(
                f"    # {i + 1}. The parcellation code {chim_code[i]} is not present in the dictionary for the supra-region {supra}."
            )

    return headerlines
