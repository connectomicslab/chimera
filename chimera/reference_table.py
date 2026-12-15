"""
Fixed color table of a Chimera parcellation.

The codes of a Chimera parcellation depend only on the parcellation code and the
cortical atlas, never on the regions a subject happens to have. Every region
listed for the chosen methods (the supra-region TSV files, the color table of
the cortical annotation and the auxiliary TSV file) has a fixed code, and the
color table of every subject lists all of them, even those without voxels. A
code therefore means the same region in every subject.

The codes follow the order in which the parcellation is assembled, so a subject
that has every region gets the same codes as before this table existed:

* consecutive codes from 1: right cortical regions (annotation order), right
  regions of each supra-region, left cortical regions, left regions of each
  supra-region, and the regions of each supra-region that belong to no
  hemisphere. Inside a supra-region the regions are ordered by their code in
  the TSV file. The auxiliary regions tagged with a supra-region (the ventral
  DC, the part of the ventral diencephalon the hypothalamus leaves over) come
  right after it, also when the code does not select it.
* ``wm-brain-whitematter``: 3000.
* ``wm-<hemi>-X``: the code of ``ctx-<hemi>-X`` plus 3000.
* other auxiliary regions (ventricles, corpus callosum): consecutive codes from
  5001, right, left and then the regions without hemisphere, each ordered by
  their code in the TSV file.
"""

import os
from collections import Counter

import clabtoolkit.freesurfertools as cltfree
import clabtoolkit.misctools as cltmisc
import nibabel as nib
import numpy as np
import pandas as pd
from clabtoolkit.colorstools import ColorTableLoader, invert_colors

from .validation import WM_OFFSET

EXTRA_OFFSET = 5000
BRAIN_WM = ("wm-brain-whitematter", "#ffffff", 1.0)

# Cortical regions that are never part of a Chimera parcellation, matched as
# case-insensitive substrings of the region name. "medial_wall" catches the
# FreeSurfer_Defined_Medial_Wall label of the Yeo 2011 annotations.
CTX_REG2REM = ["unknown", "medialwall", "medial_wall", "corpuscallosum"]

# Order of the hemispheres in the parcellation
HEMI_ORDER = ("rh", "lh")

# Supra-regions that are not assembled from their TSV regions: the cortex comes
# from its annotation, the gyral white matter is grown from the cortex, and the
# WhiteMatter supra-region is not built by the pipeline.
NOT_FROM_TSV = ("Cortical", "GyralWM", "WhiteMatter")


def noncortical_supras(parc_dict: dict) -> list[str]:
    """
    Supra-regions whose regions come from their TSV file, in assembly order.

    Parameters
    ----------
    parc_dict : dict
        Supra-regions of the parcellation code (``Chimera.parc_dict``).

    Returns
    -------
    list of str
    """
    return [supra for supra in parc_dict if supra not in NOT_FROM_TSV]


def assembly_blocks(
    parc_dict: dict,
    supra_dict: dict,
    supra_order: list[str],
    extra_df: pd.DataFrame | None = None,
) -> tuple[list[dict], dict | None]:
    """
    Region blocks of the non-cortical supra-regions, in assembly order.

    Every supra-region of the code assembled from its TSV file gives a block
    with the regions of its method. The auxiliary regions tagged with one of
    those supra-regions in the auxiliary TSV file (the ventral DC, tagged
    Hypothalamus) are the gray matter that the supra-region leaves over: they
    form a block right after it. They keep that place in the dictionary order
    when the code does not select the supra-region, so their codes never
    depend on it. The other auxiliary regions (ventricles, corpus callosum)
    are returned apart and take the codes from 5001.

    Parameters
    ----------
    parc_dict : dict
        Supra-regions of the parcellation code (``Chimera.parc_dict``).

    supra_dict : dict
        Regions of the TSV files (``Chimera.supra_dict``).

    supra_order : list of str
        All the supra-regions of the dictionary, in its order
        (``Chimera.supra_order``).

    extra_df : pandas.DataFrame, optional
        Auxiliary regions (:func:`chimera.parcellation.read_extra_regions`).

    Returns
    -------
    blocks : list of dict
        ``{"lh" | "rh" | "mid": {"index", "name", "color", "opacity"}}`` per
        block, for the ``supra_sides`` argument of
        :func:`build_reference_table`.

    extra_sides : dict or None
        The auxiliary regions not attached to a supra-region, in the same
        format, or None when there are none.

    Raises
    ------
    ValueError
        If a supra-region of the code is not in ``supra_order``.
    """
    tsv_supras = [s for s in supra_order if s not in NOT_FROM_TSV]
    unknown = [s for s in noncortical_supras(parc_dict) if s not in tsv_supras]
    if unknown:
        raise ValueError(f"Supra-regions missing from the dictionary order: {unknown}")

    attached = {}
    rest = None
    if extra_df is not None:
        for supra in tsv_supras:
            rows = extra_df[extra_df["supraregion"] == supra]
            if len(rows):
                attached[supra] = sides_from_table(rows)
        rest = extra_df[~extra_df["supraregion"].isin(attached)]

    blocks = []
    for supra in tsv_supras:
        if supra in parc_dict:
            blocks.append(supra_dict[supra][supra][parc_dict[supra]["code"]])
        if supra in attached:
            blocks.append(attached[supra])

    extra_sides = sides_from_table(rest) if rest is not None and len(rest) else None
    return blocks, extra_sides


def _side_rows(side: dict | None) -> list[tuple[str, str, float]]:
    """(name, color, opacity) of the regions of one side, ordered by their code."""
    if not side:
        return []
    order = np.argsort(np.asarray(side["index"]), kind="stable")
    opacity = side.get("opacity", [1.0] * len(side["index"]))
    return [(side["name"][i], side["color"][i], float(opacity[i])) for i in order]


def sides_from_table(df: pd.DataFrame) -> dict:
    """
    Group the rows of a supra-region table by hemisphere.

    Parameters
    ----------
    df : pandas.DataFrame
        Table with the columns hemi, index, name, color and opacity.

    Returns
    -------
    dict
        ``{hemi: {"index": [...], "name": [...], "color": [...], "opacity": [...]}}``
    """
    sides = {}
    for hemi in df["hemi"].unique():
        sub = df[df["hemi"] == hemi]
        sides[hemi] = {
            "index": [int(c) for c in sub["index"]],
            "name": sub["name"].tolist(),
            "color": sub["color"].tolist(),
            "opacity": [float(o) for o in sub["opacity"]],
        }
    return sides


def cortical_regions(annot_file: str, hemi: str, reg2rem=CTX_REG2REM) -> dict:
    """
    Cortical regions of an annotation, as they are named in the parcellation.

    Parameters
    ----------
    annot_file : str
        Annotation file of the subject (or of the template: the color table is
        the same).

    hemi : str
        "lh" or "rh".

    reg2rem : list of str, optional
        Regions to leave out. A region is left out when its name contains one
        of these strings, ignoring case, as ``Parcellation.remove_by_name``
        does.

    Returns
    -------
    dict
        ``{"name": [...], "color": [...]}`` in the order of the annotation's
        color table, with names ``ctx-<hemi>-X``.
    """
    annot = cltfree.AnnotParcellation(parc_file=annot_file)
    df, _ = annot.export_to_tsv(prefix2add=f"ctx-{hemi}-")
    names, colors = df["name"].tolist(), df["color"].tolist()
    drop = {
        int(i)
        for i in cltmisc.get_indexes_by_substring(
            input_list=names, or_filter=reg2rem, invert=False, bool_case=False
        )
    }
    return {
        "name": [n for i, n in enumerate(names) if i not in drop],
        "color": [c for i, c in enumerate(colors) if i not in drop],
    }


def build_reference_table(
    supra_sides: list[dict],
    ctx: dict | None = None,
    gyral_wm: bool = False,
    extra_sides: dict | None = None,
    wm_offset: int = WM_OFFSET,
    extra_offset: int = EXTRA_OFFSET,
) -> dict:
    """
    Fixed color table of a Chimera parcellation.

    Parameters
    ----------
    supra_sides : list of dict
        Blocks of non-cortical regions, in the order they are assembled
        (:func:`assembly_blocks`): ``{"lh" | "rh" | "mid": {"index", "name",
        "color", "opacity"}}``.

    ctx : dict, optional
        Cortical regions, ``{"lh": {"name", "color"}, "rh": {"name", "color"}}``
        as returned by :func:`cortical_regions`. None when the parcellation has
        no cortex; the white matter and auxiliary regions are then left out.

    gyral_wm : bool, optional
        Add a ``wm-<hemi>-X`` region for every cortical region (the white matter
        grown from the cortex). Default is False.

    extra_sides : dict, optional
        Auxiliary regions, in the same format as an element of
        ``supra_sides``. Only used with a cortex.

    wm_offset : int, optional
        Code of the brain white matter, and difference between the codes of
        ``wm-<hemi>-X`` and ``ctx-<hemi>-X``. Default is 3000.

    extra_offset : int, optional
        The auxiliary regions take the codes from ``extra_offset + 1``.
        Default is 5000.

    Returns
    -------
    dict
        ``{"index", "name", "color", "opacity"}`` ordered by code.

    Raises
    ------
    ValueError
        If a name or a code is repeated, or the codes before the white matter
        reach ``wm_offset``.
    """
    rows = []  # (code, name, color, opacity)
    code = 0

    def add(entries, start):
        for name, color, opacity in entries:
            start += 1
            rows.append((start, name, color, opacity))
        return start

    for hemi in HEMI_ORDER:
        if ctx is not None:
            names, colors = ctx[hemi]["name"], ctx[hemi]["color"]
            code = add([(n, c, 1.0) for n, c in zip(names, colors, strict=True)], code)
        for sides in supra_sides:
            code = add(_side_rows(sides.get(hemi)), code)
    for sides in supra_sides:
        code = add(_side_rows(sides.get("mid")), code)

    if code >= wm_offset:
        raise ValueError(
            f"The parcellation has {code} regions, so its codes reach the white "
            f"matter codes ({wm_offset})."
        )

    if ctx is not None:
        rows.append((wm_offset, *BRAIN_WM))

        if gyral_wm:
            ctx_code = {name: c for c, name, _, _ in rows}
            for hemi in HEMI_ORDER:
                ctx_tag, wm_tag = f"ctx-{hemi}-", f"wm-{hemi}-"
                wm_colors = invert_colors(list(ctx[hemi]["color"]))
                for name, color in zip(ctx[hemi]["name"], wm_colors, strict=True):
                    wm_name = wm_tag + name[len(ctx_tag) :]
                    rows.append((ctx_code[name] + wm_offset, wm_name, color, 1.0))

        if extra_sides:
            add(
                [
                    r
                    for hemi in (*HEMI_ORDER, "mid")
                    for r in _side_rows(extra_sides.get(hemi))
                ],
                extra_offset,
            )

    rows.sort(key=lambda r: r[0])
    for what, values in (
        ("names", [r[1] for r in rows]),
        ("codes", [r[0] for r in rows]),
    ):
        repeated = sorted(v for v, k in Counter(values).items() if k > 1)
        if repeated:
            raise ValueError(
                f"The reference color table repeats {what}: {repeated[:10]}"
            )

    return {
        "index": [int(r[0]) for r in rows],
        "name": [r[1] for r in rows],
        "color": [r[2] for r in rows],
        "opacity": [float(r[3]) for r in rows],
    }


def apply_reference_table(parc, ref: dict) -> None:
    """
    Give the regions of a parcellation their reference codes and the full color table.

    Regions are matched by name. The voxels are relabeled in one pass from the
    original codes, so codes swapped between regions do not cascade. The color
    table becomes the reference table, including the regions without voxels.

    Parameters
    ----------
    parc : clabtoolkit.parcellationtools.Parcellation
        Parcellation to relabel in place.

    ref : dict
        Reference table from :func:`build_reference_table`.

    Raises
    ------
    ValueError
        If a region name is repeated or not in the reference, or a code of the
        volume has no color table entry. The parcellation is not changed then.
    """
    names = list(parc.name)
    codes = [int(c) for c in parc.index]
    ref_code = dict(zip(ref["name"], ref["index"], strict=True))

    repeated = sorted(n for n, k in Counter(names).items() if k > 1)
    if repeated:
        raise ValueError(f"Repeated region names: {repeated[:10]}")
    unknown = [n for n in names if n not in ref_code]
    if unknown:
        raise ValueError(
            f"{len(unknown)} region(s) are not in the reference color table: "
            f"{unknown[:10]}"
        )
    in_volume = np.unique(parc.data)
    untabled = sorted(set(in_volume[in_volume != 0].tolist()) - set(codes))
    if untabled:
        raise ValueError(
            f"Codes in the volume without a color table entry: {untabled[:10]}"
        )

    remap = {old: ref_code[name] for name, old in zip(names, codes, strict=True)}
    if remap:
        keys = np.array(sorted(remap))
        vals = np.array([remap[k] for k in keys], dtype=parc.data.dtype)
        mask = parc.data != 0
        parc.data[mask] = vals[np.searchsorted(keys, parc.data[mask])]

    parc.index = list(ref["index"])
    parc.name = list(ref["name"])
    parc.color = list(ref["color"])
    parc.opacity = list(ref["opacity"])
    if hasattr(parc, "parc_range"):
        parc.parc_range()


def save_parcellation(
    parc,
    out_file: str,
    affine=None,
    headerlines: list | None = None,
    lut_type: list | tuple = ("lut", "tsv"),
) -> None:
    """
    Save a parcellation and its whole color table.

    ``Parcellation.save_parcellation`` leaves out of the color table the
    regions without voxels; here every entry is written.

    Parameters
    ----------
    parc : clabtoolkit.parcellationtools.Parcellation
        Parcellation to save.

    out_file : str
        Output NIfTI file. The tables are written next to it, with the same
        name and the extension of their format.

    affine : numpy.ndarray, optional
        Affine of the image. Default is the affine of ``parc``.

    headerlines : list of str, optional
        Header lines of the LUT file.

    lut_type : list of str, optional
        Formats of the color table. Default is ("lut", "tsv").
    """
    if affine is None:
        affine = parc.affine

    nib.save(nib.Nifti1Image(parc.data.astype(np.int32), affine), out_file)

    base = os.path.join(
        os.path.dirname(out_file),
        cltmisc.get_real_basename(os.path.basename(out_file)),
    )
    table = {
        "index": parc.index,
        "name": parc.name,
        "color": parc.color,
        "opacity": parc.opacity,
    }
    write_color_table(table, base, lut_type=lut_type, headerlines=headerlines)


def write_color_table(
    table: dict,
    base: str,
    lut_type: str | list | tuple = ("lut", "tsv"),
    headerlines: list | None = None,
) -> list[str]:
    """
    Write a color table, every entry included.

    Parameters
    ----------
    table : dict
        ``{"index", "name", "color", "opacity"}`` as returned by
        :func:`build_reference_table`.

    base : str
        Output path without extension; each format adds its own (".lut",
        ".tsv").

    lut_type : str or list of str, optional
        Formats to write. Default is ("lut", "tsv").

    headerlines : list of str, optional
        Header lines of the LUT file.

    Returns
    -------
    list of str
        The files written.
    """
    if isinstance(lut_type, str):
        lut_type = [lut_type]
    headerlines = list(headerlines) if headerlines else []
    ctab = {
        "index": [int(c) for c in table["index"]],
        "name": list(table["name"]),
        "color": list(table["color"]),
        "opacity": [float(o) for o in table["opacity"]],
        "headerlines": headerlines,
    }
    out_files = []
    for lt in lut_type:
        out_file = base + "." + lt
        ColorTableLoader(ctab).export(
            out_file, out_format=lt, overwrite=True, headerlines=headerlines
        )
        out_files.append(out_file)
    return out_files
