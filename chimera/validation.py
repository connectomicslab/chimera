"""
Checks applied to a Chimera parcellation before it is saved.

In a Chimera parcellation the cortical white matter region ``wm-<hemi>-X`` has
the code of the cortical region ``ctx-<hemi>-X`` plus 3000. The codes are set by
the reference table (:mod:`chimera.reference_table`); these checks confirm that
the saved parcellation and its color table agree.
"""

from collections import Counter

import numpy as np

WM_OFFSET = 3000
HEMIS = ("lh", "rh")


def check_parcellation(parc, offset: int = WM_OFFSET) -> list[str]:
    """
    Look for inconsistencies between a parcellation and its color table.

    Parameters
    ----------
    parc : clabtoolkit.parcellationtools.Parcellation
        Parcellation to check.

    offset : int, optional
        Expected difference between the white matter and cortical codes.
        Default is 3000.

    Returns
    -------
    list of str
        One message per problem found; empty when the parcellation is consistent.
        The checks are: the table lists have the same length, no name or code
        is repeated, every code of the volume is in the table, and every
        ``wm-<hemi>-X`` region has a ``ctx-<hemi>-X`` region and its code plus
        ``offset``.
    """
    problems = []
    names, codes = list(parc.name), [int(c) for c in parc.index]

    lengths = {
        attr: len(getattr(parc, attr))
        for attr in ("index", "name", "color", "opacity")
        if getattr(parc, attr, None) is not None
    }
    if len(set(lengths.values())) > 1:
        problems.append(f"The color table lists have different lengths: {lengths}")
        return problems

    repeated_names = sorted(n for n, k in Counter(names).items() if k > 1)
    if repeated_names:
        problems.append(f"Repeated region names: {repeated_names[:10]}")
    repeated_codes = sorted(c for c, k in Counter(codes).items() if k > 1)
    if repeated_codes:
        problems.append(f"Repeated region codes: {repeated_codes[:10]}")

    in_volume = np.unique(parc.data)
    missing = sorted(set(in_volume[in_volume != 0].tolist()) - set(codes))
    if missing:
        problems.append(
            f"Codes in the volume without a color table entry: {missing[:10]}"
        )

    code_of = dict(zip(names, codes, strict=True))
    for hemi in HEMIS:
        wm_tag, ctx_tag = f"wm-{hemi}-", f"ctx-{hemi}-"
        wm_names = [n for n in names if n.startswith(wm_tag)]
        no_ctx = [n for n in wm_names if ctx_tag + n[len(wm_tag) :] not in code_of]
        if no_ctx:
            problems.append(
                f"{len(no_ctx)} {wm_tag}X region(s) without a {ctx_tag}X region: "
                f"{no_ctx[:10]}"
            )
        wrong = [
            f"{n} ({code_of[n]} instead of {code_of[ctx_tag + n[len(wm_tag):]] + offset})"
            for n in wm_names
            if n not in no_ctx
            and code_of[n] != code_of[ctx_tag + n[len(wm_tag) :]] + offset
        ]
        if wrong:
            problems.append(
                f"{len(wrong)} {wm_tag}X region(s) without the code of {ctx_tag}X + "
                f"{offset}: {wrong[:10]}"
            )
    return problems


def validate_parcellation(parc, offset: int = WM_OFFSET, label: str = "") -> None:
    """
    Raise a ValueError listing every problem found by ``check_parcellation``.

    Parameters
    ----------
    parc : clabtoolkit.parcellationtools.Parcellation
        Parcellation to check.

    offset : int, optional
        Expected difference between the white matter and cortical codes.
        Default is 3000.

    label : str, optional
        Name of the parcellation (e.g. its file name), used in the message.

    Raises
    ------
    ValueError
        If the parcellation is not consistent with its color table.
    """
    problems = check_parcellation(parc, offset=offset)
    if problems:
        where = f" {label}" if label else ""
        raise ValueError(
            f"The parcellation{where} is not consistent and was not saved:\n  - "
            + "\n  - ".join(problems)
        )
