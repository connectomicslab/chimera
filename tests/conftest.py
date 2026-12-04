"""Fixtures shared by the tests of chimera."""

import numpy as np
import pytest
from clabtoolkit.parcellationtools import Parcellation


def _make_parcellation(
    regions: dict, row: int = 0, shape: tuple = (16, 8, 4)
) -> Parcellation:
    """
    Parcellation with the given {name: code} regions. Region k fills voxels of
    data[k, row, :1 + k % 3], so parcellations built with different rows do not
    overlap, and every region has a distinct color.
    """
    data = np.zeros(shape, dtype=np.int32)
    for k, code in enumerate(regions.values()):
        data[k, row, : 1 + k % 3] = code
    n = len(regions)
    return Parcellation(
        data,
        color_table={
            "index": list(regions.values()),
            "name": list(regions.keys()),
            "color": [f"#00{k:02x}00" for k in range(n)],
            "opacity": [1.0] * n,
        },
    )


@pytest.fixture
def make_parcellation():
    """Factory of small in-memory parcellations: ``make_parcellation({name: code})``."""
    return _make_parcellation
