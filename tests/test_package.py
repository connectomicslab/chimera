"""Tests of the public API exported by the chimera package."""

import subprocess
import sys

import pytest

import chimera


def test_public_api_is_importable_from_the_package():
    from chimera import Chimera, chimera_parcellation
    from chimera.cli import chimera_parcellation as cli_chimera_parcellation
    from chimera.core import Chimera as CoreChimera

    assert Chimera is CoreChimera
    assert chimera_parcellation is cli_chimera_parcellation
    assert set(chimera.__all__) <= set(dir(chimera))


def test_unknown_attribute_raises_attribute_error():
    with pytest.raises(AttributeError, match="no attribute 'nope'"):
        chimera.nope  # noqa: B018


def test_importing_the_package_does_not_import_its_heavy_modules():
    """``import chimera`` must not load core/cli (and clabtoolkit) until they are used."""
    code = (
        "import sys, chimera; "
        "print(sorted(m for m in ('chimera.core', 'chimera.cli', 'clabtoolkit') "
        "if m in sys.modules))"
    )
    out = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, check=True
    )
    assert out.stdout.strip() == "[]"
