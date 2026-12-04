"""CHIMERA: An open source framework for combining multiple parcellations."""

import importlib
import logging
from typing import TYPE_CHECKING, Any

__version__ = "0.5.0"

# The library logs to the "chimera" logger and never configures logging: the
# program that imports it decides what is shown (see chimera.logs).
logging.getLogger(__name__).addHandler(logging.NullHandler())

# The public API, importable as "from chimera import Chimera". The modules are
# imported on first use (PEP 562), so "import chimera" stays light: core and
# cli pull in clabtoolkit and its plotting stack.
_LAZY = {
    "Chimera": "chimera.core",
    "chimera_parcellation": "chimera.cli",
}

__all__ = ["Chimera", "__version__", "chimera_parcellation"]

if TYPE_CHECKING:
    from chimera.cli import chimera_parcellation
    from chimera.core import Chimera


def __getattr__(name: str) -> Any:
    if name in _LAZY:
        value = getattr(importlib.import_module(_LAZY[name]), name)
        globals()[name] = value
        return value
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__() -> list[str]:
    return sorted(set(globals()) | set(_LAZY))
