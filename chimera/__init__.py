"""CHIMERA: An open source framework for combining multiple parcellations."""

import logging

__version__ = "0.4.1"

# The library logs to the "chimera" logger and never configures logging: the
# program that imports it decides what is shown (see chimera.logs).
logging.getLogger(__name__).addHandler(logging.NullHandler())
