# Configuration file for the Sphinx documentation builder.
#
# For the full list of built-in configuration values, see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

import os
import sys

sys.path.insert(0, os.path.abspath("../.."))

import chimera  # noqa: E402

# -- Project information -----------------------------------------------------

project = "CHIMERA"
copyright = "2024-2026, Yasser Alemán-Gómez"
author = "Yasser Alemán-Gómez"
# Read from the package, so the documentation never shows a stale version.
version = release = chimera.__version__

# -- General configuration ---------------------------------------------------

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.viewcode",
    "sphinx.ext.napoleon",
    "sphinx.ext.intersphinx",
    "sphinx.ext.githubpages",
]

exclude_patterns = ["build", "Thumbs.db", ".DS_Store"]
language = "en"

# Napoleon: numpy-style docstrings (Google style is accepted too).
napoleon_google_docstring = True
napoleon_numpy_docstring = True
napoleon_include_init_with_doc = False
napoleon_include_private_with_doc = False

# Autodoc
autodoc_default_options = {
    "members": True,
    "member-order": "bysource",
    "special-members": "__init__",
    "undoc-members": True,
    "show-inheritance": True,
    "exclude-members": "__weakref__",
}
autodoc_typehints = "description"
autodoc_typehints_description_target = "documented"
autodoc_preserve_defaults = True

intersphinx_mapping = {
    "python": ("https://docs.python.org/3/", None),
    "numpy": ("https://numpy.org/doc/stable/", None),
    "pandas": ("https://pandas.pydata.org/docs/", None),
    "nibabel": ("https://nipy.org/nibabel/", None),
}

# -- Options for HTML output -------------------------------------------------

html_theme = "sphinx_rtd_theme"
html_theme_options = {
    "prev_next_buttons_location": "bottom",
    "style_external_links": False,
    "collapse_navigation": False,
    "sticky_navigation": True,
    "navigation_depth": 4,
}


def _skip_module_docstring(app, what, name, obj, options, lines):
    """The overview of each module is written at the top of its page in modules/*.rst."""
    if what == "module":
        del lines[:]


def setup(app):
    app.connect("autodoc-process-docstring", _skip_module_docstring)
