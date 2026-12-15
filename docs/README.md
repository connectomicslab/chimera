# CHIMERA documentation

Source of the documentation published at <https://chimera-brainparcellation.readthedocs.io>. It is built with [Sphinx](https://www.sphinx-doc.org) and the Read the Docs theme.

## Build the documentation

From the root of the repository:

```bash
pip install -e ".[docs]"
make docs
```

`make docs` runs `sphinx-build -W --keep-going -b html docs/source docs/build/html`: warnings are errors, as on Read the Docs. The pages are written to `docs/build/html` (ignored by git); open `docs/build/html/index.html` in a browser. From this folder, `make html` builds the same pages without failing on warnings, and `make clean` removes the build folder.

Nothing is mocked: the API pages import the real modules, so the package and all its dependencies must be installed (the `pip install -e` above does it). Python 3.11 or newer is required.

## Structure

```text
docs/
├── Makefile, make.bat      Sphinx build commands
├── Figure1.png             Figures, also shown by the README on GitHub and PyPI
├── Figure2.png
└── source/
    ├── conf.py             Sphinx configuration (the version is read from chimera.__version__)
    ├── index.rst           Landing page and table of contents
    ├── installation.rst    Installation and external tools
    ├── containers.rst      The Docker image: download, build, run, Apptainer, SLURM
    ├── quickstart.rst      First steps with the command line and the Python API
    ├── parcellations.rst   The sources of every supra-region, with their codes and citations
    ├── examples.rst        Python and command-line examples
    ├── api.rst             Table of contents of the module pages
    ├── contributing.rst    Includes CONTRIBUTING.rst
    ├── changelog.rst       Includes HISTORY.rst
    └── modules/            One page per module of the package
```

`contributing.rst` and `changelog.rst` only include the files of the repository root, so edit `CONTRIBUTING.rst` and `HISTORY.rst` there.

The figures stay in `docs/` rather than `docs/source/_static/`: the README loads them from `docs/` on the `main` branch, also on PyPI, so moving them would break the images of the released READMEs.

The reference of every function and class is generated from the docstrings (`autodoc` with `napoleon`, so numpy-style docstrings are supported). Each page in `source/modules/` adds an overview of the module, its main functions and classes and, where useful, a usage example on top of the generated reference. The module docstring itself is not shown, because the overview replaces it.

## Edit the documentation

- **Docstrings:** edit them in the code. Use the numpy style (`Parameters`, `Returns`, `Raises`, `Examples`) and leave a blank line before every list. The build fails if a docstring is not valid reStructuredText.
- **Module pages:** edit `source/modules/<module>.rst`. Run the examples before you add them, and update the page when a function or an argument changes.
- **New module:** create `source/modules/<module>.rst`, copying the structure of an existing page (overview, main functions and classes, optional usage example, `automodule` directive), and add it to the right group in `source/api.rst`.
- **New atlas:** add it to the table of its supra-region in `source/parcellations.rst`, with its code and citation.

## Read the Docs

The configuration is in `.readthedocs.yaml` in the root of the repository. It uses Python 3.12 on Ubuntu 24.04, installs the package with its `docs` extra (`pip install .[docs]`), builds `docs/source/conf.py`, and fails on any warning.
