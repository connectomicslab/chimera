.. highlight:: shell

============
Contributing
============

Contributions are welcome, and they are greatly appreciated! Every little bit
helps, and credit will always be given.

You can contribute in many ways:

Types of Contributions
----------------------

Report Bugs
~~~~~~~~~~~

Report bugs at https://github.com/connectomicslab/chimera/issues.

If you are reporting a bug, please include:

* Your operating system name and version.
* Any details about your local setup that might be helpful in troubleshooting.
* Detailed steps to reproduce the bug.

Fix Bugs
~~~~~~~~

Look through the GitHub issues for bugs. Anything tagged with "bug" and "help
wanted" is open to whoever wants to implement it.

Implement Features
~~~~~~~~~~~~~~~~~~

Look through the GitHub issues for features. Anything tagged with "enhancement"
and "help wanted" is open to whoever wants to implement it.

Write Documentation
~~~~~~~~~~~~~~~~~~~

CHIMERA could always use more documentation, whether as part of the official
CHIMERA docs, in docstrings, or even on the web in blog posts, articles, and
such. The documentation sources are in ``docs/source`` (one page per module in
``docs/source/modules``); ``docs/README.md`` explains how they are organised
and built.

Submit Feedback
~~~~~~~~~~~~~~~

The best way to send feedback is to file an issue at https://github.com/connectomicslab/chimera/issues.

If you are proposing a feature:

* Explain in detail how it would work.
* Keep the scope as narrow as possible, to make it easier to implement.
* Remember that this is a volunteer-driven project, and that contributions
  are welcome :)

Get Started!
------------

Ready to contribute? Here's how to set up `chimera` for local development.

1. Fork the `chimera` repo on GitHub.
2. Clone your fork locally::

    $ git clone git@github.com:your_name_here/chimera.git

3. Install your local copy in editable mode, with the development tools, into
   a virtual environment (Python 3.11 or newer), and set up the pre-commit
   hooks::

    $ cd chimera/
    $ python -m venv .venv && source .venv/bin/activate
    $ make dev

4. Create a branch for local development::

    $ git checkout -b name-of-your-bugfix-or-feature

   Now you can make your changes locally.

5. When you're done making changes, run what CI runs: ruff, black, mypy and
   the tests::

    $ make check

   ``make format`` fixes what ruff and black can fix by themselves, and
   ``make docs`` builds the documentation into ``docs/build/html``, failing on
   any Sphinx warning, as Read the Docs does.

6. Commit your changes and push your branch to GitHub::

    $ git add .
    $ git commit -m "Your detailed description of your changes."
    $ git push origin name-of-your-bugfix-or-feature

7. Submit a pull request through the GitHub website.

Pull Request Guidelines
-----------------------

Before you submit a pull request, check that it meets these guidelines:

1. The pull request should include tests.
2. If the pull request adds functionality, the docs should be updated. Put
   your new functionality into a function with a numpy-style docstring, update
   the page of its module in ``docs/source/modules``, and add an entry to the
   "Unreleased" section at the top of HISTORY.rst (create it if the last
   release closed it).
3. The pull request should pass CI, which runs the tests on Python 3.11, 3.12
   and 3.13 on Linux, macOS and Windows, and also builds the package and the
   documentation and scans the code with bandit.

Tips
----

To run a subset of tests, or all of them in parallel (``pytest-xdist``)::

    $ pytest tests/test_atlas_files.py
    $ pytest -k scale
    $ pytest -n auto

Shared fixtures, such as ``make_parcellation``, which builds a small in-memory
parcellation, are in ``tests/conftest.py``.

Deploying
---------

A reminder for the maintainers on how to deploy.
Make sure all your changes are committed (including an entry in HISTORY.rst).
Then run::

$ bump-my-version bump patch  # possible: major / minor / patch
$ git push
$ git push --tags

Pushing the tag publishes to TestPyPI. Check the upload there, then publish a
GitHub Release for the tag to publish to PyPI. Both fail if the tag does not
match the version in pyproject.toml.
