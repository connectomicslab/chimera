validation module
=================

The checks applied to every parcellation before it is saved: the color table lists have the same length, no name or code is repeated, every code of the image is in the color table, and every ``wm-<hemi>-X`` region has a ``ctx-<hemi>-X`` region and its code plus 3000.

Main functions and classes
--------------------------

* :func:`~chimera.validation.check_parcellation`: the list of problems found (empty when the parcellation is consistent).
* :func:`~chimera.validation.validate_parcellation`: raise ``ValueError`` listing every problem.

Usage example
-------------

.. code-block:: python

    from clabtoolkit.parcellationtools import Parcellation
    from chimera.validation import check_parcellation

    parc = Parcellation("/path/to/sub-01_atlas-chimeraLFMIIISIFF_dseg.nii.gz")
    for problem in check_parcellation(parc):
        print(problem)

API reference
-------------

.. automodule:: chimera.validation
