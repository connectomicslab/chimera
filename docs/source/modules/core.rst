core module
===========

The ``Chimera`` object: the entry point of the Python API. It reads the parcellation dictionary, resolves a CHIMERA code into one source per supra-region, prepares the templates and builds the parcellation of a T1-weighted image.

Main functions and classes
--------------------------

* :class:`~chimera.core.Chimera`: holds the code, the selected sources (``parc_dict``) and the pipeline configuration.
* :meth:`~chimera.core.Chimera.prepare_templates`: download or locate the atlases and templates the code needs.
* :meth:`~chimera.core.Chimera.create_table` / :meth:`~chimera.core.Chimera.export_table`: the table of regions every subject gets, without processing a subject.
* :meth:`~chimera.core.Chimera.build_parcellation`: build the parcellation of one T1-weighted image.

Usage example
-------------

.. code-block:: python

    from chimera import Chimera

    # Schaefer2018 cortex (scale 100, 7 networks), aseg subcortical, MIAL thalamus...
    chim = Chimera("SFMIIISIFF", scale=["100"], seg=["7n"])
    chim.prepare_templates()

    # The regions, codes and colors of this parcellation, as TSV and LUT
    chim.create_table()
    chim.export_table("/path/to/atlas-chimeraSFMIIISIFF", format=["tsv", "lut"])

    # The parcellation of one subject
    chim.build_parcellation(
        t1="/data/bids/sub-01/anat/sub-01_T1w.nii.gz",
        bids_dir="/data/bids",
        deriv_dir="/data/bids/derivatives",
    )

API reference
-------------

.. automodule:: chimera.core
