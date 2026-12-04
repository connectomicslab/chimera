atlas_files module
==================

Location of the files of an atlas and their matching to its parcels. Parcels are matched by whole BIDS entities, so ``scale-100`` never matches ``scale-1000``.

Main functions and classes
--------------------------

* :func:`~chimera.atlas_files.parcels_in_name` / :func:`~chimera.atlas_files.filter_by_parcels`: match file names to parcels.
* :func:`~chimera.atlas_files.natural_key`: sort names by the value of their numbers.
* :func:`~chimera.atlas_files.cortical_atlas_files` / :func:`~chimera.atlas_files.volumetric_atlas_files`: the files of an atlas of the dictionary.
* :func:`~chimera.atlas_files.fsaverage_annot`: an annotation of FreeSurfer's ``fsaverage``.

Usage example
-------------

.. code-block:: python

    from chimera.atlas_files import natural_key, parcels_in_name

    names = ["scale-1000", "scale-100", "scale-200"]
    sorted(names, key=natural_key)  # ['scale-100', 'scale-200', 'scale-1000']

    parcels_in_name(
        "tpl-fsaverage_hemi-L_atlas-Schaefer2018_seg-7n_scale-1000_dseg.annot",
        ["atlas-Schaefer2018_seg-7n_scale-100", "atlas-Schaefer2018_seg-7n_scale-1000"],
    )  # ['atlas-Schaefer2018_seg-7n_scale-1000']

API reference
-------------

.. automodule:: chimera.atlas_files
