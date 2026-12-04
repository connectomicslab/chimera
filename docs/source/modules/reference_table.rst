reference_table module
======================

The fixed color table of a CHIMERA parcellation. It is built once per code and cortical atlas, from the supra-region tables, the color table of the cortical annotation and the auxiliary regions, so every subject gets the same codes, including the regions without voxels.

Main functions and classes
--------------------------

* :func:`~chimera.reference_table.build_reference_table`: the table, in assembly order (``wm-<hemi>-X`` = ``ctx-<hemi>-X`` + 3000, auxiliary regions from 5001).
* :func:`~chimera.reference_table.apply_reference_table`: relabel a parcellation to it by name.
* :func:`~chimera.reference_table.save_parcellation` / :func:`~chimera.reference_table.write_color_table`: save the image with its full LUT and TSV tables.

API reference
-------------

.. automodule:: chimera.reference_table
