region_table module
===================

The table of regions of a CHIMERA code, without processing a subject. It is built with the same reference table every subject gets.

Main functions and classes
--------------------------

* :func:`~chimera.region_table.build_region_table`: the table (used by :meth:`chimera.core.Chimera.create_table`).
* :func:`~chimera.region_table.export_table`: write it as TSV or LUT.
* :func:`~chimera.region_table.build_lut_header`: the LUT header, with the citation of every atlas used.

API reference
-------------

.. automodule:: chimera.region_table
