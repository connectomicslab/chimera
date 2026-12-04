parcellation_builder module
===========================

Construction of the volumetric parcellation of one T1-weighted image: FreeSurfer is run when its results are missing, every supra-region is computed with its method, and the results are fused, relabeled to the reference table, checked and saved with their color tables and log.

Main functions and classes
--------------------------

* :class:`~chimera.parcellation_builder.ParcellationBuilder`: the parcellation of one image; :meth:`~chimera.parcellation_builder.ParcellationBuilder.run` computes only what is missing.
* :func:`~chimera.parcellation_builder.cortical_volume_problems`: why a cortical volume made earlier cannot be reused.

API reference
-------------

.. automodule:: chimera.parcellation_builder
