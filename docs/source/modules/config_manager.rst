config_manager module
=====================

Loading of the configuration files: the parcellation dictionary (``supraregions_dictionary.json``), which lists the sources available for every supra-region, and the pipeline configuration (``pipe_config.json``), which says how FreeSurfer, FSL and ANTs are run.

Main functions and classes
--------------------------

* :func:`~chimera.config_manager.load_parcellation_dictionary`: the sources of every supra-region, from the bundled dictionary or a custom one.
* :func:`~chimera.config_manager.load_parcellations_info`: the dictionary together with the region tables of the supra-regions.

Usage example
-------------

.. code-block:: python

    from chimera.config_manager import load_parcellation_dictionary

    parc_dict = load_parcellation_dictionary()
    list(parc_dict)                   # ['Cortical', 'Subcortical', 'Thalamus', ...]
    parc_dict["Cortical"]["L"]["name"]  # 'Lausanne'

API reference
-------------

.. automodule:: chimera.config_manager
