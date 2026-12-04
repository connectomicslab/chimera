API Reference
=============

Every module of CHIMERA, grouped by what it is used for. Each page gives an
overview of the module, its main functions and classes, and the reference
generated from the docstrings.

Using CHIMERA
-------------

The Python API and the command line.

.. toctree::
   :maxdepth: 1

   modules/core
   modules/cli
   modules/chimera_code_generator
   modules/config_manager

Building a parcellation
-----------------------

From the templates to the parcellation of one T1-weighted image.

.. toctree::
   :maxdepth: 1

   modules/template_preparation
   modules/parcellation_builder
   modules/parcellation
   modules/processing
   modules/atlas_files

Region tables and checks
------------------------

The fixed codes and colors every subject gets, and the checks applied before
a parcellation is saved.

.. toctree::
   :maxdepth: 1

   modules/reference_table
   modules/region_table
   modules/validation

Logging
-------

.. toctree::
   :maxdepth: 1

   modules/logs
