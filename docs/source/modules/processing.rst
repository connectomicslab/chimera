processing module
=================

Execution of the external tools, locally or inside a Singularity or Docker container, with errors that give the command and its output.

Main functions and classes
--------------------------

* :func:`~chimera.processing.run_command`: run a command and return its standard output, raising ``RuntimeError`` when it fails.
* :func:`~chimera.processing.launch_fsl_first`: the FSL FIRST subcortical segmentation (code ``R``).

API reference
-------------

.. automodule:: chimera.processing
