cli module
==========

The ``chimera`` command: argument parsing, selection of the T1-weighted images of a BIDS dataset, and the parallel processing of the subjects. See ``chimera --help`` and :doc:`../examples`.

Main functions and classes
--------------------------

* :func:`~chimera.cli.main`: entry point of the ``chimera`` command. It exits with status 1 when any subject failed and 2 on invalid arguments.
* :func:`~chimera.cli.chimera_parcellation`: build the parcellations of every selected subject, for every code, and return the subjects that failed.

API reference
-------------

.. automodule:: chimera.cli
