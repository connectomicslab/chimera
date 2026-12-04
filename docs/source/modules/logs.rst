logs module
===========

Logging. Every module logs to its own logger under ``chimera``, and the library never configures logging: the program that imports it decides what is shown. The ``chimera`` command sets it up with :func:`~chimera.logs.setup_logging`, and the full log of every subject is written next to its parcellation.

Main functions and classes
--------------------------

* :func:`~chimera.logs.setup_logging`: show the messages on the console (``--verbose`` 0, 1 or 2).
* :func:`~chimera.logs.subject_log`: tag the messages of a subject and write them to its log file.
* :func:`~chimera.logs.verbosity_level`: the logging level of a ``--verbose`` value.

Usage example
-------------

.. code-block:: python

    import logging
    from chimera.logs import setup_logging

    # In your own program: show the steps of every subject
    setup_logging(verbosity=1)

    # Or route Chimera's messages to your own handlers
    logging.getLogger("chimera").setLevel(logging.INFO)

API reference
-------------

.. automodule:: chimera.logs
