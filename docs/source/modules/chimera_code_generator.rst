chimera_code_generator module
=============================

The interactive and non-interactive builder of CHIMERA codes, used by ``chimera --gencode``. It walks through the supra-regions, shows the sources of each with their citation, and writes the code with a human-readable breakdown.

Main functions and classes
--------------------------

* :func:`~chimera.chimera_code_generator.run_interactive`: choose a source for every supra-region interactively.
* :func:`~chimera.chimera_code_generator.validate_code`: check a code string against the dictionary (non-interactive).
* :func:`~chimera.chimera_code_generator.build_code_string` / :func:`~chimera.chimera_code_generator.save_code`: assemble the code and save it.

Usage example
-------------

.. code-block:: python

    from chimera.chimera_code_generator import (
        build_code_string,
        load_parcellations_info,
        validate_code,
    )

    data = load_parcellations_info()
    code = validate_code(data, "LFMIIISIFF")  # one entry per supra-region
    build_code_string(code)                   # 'LFMIIISIFF'

API reference
-------------

.. automodule:: chimera.chimera_code_generator
