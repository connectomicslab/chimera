CHIMERA: combining multiple parcellations of the human brain
=============================================================

Creating multi-source parcellations of the human brain is a fundamental task at
several steps of the MRI analysis research workflow. **CHIMERA** facilitates this
otherwise difficult operation with an intuitive and flexible interface for humans
and machines, thereby assisting in the construction of sophisticated and more
reliable processing pipelines.

* **Free software**: Apache License 2.0 (the bundled Campbell, Flechsig, Kleist,
  Smith, Brodmann and von Economo atlases are CC BY-NC-SA 4.0, see :doc:`parcellations`)
* **Source code**: https://github.com/connectomicslab/chimera
* **Python versions**: 3.11+
* **Cite**: https://doi.org/10.5281/zenodo.24845931

.. image:: ../Figure1.png
   :alt: CHIMERA supra-regions and parcellation code
   :align: center

How it works
------------

CHIMERA defines ten supra-regions: cortex, subcortical structures, thalamus,
amygdala, hippocampus, hypothalamus, cerebellum, brainstem, gyral white matter and
white matter. Each supra-region is filled with the parcellation of a single source,
chosen with a one-character identifier. A **CHIMERA code** is the sequence of ten
identifiers, one per supra-region (``N`` leaves a supra-region out), and it
unambiguously describes one combined parcellation. Given a code, CHIMERA selects
the atlas or applies the method of each supra-region and fuses the results into one
volumetric parcellation per subject, with its table of codes, names and colors.

CHIMERA uses FreeSurfer to map the cortical templates from fsaverage to each
subject, and to obtain the hippocampal subfields, the brainstem parcellation and
the thalamic, amygdala and hypothalamic nuclei. FSL FIRST and ANTs are used for
the subcortical structures and the atlas-based supra-regions. The available
sources of every supra-region are listed in :doc:`parcellations`.

.. toctree::
   :maxdepth: 2
   :caption: Getting started

   installation
   containers
   quickstart
   parcellations
   examples

.. toctree::
   :maxdepth: 2
   :caption: Reference

   api

.. toctree::
   :maxdepth: 1
   :caption: Project

   contributing
   changelog

Indices and tables
==================

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
