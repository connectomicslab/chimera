Parcellations and Methodologies
===============================

This section describes all available parcellations for each supra-region in CHIMERA.

Overview
--------

CHIMERA defines ten different supra-regions where each can be parcellated using different methodologies. The parcellation code consists of 10 characters, one for each supra-region, allowing you to create custom combinations.

Available Parcellations by Supra-region
---------------------------------------

1. Cortical (Supra-region: Cortical)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The first character of the parcellation code selects the cortical parcellation method.

.. list-table::
   :header-rows: 1
   :widths: 10 20 40 10 20 40

   * - Code
     - Name
     - Citation
     - Code
     - Name
     - Citation
   * - A
     - AALv2
     - Rolls et al, 2015
     - B
     - Brainnetome
     - Fan et al, 2016
   * - C
     - Campbell
     - Campbell, 1905 [#pijnenburg]_
     - D
     - Desikan-Killiany
     - Desikan et al, 2006
   * - F
     - Flechsig
     - Flechsig, 1920 [#pijnenburg]_
     - H
     - HCP-MMP1
     - Glasser et al, 2016
   * - K
     - Kleist
     - Kleist, 1934 [#pijnenburg]_
     - L
     - Lausanne
     - Symmetric version of Cammoun et al, 2012
   * - M
     - Smith
     - Smith et al, 1907 [#pijnenburg]_
     - R
     - Brodmann
     - Brodmann, 1909 [#pijnenburg]_
   * - S
     - Schaefer
     - Schaefer et al, 2018
     - T
     - Desikan-Killiany-Tourville
     - Klein and Tourville, 2012
   * - V
     - vonEconomo
     - von Economo and Koskinas, 1925 [#pijnenburg]_
     - X
     - Destrieux
     - Destrieux et al, 2009
   * - Y
     - Yeo
     - Yeo et al, 2011
     -
     -
     -

.. [#pijnenburg] Reconstructed in fsaverage space and distributed as FreeSurfer
   GCS files by Pijnenburg R, Scholtens LH, Ardesch DJ, de Lange SC, Wei Y,
   van den Heuvel MP. Myelo- and cytoarchitectonic microstructural and
   functional human cortical atlases reconstructed in common MRI space.
   *NeuroImage* 239:118274 (2021).
   `doi:10.1016/j.neuroimage.2021.118274
   <https://doi.org/10.1016/j.neuroimage.2021.118274>`_.
   Please cite this paper together with the original atlas.

.. note::

   The six atlases of Pijnenburg et al. (codes C, F, K, M, R and V) are
   licensed under `CC BY-NC-SA 4.0
   <https://creativecommons.org/licenses/by-nc-sa/4.0/>`_, not under Chimera's
   Apache 2.0 license: they may not be used for commercial purposes, and
   anything built from them must be shared under the same license. The
   complete atlas packages, with volumetric versions and color tables, are
   available from the `Connectome Lab <https://www.connectomelab.nl/>`_.

2. Subcortical (Supra-region: Subcortical)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The second character selects the subcortical structures parcellation method.

.. list-table::
   :header-rows: 1
   :widths: 10 30 60

   * - Code
     - Name
     - Citation
   * - F
     - Aseg
     - Fischl et al, 2002
   * - R
     - FIRST
     - Patenaude et al, 2011

3. Thalamus (Supra-region: Thalamus)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The third character selects the thalamic parcellation method.

.. list-table::
   :header-rows: 1
   :widths: 10 20 40 10 20 40

   * - Code
     - Name
     - Citation
     - Code
     - Name
     - Citation
   * - F
     - Aseg
     - Fischl et al, 2002
     - I
     - FSThalParc
     - Iglesias et al, 2018
   * - M
     - MIALThalParc
     - Najdenovska and Aleman-Gomez et al, 2018
     - R
     - FIRST
     - Patenaude et al, 2011

4. Amygdala (Supra-region: Amygdala)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The fourth character selects the amygdala parcellation method.

.. list-table::
   :header-rows: 1
   :widths: 10 30 60

   * - Code
     - Name
     - Citation
   * - F
     - Aseg
     - Fischl et al, 2002
   * - I
     - FSAmygHippoParc
     - Saygin et al, 2017
   * - R
     - FIRST
     - Patenaude et al, 2011

5. Hippocampus (Supra-region: Hippocampus)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The fifth character selects the hippocampal parcellation method.

.. list-table::
   :header-rows: 1
   :widths: 10 20 40 10 20 40

   * - Code
     - Name
     - Citation
     - Code
     - Name
     - Citation
   * - F
     - Aseg
     - Fischl et al, 2002
     - I
     - FSAmygHippoParc
     - Iglesias et al, 2015
   * - H
     - HBT
     - Iglesias et al, 2015
     - R
     - FIRST
     - Patenaude et al, 2011

6. Hypothalamus (Supra-region: Hypothalamus)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The sixth character selects the hypothalamic parcellation method.

.. list-table::
   :header-rows: 1
   :widths: 10 30 60

   * - Code
     - Name
     - Citation
   * - F
     - Aseg
     - Based on in-house protocol
   * - I
     - FSHypoThalParc
     - Billot et al, 2020

7. Cerebellum (Supra-region: Cerebellum)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The seventh character selects the cerebellar parcellation method.

.. list-table::
   :header-rows: 1
   :widths: 10 30 60

   * - Code
     - Name
     - Citation
   * - A
     - AALv2
     - Rolls et al, 2015
   * - F
     - Aseg
     - Fischl et al, 2002
   * - S
     - SUIT
     - Diedrichsen, J. et al, 2009

8. Brainstem (Supra-region: Brainstem)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The eighth character selects the brainstem parcellation method.

.. list-table::
   :header-rows: 1
   :widths: 10 30 60

   * - Code
     - Name
     - Citation
   * - F
     - Aseg
     - Fischl et al, 2002
   * - I
     - FSBrainStemParc
     - Iglesias et al, 2015
   * - R
     - FIRST
     - Patenaude et al, 2011

9. Gyral White Matter (Supra-region: GyralWM)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The ninth character selects the gyral white matter parcellation method.

.. list-table::
   :header-rows: 1
   :widths: 10 30 60

   * - Code
     - Name
     - Citation
   * - F
     - Cortical
     - Depends on the cortical parcellation

10. White Matter (Supra-region: WhiteMatter)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The tenth character selects the white matter parcellation method.

.. list-table::
   :header-rows: 1
   :widths: 10 30 60

   * - Code
     - Name
     - Citation
   * - F
     - Aseg
     - Fischl et al, 2002
   * - J
     - JHU
     - Hua et al, 2008

Example Parcellation Codes
---------------------------

Here are some example codes and their meanings:

**LFMIIISIFF** (Recommended default):
  - L: Lausanne multiscale cortical parcellation
  - F: FreeSurfer subcortical structures
  - M: MIAL thalamic nuclei
  - I: FreeSurfer amygdala nuclei
  - I: FreeSurfer hippocampal subfields
  - I: FreeSurfer hypothalamic regions
  - S: SUIT parcellation for the cerebellum
  - I: FreeSurfer brainstem regions
  - F: Cortical-based gyral white matter
  - F: FreeSurfer white matter

**HFIIIISIFF** (High-resolution cortical):
  - H: HCP-MMP1 high-resolution cortical (360 regions)
  - F: FreeSurfer subcortical structures
  - I: FreeSurfer thalamic nuclei
  - (rest same as above)

**SFMIIISIFF** (Schaefer cortical):
  - S: Schaefer cortical parcellation (customizable scale)
  - F: FreeSurfer subcortical structures
  - M: MIAL thalamic nuclei
  - (rest same as above)

Command Line Usage
------------------

To see all available parcellations:

.. code-block:: bash

    chimera --regions

To use a specific parcellation code:

.. code-block:: bash

    chimera -b /path/to/bids -d /path/to/derivatives -p DFMIIIFIFF
