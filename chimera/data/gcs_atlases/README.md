# Cortical atlases as FreeSurfer GCS files

One classifier file per hemisphere (`hemi-L`, `hemi-R`) in fsaverage space,
applied to each subject with FreeSurfer's `mris_ca_label`.

## Historical myelo- and cytoarchitectonic atlases

| Chimera code | Atlas                      | Files                         |
| ------------ | -------------------------- | ----------------------------- |
| `C`          | Campbell, 1905             | `*_atlas-Campbell1905_*`      |
| `F`          | Flechsig, 1920             | `*_atlas-Flechsig1920_*`      |
| `K`          | Kleist, 1934               | `*_atlas-Kleist1934_*`        |
| `M`          | Smith et al, 1907          | `*_atlas-Smith1907_*`         |
| `R`          | Brodmann, 1909             | `*_atlas-Broadmann1909_*`     |
| `V`          | von Economo and Koskinas, 1925 | `*_atlas-vonEconomo1925_*` |

These GCS files were created by, and are redistributed from:

> Pijnenburg R, Scholtens LH, Ardesch DJ, de Lange SC, Wei Y, van den Heuvel MP.
> Myelo- and cytoarchitectonic microstructural and functional human cortical
> atlases reconstructed in common MRI space. *NeuroImage* 239:118274 (2021).
> <https://doi.org/10.1016/j.neuroimage.2021.118274>

Please cite this paper, together with the original atlas, in any work that
uses these parcellations.

### License

These six atlases are licensed under the
[Creative Commons Attribution-NonCommercial-ShareAlike 4.0 International](https://creativecommons.org/licenses/by-nc-sa/4.0/)
license (CC BY-NC-SA 4.0), **not** under Chimera's Apache 2.0 license. In
short: give credit, do not use them for commercial purposes, and share
anything you build from them under the same license.

The complete packages, including the label files, color tables, the
volumetric versions for Colin27 and ICBM152 and, for Kleist, the functional
allocation of each region, are available from the Connectome Lab:
<https://www.connectomelab.nl/> (downloads).

The file names keep the identifier `Broadmann1909` so that existing Chimera
codes and output names do not change; the atlas is Brodmann's.

## Desikan-Killiany-Tourville

| Chimera code | Atlas                     | Files                       |
| ------------ | ------------------------- | --------------------------- |
| `T`          | Klein and Tourville, 2012 | `*_atlas-DKT2012_scale-40_*` |

> Klein A, Tourville J. 101 labeled brain images and a consistent human
> cortical labeling protocol. *Frontiers in Neuroscience* 6:171 (2012).
> <https://doi.org/10.3389/fnins.2012.00171>
