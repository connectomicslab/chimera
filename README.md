# **CHIMERA**: An open source framework for combining multiple parcellations

[![CI](https://github.com/connectomicslab/chimera/actions/workflows/ci.yml/badge.svg)](https://github.com/connectomicslab/chimera/actions/workflows/ci.yml)
[![codecov](https://codecov.io/gh/connectomicslab/chimera/branch/main/graph/badge.svg)](https://codecov.io/gh/connectomicslab/chimera)
[![PyPI version](https://img.shields.io/pypi/v/chimera-brainparcellation.svg)](https://pypi.org/project/chimera-brainparcellation/)
[![Python versions](https://img.shields.io/pypi/pyversions/chimera-brainparcellation.svg)](https://pypi.org/project/chimera-brainparcellation/)
[![Documentation Status](https://app.readthedocs.org/projects/chimera-brainparcellation/badge/?version=latest)](https://chimera-brainparcellation.readthedocs.io/en/latest/)
[![License: Apache 2.0](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](https://opensource.org/licenses/Apache-2.0)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24845931.svg)](https://doi.org/10.5281/zenodo.24845931)

Creating multi-source parcellations of the human brain is a fundamental task at several steps of the MRI analysis research workflow. **CHIMERA** facilitates this otherwise difficult operation with an intuitive and flexible interface for humans and machines, thereby assisting in the construction of sophisticated and more reliable processing pipelines.

📖 **Documentation: <https://chimera-brainparcellation.readthedocs.io>** (installation, quickstart, every parcellation source with its citation, examples and the API reference).

## How it works

CHIMERA defines ten supra-regions: cortex, subcortical structures, thalamus, amygdala, hippocampus, hypothalamus, cerebellum, brainstem, gyral white matter and white matter. Each supra-region is filled with the parcellation of a single source, chosen with a one-character identifier. The available sources of every supra-region, with their name, identifier and citation, are configured in a JSON file.

A **CHIMERA code** is the sequence of ten identifiers, one per supra-region, and it unambiguously describes one combined parcellation (Figure 1B). Given a code, CHIMERA selects the atlas or applies the method of each supra-region, and fuses the results into one volumetric parcellation per subject, with its table of codes, region names and colors. Every subject gets the same codes, so the parcellations of a study can be compared region by region.

CHIMERA uses FreeSurfer to map the cortical templates from fsaverage to each subject, and to obtain the hippocampal subfields, the brainstem parcellation and the thalamic, amygdala and hypothalamic nuclei. FSL FIRST and ANTs are used for the subcortical structures and the atlas-based supra-regions.

![Chimera supra-regions and parcellation code](https://raw.githubusercontent.com/connectomicslab/chimera/main/docs/Figure1.png)

## Installation

```bash
pip install chimera-brainparcellation
```

Python 3.11 or newer is required. The Python dependencies are installed with the package. The methods of some supra-regions also need external tools:

- [FreeSurfer](https://surfer.nmr.mgh.harvard.edu/) 7.2 or newer
- [FSL](https://fsl.fmrib.ox.ac.uk/fsl/fslwiki) (FIRST)
- [ANTs](http://stnava.github.io/ANTs/)

Each of them can run locally or from a Singularity or Docker container, as set in the pipeline configuration file (`--config`).

**Conda.** `environment.yaml` (Linux) and `environment-mac.yaml` (macOS) create a `chimera-env` environment with the dependencies and the development tools:

```bash
conda env create -f environment.yaml
conda activate chimera-env
pip install -e .
```

**Docker.** The `Dockerfile` builds an image with Chimera, FreeSurfer 7.4.1, ANTs, FSL FIRST and the TemplateFlow templates, so every code runs without other containers. It is on Docker Hub as `yasseraleman/chimera`; the [documentation](https://chimera-brainparcellation.readthedocs.io/en/latest/containers.html) shows how to download or build it, run it with Docker, convert it for Apptainer or Singularity, and run it on a SLURM cluster. `scripts/run_chimera_slurm.sh` runs Chimera from a Conda environment as a SLURM array job. Because of FSL, the image as a whole is for non-commercial use only.

## Usage

```bash
chimera -b <BIDS directory> -d <derivatives directory> -p <CHIMERA code>
```

This builds the parcellation of every T1-weighted image of the BIDS dataset. The results are written to `<derivatives directory>/chimera/sub-*/[ses-*/]anat`: the parcellation, its color tables (a LUT, whose header cites every atlas used, and a TSV) and the log of the run.

| Option                   | Description                                                                                                         |
| ------------------------ | ------------------------------------------------------------------------------------------------------------------- |
| `--regions`, `-r`        | List the available parcellations of each supra-region.                                                              |
| `--bidsdir`, `-b`        | BIDS dataset folder. Several folders can be given, separated by commas.                                             |
| `--derivdir`, `-d`       | Derivatives folder. Several folders can be given, separated by commas.                                              |
| `--parcodes`, `-p`       | CHIMERA code: ten one-character identifiers, one per supra-region. Several codes can be given, separated by commas. |
| `--freesurferdir`, `-fr` | FreeSurfer subjects directory. It is created if it does not exist.                                                  |
| `--scale`, `-s`          | Scale of a multi-resolution cortical parcellation (e.g. Lausanne or Schaefer).                                      |
| `--seg`, `-e`            | Segmentation identifier (e.g. the 7 or 17 networks of Schaefer).                                                    |
| `--nthreads`, `-n`       | Number of subjects processed in parallel (default: number of cores - 4).                                            |
| `--gencode`, `-g`        | Launch the interactive code generator (sets `--parcodes`, `--seg`, `--scale` and `--growwm`).                       |
| `--growwm`, `-gw`        | Grow the cortical labels inside the white matter by these distances (mm).                                           |
| `--subjids`, `-ids`      | Subject IDs separated by commas, or a text file with one ID per line.                                               |
| `--config`, `-c`         | Pipeline configuration file: how FreeSurfer, FSL and ANTs are run (locally or in a container).                      |
| `--mergectx`, `-mctx`    | Merge the cortical white matter and the cortical gray matter regions.                                               |
| `--overwrite`, `-ow`     | Overwrite the results.                                                                                              |
| `--verbose`, `-v`        | Verbosity: **0** (warnings and errors), **1** (the steps of every subject) or **2** (debug).                        |

The command exits with status 1 when any subject failed and 2 on invalid arguments, so batch jobs can detect it.

### Examples

1. Three codes for every T1-weighted image of the dataset:

   ```bash
   chimera -b <BIDS directory> -d <derivatives directory> -p LFMFIIFIFF,SFMFIIFIFF,CFMFIIFIFF
   ```

2. Only the T1-weighted images listed in a text file, one ID per line (the T1w file name without its suffix and extension):

   ```bash
   chimera -b <BIDS directory> -d <derivatives directory> -p LFMFIIFIFF -ids t1s.txt
   ```

   ```text
   sub-00001_ses-0001_run-2
   sub-00001_ses-0003_run-1
   sub-00001_ses-post_acq-mprage
   ```

3. Grow the cortical regions 0 and 2 mm inside the white matter:

   ```bash
   chimera -b <BIDS directory> -d <derivatives directory> -p LFMFIIFIFF -gw 0,2
   ```

4. Build the code interactively:

   ```bash
   chimera -b <BIDS directory> -d <derivatives directory> -g
   ```

CHIMERA can also be used from Python (`from chimera import Chimera`); see the [quickstart](https://chimera-brainparcellation.readthedocs.io/en/latest/quickstart.html).

## Parcellation sources

The identifiers of every supra-region, in the order of the code. `N` leaves a supra-region out. The [parcellations page](https://chimera-brainparcellation.readthedocs.io/en/latest/parcellations.html) gives the name and citation of each source, and `chimera --regions` lists them.

| #   | Supra-region           | Identifiers                                                                                                                                                                                                       |
| --- | ---------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| 1   | Cortex                 | `A` AALv2, `B` Brainnetome, `C` Campbell ¹, `D` Desikan-Killiany, `F` Flechsig ¹, `H` HCP-MMP1, `K` Kleist ¹, `L` Lausanne, `M` Smith ¹, `R` Brodmann ¹, `S` Schaefer, `T` Desikan-Killiany-Tourville, `V` von Economo ¹, `X` Destrieux, `Y` Yeo |
| 2   | Subcortical structures | `F` aseg, `R` FIRST                                                                                                                                                                                               |
| 3   | Thalamus               | `F` aseg, `I` FreeSurfer thalamic nuclei, `M` MIAL thalamic nuclei, `R` FIRST                                                                                                                                     |
| 4   | Amygdala               | `F` aseg, `I` FreeSurfer amygdala nuclei, `R` FIRST                                                                                                                                                               |
| 5   | Hippocampus            | `F` aseg, `I` FreeSurfer hippocampal subfields, `H` head-body-tail, `R` FIRST                                                                                                                                     |
| 6   | Hypothalamus           | `F` aseg-based, `I` FreeSurfer hypothalamic subunits                                                                                                                                                              |
| 7   | Cerebellum             | `A` AALv2, `F` aseg, `S` SUIT                                                                                                                                                                                     |
| 8   | Brainstem              | `F` aseg, `I` FreeSurfer brainstem structures, `R` FIRST                                                                                                                                                          |
| 9   | Gyral white matter     | `F` cortical labels grown into the white matter                                                                                                                                                                   |
| 10  | White matter           | `F` aseg, `J` JHU                                                                                                                                                                                                 |

¹ Reconstructed in fsaverage space by Pijnenburg et al. (2021), [NeuroImage 239:118274](https://doi.org/10.1016/j.neuroimage.2021.118274). Please cite this paper together with the original atlas. These six atlases are licensed under CC BY-NC-SA 4.0 (see [License](#license)).

## Results

Chimera parcellations were generated with the codes LFMIIIFIF, HFIIIIFIF and BFIIHIFIF (162, 492 and 314 regions respectively). Figure 2A shows the fused parcellations of a single subject. Filtering each subject's tractogram with the corresponding Chimera parcellations gave the connectivity matrices of Figure 2B.

![Fused parcellations and connectivity matrices](https://raw.githubusercontent.com/connectomicslab/chimera/main/docs/Figure2.png)

## Citing

If you use CHIMERA, please cite it through its Zenodo record (the concept DOI always resolves to the latest version), and cite the atlases and methods of the CHIMERA code you used: their references are written in the header of every LUT file CHIMERA produces.

> Alemán-Gómez, Y. CHIMERA: An open source framework for combining multiple parcellations of the human brain. Zenodo. <https://doi.org/10.5281/zenodo.24845931>

GitHub's "Cite this repository" button gives the same reference in APA and BibTeX, from [`CITATION.cff`](https://github.com/connectomicslab/chimera/blob/main/CITATION.cff).

## License

CHIMERA's code is licensed under the [Apache License 2.0](https://github.com/connectomicslab/chimera/blob/main/LICENSE). The atlases it bundles keep their own licenses: the Campbell, Flechsig, Kleist, Smith, Brodmann and von Economo GCS files (codes `C`, `F`, `K`, `M`, `R` and `V` of the cortex) are licensed under [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/), which does not allow commercial use (see [`chimera/data/gcs_atlases/README.md`](https://github.com/connectomicslab/chimera/blob/main/chimera/data/gcs_atlases/README.md) and [`NOTICE`](https://github.com/connectomicslab/chimera/blob/main/NOTICE)).
