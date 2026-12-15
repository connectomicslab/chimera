Docker and Apptainer
====================

The CHIMERA image holds everything a run needs: CHIMERA, FreeSurfer 7.4.1,
ANTs 2.6.5, FSL FIRST and the TemplateFlow templates of every atlas. Every
CHIMERA code runs inside it, without other installations or containers and
without internet access, which makes it the simplest way to run CHIMERA on a
workstation or on a cluster.

The image is published on Docker Hub as ``yasseraleman/chimera``. It runs with
Docker, or with Apptainer (formerly Singularity) after converting it to a
``.sif`` file.

.. note::

   **Licenses.** CHIMERA is Apache-2.0, but the image also contains FreeSurfer,
   which needs a license file of your own (free, from
   https://surfer.nmr.mgh.harvard.edu/registration.html), and FSL, which is free
   for non-commercial use only. The image as a whole is therefore for
   non-commercial use. The FreeSurfer license is never part of the image: you
   mount yours at run time.

Get the image
-------------

Download it from Docker Hub
~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

    docker pull yasseraleman/chimera:0.5.0

Use a version tag, as in ``yasseraleman/chimera:0.5.0``, rather than
``latest``, so that you know which version of CHIMERA processed your data. The
image takes about 37 GB of disk once pulled.

Build it from the source
~~~~~~~~~~~~~~~~~~~~~~~~

The ``Dockerfile`` at the root of the repository builds the same image. It needs
Docker with BuildKit (the default since Docker 23):

.. code-block:: bash

    git clone https://github.com/connectomicslab/chimera
    cd chimera
    docker build -t chimera:0.5.0 .

The build downloads FSL FIRST (about 1.3 GB, from a server that often drops
connections: the build retries it) and every TemplateFlow template CHIMERA can
use, so the first build takes a while; later builds reuse the cached layers.

``docker build .`` installs CHIMERA from the ``chimera/`` folder as it is on
disk, files that git does not track included. To build exactly what a commit
holds, build from an export of it instead:

.. code-block:: bash

    git archive --format=tar HEAD | docker build -t chimera:0.5.0 -

The versions of the tools are build arguments of the ``Dockerfile``
(``FREESURFER_VERSION``, ``ANTS_VERSION``, ``PYTHON_VERSION`` and
``CLABTOOLKIT_VERSION``), set with ``--build-arg NAME=value``.

Run CHIMERA with Docker
-----------------------

The arguments after the image name are the arguments of the ``chimera`` command;
``--help`` lists all of them:

.. code-block:: bash

    docker run --rm -u "$(id -u):$(id -g)" \
        -v /data/bids:/data/bids:ro \
        -v /data/derivatives:/data/derivatives \
        -v $HOME/freesurfer/license.txt:/opt/freesurfer-license.txt:ro \
        -e FS_LICENSE=/opt/freesurfer-license.txt \
        yasseraleman/chimera:0.5.0 \
        --bidsdir /data/bids --derivdir /data/derivatives \
        --parcodes LFIIHISIFN --scale 1

What each part does:

* ``--rm`` deletes the container when the run ends. The results are in the
  mounted folders, not in the container.
* ``-u "$(id -u):$(id -g)"`` runs CHIMERA as you, so the files it writes belong
  to you and not to ``root``.
* ``-v host:container`` makes a host folder visible inside the container. The
  paths given to CHIMERA are paths **inside** the container. Mounting each
  folder at the same path as on the host, as above, keeps the paths of the logs
  and the results the same on both sides. The BIDS dataset can be read-only
  (``:ro``); the derivatives folder must be writable.
* ``FS_LICENSE`` tells FreeSurfer where the mounted license is. Without it the
  container prints a warning at start, and FreeSurfer fails.

To list the parcellations of every supra-region:

.. code-block:: bash

    docker run --rm yasseraleman/chimera:0.5.0 --regions

FreeSurfer outputs
~~~~~~~~~~~~~~~~~~

CHIMERA needs the FreeSurfer outputs of every subject. It looks for them in
``<derivatives>/freesurfer``, or in the folder given with ``--freesurferdir``,
and runs ``recon-all`` itself for the subjects that do not have them yet. This
takes several hours per subject.

When the FreeSurfer outputs are somewhere else, mount that folder too, and pass
its path inside the container:

.. code-block:: bash

    docker run --rm -u "$(id -u):$(id -g)" \
        -v /data/bids:/data/bids:ro \
        -v /data/derivatives:/data/derivatives \
        -v /data/freesurfer:/data/freesurfer \
        -v $HOME/freesurfer/license.txt:/opt/freesurfer-license.txt:ro \
        -e FS_LICENSE=/opt/freesurfer-license.txt \
        yasseraleman/chimera:0.5.0 \
        --bidsdir /data/bids --derivdir /data/derivatives \
        --freesurferdir /data/freesurfer --parcodes LFIIHISIFN --scale 1

The ``fsaverage`` folder
~~~~~~~~~~~~~~~~~~~~~~~~

The cortical atlases that come from TemplateFlow (codes ``A``, ``B``, ``D``,
``L`` and ``S`` of the cortex) are written into ``fsaverage/label`` of the
FreeSurfer subjects folder before they are mapped to each subject.

``recon-all`` usually leaves ``fsaverage`` in that folder as a link to the
``fsaverage`` of the FreeSurfer installation that ran it, such as
``/usr/local/freesurfer/7.4.1/subjects/fsaverage`` on a workstation. Inside the
container that path does not exist. CHIMERA then points the link at the
container's own ``fsaverage`` (``/usr/local/freesurfer/subjects/fsaverage``) and
logs a warning that shows the old target. Older images, such as
``yasseraleman/chimera:0.4.1``, stopped instead with an error such as::

    FileNotFoundError: [Errno 2] No such file or directory:
    '/data/derivatives/freesurfer/fsaverage/label/lh.atlas-Lausanne2018_scale-1.annot'

A link to the container's ``fsaverage`` does not resolve on the host, in turn.
If the same FreeSurfer folder is used both on the host and in the container,
replace the link with a real copy of ``fsaverage``, which works on both sides:

.. code-block:: bash

    cd /data/derivatives/freesurfer
    ls -l fsaverage          # a link shows as "fsaverage -> ..."
    rm fsaverage             # removes the link only, not what it points to
    cp -rL "$FREESURFER_HOME/subjects/fsaverage" fsaverage

Run CHIMERA with Apptainer or Singularity
-----------------------------------------

Clusters usually offer Apptainer (or SingularityCE) instead of Docker. Both run
a ``.sif`` file converted from the Docker image; the commands below use
``apptainer``, and ``singularity`` takes the same arguments.

Convert the image
~~~~~~~~~~~~~~~~~

From Docker Hub, on a machine without Docker such as a cluster login node:

.. code-block:: bash

    apptainer build chimera-0.5.0.sif docker://yasseraleman/chimera:0.5.0

Or from an image of the local Docker, such as one you built:

.. code-block:: bash

    apptainer build chimera-0.5.0.sif docker-daemon://chimera:0.5.0

The conversion takes about ten minutes and gives an 11 GB ``.sif`` file. It
downloads and unpacks the whole image, so it needs about 50 GB of temporary
space besides the ``.sif`` file itself. By default it uses ``/tmp`` and
``~/.apptainer/cache``, which are often too small on clusters: point
``APPTAINER_TMPDIR`` and ``APPTAINER_CACHEDIR`` (``SINGULARITY_TMPDIR`` and
``SINGULARITY_CACHEDIR`` for SingularityCE) at a folder with enough space, and
delete the cache afterwards:

.. code-block:: bash

    export APPTAINER_TMPDIR=/scratch/$USER/apptainer-tmp
    export APPTAINER_CACHEDIR=/scratch/$USER/apptainer-cache
    mkdir -p "$APPTAINER_TMPDIR" "$APPTAINER_CACHEDIR"
    apptainer build chimera-0.5.0.sif docker://yasseraleman/chimera:0.5.0
    rm -rf "$APPTAINER_TMPDIR" "$APPTAINER_CACHEDIR"

Run it
~~~~~~

.. code-block:: bash

    apptainer run --writable-tmpfs \
        --env FS_LICENSE=$HOME/freesurfer/license.txt \
        -B /data \
        chimera-0.5.0.sif \
        --bidsdir /data/bids --derivdir /data/derivatives \
        --parcodes LFIIHISIFN --scale 1

* ``--writable-tmpfs`` is needed for the TemplateFlow cortical atlases (codes
  ``A``, ``B``, ``D``, ``L`` and ``S``): a ``.sif`` image is read-only, and
  CHIMERA writes these atlases into the image's ``fsaverage/label``. Without it
  the container warns at start and those codes fail. The writable layer is
  kept in memory and discarded when the run ends; its size is capped by
  ``sessiondir max size`` in ``apptainer.conf`` (64 MB by default).
* ``-B /data`` mounts ``/data`` at the same path inside the container.
  Apptainer already mounts your home folder, the current folder and ``/tmp``,
  and runs as you, so ``-u`` is not needed.
* ``FS_LICENSE`` points at your FreeSurfer license, which is in your home folder
  here and therefore visible inside the container.

On a SLURM cluster
~~~~~~~~~~~~~~~~~~

An array job processes one subject per task. ``ids.txt`` holds one subject per
line, named as its T1-weighted image without the suffix and the extension (for
``sub-01_ses-01_T1w.nii.gz``, ``sub-01_ses-01``):

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=chimera
    #SBATCH --cpus-per-task=4
    #SBATCH --mem=16G
    #SBATCH --time=24:00:00

    subj=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ids.txt)

    apptainer run --writable-tmpfs \
        --env FS_LICENSE=$HOME/freesurfer/license.txt \
        -B /data \
        chimera-0.5.0.sif \
        --bidsdir /data/bids --derivdir /data/derivatives \
        --parcodes LFIIHISIFN --scale 1 \
        -ids "$subj" --nthreads 1

Submit it with one task per line of ``ids.txt``:

.. code-block:: bash

    sbatch --array=1-$(wc -l < ids.txt) run_chimera.sbatch

The resources above are starting points. ``recon-all`` alone can take up to a
day for a subject without FreeSurfer outputs, so adjust ``--time`` and
``--mem`` to your data and your cluster. ``scripts/run_chimera_slurm.sh``
in the repository is a fuller version, with lock files and an error log per
subject, for CHIMERA installed in a Conda environment.

Publish a new image
-------------------

For maintainers, after a release. Build the image from the release tag, tag
it for Docker Hub with the version and ``latest``, and push both:

.. code-block:: bash

    git archive --format=tar v0.5.0 | docker build -t chimera:0.5.0 -
    docker tag chimera:0.5.0 yasseraleman/chimera:0.5.0
    docker tag chimera:0.5.0 yasseraleman/chimera:latest
    docker login
    docker push yasseraleman/chimera:0.5.0
    docker push yasseraleman/chimera:latest

Only the layers that changed are uploaded. Check that both tags point to the
same image:

.. code-block:: bash

    docker buildx imagetools inspect yasseraleman/chimera:0.5.0
    docker buildx imagetools inspect yasseraleman/chimera:latest

Troubleshooting
---------------

``no FreeSurfer license found``
    The container did not find a license. Mount your ``license.txt`` and set
    ``FS_LICENSE`` to its path inside the container.

``fsaverage/label is read-only``, or ``Read-only file system`` on a file of ``fsaverage/label``
    With Apptainer or Singularity, add ``--writable-tmpfs``.

``No space left on device`` with Apptainer
    The writable layer of ``--writable-tmpfs`` is full. It holds the cortical
    atlases written during the run: run fewer CHIMERA codes or scales at a
    time, or ask the cluster administrators to raise ``sessiondir max size``.

``Permission denied`` when writing the results
    With Docker, the user given with ``-u`` must be able to write in the
    derivatives folder (and in the FreeSurfer folder). With Apptainer, check
    that the folder is mounted with ``-B``: a folder that is not mounted does
    not exist inside the container.

``FileNotFoundError`` on a file of ``fsaverage/label``
    The ``fsaverage`` link of the FreeSurfer folder points to a folder that does
    not exist in the container, and the image is older than the fix described
    in `The fsaverage folder`_. Pull the current image, or replace the link with
    a copy of ``fsaverage``.
