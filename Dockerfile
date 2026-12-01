# syntax=docker/dockerfile:1
#
# Self-contained Chimera image: Chimera with FreeSurfer, ANTs and FSL FIRST, so
# that every Chimera code runs with "cont_tech": "local" (the default
# configuration shipped with the package) and no other container is needed.
#
# Build:
#   docker build -t chimera:0.4.1 .
#
# Run (Docker). The FreeSurfer license is never part of the image: mount yours.
#   docker run --rm -u "$(id -u):$(id -g)" \
#       -v /data/bids:/data/bids:ro -v /data/derivatives:/data/derivatives \
#       -v $HOME/freesurfer/license.txt:/opt/freesurfer-license.txt:ro \
#       -e FS_LICENSE=/opt/freesurfer-license.txt \
#       chimera:0.4.1 --bidsdir /data/bids --derivdir /data/derivatives \
#       --parcodes LFIIHISIFN
#
# Run (Apptainer/Singularity, e.g. on SLURM). --writable-tmpfs is needed for
# the TemplateFlow cortical atlases (codes B, D, L, S), which Chimera writes
# into FreeSurfer's fsaverage/label folder inside the image.
#   apptainer build chimera-0.4.1.sif docker-daemon://chimera:0.4.1
#   apptainer run --writable-tmpfs --env FS_LICENSE=$HOME/freesurfer/license.txt \
#       -B /data chimera-0.4.1.sif --bidsdir /data/bids ...
#
# Licenses: Chimera is Apache-2.0, but the image also contains FreeSurfer
# (each user needs their own free license file) and FSL, which is free for
# non-commercial use only. The image as a whole is therefore for
# non-commercial use.

ARG FREESURFER_VERSION=7.4.1
ARG MICROMAMBA_VERSION=2.10.0

FROM mambaorg/micromamba:${MICROMAMBA_VERSION} AS micromamba

# Only the files pip needs. Installing from this stage, instead of from the
# whole build context, means editing docker/ (e.g. the entrypoint) does not
# reinstall Chimera and download TemplateFlow again.
FROM scratch AS chimera-src
COPY pyproject.toml README.md MANIFEST.in LICENSE AUTHORS.rst HISTORY.rst CONTRIBUTING.rst /
COPY chimera /chimera

# The official FreeSurfer image (CentOS Stream 8). Its package repositories are
# end-of-life, so nothing below uses dnf: every other tool comes from conda
# packages installed with the static micromamba binary.
FROM freesurfer/freesurfer:${FREESURFER_VERSION}

# Re-declared: an ARG before FROM is not visible after it (used in LABEL).
ARG FREESURFER_VERSION
# Not 2.5.3: its conda-forge build crashes (segmentation fault) on every
# registration, which clabtoolkit does not detect, so atlas-based methods
# (e.g. cerebellum code S) failed later with a missing file. 2.6.x works.
ARG ANTS_VERSION=2.6.5
ARG PYTHON_VERSION=3.12
# 0.6.4 or newer: 0.6.3 mislabels the SUIT cerebellum (spams2maxprob drops the
# first volume of vol_indexes), so code S gives wrong lobules.
ARG CLABTOOLKIT_VERSION=0.6.4
ARG FSL_CHANNEL=https://fsl.fmrib.ox.ac.uk/fsldownloads/fslconda/public/

COPY --from=micromamba /bin/micromamba /usr/local/bin/micromamba
ENV MAMBA_ROOT_PREFIX=/opt/micromamba

# ANTs, in its own environment so its dependencies cannot shadow FreeSurfer's.
RUN micromamba create -y -p /opt/ants -c conda-forge "ants=${ANTS_VERSION}" \
    && micromamba clean -a -y

# Only FSL FIRST and the tools run_first_all calls, not the whole of FSL.
# run_first_all always uses the 336-subject models (modelN=336 in the script),
# so the 317 set (0.9 GB) is left out. fsl-data_standard holds the MNI152
# template and masks first_flirt registers to; fsl-fast4 provides fast, which
# first_boundary_corr runs on every structure.
# FSL's packages normally add wrappers for their commands to
# $FSLDIR/share/fsl/bin, but the helper that writes them (createFSLWrapper) is
# not installed here. /opt/fsl/bin cannot go on PATH either: it holds FSL's own
# python. So only the FSL command Chimera calls is linked into /opt/fsl-cmds;
# FSL's scripts reach the rest of FSL through $FSLDIR/bin.
# FSL's server is slow and drops connections, and the two data packages are
# 1.1 GB and 0.2 GB. The package cache is a BuildKit cache mount, so packages
# that finished downloading are kept across attempts and across builds; it is
# not part of the image, so there is nothing to clean. --always-copy because
# the cache is on another filesystem and cannot be hard-linked into the env.
RUN --mount=type=cache,target=/opt/micromamba/pkgs,id=chimera-fsl-pkgs,sharing=locked \
    for attempt in 1 2 3; do \
        micromamba create -y --always-copy -p /opt/fsl -c "${FSL_CHANNEL}" -c conda-forge \
            fsl-first fsl-flirt fsl-fast4 fsl-avwutils fsl-misc_scripts \
            fsl-data_first_models_336_bin fsl-data_standard \
        && break; \
        [ "$attempt" -lt 3 ] || exit 1; \
        echo "FSL download failed (attempt $attempt), retrying in 60 s"; \
        rm -rf /opt/fsl; sleep 60; \
    done \
    && mkdir -p /opt/fsl-cmds \
    && ln -s /opt/fsl/bin/run_first_all /opt/fsl-cmds/run_first_all

# Chimera's own Python. pip runs here, on the final image, so it picks wheels
# that match this image's glibc.
RUN micromamba create -y -p /opt/chimera -c conda-forge "python=${PYTHON_VERSION}" pip \
    && micromamba clean -a -y

# The source is bind-mounted rather than copied, so it leaves no layer behind
# (a COPY would keep ~400 MB of atlases in the image even after deletion). rw
# lets pip write its build files; they are discarded after this step.
RUN --mount=type=bind,from=chimera-src,target=/tmp/chimera-src,rw \
    /opt/chimera/bin/pip install --no-cache-dir \
        /tmp/chimera-src "clabtoolkit==${CLABTOOLKIT_VERSION}"

# FreeSurfer comes first on PATH, then the linked FSL command and ANTs.
# Chimera's Python environment is not on PATH, so its python cannot shadow
# FreeSurfer's: only the chimera command is linked.
ENV FSLDIR=/opt/fsl \
    FSLOUTPUTTYPE=NIFTI_GZ \
    FSLMULTIFILEQUIT=TRUE \
    ANTSPATH=/opt/ants/bin/ \
    PATH="${PATH}:/opt/fsl-cmds:/opt/ants/bin" \
    TEMPLATEFLOW_HOME=/opt/templateflow \
    TEMPLATEFLOW_AUTOUPDATE=0
RUN ln -s /opt/chimera/bin/chimera /usr/local/bin/chimera

# Every TemplateFlow file Chimera can request, so runs work offline.
COPY docker/fetch_templateflow.py /usr/local/share/chimera/fetch_templateflow.py
RUN /opt/chimera/bin/python /usr/local/share/chimera/fetch_templateflow.py \
    && chmod -R a+rX "${TEMPLATEFLOW_HOME}"

# Chimera writes the TemplateFlow cortical atlases into fsaverage/label. This
# makes that writable under Docker for any user; Apptainer images are
# read-only, hence --writable-tmpfs above.
RUN chmod -R a+rwX "${FREESURFER_HOME}/subjects/fsaverage/label"

# Fail the build if a tool Chimera calls is missing.
RUN set -e; \
    for cmd in recon-all mris_ca_label mri_surf2surf mri_aparc2aseg mri_vol2vol \
               segment_subregions mri_segment_hypothalamic_subunits \
               antsRegistrationSyN.sh antsApplyTransforms \
               run_first_all chimera; do \
        command -v "$cmd" > /dev/null || { echo "missing: $cmd"; exit 1; }; \
    done; \
    for cmd in run_first first first_flirt first_utils first_boundary_corr \
               first_mult_bcorr fast flirt fslmaths fslmerge imcp imrm imtest; do \
        test -x "${FSLDIR}/bin/$cmd" || { echo "missing: \$FSLDIR/bin/$cmd"; exit 1; }; \
    done; \
    test -d "${FSLDIR}/data/first/models_336_bin"; \
    test -f "${FSLDIR}/data/standard/MNI152_T1_1mm_subbr_mask.nii.gz"; \
    mni="${FSLDIR}/data/standard/MNI152_T1_2mm_brain.nii.gz"; \
    ( cd "$(mktemp -d)" && antsRegistration -d 3 -o "[ants_check_]" \
        -r "[$mni,$mni,1]" -t "Rigid[0.1]" -m "MI[$mni,$mni,1,32,Regular,0.25]" \
        -c "[5x0,1e-6,10]" -f 2x1 -s 1x0vox > /dev/null \
      && test -f ants_check_0GenericAffine.mat && rm -rf "$PWD" ) \
      || { echo "antsRegistration does not work"; exit 1; }; \
    /opt/chimera/bin/python -c "import chimera.cli, chimera.parcellation_builder"

COPY docker/entrypoint.sh /usr/local/bin/chimera-entrypoint
RUN chmod a+rx /usr/local/bin/chimera-entrypoint

WORKDIR /tmp
ENTRYPOINT ["/usr/local/bin/chimera-entrypoint"]
CMD ["--help"]

LABEL org.opencontainers.image.title="Chimera" \
      org.opencontainers.image.description="Chimera brain parcellation with FreeSurfer ${FREESURFER_VERSION}, ANTs ${ANTS_VERSION} and FSL FIRST. Contains FSL: non-commercial use only." \
      org.opencontainers.image.source="https://github.com/connectomicslab/chimera" \
      org.opencontainers.image.documentation="https://chimera-brainparcellation.readthedocs.io" \
      org.opencontainers.image.licenses="Apache-2.0"
