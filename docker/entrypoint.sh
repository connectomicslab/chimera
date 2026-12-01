#!/bin/bash
# Entrypoint of the Chimera image: fix up the environment, then run chimera.
set -euo pipefail

warn() { echo "chimera-entrypoint: $*" >&2; }

# The FreeSurfer base image sets SUBJECTS_DIR to its own subjects folder.
# Chimera uses SUBJECTS_DIR when --freesurferdir is not given, so it would
# write recon-all outputs inside the image. Drop it so Chimera falls back to
# <derivatives>/freesurfer.
if [ "${SUBJECTS_DIR:-}" = "${FREESURFER_HOME}/subjects" ]; then
    unset SUBJECTS_DIR
fi

# FreeSurfer refuses to run without a license. It is never in the image.
if [ -n "${FS_LICENSE:-}" ]; then
    [ -r "${FS_LICENSE}" ] || warn "FS_LICENSE=${FS_LICENSE} is not a readable file."
elif [ ! -r "${FREESURFER_HOME}/license.txt" ] && [ ! -r "${FREESURFER_HOME}/.license" ]; then
    warn "no FreeSurfer license found. Mount your license.txt and set FS_LICENSE to its path."
fi

# Docker run with -u gives a user with no name and no home folder.
# FSL's fsl_sub (called by run_first_all) needs a user name and crashes without
# one, while run_first_all still exits 0. Python, matplotlib and FreeSurfer
# write caches in HOME.
if [ -z "${USER:-}" ]; then
    # For a uid with no passwd entry, id -un prints the number and fails.
    USER="$(id -un 2>/dev/null)" || USER="chimera"
fi
export USER LOGNAME="${LOGNAME:-$USER}"

if [ ! -w "${HOME:-/nonexistent}" ]; then
    if tmp_home="$(mktemp -d 2>/dev/null)"; then
        export HOME="$tmp_home"
    else
        warn "HOME (${HOME:-unset}) and /tmp are not writable; caches cannot be written."
    fi
fi

# Apptainer images are read-only unless run with --writable-tmpfs.
if [ ! -w "${FREESURFER_HOME}/subjects/fsaverage/label" ]; then
    warn "fsaverage/label is read-only: TemplateFlow cortical atlases (codes B, D, L, S)" \
         "will fail. With Apptainer/Singularity, add --writable-tmpfs."
fi

exec /opt/chimera/bin/chimera "$@"
