=======
History
=======

Unreleased
----------

* The documentation has a page on the Docker image: how to download it from
  Docker Hub or build it, run CHIMERA with Docker, convert the image for
  Apptainer or Singularity, run it on a SLURM cluster, publish a new image,
  and what to do when the ``fsaverage`` link of the FreeSurfer folder points
  outside the container.
* The TemplateFlow cortical atlases (codes A, B, D, L and S) no longer fail
  with ``FileNotFoundError`` when ``fsaverage`` in the FreeSurfer directory is
  a link that does not resolve, as when recon-all ran outside the Chimera
  container. Chimera writes these atlases into ``fsaverage/label``; it now
  points such a link at ``$FREESURFER_HOME/subjects/fsaverage`` first, with a
  warning, and reports a clear error when there is nothing to point it at.
* The Yeo 2011 parcellations (code Y) no longer keep the medial wall as a
  cortical region. Their annotations name it ``FreeSurfer_Defined_Medial_Wall``,
  which the list of regions to leave out (``medialwall``) did not match, so the
  color and region tables of both hemispheres had an extra region. The builder
  now removes the same regions as the tables, from one shared list.
* ``from chimera import Chimera`` and ``from chimera import
  chimera_parcellation`` work, as the documentation always showed; they raised
  ``ImportError``. The package imports them on first use, so ``import
  chimera`` stays light.
* The documentation has one page per module, with an overview, the main
  functions and classes and usage examples: seven modules (the code generator,
  logging, the parcellation builder, the reference and region tables, the
  template preparation and the validation) had no reference at all, and the
  API page listed private helpers. The sources moved to ``docs/source``, with
  ``docs/Makefile`` and ``make.bat``; the changelog and the contributing guide
  are part of the documentation; ``docs/README.md`` explains how it is built.
  Read the Docs installs the ``docs`` extra, so ``docs/requirements.txt`` is
  gone.
* Read the Docs builds the documentation again. Every build since 0.5.0
  failed, so the published documentation did not show it: Read the Docs also
  builds an EPUB, and the EPUB builder warned about the ``.nojekyll`` file
  that ``sphinx.ext.githubpages`` writes, which ``fail_on_warning`` turned
  into an error. The extension, which only matters on GitHub Pages, is gone,
  and CI builds the EPUB too.
* The README is a shorter landing page: overview, installation (with Conda and
  Docker), usage with every option (``--config`` was missing), a compact list
  of the identifiers of every supra-region, how to cite and the license. The
  full tables of sources and citations are in the documentation, which no
  longer keeps its own copy of the README. The examples use ten-character
  codes.
* Python 3.13 is supported and tested. CI also runs every week, builds the
  documentation, checks that the source distribution holds every tracked
  file, and scans the code with bandit and the dependencies with pip-audit.
* ``MANIFEST.in`` no longer ends directory names with a slash, which
  setuptools rejects on Windows; the root ``Makefile`` and the new ``NOTICE``,
  which credits the GCS atlases of Pijnenburg et al. (2021), ship in the
  source distribution.
* ``pyproject.toml``: keywords, maintainers, a ``test`` extra with
  ``pytest-xdist``, ``bump-my-version`` in the ``dev`` extra, minimum versions
  of the development tools that match the pre-commit hooks, and the bandit
  and check-manifest settings. ``.editorconfig`` sets the whitespace rules.

0.5.0 (2026-12-04)
------------------

Breaking changes:

* ``--force`` / ``-f`` is now ``--overwrite`` / ``-ow``, and the ``force``
  argument of ``Chimera.build_parcellation`` is now ``overwrite``.
* The region codes are not the same as those of 0.4.1: every subject now gets
  the codes of a fixed reference table, and the ventral DC moved next to the
  hypothalamus (see below). Do not mix parcellations made by 0.4.1 and 0.5.0
  in one study; build them again with ``--overwrite``.
* A custom parcellation dictionary whose ``"source": "local"`` entries point
  at one of the removed bundled atlases (see below) must use the TemplateFlow
  source instead.

Other changes:

* The Destrieux cortical parcellation (code X) works. It is the subject's own
  ``?h.aparc.a2009s.annot``, computed by recon-all, so no template is
  projected: the new ``native`` method copies it into the outputs. Its entry
  in the dictionary had a type (``freesurfer``) that no version of Chimera
  handled, so any code starting with X failed while preparing the templates.
  The entry now has ``"source": "freesurfer"``, as the other supra-regions
  taken from FreeSurfer's results, an ``fs_annot`` field naming the
  annotation, and the parcel ``atlas-Destrieux2009``, so its outputs are named
  like every other atlas's and the subject's ``aparc.a2009s`` annotation is
  never overwritten. Without a subject (``Chimera.create_table``), the regions
  are read from FreeSurfer's ``fsaverage``, which needs ``FREESURFER_HOME``.
* The Campbell, Flechsig, Kleist, Smith, Brodmann and von Economo atlases
  (codes C, F, K, M, R and V) now cite Pijnenburg et al. (2021), who
  reconstructed them as the GCS files Chimera bundles, next to the original
  atlas: in the dictionary's ``citation`` field, and so in the header of every
  LUT file Chimera writes, in the README and in the documentation.
  ``chimera/data/gcs_atlases/README.md`` gives the full reference and states
  their license, CC BY-NC-SA 4.0 (non-commercial), which differs from
  Chimera's Apache 2.0; the package's license is now declared as
  ``Apache-2.0 AND CC-BY-NC-SA-4.0``. Brodmann's name is now spelled correctly in the
  dictionary's name, description and citation; the atlas identifier and file
  names keep ``Broadmann1909``, so codes and output names do not change.
* Fixed parcels being matched by substring, which confused scales whose
  number is a prefix of another (Schaefer2018 ``scale-100`` and
  ``scale-1000``):

  - ``--scale 100`` also selected scale 1000.
  - With every Schaefer2018 scale selected (the default), scale 1000 was
    converted into the annotation of scale 100, so the scale-1000
    parcellations of the three networks were never built and scale 100 was
    built twice. 30 GIFTI files gave 27 parcellations.
  - When reusing an earlier Chimera parcellation, one of scale 1000 could be
    taken for scale 100.

  Parcels now match whole BIDS entities (``chimera.atlas_files``). The second
  Yeo2011 parcel of the dictionary, ``Yeo2011_seg-17n``, gets the
  ``atlas-`` prefix the others have.  ``--seg`` is now ignored for an atlas
  without segmentations, as ``--scale`` already was for one without scales,
  instead of leaving it with no parcels.
* Removed the bundled atlases that nothing uses: the Schaefer2018,
  Lausanne2018 and brainnetome annotations (TemplateFlow serves them), the
  HCPMM1 and Yeo2011 GCS files (codes H and Y use the annotations) and the
  MNI152NLin2009cAsym template, MIAL67ThalamicNuclei and SUIT volumes
  (TemplateFlow too). The wheel goes from about 78 MB to 19 MB. A custom
  parcellation dictionary that pointed a ``"source": "local"`` entry at one
  of them must now use the TemplateFlow source. The figures in the README
  now load from ``docs/``, so they also show on PyPI.
* The bundled-atlas lookup that ``template_preparation`` and ``region_table``
  each had is now ``chimera.atlas_files``. A local volumetric atlas finds its
  T1w template by the reference space; it looked for the atlas name in the
  template's file name, which never matched.
* The code generator reads the parcellation dictionary through
  ``chimera.config_manager.load_parcellation_dictionary`` instead of its own
  copy of the loader.
* Tooling: the ``Makefile`` runs the project's actual tools (``make check``
  runs what CI runs; ``setup.py``, flake8 and tox are gone); the docs no
  longer need ``m2r2`` and build without warnings, which now fail the Read the
  Docs build; CI builds the distributions in every pull request and fails if
  the bundled atlases are missing from the wheel or it nears PyPI's size
  limit; a release fails if its tag does not match the package version;
  ``mypy`` now checks every module but ``parcellation_builder``; ruff's
  unused-variable and ``zip(strict=)`` rules are on again; Dependabot keeps
  the Actions up to date; issues are opened through forms.

* Chimera now logs with Python's ``logging`` instead of printing.  Every
  module logs to its own logger under ``chimera`` and the library never
  configures logging (``chimera/__init__.py`` adds a ``NullHandler``), so a
  program that imports it decides what is shown.  The command line sets it up
  with the new ``chimera.logs.setup_logging``: ``--verbose`` now works
  (0 = warnings and errors, the default; 1 = the steps of every subject;
  2 = debug, with the commands run), and the messages print above the
  progress bar instead of breaking it, prefixed with the subject they belong
  to.  The full log of every subject, debug messages and tracebacks
  included, is appended to ``<id>_atlas-chimera<code>.log`` next to its
  parcellation, also when subjects run in parallel
  (``Chimera.build_parcellation(..., write_log=True)``).
* Raised the minimum ``clabtoolkit`` to 0.6.4 (``pyproject.toml``,
  ``docs/requirements.txt`` and ``environment.yaml``).  The previous bound
  (0.4.2) was never tested: CI installs the latest release, which is what
  Chimera is developed against.  0.6.3 is not enough: its ``spams2maxprob``
  drops the first volume of ``vol_indexes``, so the SUIT cerebellum (code S)
  lost lobules I-IV and its labels ended up on the wrong lobules (found in
  the Docker image, which installed clabtoolkit 0.6.3 from PyPI).
  ``environment.yaml`` also gets the development tools of ``pyproject.toml``
  it lacked: ``pytest-cov``, ``black``, ``mypy`` and ``pre-commit``.
* The codes of a Chimera parcellation are now the same for every subject.
  They used to be renumbered over the regions each subject had, so a region
  without voxels (for example ``ctx-lh-H`` of HCP-MMP1, which lies on the
  medial wall where FreeSurfer's ribbon has no cortex, or a thalamic nucleus
  not found by FreeSurfer) shifted the codes of every region after it, and
  the same code named different regions in different subjects.  The new
  ``reference_table`` module builds one fixed table per parcellation code and
  cortical atlas from the supra-region TSV files, the color table of the
  cortical annotation and ``AuxiliaryLUTTable.tsv``.  The final regions are
  relabeled to it by name, and the color table of every subject lists all its
  regions, including those without voxels.  The codes follow the previous
  order (right cortex, right supra-regions, left cortex, left supra-regions,
  regions without hemisphere; ``wm-brain-whitematter`` = 3000;
  ``wm-<hemi>-X`` = ``ctx-<hemi>-X`` + 3000; auxiliary regions from 5001).
* The ventral DC (``vdc-<hemi>-ventraldc``) moved from the auxiliary regions
  (5000s) to the gray matter codes, right after the hypothalamus, which is
  carved out of it.  It keeps that place when the code does not select a
  hypothalamus method, so its code never depends on it.  It is now also part
  of the parcellations without cortex, which had no auxiliary regions.  Only
  the ventricles and the corpus callosum remain from 5001.  The regions after
  the ventral DC (cerebellum, left cortex, ...) move up by one or two codes
  compared with earlier versions.
* The cortical volume made by ``surf2vol`` is reused only when the volume,
  its ``.lut`` and its ``.tsv`` exist and both tables name every cortical
  region of the annotation.  Otherwise the three files are removed and the
  volume is made again (``surf2vol`` with ``overwrite=True``).  A failed or
  interrupted run could leave a volume without its tables, or with a
  placeholder table.  This also fixes the first ``--mergectx`` run of every
  subject, which failed with ``Output file already exists ... .lut``: in
  clabtoolkit's ``surf2vol`` the mixed white matter step writes a placeholder
  ``.lut`` (``auto-roi-*`` names) that the color table export then refused to
  replace, and the next run reused that volume.
* ``Chimera.create_table`` / ``export_table`` (``region_table.py``) now build
  their tables with the same ``build_reference_table``, from the template
  files of the cortical atlas, so the exported table is the one every subject
  gets (now with the opacity column, ``wm-brain-whitematter`` and the
  auxiliary regions).  ``create_table`` takes a new ``gyral_wm`` option
  (default: on when the code selects a GyralWM method).  Fixed along the way:
  ``create_table`` failed with ``AttributeError`` (``.tolist()`` on a list);
  local atlases were looked for outside the package directory, so they were
  never found; ``export_table`` called ``Parcellation.write_luttable`` and
  ``write_tsvtable``, which clabtoolkit no longer has; every LUT got the
  descriptions of all the tables; and the ``parc_id`` of the scales after
  the first accumulated the previous scales.
* Fixed the white matter refill of the hypothalamus, which relabeled the
  left cerebral white matter.  The voxels of an aseg structure that its
  subdivision leaves unlabeled (thalamus, hippocampus ...) are given to the
  white matter, and the aseg codes are taken from the "F" rows of the
  supra-region.  The "F" rows of the hypothalamus are the codes of its own
  FreeSurfer-based parcellation (1 and 2), not aseg codes, so the right
  hemisphere refill took aseg label 2, the whole left cerebral white matter.
  With ``--mergectx`` this replaced the white matter grown into the left
  cortical regions with ``wm-brain-whitematter`` (66,464 voxels, a quarter of
  the left cortical labels, on a test subject), whatever the hypothalamus
  method.  The hypothalamus no longer refills the white matter: what it
  leaves of the ventral DC belongs to the ventral DC region.  Supra-regions
  tagged in ``AuxiliaryLUTTable.tsv`` are left out of the refill.
* Fixed the codes of the cortical white matter regions, which could be wrong
  in the left hemisphere.  ``wm-lh-X`` must have the code of ``ctx-lh-X``
  plus 3000, but its code was computed from the number of regions in the
  right non-cortical table (``nrh_subc``), while the code of ``ctx-lh-X``
  comes from the labels in the image.  When the table listed regions that
  had no voxels in the image, the left white matter codes were shifted (by
  14 in a cohort that had to be corrected by hand).  The codes of
  ``wm-lh-X`` and ``wm-rh-X`` now come from the reference table (see above),
  and the region table (``region_table.py``) derives them from the cortical
  codes instead of counting.
* Every parcellation is now checked before it is saved: the color table lists
  have the same length, no name or code is repeated, every code of the image
  is in the color table, and every ``wm-<hemi>-X`` region has a
  ``ctx-<hemi>-X`` region and its code plus 3000.  An inconsistent
  parcellation raises a ``ValueError`` listing the problems and is not
  written.  The checks are in the new ``validation`` module
  (``check_parcellation``, ``validate_parcellation``), with the first tests
  of the package.
* The command exits with status 2 when ``--bidsdir`` or ``--parcodes`` is
  missing or the BIDS directory does not exist (it printed the help and
  exited with 0), and with status 1 when any subject failed, so SLURM jobs
  and scripts can tell. With ``--nthreads 1`` a failing subject no longer
  stops the remaining ones: as in parallel runs, the failures are reported at
  the end. ``chimera_parcellation`` returns the failed subjects.
* FSL FIRST (code R) stops with a ``RuntimeError`` giving the command and its
  error output when FIRST fails; the failure went unnoticed and the pipeline
  failed later with an unrelated error. Its temporary files, which were never
  removed, are now deleted, also when FIRST fails, and two runs sharing an
  output folder no longer collide.
* In a container, the FreeSurfer color table is read through ``bash -c``: the
  container commands run without a shell, so ``$FREESURFER_HOME`` was never
  expanded. A local run with ``FREESURFER_HOME`` unset gives a clear error.
* SPAM-based supra-regions (SUIT cerebellum, code S): fixed ``apply_mask``
  failing with "index, name, color and opacity must have the same length"
  when a region gets no voxels (SUIT lobules I-IV in some subjects); the
  maximum probability labels are computed on the cropped grid, which avoids
  running out of memory on high-resolution images (11.4 GB for a 0.6 mm
  image); and a temporary label image left by an interrupted run no longer
  stops the next one.
* A Docker image (``Dockerfile``): FreeSurfer 7.4.1, ANTs 2.6.5, FSL FIRST and
  Chimera, with the TemplateFlow templates already downloaded, so every code
  runs without other containers. The comments in the ``Dockerfile`` show how
  to run it with Docker or convert it for Apptainer. FSL makes the image as a
  whole free for non-commercial use only. ``scripts/run_chimera_slurm.sh``
  runs Chimera on a SLURM cluster.
* Packaging: the atlas ``.tsv`` tables and ``.txt`` lists were missing from
  the sdist and the wheel; the license is declared as an SPDX expression; the
  project links point to ``connectomicslab/chimera`` and to Chimera's
  documentation (the Documentation link pointed to an unrelated project); a
  local volumetric atlas template is stored as a path, not as the text of a
  list.
* ``CITATION.cff`` and ``.zenodo.json``: every release is archived in Zenodo
  with a DOI, and GitHub shows how to cite Chimera. Test coverage is reported
  to Codecov.

0.4.1 (2026-08-11)
------------------

* Fixed ``processing.py`` never importing ``cltmisc``, which made every FSL
  FIRST subcortical parcellation fail with ``NameError``.  The import was
  lost when ``chimera.py`` was decomposed in 0.4.0.
* Fixed ``main()`` performing arithmetic on ``os.cpu_count()`` without
  handling ``None``, which raised ``TypeError`` before any subject was
  processed on platforms where the core count is undeterminable.
* Corrected ``requires-python`` to ``>=3.11``.  0.4.0 advertised ``>=3.9``
  but could not be installed there: ``clabtoolkit`` requires
  ``scipy>=1.16``, which is Python 3.11+ only.  ``scipy>=1.16`` is now
  pinned directly so the constraint is visible.
* Repaired the CI pipeline, which had never passed: dropped the
  unresolvable 3.9/3.10 matrix entries, replaced the ``types-all``
  pre-commit hook (its dependency was removed from PyPI), moved the ruff
  settings under ``[tool.ruff.lint]``, and relaxed mypy to the checks the
  codebase can meet.
* Switched PyPI and TestPyPI uploads to Trusted Publishing.  The workflow
  referenced API token secrets that were never configured, so every
  release since 0.3.1 failed to publish.

0.4.0 (2026-07-28)
------------------

* Decomposed the ``chimera.py`` monolith into focused modules: ``core``
  (the ``Chimera`` class), ``template_preparation``, ``region_table``,
  ``parcellation_builder`` and ``cli``.
* Rewrote the 1,780-line ``build_parcellation`` as a ``ParcellationBuilder``
  with named steps, replacing ``"<name>" in locals()`` state tracking with
  explicit attributes and threading ``pipe_dict`` explicitly.
* Moved the console entry point to ``chimera.cli:main`` and removed the
  legacy ``chimera.py``.
* Consolidated the PyPI/TestPyPI publish workflows into one, gated on tags
  (TestPyPI) and GitHub Releases (PyPI); bumped artifact actions to v4.
* Dropped the redundant root ``requirements.txt`` in favour of
  ``pyproject.toml`` and ``docs/requirements.txt``.

0.3.1 (2026-02-20)
------------------

* Corrected typos in the supraregions files.
* Pinned ``clabtoolkit>=0.4.2``.

0.3.0 (2026-02-19)
------------------

* Added opacity support to parcellations and supra-region tables.
* Added atlas entity prefix to parcel names.
* Updated color table export using new clabtoolkit API.
* Replaced deprecated ``codes2mask`` argument with ``mask_codes``.
* Replaced deprecated ``names2look`` argument with ``names2keep``.
* Migrated ``group_by_code`` to use a grouping dictionary interface.
* Renamed ``rearrange_parc`` method to ``rearrange`` throughout.
* Used ``ColorTableLoader`` class for color table manipulation.
* Adapted to updated ``Parcellation`` class that loads color tables as dictionaries.
* Pinned ``clabtoolkit>=0.4.1`` dependency.
* Comprehensive documentation updates.

0.1.0 (2024-01-01)
------------------

* First release on PyPI.
* Initial implementation of brain parcellation fusion framework.
* Support for 10 supra-regions with multiple atlas options.
* Command-line interface for processing BIDS datasets.
* Integration with FreeSurfer, FSL, and ANTs tools.
