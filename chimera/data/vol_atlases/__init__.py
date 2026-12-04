"""Volumetric atlases for ``"source": "local"`` entries of a custom dictionary.

None is bundled. An entry with reference ``<ref>`` and atlas ``<atlas>`` is
looked up here as ``tpl-<ref>_*T1w.nii.gz`` and
``tpl-<ref>_*atlas-<atlas>_*{probseg,dseg}.nii.gz``.
"""
