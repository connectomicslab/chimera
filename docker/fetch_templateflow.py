#!/usr/bin/env python3
"""Download every TemplateFlow file Chimera can request, into TEMPLATEFLOW_HOME.

Run at image build time so that containers work on compute nodes without
internet access. The queries mirror the ones in chimera/template_preparation.py
(_prepare_cortical_templates and _prepare_volumetric_templates): when those
change, change these too, or a run will try to download at run time and fail
offline.

The atlases are read from Chimera's own supraregions_dictionary.json, so an
atlas added there is picked up without editing this script.

Queries that return nothing are listed and, unless --strict is given, do not
fail the build: they are atlases that Chimera itself cannot fetch, so the
image is no worse for them being absent.
"""

import json
import os
import sys
from importlib.resources import files

from templateflow import api as tflow


def _as_list(result):
    """tflow.get returns a path, a list of paths, or an empty list."""
    if isinstance(result, (list, tuple)):
        return [str(p) for p in result]
    return [str(result)]


def main() -> int:
    strict = "--strict" in sys.argv[1:]
    if not os.environ.get("TEMPLATEFLOW_HOME"):
        print("TEMPLATEFLOW_HOME must be set.", file=sys.stderr)
        return 1

    supra_json = files("chimera").joinpath("config", "supraregions_dictionary.json")
    supra_dict = json.loads(supra_json.read_text())

    queries = []
    for supra, atlases in supra_dict.items():
        for code, atlas in atlases.items():
            if not isinstance(atlas, dict) or atlas.get("source") != "templateflow":
                continue
            ref = atlas["reference"]
            label = f"{supra} {code} ({atlas['atlas']})"

            if supra == "Cortical":
                for hemi in ("L", "R"):
                    queries.append(
                        (
                            label,
                            {
                                "template": ref,
                                "atlas": atlas["atlas"],
                                "hemi": hemi,
                                "suffix": "dseg",
                                "extension": ".label.gii",
                            },
                        )
                    )
            else:
                suffix = {"spam": "probseg", "maxprob": "dseg"}[atlas["type"]]
                for query in (
                    {"suffix": "T1w"},
                    {"atlas": atlas["atlas"], "suffix": suffix},
                ):
                    queries.append(
                        (
                            label,
                            dict(
                                template=ref,
                                desc=None,
                                resolution=[None, 1],
                                extension="nii.gz",
                                **query,
                            ),
                        )
                    )

    failed = []
    for label, query in queries:
        found = _as_list(tflow.get(**query))
        if not found:
            failed.append((label, query))
            print(f"MISSING  {label}: {query}")
        else:
            print(f"ok       {label}: {len(found)} file(s)")

    if failed:
        print(
            f"\n{len(failed)} TemplateFlow queries returned nothing. Chimera "
            "cannot use these atlases until their source is fixed.",
            file=sys.stderr,
        )
        return 1 if strict else 0
    return 0


if __name__ == "__main__":
    sys.exit(main())
