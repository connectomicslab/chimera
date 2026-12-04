"""Tests of the parcellation code generator's non-interactive helpers."""

import pytest

from chimera.chimera_code_generator import (
    _build_command_line,
    _filter_parcels,
    _parse_parcel_variants,
    build_code_string,
    load_parcellations_info,
    validate_code,
)


@pytest.fixture(scope="module")
def data():
    return load_parcellations_info()


def test_validate_code_round_trip(data):
    code = validate_code(data, "hfiihisifn")
    assert list(code) == list(data)
    assert build_code_string(code) == "HFIIHISIFN"


@pytest.mark.parametrize("bad", ["HFI", "QFIIHISIFN"])
def test_validate_code_rejects(data, bad):
    with pytest.raises(SystemExit):
        validate_code(data, bad)


def test_missing_dictionary_exits():
    with pytest.raises(SystemExit):
        load_parcellations_info("/does/not/exist.json")


def test_parse_variants():
    parcels = [
        "atlas-Schaefer2018_seg-7n_scale-100",
        "atlas-Schaefer2018_seg-17n_scale-100",
        "atlas-Schaefer2018_seg-7n_scale-1000",
    ]
    assert _parse_parcel_variants(parcels) == {
        "seg": ["7n", "17n"],
        "scale": ["100", "1000"],
    }
    assert _filter_parcels(parcels, ["7n"], ["100"], True, True) == parcels[:1]


def test_command_line():
    code = {
        "Cortical": {
            "key": "S",
            "selected_parcels": [
                "atlas-Schaefer2018_seg-7n_scale-100",
                "atlas-Schaefer2018_seg-7n_scale-400",
            ],
        },
        "Subcortical": {"key": "F", "selected_parcels": None},
    }
    line = _build_command_line("SF", code, ["0", "wm"])
    assert line == "--parcodes SF  --seg 7n  --scale 100,400  --growwm 0,wm"
