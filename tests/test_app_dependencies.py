"""The registry lists only packages the application does not install itself."""

import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from app_dependencies import drop_app_dependencies, is_app_dependency


@pytest.mark.parametrize(
    "dependency",
    ["numpy", "rdkit", "RDKit", "pyvista", "pyvistaqt", "PySide6-Essentials", "pyside6_essentials"],
)
def test_bare_application_packages_are_recognized(dependency):
    assert is_app_dependency(dependency)


@pytest.mark.parametrize(
    "dependency", ["PySide6", "matplotlib", "scipy", "rdkit>=2026.3", "numpy<3"]
)
def test_other_packages_and_constraints_are_kept(dependency):
    assert not is_app_dependency(dependency)


def test_only_visible_entries_change():
    entries = [
        {"dependencies": ["rdkit", "matplotlib"]},
        {"visible": False, "dependencies": ["rdkit"]},
        {"dependencies": ["scipy"]},
        {},
    ]
    assert drop_app_dependencies(entries) == 1
    assert [entry.get("dependencies") for entry in entries] == [
        ["matplotlib"],
        ["rdkit"],
        ["scipy"],
        None,
    ]


def test_registry_lists_no_application_packages():
    registry = json.loads((ROOT / "REGISTRY/plugins.json").read_text(encoding="utf-8"))
    stale = {
        entry["id"]: entry["dependencies"]
        for entry in registry
        if entry.get("visible", True)
        and any(is_app_dependency(dep) for dep in entry.get("dependencies", []))
    }
    assert not stale
