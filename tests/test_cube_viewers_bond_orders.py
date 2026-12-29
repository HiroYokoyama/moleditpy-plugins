"""Closing a cube viewer gives the host back what it knew about the bond orders."""

from pathlib import Path
from types import SimpleNamespace
from unittest.mock import MagicMock

import pytest

from conftest import extract_function

PLUGINS = Path(__file__).resolve().parents[1] / "plugins"
FILES = [
    PLUGINS / "Cube_File_Viewer" / "cube_viewer.py",
    PLUGINS / "Cube_File_Viewer_Advanced" / "cube_viewer_advanced.py",
    PLUGINS / "Mapped_Cube_Viewer" / "mapped_cube_viewer.py",
]


@pytest.mark.parametrize("path", FILES, ids=lambda path: path.stem)
@pytest.mark.parametrize("before", [False, True])
def test_flag_comes_back_with_the_document(path, before):
    remember = extract_function(path, None, "remember_document")
    restore = extract_function(path, None, "restore_document")
    window = MagicMock(is_xyz_derived=before)
    window.ui_manager.enable_3d_features.side_effect = lambda _on: seen.append(
        window.is_xyz_derived
    )
    seen = []
    context = MagicMock(current_molecule=SimpleNamespace())
    context.get_main_window.return_value = window
    document = remember(context)
    window.is_xyz_derived = not before  # the cube's own structure
    restore(context, document)
    assert window.is_xyz_derived is before
    assert seen in ([], [before])  # set before the host updates its buttons
