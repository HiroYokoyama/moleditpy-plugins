"""How the cube viewers ask about, empty and restart MoleditPy's document."""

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


@pytest.fixture(params=FILES, ids=lambda path: path.stem)
def function(request):
    return lambda name: extract_function(request.param, None, name)


@pytest.mark.parametrize("answer", [False, True])
def test_the_host_asks_about_unsaved_work(function, answer):
    mw = MagicMock()
    mw.state_manager.check_unsaved_changes.return_value = answer
    assert function("confirm_new_document")(mw) is answer


def test_the_host_is_not_asked_twice(function):
    mw = MagicMock()
    function("clear_document")(mw)
    mw.edit_actions_manager.clear_all.assert_called_once_with(skip_check=True)
    mw.state_manager.check_unsaved_changes.assert_not_called()


def test_the_shown_structure_starts_a_saved_document(function):
    mw = MagicMock()
    function("start_history")(mw)
    # The reset marks the document as changed, and the title shows that mark.
    assert [call[0] for call in mw.mock_calls] == [
        "state_manager.reset_undo_stack",
        "set_has_unsaved_changes",
        "state_manager.update_window_title",
    ]
    mw.set_has_unsaved_changes.assert_called_once_with(False)


def test_a_window_without_managers_is_left_alone(function):
    mw = SimpleNamespace()
    assert function("confirm_new_document")(mw) is True
    function("clear_document")(mw)
    function("start_history")(mw)
