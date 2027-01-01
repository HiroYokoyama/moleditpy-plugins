"""
Saving an open .pmeenc through the host's own code.

The window below has the structure of MoleditPy 5: the save methods, the
unsaved-changes question, the close question, clear_all and the File menu are
the real ones, taken from the main app's source files. Only what they call for
display is a stub. A hook that no longer fits the host fails here.
"""

from __future__ import annotations

import __future__
import ast
import base64
import importlib.util
import json
import logging
import os
import stat
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import MagicMock

import pytest

from conftest import load_plugin_for_gui, mock_chemistry_imports

ENC_PATH = (
    Path(__file__).resolve().parents[1]
    / "plugins"
    / "Encrypted_Project"
    / "encrypted_project.py"
)

with mock_chemistry_imports():
    _enc = load_plugin_for_gui(ENC_PATH)

SAVE = "Save Project"
SAVE_AS = "Save Project As..."
SAVE_AS_PLAIN = "Save Project As (Not Encrypted)..."


# ---------------------------------------------------------------------------
# A readable stand-in for the cipher, so the tests need no cryptography
# ---------------------------------------------------------------------------


class _InvalidToken(Exception):
    pass


class _Cipher:
    def __init__(self, key):
        self.key = key

    def encrypt(self, data):
        return b"ENC:" + base64.b64encode(self.key + b"|" + data)

    def decrypt(self, token):
        key, _, data = base64.b64decode(token[4:]).partition(b"|")
        if key != self.key:
            raise _InvalidToken()
        return data


def _encrypted_atoms(path, password="pw"):
    """Atoms stored in a .pmeenc, read with the password."""
    blob = Path(path).read_bytes()
    _rounds, salt, token = _enc.unpack_file(blob)
    key = f"{password}:".encode() + base64.b64encode(salt)
    return json.loads(_Cipher(key).decrypt(token))["atoms"]


# ---------------------------------------------------------------------------
# The host
# ---------------------------------------------------------------------------


def _host_class(ui_dir, file_name, class_name, methods, namespace):
    """Build a class from the named methods of a host class."""
    path = ui_dir / file_name
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    source = next(
        node
        for node in tree.body
        if isinstance(node, ast.ClassDef) and node.name == class_name
    )
    source.body = [
        node
        for node in source.body
        if isinstance(node, ast.FunctionDef) and node.name in methods
    ]
    assert {node.name for node in source.body} == set(methods)
    source.bases = []
    source.decorator_list = []
    code = compile(
        ast.Module(body=[source], type_ignores=[]),
        str(path),
        "exec",
        flags=__future__.annotations.compiler_flag,
        dont_inherit=True,
    )
    exec(code, namespace)
    return namespace[class_name]


def _save_path_functions(ui_dir):
    """The host's own checks of a save path, which hosts since 5.5.0 have."""
    path = ui_dir / "save_path.py"
    if not path.exists():
        return {}
    spec = importlib.util.spec_from_file_location("_host_save_path", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return {
        name: getattr(module, name) for name in ("check_writable", "complete_save_path")
    }


class _Slots:
    """A manager of which only the signal connections of the menu are used."""

    def __getattr__(self, name):
        if name.startswith("__"):
            raise AttributeError(name)
        return lambda *args: None


@pytest.fixture
def host(qapp, app_src_path, monkeypatch):
    from PySide6.QtGui import QAction, QKeySequence
    from PySide6.QtWidgets import (
        QFileDialog,
        QInputDialog,
        QMainWindow,
        QMenu,
        QMessageBox,
        QWidget,
    )

    ui_dir = app_src_path / "moleditpy" / "ui"
    save_path_functions = _save_path_functions(ui_dir)

    def add_menu(parent, title):
        menu = QMenu(title, parent)
        parent.addMenu(menu)
        return menu

    def names():
        return dict(
            QAction=QAction,
            QKeySequence=QKeySequence,
            QFileDialog=QFileDialog,
            QMessageBox=QMessageBox,
            QMainWindow=QMainWindow,
            QWidget=QWidget,
            QApplication=SimpleNamespace(topLevelWidgets=list, instance=lambda: None),
            VERSION="5",
            MolecularData=lambda: SimpleNamespace(atoms=[]),
            add_menu=add_menu,
            json=json,
            logging=logging,
            os=os,
            stat=stat,
            tempfile=tempfile,
            **save_path_functions,
        )

    win = QMainWindow()

    def manager(file_name, class_name, methods, **attributes):
        cls = _host_class(ui_dir, file_name, class_name, methods, names())
        obj = cls.__new__(cls)
        obj.host = win
        vars(obj).update(attributes)
        return obj

    win.io_manager = manager(
        "io_logic.py",
        "IOManager",
        {
            "save_project",
            "save_project_as",
            "_write_project_json",
            "_get_default_path",
            "_get_default_basename",
        },
    )
    state_methods = {"check_unsaved_changes", "update_window_title"}
    app_state = (ui_dir / "app_state.py").read_text("utf-8")
    for name in ("reset_plugin_data", "project_written"):  # since host 5.5.0
        if f"def {name}(" in app_state:
            state_methods.add(name)
    state = win.state_manager = manager(
        "app_state.py",
        "StateManager",
        state_methods,
        data=SimpleNamespace(atoms=[]),
        has_unsaved_changes=False,
        create_json_data=lambda: {"atoms": list(state.data.atoms)},
        load_from_json_data=lambda data: setattr(
            state, "data", SimpleNamespace(atoms=list(data["atoms"]))
        ),
        reset_undo_stack=lambda: None,
    )
    win.edit_actions_manager = manager(
        "edit_actions_logic.py",
        "EditActionsManager",
        {"clear_all"},
        clear_2d_editor=lambda push_to_undo=True: setattr(
            state, "data", SimpleNamespace(atoms=[])
        ),
    )
    win.ui_manager = manager(
        "ui_manager.py",
        "UIManager",
        {"handle_close_event"},
        restore_ui_for_editing=lambda: None,
        enable_3d_features=lambda enabled: None,
    )
    win.view_3d_manager = MagicMock(current_mol=None)
    win.edit_3d_manager = MagicMock(measurement_mode=False, is_3d_edit_mode=False)
    win.compute_manager = MagicMock()
    win.initial_settings = {}
    for name in ("clear_3d_view", "set_constraints_3d", "save_state_snapshot"):
        setattr(win, name, lambda *args: None)
    win.update_status_message = lambda text: win.statusBar().showMessage(text)
    win.update_window_title = lambda: state.update_window_title()
    win.set_has_unsaved_changes = lambda value: setattr(
        state, "has_unsaved_changes", value
    )
    win.set_current_file_path = lambda path: setattr(
        win.init_manager, "current_file_path", path
    )
    win.get_current_file_path = lambda: win.init_manager.current_file_path

    # The File menu connects the real save and clear methods; every other
    # entry only needs something to connect to.
    menu_owner = SimpleNamespace(
        io_manager=_with_slots(win.io_manager),
        edit_actions_manager=win.edit_actions_manager,
    )
    _build_file_menu(ui_dir, names(), win, menu_owner)

    # Dialogs: what was asked, and the prepared answers.
    win.asked = []
    win.answers = {}
    win.save_name = ""
    win.password = "pw"
    win.confirm = None  # typed the second time, if not the same

    def ask(kind):
        def box(_parent, title, *_args):
            win.asked.append(title)
            if kind == "critical":
                return None
            return win.answers.get(title, QMessageBox.StandardButton.Cancel)

        return staticmethod(box)

    for kind in ("question", "warning", "critical", "information"):
        monkeypatch.setattr(QMessageBox, kind, ask(kind))

    def save_dialog(_parent, title, suggested="", *_args):
        win.asked.append(title)
        win.suggested = suggested
        return win.save_name, ""

    def text_dialog(_parent, title, *_args):
        win.asked.append(title)
        if title == "Confirm Password" and win.confirm is not None:
            return win.confirm.pop(0), True
        return win.password or "", win.password is not None

    monkeypatch.setattr(QFileDialog, "getSaveFileName", staticmethod(save_dialog))
    monkeypatch.setattr(QInputDialog, "getText", staticmethod(text_dialog))

    # The plugin, as the host starts it.
    monkeypatch.setattr(_enc, "Fernet", _Cipher)
    monkeypatch.setattr(_enc, "InvalidToken", _InvalidToken)
    context = MagicMock()
    context.get_main_window.return_value = win
    context.current_molecule = None
    context.refresh_ui = state.update_window_title
    plugin = win.plugin = _enc.PmeencPlugin(context)
    plugin.derive_key = lambda password, salt, rounds: (
        f"{password}:".encode() + base64.b64encode(salt)
    )
    monkeypatch.setattr(_enc, "CRYPTOGRAPHY_AVAILABLE", True)
    monkeypatch.setattr(_enc, "_host_accepts_false", lambda: True)
    plugin.initialize()
    win.plugin_manager = SimpleNamespace(
        invoke_document_reset_handlers=plugin.on_document_reset
    )
    yield win
    win.deleteLater()


def _with_slots(io_manager):
    """The real io_manager for saving, stubs for the other menu entries."""
    slots = _Slots()
    slots.save_project = io_manager.save_project
    slots.save_project_as = io_manager.save_project_as
    return slots


def _build_file_menu(ui_dir, namespace, win, menu_owner):
    """Run the host's _init_file_menu, which makes the menu entries."""
    cls = _host_class(
        ui_dir, "main_window_init.py", "MainInitManager", {"_init_file_menu"}, namespace
    )
    init = win.init_manager = cls.__new__(cls)
    init.current_file_path = None
    init.settings_dirty = False
    init.settings = {}
    init.save_settings = lambda: None
    init.scene = MagicMock()
    init.view_2d = None

    # Menu entries get the window as parent, so the host must be the window:
    # give it the stub managers while the menu is made.
    real = {name: getattr(win, name) for name in vars(menu_owner)}
    stubs = ("dialog_manager", "string_importer_manager", "export_manager")
    for name, value in vars(menu_owner).items():
        setattr(win, name, value)
    for name in stubs:
        setattr(win, name, _Slots())
    init.host = win
    init._init_file_menu(win.menuBar())
    for name, value in real.items():
        setattr(win, name, value)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _yes():
    from PySide6.QtWidgets import QMessageBox

    return QMessageBox.StandardButton.Yes


def _no():
    from PySide6.QtWidgets import QMessageBox

    return QMessageBox.StandardButton.No


def _file_actions(win):
    """Text to action of the visible save entries."""
    menu = win.menuBar().actions()[0].menu()
    return {
        action.text().replace("&", ""): action
        for action in menu.actions()
        if action.isVisible() and action.text().replace("&", "").startswith(SAVE)
    }


def _edit(win, atom):
    win.state_manager.data.atoms.append(atom)
    win.state_manager.has_unsaved_changes = True


@pytest.fixture
def open_project(host, tmp_path):
    """The host with an exported .pmeenc open that holds one atom."""
    target = tmp_path / "secret.pmeenc"
    _edit(host, "C")
    host.plugin.export_encrypted(str(target))
    assert _encrypted_atoms(target) == ["C"]
    # If anything opens the plain save dialog, it can write here.
    host.save_name = str(tmp_path / "secret.pmeprj")
    host.asked.clear()
    return host, target


# ---------------------------------------------------------------------------
# H1: every save of an open .pmeenc is encrypted
# ---------------------------------------------------------------------------


def _save_menu(win):
    _file_actions(win)[SAVE].trigger()


def _save_program(win):
    # Project Notes and others call the method.
    win.io_manager.save_project()


def _save_close(win):
    win.answers["Unsaved Changes"] = _yes()
    assert win.ui_manager.handle_close_event(None) is True


def _save_unsaved_question(win):
    # Asked by Open Project and by every import of the host.
    win.answers["Unsaved Changes"] = _yes()
    assert win.state_manager.check_unsaved_changes() is True


@pytest.mark.parametrize(
    "save", [_save_menu, _save_program, _save_close, _save_unsaved_question]
)
def test_save_writes_the_open_encrypted_file(open_project, tmp_path, save):
    win, target = open_project
    salt = _enc.unpack_file(target.read_bytes())[1]
    _edit(win, "N")
    save(win)
    assert _encrypted_atoms(target) == ["C", "N"]
    assert _enc.unpack_file(target.read_bytes())[1] == salt  # the key in use, no new password
    assert [p.name for p in tmp_path.iterdir()] == ["secret.pmeenc"]
    assert set(win.asked) <= {"Unsaved Changes"}
    assert win.state_manager.has_unsaved_changes is False
    assert win.init_manager.current_file_path == str(target)
    assert win.windowTitle().startswith("secret.pmeenc")


def test_new_with_yes_saves_encrypted_and_gives_the_menu_back(open_project, tmp_path):
    win, target = open_project
    _edit(win, "N")
    win.answers["Unsaved Changes"] = _yes()
    assert win.edit_actions_manager.clear_all() is True
    assert _encrypted_atoms(target) == ["C", "N"]
    assert [p.name for p in tmp_path.iterdir()] == ["secret.pmeenc"]
    assert win.plugin.current_key is None
    assert set(_file_actions(win)) == {SAVE, SAVE_AS}
    assert "save_project" not in vars(win.io_manager)
    assert "save_project_as" not in vars(win.io_manager)


def test_shortcut_moves_to_the_replacement(open_project):
    win, _ = open_project
    actions = _file_actions(win)
    assert set(actions) == {SAVE, SAVE_AS_PLAIN}
    assert actions[SAVE].shortcut().toString() == "Ctrl+S"
    assert actions[SAVE_AS_PLAIN].shortcut().toString() == "Ctrl+Shift+S"


def test_opened_project_saves_encrypted(open_project, tmp_path):
    win, target = open_project
    win.edit_actions_manager.clear_all()
    win.plugin.on_import(str(target))
    assert win.state_manager.data.atoms == ["C"]
    _edit(win, "O")
    win.asked.clear()
    _save_menu(win)
    assert _encrypted_atoms(target) == ["C", "O"]
    assert win.asked == []
    assert [p.name for p in tmp_path.iterdir()] == ["secret.pmeenc"]


def test_failed_encryption_keeps_the_window_open(open_project, monkeypatch):
    win, target = open_project
    _edit(win, "N")
    win.answers["Unsaved Changes"] = _yes()
    before = target.read_bytes()
    monkeypatch.setattr(_enc.os, "replace", MagicMock(side_effect=OSError("disk full")))
    assert win.ui_manager.handle_close_event(None) is False
    assert win.edit_actions_manager.clear_all() is False
    assert "Encryption Error" in win.asked
    assert win.state_manager.has_unsaved_changes is True
    assert win.state_manager.data.atoms == ["C", "N"]
    assert target.read_bytes() == before


def test_cancelled_password_keeps_the_window_open(open_project):
    win, target = open_project
    _edit(win, "N")
    win.answers["Unsaved Changes"] = _yes()
    win.plugin.current_key = None  # asks for a password again
    win.password = None
    assert win.ui_manager.handle_close_event(None) is False
    assert win.edit_actions_manager.clear_all() is False
    assert win.state_manager.has_unsaved_changes is True
    assert _encrypted_atoms(target) == ["C"]


def test_save_as_warns_and_cancel_writes_nothing(open_project, tmp_path):
    win, target = open_project
    _edit(win, "N")
    _file_actions(win)[SAVE_AS_PLAIN].trigger()
    assert win.asked == ["Save Without Encryption"]
    assert [p.name for p in tmp_path.iterdir()] == ["secret.pmeenc"]
    assert win.state_manager.has_unsaved_changes is True
    assert win.init_manager.current_file_path == str(target)


def test_save_as_can_still_write_a_plain_project(open_project, tmp_path):
    win, target = open_project
    _edit(win, "N")
    win.answers["Save Without Encryption"] = _yes()

    # Closing the file dialog changes nothing: Save still encrypts.
    win.save_name = ""
    _file_actions(win)[SAVE_AS_PLAIN].trigger()
    assert win.init_manager.current_file_path == str(target)
    _save_menu(win)
    assert _encrypted_atoms(target) == ["C", "N"]

    plain = tmp_path / "plain.pmeprj"
    win.save_name = str(plain)
    _file_actions(win)[SAVE_AS_PLAIN].trigger()
    assert json.loads(plain.read_text(encoding="utf-8")) == {"atoms": ["C", "N"]}
    assert win.init_manager.current_file_path == str(plain)
    assert win.state_manager.has_unsaved_changes is False
    # It is a normal project now, and the menu says so.
    assert set(_file_actions(win)) == {SAVE, SAVE_AS}
    assert win.plugin.current_key is None
    _edit(win, "O")
    _save_menu(win)
    assert json.loads(plain.read_text(encoding="utf-8")) == {"atoms": ["C", "N", "O"]}
    assert _encrypted_atoms(target) == ["C", "N"]


def test_missing_menu_entry_is_told_to_the_user(host, tmp_path):
    host.menuBar().clear()
    _edit(host, "C")
    host.plugin.export_encrypted(str(tmp_path / "a.pmeenc"))
    assert host.asked.count("Saving Is Not Protected") == 1
    # What could be hooked still protects the file.
    _edit(host, "N")
    host.io_manager.save_project()
    assert _encrypted_atoms(tmp_path / "a.pmeenc") == ["C", "N"]


# ---------------------------------------------------------------------------
# H2: opening a .pmeenc asks about unsaved work, and clears as the host does
# ---------------------------------------------------------------------------


def test_open_asks_and_cancel_keeps_the_document(open_project, tmp_path):
    win, target = open_project
    win.edit_actions_manager.clear_all()
    _edit(win, "Fe")
    win.asked.clear()
    assert win.plugin.on_import(str(target)) is False
    assert win.asked == ["Decryption Password", "Unsaved Changes"]
    assert win.state_manager.data.atoms == ["Fe"]
    assert win.state_manager.has_unsaved_changes is True
    assert win.init_manager.current_file_path is None


def test_open_with_no_discards_and_resets_the_plugins(open_project):
    win, target = open_project
    win.edit_actions_manager.clear_all()
    _edit(win, "Fe")
    win.answers["Unsaved Changes"] = _no()
    resets = []
    own_reset = win.plugin_manager.invoke_document_reset_handlers
    win.plugin_manager.invoke_document_reset_handlers = lambda: (
        resets.append(list(win.state_manager.data.atoms)),
        own_reset(),
    )
    win.plugin.on_import(str(target))
    # Plugin data of the previous project goes before the new one is loaded.
    assert resets == [[]]
    assert win.state_manager.data.atoms == ["C"]
    assert win.state_manager.has_unsaved_changes is False
    assert win.init_manager.current_file_path == str(target)
    assert win.plugin.current_key is not None


def test_open_with_yes_saves_the_previous_encrypted_file_first(open_project, tmp_path):
    win, first = open_project
    second = tmp_path / "second.pmeenc"
    second.write_bytes(first.read_bytes())
    _edit(win, "N")
    win.answers["Unsaved Changes"] = _yes()
    win.plugin.on_import(str(second))
    assert _encrypted_atoms(first) == ["C", "N"]
    assert _encrypted_atoms(second) == ["C"]
    assert win.state_manager.data.atoms == ["C"]
    assert win.init_manager.current_file_path == str(second)


# ---------------------------------------------------------------------------
# The document stays, but its path or the plugin instance changes
# ---------------------------------------------------------------------------


def _raw_export(win, tmp_path):
    # The host's save_raw_data makes the .pmeraw the current file.
    win.init_manager.current_file_path = str(tmp_path / "secret.pmeraw")


def _result_viewer(win, tmp_path):
    # The result analyzers show their file as the current one.
    win.init_manager.current_file_path = str(tmp_path / "result.out")


@pytest.mark.parametrize("change_path", [_raw_export, _result_viewer])
def test_save_warns_when_the_path_is_no_longer_the_encrypted_file(
    open_project, tmp_path, change_path
):
    win, target = open_project
    change_path(win, tmp_path)
    _edit(win, "N")

    _save_menu(win)
    assert win.asked == ["Save Without Encryption"]
    win.answers["Unsaved Changes"] = _yes()
    assert win.ui_manager.handle_close_event(None) is False
    assert win.edit_actions_manager.clear_all() is False
    assert [p.name for p in tmp_path.iterdir()] == ["secret.pmeenc"]

    # Agreed, but the file dialog is closed: the next save asks again.
    win.answers["Save Without Encryption"] = _yes()
    plain, win.save_name = win.save_name, ""
    _save_menu(win)
    assert win.plugin.current_key is not None

    win.save_name = plain
    win.asked.clear()
    _save_menu(win)
    assert win.asked == ["Save Without Encryption", "Save Project As"]
    assert json.loads(Path(plain).read_text(encoding="utf-8")) == {"atoms": ["C", "N"]}
    assert set(_file_actions(win)) == {SAVE, SAVE_AS}
    assert _encrypted_atoms(target) == ["C"]


def _reload(win):
    """A second instance on the same window, as the plugin manager makes it."""
    old = win.plugin
    plugin = win.plugin = _enc.PmeencPlugin(old.context)
    plugin.derive_key = old.derive_key
    plugin.initialize()
    win.plugin_manager.invoke_document_reset_handlers = plugin.on_document_reset


def _assert_one_entry_per_shortcut(win):
    # Two active entries with one shortcut would make Qt run neither.
    menu = win.menuBar().actions()[0].menu()
    active = [a for a in menu.actions() if a.isVisible() and a.isEnabled()]
    for keys in ("Ctrl+S", "Ctrl+Shift+S"):
        assert [a.shortcut().toString() for a in active].count(keys) == 1


def test_plugin_reload_keeps_the_open_file_protected(open_project):
    win, target = open_project
    _reload(win)
    _assert_one_entry_per_shortcut(win)
    _edit(win, "N")
    _save_menu(win)
    assert _encrypted_atoms(target) == ["C", "N"]
    assert win.asked == []  # the password in use was handed over


def test_key_of_a_plugin_from_before_the_header_stays_readable(open_project):
    """Updating the plugin while a file is open hands over a 100,000 round key."""
    win, target = open_project
    del win.plugin.current_rounds
    _reload(win)
    _edit(win, "N")
    _save_menu(win)
    assert _enc.unpack_file(target.read_bytes())[0] == 100_000
    assert _encrypted_atoms(target) == ["C", "N"]


def test_file_opened_after_a_reload_keeps_its_own_password(open_project, tmp_path):
    win, _ = open_project
    second = tmp_path / "second.pmeenc"
    win.password = "other"
    win.plugin.export_encrypted(str(second))
    win.password = "pw"
    win.plugin.on_import(str(tmp_path / "secret.pmeenc"))
    _reload(win)
    win.edit_actions_manager.clear_all()
    assert set(_file_actions(win)) == {SAVE, SAVE_AS}
    assert "save_project" not in vars(win.io_manager)

    win.password = "other"
    win.plugin.on_import(str(second))
    _assert_one_entry_per_shortcut(win)
    _edit(win, "N")
    _save_menu(win)
    assert _encrypted_atoms(second, "other") == ["C", "N"]


def test_path_put_back_after_a_reset_is_protected(open_project, qapp):
    """MCP Server resets the document and then restores content and path."""
    win, target = open_project
    win.edit_actions_manager.clear_all(skip_check=True)
    win.state_manager.load_from_json_data({"atoms": ["C", "N"]})
    win.init_manager.current_file_path = str(target)
    qapp.processEvents()
    win.password = "new"
    _save_menu(win)
    assert win.asked == ["Encryption Password", "Confirm Password"]
    assert _encrypted_atoms(target, "new") == ["C", "N"]


# ---------------------------------------------------------------------------
# Passwords and names of exported files
# ---------------------------------------------------------------------------


def test_a_mistyped_password_is_asked_again(host, tmp_path):
    target = tmp_path / "secret.pmeenc"
    _edit(host, "C")
    host.confirm = ["pq", "pw"]
    host.plugin.export_encrypted(str(target))
    assert host.asked == ["Encryption Password", "Confirm Password", "Error"] + [
        "Encryption Password",
        "Confirm Password",
    ]
    assert _encrypted_atoms(target) == ["C"]


def test_export_to_the_open_file_can_change_its_password(open_project):
    win, target = open_project
    win.save_name = str(target)
    win.password = "new"
    win.plugin.on_export()
    assert _encrypted_atoms(target, "new") == ["C"]
    win.asked.clear()
    _edit(win, "N")
    _save_menu(win)
    assert win.asked == []
    assert _encrypted_atoms(target, "new") == ["C", "N"]


def test_export_suggests_the_full_name_and_asks_before_replacing(open_project, tmp_path):
    win, target = open_project
    before = target.read_bytes()
    win.save_name = str(tmp_path / "secret")
    win.plugin.on_export()
    assert win.suggested == str(target)
    assert win.asked == ["Export Encrypted", "Replace File"]
    assert target.read_bytes() == before

    win.answers["Replace File"] = _yes()
    win.password = "new"
    win.plugin.on_export()
    assert _encrypted_atoms(target, "new") == ["C"]


@pytest.mark.parametrize("damage", ["format", "3d"])
def test_damaged_project_keeps_the_open_document(open_project, monkeypatch, damage):
    win, target = open_project
    data = {"atoms": ["C"], "format": "PME Project"}
    if damage == "format":
        data["format"] = "PME Template"
    else:
        checked = MagicMock(side_effect=RuntimeError("Bad pickle format"))
        for name in ("moleditpy", "moleditpy.core"):
            monkeypatch.setitem(sys.modules, name, MagicMock())
        monkeypatch.setitem(
            sys.modules,
            "moleditpy.core.project_validation",
            SimpleNamespace(validate_project_data=checked),
        )
    rounds, salt, _token = _enc.unpack_file(target.read_bytes())
    key = win.plugin.derive_key("pw", salt, rounds)
    token = _Cipher(key).encrypt(json.dumps(data).encode())
    target.write_bytes(_enc.pack_file(rounds, salt, token))
    _edit(win, "N")
    assert win.plugin.on_import(str(target)) is False
    assert win.asked == ["Decryption Password", "Decryption Error"]
    assert win.state_manager.data.atoms == ["C", "N"]
    assert win.state_manager.has_unsaved_changes is True


@pytest.mark.skipif(os.name == "nt", reason="POSIX file modes and links")
def test_save_keeps_the_file_mode_and_the_link(open_project, tmp_path):
    win, target = open_project
    target.chmod(0o640)
    link = tmp_path / "link.pmeenc"
    link.symlink_to(target)
    win.init_manager.current_file_path = str(link)
    _edit(win, "N")
    _save_menu(win)
    assert link.is_symlink()
    assert stat.S_IMODE(target.stat().st_mode) == 0o640
    assert _encrypted_atoms(target) == ["C", "N"]


def test_save_goes_to_the_file_a_link_points_to(open_project, tmp_path, monkeypatch):
    win, target = open_project
    link = str(tmp_path / "link.pmeenc")
    modes = []
    monkeypatch.setattr(_enc.os.path, "realpath", lambda path: str(target))
    monkeypatch.setattr(_enc.os, "chmod", lambda path, mode: modes.append(mode))
    win.init_manager.current_file_path = link
    _edit(win, "N")
    _save_menu(win)
    assert modes == [stat.S_IMODE(target.stat().st_mode)]
    assert not Path(link).exists()
    assert _encrypted_atoms(target) == ["C", "N"]
