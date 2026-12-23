"""
Headless GUI tests for the XYZ Editor plugin.

Covers: XYZEditorWindow.

Real PySide6 is used (QT_QPA_PLATFORM=offscreen); chemistry libs are MagicMocked.
Run via: python tests_gui/run_gui_tests.py tests_gui/test_gui_plugin_xyz_editor.py
"""

from __future__ import annotations

import contextlib
import sys
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import MagicMock

import pytest

from conftest import load_plugin_for_gui, mock_chemistry_imports

PLUGINS_DIR = Path(__file__).resolve().parents[1] / "plugins"

XYZ_EDITOR_PATH = PLUGINS_DIR / "XYZ_Editor" / "xyz_editor.py"

with mock_chemistry_imports():
    _xyz_editor = load_plugin_for_gui(XYZ_EDITOR_PATH)


# ---------------------------------------------------------------------------
# Second module instance with real numpy/rdkit/pyvista/vtk kept, so tests that
# need real molecule reconstruction (apply_changes, duplicate_atoms,
# adjust_hydrogens, _on_plotter_click, highlight_selected_atoms) exercise the
# actual code paths instead of chasing MagicMock attribute chains. Mirrors
# tests_gui/test_gui_plugin_bond_editor.py.
# ---------------------------------------------------------------------------

_np = pytest.importorskip("numpy")
_pv = pytest.importorskip("pyvista")
_vtk = pytest.importorskip("vtk")
_Chem = pytest.importorskip("rdkit.Chem")
_Point3D = pytest.importorskip("rdkit.Geometry").Point3D


@contextlib.contextmanager
def _mock_chemistry_keep_real_chem():
    keep_prefixes = ("numpy", "rdkit", "pyvista", "pyvistaqt", "vtk", "vtkmodules")
    real_mods = {
        k: v for k, v in sys.modules.items() if k.split(".")[0] in keep_prefixes
    }
    with mock_chemistry_imports():
        sys.modules.update(real_mods)
        yield


with _mock_chemistry_keep_real_chem():
    _xyzrn = load_plugin_for_gui(XYZ_EDITOR_PATH)


def _real_mol():
    """Real RDKit RWMol with a conformer: C0-C1(single)-O2(single)."""
    rw = _Chem.RWMol()
    rw.AddAtom(_Chem.Atom(6))
    rw.AddAtom(_Chem.Atom(6))
    rw.AddAtom(_Chem.Atom(8))
    rw.AddBond(0, 1, _Chem.BondType.SINGLE)
    rw.AddBond(1, 2, _Chem.BondType.SINGLE)
    conf = _Chem.Conformer(3)
    for i, (x, y, z) in enumerate([(0, 0, 0), (1.5, 0, 0), (2.5, 1.0, 0)]):
        conf.SetAtomPosition(i, _Point3D(x, y, z))
    rw.AddConformer(conf, assignId=True)
    mol = rw.GetMol()
    _Chem.SanitizeMol(mol)
    return mol


def _real_ctx(mol=None):
    ctx = MagicMock()
    ctx.get_main_window.return_value = None
    ctx.plotter = None
    ctx.current_mol = mol
    ctx.current_molecule = mol
    return ctx


def _ctx_no_mol() -> MagicMock:
    """Context with no main window and no active molecule."""
    ctx = MagicMock()
    ctx.get_main_window.return_value = None
    ctx.current_mol = None
    ctx.current_molecule = None
    return ctx


# ===========================================================================
# XYZEditorWindow  (visible plugin: "XYZ Editor")
# ===========================================================================


class TestXYZEditorWindow:
    """XYZEditorWindow with no main window and no molecule."""

    @pytest.fixture
    def win(self, qapp):
        ctx = _ctx_no_mol()
        w = _xyz_editor.XYZEditorWindow(context=ctx)
        yield w
        w.update_timer.stop()
        w.destroy()

    def test_creates_without_error(self, win):
        assert win is not None

    def test_window_title(self, win):
        assert win.windowTitle() == "XYZ Editor"

    def test_table_has_five_columns(self, win):
        assert win.table.columnCount() == 5

    def test_table_column_headers(self, win):
        headers = [
            win.table.horizontalHeaderItem(i).text() for i in range(5)
        ]
        assert headers == ["Index", "Symbol", "X", "Y", "Z"]

    def test_table_empty_with_no_molecule(self, win):
        assert win.table.rowCount() == 0

    def test_apply_button_exists(self, win):
        assert win.apply_btn.text() == "Apply to View"

    def test_save_button_exists(self, win):
        assert win.save_btn.text() == "Save as XYZ..."

    def test_add_atom_button_exists(self, win):
        assert win.add_btn.text() == "Add Atom"

    def test_timer_is_active(self, win):
        assert win.update_timer.isActive()

    def test_resize_to_expected_size(self, win):
        assert win.width() >= 400
        assert win.height() >= 300


# ===========================================================================
# Fakes with a conformer (load_molecule calls mol.GetConformer())
# ===========================================================================

from gui_test_helpers import FakeAtom, FakeMol


class _Pos:
    def __init__(self, x, y, z):
        self.x, self.y, self.z = x, y, z


class _FakeConf:
    def __init__(self, coords):
        self._coords = coords

    def GetAtomPosition(self, i):
        return _Pos(*self._coords[i])

    def GetPositions(self):
        return self._coords


class _MolWithConf(FakeMol):
    def __init__(self, atoms, bonds=(), coords=None):
        super().__init__(atoms, bonds)
        self._conf = _FakeConf(
            coords or [(float(i), 0.5, -0.5) for i in range(len(atoms))]
        )

    def GetNumConformers(self):
        return 1

    def GetConformer(self):
        return self._conf


def _win_with_mol(symbols=("C", "O", "H")):
    ctx = _ctx_no_mol()
    ctx.plotter = None
    mol = _MolWithConf([FakeAtom(i, s) for i, s in enumerate(symbols)])
    ctx.current_molecule = mol
    w = _xyz_editor.XYZEditorWindow(context=ctx)
    return w, ctx, mol


def _teardown(w):
    w.update_timer.stop()
    w.destroy()


# ===========================================================================
# Table population from a molecule
# ===========================================================================


class TestXYZEditorLoadMolecule:
    def test_rows_match_atom_count(self, qapp):
        w, ctx, mol = _win_with_mol(("C", "O", "H"))
        assert w.table.rowCount() == 3
        _teardown(w)

    def test_symbols_and_indices_in_table(self, qapp):
        w, ctx, mol = _win_with_mol(("C", "O"))
        assert w.table.item(0, 0).text() == "0"
        assert w.table.item(0, 1).text() == "C"
        assert w.table.item(1, 1).text() == "O"
        _teardown(w)

    def test_coordinates_formatted_5_decimals(self, qapp):
        w, ctx, mol = _win_with_mol(("C",))
        assert w.table.item(0, 2).text() == "0.00000"
        assert w.table.item(0, 3).text() == "0.50000"
        assert w.table.item(0, 4).text() == "-0.50000"
        _teardown(w)

    def test_index_column_not_editable(self, qapp):
        from PySide6.QtCore import Qt

        w, ctx, mol = _win_with_mol(("C",))
        flags = w.table.item(0, 0).flags()
        assert not flags & Qt.ItemFlag.ItemIsEditable
        _teardown(w)

    def test_reload_replaces_rows(self, qapp):
        w, ctx, mol = _win_with_mol(("C", "O", "H"))
        ctx.current_molecule = _MolWithConf([FakeAtom(0, "N")])
        w.load_molecule()
        assert w.table.rowCount() == 1
        assert w.table.item(0, 1).text() == "N"
        _teardown(w)

    def test_check_molecule_update_detects_new_mol(self, qapp):
        w, ctx, mol = _win_with_mol(("C",))
        ctx.current_molecule = _MolWithConf([FakeAtom(0, "S"), FakeAtom(1, "S")])
        w.check_molecule_update()
        assert w.table.rowCount() == 2
        _teardown(w)

    def test_check_molecule_update_noop_when_unchanged(self, qapp):
        w, ctx, mol = _win_with_mol(("C",))
        w.load_molecule = MagicMock()
        w.check_molecule_update()
        w.load_molecule.assert_not_called()
        _teardown(w)


# ===========================================================================
# Row editing: add / remove / select
# ===========================================================================


class TestXYZEditorRowOps:
    def test_add_atom_row_appends_placeholder(self, qapp):
        w, ctx, mol = _win_with_mol(("C",))
        w.add_atom_row()
        assert w.table.rowCount() == 2
        assert w.table.item(1, 0).text() == "+"
        assert w.table.item(1, 1).text() == "C"
        _teardown(w)

    def test_selected_atom_indices_skips_placeholder_rows(self, qapp):
        w, ctx, mol = _win_with_mol(("C", "O"))
        w.add_atom_row()
        w.table.selectAll()
        assert w._selected_atom_indices() == {0, 1}
        _teardown(w)

    def test_selected_atom_indices_empty_without_selection(self, qapp):
        w, ctx, mol = _win_with_mol(("C", "O"))
        assert w._selected_atom_indices() == set()
        _teardown(w)

    def test_unselect_all_clears_selection(self, qapp):
        w, ctx, mol = _win_with_mol(("C", "O"))
        w.table.selectAll()
        assert w.table.selectedIndexes()
        w.unselect_all()
        assert not w.table.selectedIndexes()
        _teardown(w)

    def test_delete_without_selection_warns(self, qapp):
        w, ctx, mol = _win_with_mol(("C", "O"))
        w.apply_changes = MagicMock()
        w.delete_selected_atoms()
        ctx.show_status_message.assert_called_with("No atoms selected to delete.")
        w.apply_changes.assert_not_called()
        _teardown(w)

    def test_delete_with_selection_removes_and_applies(self, qapp):
        w, ctx, mol = _win_with_mol(("C", "O"))
        w.apply_changes = MagicMock()
        w.table.selectRow(0)
        w.delete_selected_atoms()
        assert w.table.rowCount() == 1
        w.apply_changes.assert_called_once()
        _teardown(w)


# ===========================================================================
# Duplicate / Adjust-H guard paths (recent features)
# ===========================================================================


class TestXYZEditorDuplicateGuards:
    def test_duplicate_without_molecule_warns(self, qapp):
        ctx = _ctx_no_mol()
        ctx.plotter = None
        w = _xyz_editor.XYZEditorWindow(context=ctx)
        w.duplicate_atoms()
        ctx.show_status_message.assert_called_with("No molecule to duplicate.")
        _teardown(w)

    def test_duplicate_with_unapplied_selection_warns(self, qapp):
        w, ctx, mol = _win_with_mol(("C",))
        w.add_atom_row()
        w.table.clearSelection()
        w.table.selectRow(1)  # only the unapplied '+' row
        w.duplicate_atoms()
        ctx.show_status_message.assert_called_with(
            "Selected rows are not applied yet — press Apply first."
        )
        _teardown(w)

    def test_adjust_h_without_molecule_warns(self, qapp):
        ctx = _ctx_no_mol()
        ctx.plotter = None
        w = _xyz_editor.XYZEditorWindow(context=ctx)
        w.adjust_hydrogens()
        ctx.show_status_message.assert_called_with(
            "No molecule to adjust hydrogens on."
        )
        _teardown(w)

    def test_adjust_h_with_unapplied_selection_warns(self, qapp):
        w, ctx, mol = _win_with_mol(("C",))
        w.add_atom_row()
        w.table.clearSelection()
        w.table.selectRow(1)
        w.adjust_hydrogens()
        ctx.show_status_message.assert_called_with(
            "Selected rows are not applied yet — press Apply first."
        )
        _teardown(w)


# ===========================================================================
# XYZ generation / clipboard / save
# ===========================================================================


class TestXYZEditorExport:
    def test_generate_xyz_content_layout(self, qapp):
        w, ctx, mol = _win_with_mol(("C", "O"))
        lines = w._generate_xyz_content()
        assert lines[0] == "2"
        assert lines[1] == "Generated by MoleditPy XYZ Editor"
        assert lines[2].split() == ["C", "0.00000", "0.50000", "-0.50000"]
        assert len(lines) == 4
        _teardown(w)

    def test_copy_to_clipboard_sets_text(self, qapp):
        from PySide6.QtGui import QGuiApplication

        w, ctx, mol = _win_with_mol(("C",))
        w.copy_to_clipboard()
        text = QGuiApplication.clipboard().text()
        assert text.startswith("1\nGenerated by MoleditPy XYZ Editor")
        ctx.show_status_message.assert_called_with("XYZ data copied to clipboard.")
        _teardown(w)

    def test_save_as_xyz_cancel_writes_nothing(self, qapp, tmp_path, monkeypatch):
        w, ctx, mol = _win_with_mol(("C",))
        monkeypatch.setattr(
            _xyz_editor.QFileDialog,
            "getSaveFileName",
            staticmethod(lambda *a, **k: ("", "")),
        )
        w.save_as_xyz()
        assert list(tmp_path.iterdir()) == []
        _teardown(w)

    def test_save_as_xyz_appends_extension_and_writes(self, qapp, tmp_path, monkeypatch):
        w, ctx, mol = _win_with_mol(("C",))
        target = tmp_path / "out"
        monkeypatch.setattr(
            _xyz_editor.QFileDialog,
            "getSaveFileName",
            staticmethod(lambda *a, **k: (str(target), "")),
        )
        w.save_as_xyz()
        written = tmp_path / "out.xyz"
        assert written.exists()
        assert written.read_text(encoding="utf-8").startswith("1\n")
        _teardown(w)


# ===========================================================================
# Close behavior — timer stop + window-registry unregister (reopen fix)
# ===========================================================================


class TestXYZEditorClose:
    def test_close_stops_timer(self, qapp):
        w, ctx, mol = _win_with_mol(("C",))
        assert w.update_timer.isActive()
        w.close()
        assert not w.update_timer.isActive()
        w.destroy()

    def test_close_unregisters_main_panel(self, qapp):
        w, ctx, mol = _win_with_mol(("C",))
        w.close()
        ctx.register_window.assert_called_with("main_panel", None)
        w.destroy()

    def test_close_removes_selection_actor(self, qapp):
        w, ctx, mol = _win_with_mol(("C",))
        plotter = MagicMock()
        ctx.plotter = plotter
        w.close()
        plotter.remove_actor.assert_called_with("xyz_selection")
        plotter.render.assert_called()
        w.destroy()


# ===========================================================================
# initialize() — menu, persistence, document reset
# ===========================================================================


class TestXYZEditorInitialize:
    def _init_ctx(self):
        ctx = _ctx_no_mol()
        ctx.get_window.return_value = None
        handlers = {}
        ctx.register_save_handler.side_effect = lambda fn: handlers.setdefault(
            "save", fn
        )
        ctx.register_load_handler.side_effect = lambda fn: handlers.setdefault(
            "load", fn
        )
        ctx.register_document_reset_handler.side_effect = (
            lambda fn: handlers.setdefault("reset", fn)
        )
        _xyz_editor.initialize(ctx)
        return ctx, handlers

    def test_registers_menu_action(self, qapp):
        ctx, handlers = self._init_ctx()
        path = ctx.add_menu_action.call_args[0][0]
        assert path == "3D Edit/XYZ Editor..."

    def test_registers_all_handlers(self, qapp):
        ctx, handlers = self._init_ctx()
        assert set(handlers) == {"save", "load", "reset"}

    def test_save_state_empty_without_molecule(self, qapp):
        ctx, handlers = self._init_ctx()
        ctx.current_molecule = None
        assert handlers["save"]() == {}

    def test_save_state_collects_custom_labels(self, qapp):
        class _Labelled(FakeAtom):
            def HasProp(self, name):
                return name == "custom_symbol"

            def GetProp(self, name):
                return "Xx"

        ctx, handlers = self._init_ctx()
        ctx.current_molecule = _MolWithConf([_Labelled(0, "C"), FakeAtom(1, "O")])
        assert handlers["save"]() == {"custom_labels": {0: "Xx"}}

    def test_load_state_ignores_non_dict_labels(self, qapp):
        ctx, handlers = self._init_ctx()
        ctx.current_molecule = _MolWithConf([FakeAtom(0, "C")])
        handlers["load"]({"custom_labels": ["not", "a", "dict"]})  # must not raise

    def test_document_reset_reloads_open_window(self, qapp):
        ctx, handlers = self._init_ctx()
        win = MagicMock()
        ctx.get_window.return_value = win
        handlers["reset"]()
        win.load_molecule.assert_called_once()

    def test_show_editor_reuses_existing_window(self, qapp):
        ctx, handlers = self._init_ctx()
        win = MagicMock()
        ctx.get_window.return_value = win
        show_editor = ctx.add_menu_action.call_args[0][1]
        show_editor()
        win.show.assert_called_once()
        win.raise_.assert_called_once()
        win.activateWindow.assert_called_once()
        win.load_molecule.assert_called_once()

    def test_show_editor_creates_new_window_when_none_open(self, qapp):
        ctx, handlers = self._init_ctx()
        ctx.get_window.return_value = None
        show_editor = ctx.add_menu_action.call_args[0][1]
        show_editor()
        new_win = ctx.register_window.call_args[0][1]
        assert new_win is not None
        new_win.update_timer.stop()
        new_win.destroy()

    def test_load_state_defer_singleshot_exception_silenced(self, qapp, monkeypatch):
        ctx, handlers = self._init_ctx()
        ctx.current_molecule = _MolWithConf([FakeAtom(0, "C")])
        monkeypatch.setattr(
            _xyz_editor.QTimer, "singleShot", MagicMock(side_effect=RuntimeError("boom"))
        )
        handlers["load"]({"custom_labels": {"0": "C13"}})  # must not raise


# ===========================================================================
# run(mw) legacy entry point
# ===========================================================================


class TestXYZEditorRun:
    def test_run_without_context_is_noop(self, qapp):
        _xyz_editor.PLUGIN_CONTEXT = None
        _xyz_editor.run(MagicMock())  # must not raise

    def test_run_unwraps_host_and_creates_window(self, qapp):
        ctx = _ctx_no_mol()
        ctx.get_window.return_value = None
        _xyz_editor.PLUGIN_CONTEXT = ctx
        mw = MagicMock()
        mw.host = MagicMock()
        _xyz_editor.run(mw)
        new_win = ctx.register_window.call_args_list[-1][0][1]
        assert new_win is not None
        assert new_win.isVisible()
        new_win.update_timer.stop()
        new_win.destroy()

    def test_run_reuses_existing_window(self, qapp):
        ctx = _ctx_no_mol()
        win = MagicMock()
        ctx.get_window.return_value = win
        _xyz_editor.PLUGIN_CONTEXT = ctx
        _xyz_editor.run(MagicMock())
        win.show.assert_called_once()
        win.raise_.assert_called_once()
        win.activateWindow.assert_called_once()


# ===========================================================================
# _ClickFilter — real QMouseEvent objects
# ===========================================================================


class TestXYZClickFilterRealEvents:
    def _events(self, press_xy, release_xy):
        from PySide6.QtCore import QEvent, QPointF, Qt
        from PySide6.QtGui import QMouseEvent

        press = QMouseEvent(
            QEvent.Type.MouseButtonPress,
            QPointF(*press_xy),
            QPointF(*press_xy),
            Qt.MouseButton.LeftButton,
            Qt.MouseButton.LeftButton,
            Qt.KeyboardModifier.NoModifier,
        )
        release = QMouseEvent(
            QEvent.Type.MouseButtonRelease,
            QPointF(*release_xy),
            QPointF(*release_xy),
            Qt.MouseButton.LeftButton,
            Qt.MouseButton.NoButton,
            Qt.KeyboardModifier.NoModifier,
        )
        return press, release

    def test_click_within_threshold_invokes_callback(self, qapp):
        calls = []
        f = _xyz_editor._ClickFilter(lambda x, y, obj, mods: calls.append((x, y)))
        press, release = self._events((10, 10), (12, 13))
        obj = MagicMock()
        f.eventFilter(obj, press)
        f.eventFilter(obj, release)
        assert calls == [(12, 13)]

    def test_drag_beyond_threshold_ignored(self, qapp):
        calls = []
        f = _xyz_editor._ClickFilter(lambda x, y, obj, mods: calls.append((x, y)))
        press, release = self._events((10, 10), (30, 30))
        f.eventFilter(MagicMock(), press)
        f.eventFilter(MagicMock(), release)
        assert calls == []

    def test_never_consumes_events(self, qapp):
        f = _xyz_editor._ClickFilter(lambda *a: None)
        press, release = self._events((0, 0), (0, 0))
        assert f.eventFilter(MagicMock(), press) is False
        assert f.eventFilter(MagicMock(), release) is False

    def test_release_without_press_ignored(self, qapp):
        calls = []
        f = _xyz_editor._ClickFilter(lambda x, y, obj, mods: calls.append((x, y)))
        _, release = self._events((0, 0), (5, 5))
        f.eventFilter(MagicMock(), release)
        assert calls == []


# ===========================================================================
# Plotter-picking install/remove — real interactor, exception branches
# ===========================================================================


class TestXYZPlotterPickingRealInteractor:
    def test_enable_installs_and_disable_removes(self, qapp):
        interactor = MagicMock()
        plotter = MagicMock()
        plotter.interactor = interactor
        ctx = _real_ctx(mol=None)
        ctx.plotter = plotter
        w = _xyzrn.XYZEditorWindow(context=ctx)
        assert w._click_filter is not None
        filt = w._click_filter
        interactor.installEventFilter.assert_called_once_with(filt)
        w.close()
        interactor.removeEventFilter.assert_called_once_with(filt)
        assert w._click_filter is None
        w.destroy()

    def test_enable_noop_when_interactor_is_none(self, qapp):
        plotter = MagicMock()
        plotter.interactor = None
        ctx = _real_ctx(mol=None)
        ctx.plotter = plotter
        w = _xyzrn.XYZEditorWindow(context=ctx)
        assert w._click_filter is None
        w.close()
        w.destroy()

    def test_enable_exception_silenced(self, qapp):
        plotter = MagicMock()
        type(plotter).interactor = property(lambda self: (_ for _ in ()).throw(RuntimeError("boom")))
        ctx = _real_ctx(mol=None)
        ctx.plotter = plotter
        w = _xyzrn.XYZEditorWindow(context=ctx)  # must not raise
        assert w._click_filter is None
        w.close()
        w.destroy()

    def test_disable_exception_silenced(self, qapp):
        ctx = _real_ctx(mol=None)
        ctx.plotter = None
        w = _xyzrn.XYZEditorWindow(context=ctx)
        w._click_filter = MagicMock()
        # context.plotter access itself won't raise (MagicMock ctx), but
        # removeEventFilter on a bogus interactor will.
        bad_plotter = MagicMock()
        bad_plotter.interactor.removeEventFilter.side_effect = RuntimeError("boom")
        w.context.plotter = bad_plotter
        w._disable_plotter_picking()  # must not raise
        assert w._click_filter is None
        w.destroy()


# ===========================================================================
# _on_plotter_click — real molecule + fragment/row-map/select_rows helpers
# ===========================================================================


class _FakePicker:
    def __init__(self, actor=None, pos=(0.0, 0.0, 0.0)):
        self._actor = actor
        self._pos = pos

    def SetTolerance(self, tol):
        pass

    def Pick(self, x, y, z, renderer):
        pass

    def GetActor(self):
        return self._actor

    def GetPickPosition(self):
        return self._pos


class TestXYZOnPlotterClick:
    @pytest.fixture
    def win(self, qapp):
        ctx = _real_ctx(mol=_real_mol())
        ctx.plotter = MagicMock()
        w = _xyzrn.XYZEditorWindow(context=ctx)
        mw = MagicMock()
        mw.view_3d_manager = MagicMock()
        ctx.get_main_window.return_value = mw
        yield w
        w.update_timer.stop()
        w.destroy()

    def _widget(self):
        from PySide6.QtWidgets import QWidget

        widget = QWidget()
        widget.resize(400, 300)
        return widget

    def test_no_molecule_returns_early(self, win, monkeypatch):
        widget = self._widget()
        win.context.current_mol = None
        monkeypatch.setattr(_vtk, "vtkCellPicker", lambda: _FakePicker(actor="x"))
        win._on_plotter_click(10, 10, widget, None)  # must not raise

    def test_no_view3d_manager_returns_early(self, win, monkeypatch):
        widget = self._widget()
        win.context.get_main_window.return_value.view_3d_manager = None
        monkeypatch.setattr(_vtk, "vtkCellPicker", lambda: _FakePicker(actor="x"))
        win._on_plotter_click(10, 10, widget, None)  # must not raise

    def test_wrong_actor_returns_early(self, win, monkeypatch):
        widget = self._widget()
        win.context.get_main_window.return_value.view_3d_manager.atom_actor = "atom-actor"
        monkeypatch.setattr(
            _vtk, "vtkCellPicker", lambda: _FakePicker(actor="other-actor")
        )
        win._on_plotter_click(10, 10, widget, None)
        assert len(win.table.selectedIndexes()) == 0

    def test_click_selects_nearest_atom(self, win, monkeypatch):
        from PySide6.QtCore import Qt

        widget = self._widget()
        atom_actor = win.context.get_main_window().view_3d_manager.atom_actor
        monkeypatch.setattr(
            _vtk,
            "vtkCellPicker",
            lambda: _FakePicker(actor=atom_actor, pos=(1.5, 0.0, 0.0)),
        )
        win._on_plotter_click(10, 10, widget, Qt.KeyboardModifier.NoModifier)
        rows = {i.row() for i in win.table.selectedIndexes()}
        assert rows == {1}

    def test_ctrl_click_adds_fragment_selection_whole_mol_mode(self, win, monkeypatch):
        from PySide6.QtCore import Qt

        widget = self._widget()
        win.whole_mol_cb.setChecked(True)
        atom_actor = win.context.get_main_window().view_3d_manager.atom_actor
        monkeypatch.setattr(
            _vtk,
            "vtkCellPicker",
            lambda: _FakePicker(actor=atom_actor, pos=(0.0, 0.0, 0.0)),
        )
        win._on_plotter_click(10, 10, widget, Qt.KeyboardModifier.NoModifier)
        rows = {i.row() for i in win.table.selectedIndexes()}
        assert rows == {0, 1, 2}  # whole connected fragment


class TestXYZFragmentHelpersRealChem:
    @pytest.fixture
    def win(self, qapp):
        ctx = _real_ctx(mol=_real_mol())
        w = _xyzrn.XYZEditorWindow(context=ctx)
        yield w
        w.update_timer.stop()
        w.destroy()

    def test_fragment_atom_indices_whole_molecule(self, win):
        mol = win.context.current_molecule
        assert win._fragment_atom_indices(mol, 0) == {0, 1, 2}

    def test_atom_index_to_row_map(self, win):
        assert win._atom_index_to_row_map() == {0: 0, 1: 1, 2: 2}

    def test_select_rows_ctrl_toggle(self, win):
        win._select_rows({0, 1}, False, 0)
        rows = {i.row() for i in win.table.selectedIndexes()}
        assert rows == {0, 1}
        win._select_rows({0}, True, 0)  # ctrl-click already-selected row -> deselect
        rows = {i.row() for i in win.table.selectedIndexes()}
        assert rows == {1}


# ===========================================================================
# closeEvent / get_mol_signature / check_molecule_update exception branches
# ===========================================================================


class TestXYZExceptionBranches:
    def test_close_event_timer_stop_exception_silenced(self, qapp):
        ctx = _ctx_no_mol()
        w = _xyz_editor.XYZEditorWindow(context=ctx)
        bad_timer = MagicMock()
        bad_timer.isActive.side_effect = RuntimeError("boom")
        w.update_timer = bad_timer
        w.close()  # must not raise
        w.destroy()

    def test_get_mol_signature_exception_returns_none(self, qapp):
        ctx = _ctx_no_mol()
        w = _xyz_editor.XYZEditorWindow(context=ctx)
        bad_mol = MagicMock()
        bad_mol.GetNumAtoms.side_effect = RuntimeError("boom")
        assert w.get_mol_signature(bad_mol) is None
        w.update_timer.stop()
        w.destroy()

    def test_check_molecule_update_exception_silenced(self, qapp):
        ctx = _ctx_no_mol()
        w = _xyz_editor.XYZEditorWindow(context=ctx)
        type(ctx).current_molecule = property(
            lambda self: (_ for _ in ()).throw(RuntimeError("boom"))
        )
        w.check_molecule_update()  # must not raise
        w.update_timer.stop()
        w.destroy()
        del type(ctx).current_molecule


# ===========================================================================
# load_molecule: dummyLabel fallback
# ===========================================================================


class TestXYZLoadMoleculeDummyLabel:
    def test_dummy_label_used_when_no_custom_symbol(self, qapp):
        class _DummyAtom(FakeAtom):
            def HasProp(self, name):
                return name == "dummyLabel"

            def GetProp(self, name):
                return "Xx"

        w, ctx, mol = _win_with_mol(("C",))
        ctx.current_molecule = _MolWithConf([_DummyAtom(0, "C")])
        w.load_molecule()
        assert w.table.item(0, 1).text() == "Xx"
        _teardown(w)


# ===========================================================================
# remove_selected_rows: no-selection guard + noncontiguous batches
# ===========================================================================


class TestXYZRemoveSelectedRowsReal:
    def test_no_selection_is_noop(self, qapp):
        w, ctx, mol = _win_with_mol(("C", "O"))
        w.remove_selected_rows()
        assert w.table.rowCount() == 2
        _teardown(w)

    def test_noncontiguous_rows_removed(self, qapp):
        from PySide6.QtWidgets import QTableWidgetSelectionRange

        w, ctx, mol = _win_with_mol(("C", "O", "N", "H"))
        last_col = w.table.columnCount() - 1
        w.table.setRangeSelected(
            QTableWidgetSelectionRange(0, 0, 0, last_col), True
        )
        w.table.setRangeSelected(
            QTableWidgetSelectionRange(2, 0, 2, last_col), True
        )
        w.remove_selected_rows()
        assert w.table.rowCount() == 2
        remaining = {w.table.item(r, 1).text() for r in range(w.table.rowCount())}
        assert remaining == {"O", "H"}
        _teardown(w)


class TestXYZSelectedAtomIndicesInvalidText:
    def test_non_integer_index_skipped(self, qapp):
        w, ctx, mol = _win_with_mol(("C",))
        w.table.item(0, 0).setText("not_an_int")
        w.table.selectRow(0)
        assert w._selected_atom_indices() == set()
        _teardown(w)


# ===========================================================================
# duplicate_atoms / adjust_hydrogens / apply_changes — real RDKit flows
# ===========================================================================


class TestXYZDuplicateAtomsRealChem:
    @pytest.fixture
    def win(self, qapp):
        ctx = _real_ctx(mol=_real_mol())
        w = _xyzrn.XYZEditorWindow(context=ctx)
        yield w
        w.update_timer.stop()
        w.destroy()

    def test_duplicate_whole_molecule(self, win):
        win.duplicate_atoms()
        new_mol = win.context.current_molecule
        assert new_mol.GetNumAtoms() == 6
        win.context.push_undo_checkpoint.assert_called_once()
        msg = win.context.show_status_message.call_args[0][0]
        assert "Duplicated 3 atom" in msg

    def test_duplicate_selected_subset(self, win):
        from PySide6.QtWidgets import QTableWidgetSelectionRange

        last_col = win.table.columnCount() - 1
        win.table.setRangeSelected(
            QTableWidgetSelectionRange(0, 0, 1, last_col), True
        )
        win.duplicate_atoms()
        new_mol = win.context.current_molecule
        assert new_mol.GetNumAtoms() == 5

    def test_duplicate_custom_offset(self, win):
        for spin, val in zip(win.dup_offset, (2.0, 0.0, 0.0)):
            spin.setValue(val)
        win.duplicate_atoms()
        new_mol = win.context.current_molecule
        conf = new_mol.GetConformer()
        p = conf.GetAtomPosition(3)
        assert p.x == pytest.approx(2.0)

    def test_duplicate_exception_shows_critical(self, win, monkeypatch):
        from PySide6.QtWidgets import QMessageBox

        calls = []
        monkeypatch.setattr(
            QMessageBox, "critical", lambda *a, **k: calls.append(a) or None
        )
        monkeypatch.setattr(
            _xyzrn.Chem, "RWMol", MagicMock(side_effect=RuntimeError("boom"))
        )
        win.duplicate_atoms()
        assert calls
        assert "Failed to duplicate" in calls[0][2]


class TestXYZAdjustHydrogensRealChem:
    @pytest.fixture
    def win(self, qapp):
        ctx = _real_ctx(mol=_real_mol())
        w = _xyzrn.XYZEditorWindow(context=ctx)
        yield w
        w.update_timer.stop()
        w.destroy()

    def test_add_missing_hydrogens_whole_molecule(self, win):
        win.adjust_hydrogens()
        new_mol = win.context.current_molecule
        assert new_mol.GetNumAtoms() > 3
        win.context.push_undo_checkpoint.assert_called_once()

    def test_selection_passes_only_on_atoms(self, win):
        win.table.selectRow(0)
        win.adjust_hydrogens()
        new_mol = win.context.current_molecule
        assert new_mol.GetNumAtoms() > 3

    def test_exception_shows_critical(self, win, monkeypatch):
        from PySide6.QtWidgets import QMessageBox

        calls = []
        monkeypatch.setattr(
            QMessageBox, "critical", lambda *a, **k: calls.append(a) or None
        )
        monkeypatch.setattr(
            _xyzrn.Chem, "RWMol", MagicMock(side_effect=RuntimeError("boom"))
        )
        win.adjust_hydrogens()
        assert calls
        assert "Failed to adjust hydrogens" in calls[0][2]

    def test_excess_hydrogen_removed(self, win):
        # Build a methane-like overvalent carbon with 5 H's, then adjust down to 4.
        rw = _Chem.RWMol()
        c = rw.AddAtom(_Chem.Atom(6))
        h_idxs = [rw.AddAtom(_Chem.Atom(1)) for _ in range(5)]
        for h in h_idxs:
            rw.AddBond(c, h, _Chem.BondType.SINGLE)
        conf = _Chem.Conformer(6)
        coords = [(0, 0, 0)] + [(1.0, i * 0.5, 0.0) for i in range(5)]
        for i, (x, y, z) in enumerate(coords):
            conf.SetAtomPosition(i, _Point3D(x, y, z))
        rw.AddConformer(conf, assignId=True)
        rw.UpdatePropertyCache(strict=False)
        mol = rw.GetMol()
        win.context.current_molecule = mol
        win.adjust_hydrogens()
        new_mol = win.context.current_molecule
        assert new_mol.GetNumAtoms() == 5


    def test_bond_deleted_radical_gets_its_hydrogen_back(self, win):
        """Deleting a C-H bond, then Adjust Hydrogens, must give benzene again.

        Before, the carbon was a NoImplicit radical, AddHs added nothing and
        the editor reported 'already consistent'.
        """
        mol = _benzene_with_deleted_ch_bonds(0)
        assert _radicals(mol) == [0]
        win.context.current_molecule = mol
        win.adjust_hydrogens()
        new_mol = win.context.current_molecule
        assert new_mol is not mol
        assert _Chem.MolToSmiles(_Chem.RemoveHs(new_mol)) == "c1ccccc1"
        assert _radicals(new_mol) == []
        # The detached H was dropped and replaced, not duplicated on top of it.
        assert new_mol.GetNumAtoms() == 12
        assert len(_Chem.GetMolFrags(new_mol)) == 1
        msg = win.context.show_status_message.call_args[0][0]
        assert "+1" in msg and "-1" in msg

    def test_bond_deleted_radical_outside_selection_is_left_alone(self, win):
        mol = _benzene_with_deleted_ch_bonds(0, 3)
        win.context.current_molecule = mol
        win.load_molecule()
        win.table.selectRow(0)
        win.adjust_hydrogens()
        new_mol = win.context.current_molecule
        assert new_mol.GetNumAtoms() == mol.GetNumAtoms()  # +1 on C0, -1 detached H
        assert _radicals(new_mol) != []
        assert new_mol.GetAtomWithIdx(0).GetNumRadicalElectrons() == 0
        assert new_mol.GetAtomWithIdx(3).GetNumRadicalElectrons() == 1

    def test_distant_lone_hydrogen_is_kept(self, win):
        rw = _Chem.RWMol(_Chem.MolFromSmiles("C"))
        rw.AddAtom(_Chem.Atom(1))
        conf = _Chem.Conformer(2)
        conf.SetAtomPosition(1, _Point3D(5.0, 0.0, 0.0))
        rw.AddConformer(conf, assignId=True)
        _Chem.SanitizeMol(rw)
        lone = _xyzrn.detached_hydrogen_indices(rw, range(rw.GetNumAtoms()))
        assert lone == []
        conf.SetAtomPosition(1, _Point3D(1.1, 0.0, 0.0))
        rw.GetConformer().SetAtomPosition(1, _Point3D(1.1, 0.0, 0.0))
        assert _xyzrn.detached_hydrogen_indices(rw, [0]) == [1]
        assert _xyzrn.detached_hydrogen_indices(rw, [1]) == []


def _benzene_with_deleted_ch_bonds(*ring_atoms):
    """Benzene read from XYZ (every atom NoImplicit), with C-H bonds deleted.

    That is what deleting a C-H bond in the Bond/XYZ Editor leaves: radical
    ring carbons and their detached hydrogens still in place.
    """
    from rdkit.Chem import AllChem, rdDetermineBonds

    benzene = _Chem.AddHs(_Chem.MolFromSmiles("c1ccccc1"))
    AllChem.EmbedMolecule(benzene, randomSeed=7)
    mol = _Chem.MolFromXYZBlock(_Chem.MolToXYZBlock(benzene))
    rdDetermineBonds.DetermineBonds(mol, charge=0)
    rw = _Chem.RWMol(mol)
    for c in ring_atoms:
        h = next(n.GetIdx() for n in rw.GetAtomWithIdx(c).GetNeighbors()
                 if n.GetAtomicNum() == 1)
        rw.RemoveBond(c, h)
    _Chem.SanitizeMol(rw)
    return rw.GetMol()


def _radicals(mol):
    """Heavy atoms carrying radical electrons (a detached lone H is one too)."""
    return [
        a.GetIdx()
        for a in mol.GetAtoms()
        if a.GetAtomicNum() > 1 and a.GetNumRadicalElectrons()
    ]


class TestXYZApplyChangesRealChem:
    @pytest.fixture
    def win(self, qapp):
        ctx = _real_ctx(mol=_real_mol())
        w = _xyzrn.XYZEditorWindow(context=ctx)
        yield w
        w.update_timer.stop()
        w.destroy()

    def test_edit_coordinate_and_apply(self, win):
        win.table.blockSignals(True)
        win.table.item(0, 2).setText("5.0")
        win.table.blockSignals(False)
        win.apply_changes()
        new_mol = win.context.current_molecule
        conf = new_mol.GetConformer()
        assert conf.GetAtomPosition(0).x == pytest.approx(5.0)
        win.context.push_undo_checkpoint.assert_called_once()

    def test_unrecognized_symbol_becomes_dummy(self, win):
        win.table.blockSignals(True)
        win.table.item(0, 1).setText("Xx")
        win.table.blockSignals(False)
        win.apply_changes()
        new_mol = win.context.current_molecule
        assert new_mol.GetAtomWithIdx(0).HasProp("custom_symbol")

    def test_prefix_match_ghost_suffix(self, win):
        win.table.blockSignals(True)
        win.table.item(0, 1).setText("Ag*")
        win.table.blockSignals(False)
        win.apply_changes()
        new_mol = win.context.current_molecule
        assert new_mol.GetAtomWithIdx(0).GetAtomicNum() == 47
        assert new_mol.GetAtomWithIdx(0).GetProp("custom_symbol") == "Ag*"

    def test_malformed_coordinate_aborts(self, win):
        win.table.blockSignals(True)
        win.table.item(0, 2).setText("abc")
        win.table.blockSignals(False)
        before = win.context.current_molecule
        win.apply_changes()
        assert win.context.current_molecule is before
        win.context.push_undo_checkpoint.assert_not_called()

    def test_bonds_preserved_for_surviving_atoms(self, win):
        win.apply_changes()
        new_mol = win.context.current_molecule
        assert new_mol.GetBondBetweenAtoms(0, 1) is not None
        assert new_mol.GetBondBetweenAtoms(1, 2) is not None

    def test_apply_after_row_removed_drops_bond(self, win):
        win.table.selectRow(2)
        win.remove_selected_rows()
        win.apply_changes()
        new_mol = win.context.current_molecule
        assert new_mol.GetNumAtoms() == 2

    def test_no_molecule_still_builds_from_table(self, qapp):
        ctx = _real_ctx(mol=None)
        w = _xyzrn.XYZEditorWindow(context=ctx)
        w.add_atom_row()
        w.apply_changes()
        new_mol = w.context.current_molecule
        assert new_mol.GetNumAtoms() == 1
        w.update_timer.stop()
        w.destroy()

    def test_exception_shows_critical(self, win, monkeypatch):
        from PySide6.QtWidgets import QMessageBox

        calls = []
        monkeypatch.setattr(
            QMessageBox, "critical", lambda *a, **k: calls.append(a) or None
        )
        # Conformer() is inside apply_changes' try block (RWMol() itself is
        # constructed before the try, so patching it would raise uncaught).
        monkeypatch.setattr(
            _xyzrn.Chem, "Conformer", MagicMock(side_effect=RuntimeError("boom"))
        )
        win.apply_changes()
        assert calls
        assert "Failed to apply changes" in calls[0][2]


# ===========================================================================
# highlight_selected_atoms — real pyvista PolyData/glyph path
# ===========================================================================


class TestXYZHighlightSelectedAtomsRealChem:
    @pytest.fixture
    def win(self, qapp):
        ctx = _real_ctx(mol=_real_mol())
        ctx.plotter = MagicMock()
        w = _xyzrn.XYZEditorWindow(context=ctx)
        yield w
        w.update_timer.stop()
        w.destroy()

    def test_no_selection_removes_actor(self, win):
        win.table.clearSelection()
        win.highlight_selected_atoms()
        win.context.plotter.remove_actor.assert_called_with("xyz_selection")
        win.context.plotter.render.assert_called()

    def test_selection_adds_sphere_mesh(self, win):
        win.table.selectRow(0)  # itemSelectionChanged already ran highlight once
        win.context.plotter.reset_mock()
        win.highlight_selected_atoms()
        win.context.plotter.add_mesh.assert_called_once()
        kwargs = win.context.plotter.add_mesh.call_args[1]
        assert kwargs["name"] == "xyz_selection"

    def test_unknown_symbol_uses_default_radius(self, win):
        win.table.item(0, 1).setText("Xx")
        win.table.selectRow(0)
        win.context.plotter.reset_mock()
        win.highlight_selected_atoms()  # must not raise
        win.context.plotter.add_mesh.assert_called_once()

    def test_malformed_row_skipped_falls_to_no_points(self, win):
        win.table.blockSignals(True)
        win.table.item(0, 2).setText("not_a_float")
        win.table.blockSignals(False)
        win.table.selectRow(0)
        win.highlight_selected_atoms()  # must not raise
        win.context.plotter.remove_actor.assert_called_with("xyz_selection")

    def test_camera_position_restored_after_highlight(self, win):
        win.context.plotter.camera_position = "cam1"
        win.table.selectRow(0)
        win.highlight_selected_atoms()
        assert win.context.plotter.camera_position == "cam1"

    def test_on_item_changed_updates_highlight_for_selected_row(self, win):
        win.table.selectRow(0)
        win.context.plotter.reset_mock()
        item = win.table.item(0, 2)
        item.setText("9.0")
        win.context.plotter.add_mesh.assert_called()

    def test_on_item_changed_ignores_unselected_row(self, win):
        win.context.plotter.reset_mock()
        item = win.table.item(0, 2)
        item.setText("9.0")
        win.context.plotter.add_mesh.assert_not_called()


# ===========================================================================
# Rectangle (box) selection in the 3D view
# ===========================================================================


class _FakeRenderer:
    """Projects world coords to display coords with a fixed 100x scale."""

    def __init__(self):
        self._display = (0.0, 0.0, 0.0)

    def SetWorldPoint(self, x, y, z, w):
        self._display = (x * 100.0, y * 100.0, 0.0)

    def WorldToDisplay(self):
        pass

    def GetDisplayPoint(self):
        return self._display


class _Sel:
    def __init__(self, viewport):
        self.viewport = viewport


class _NoIrenPlotter:
    """Plotter stub without pyvista's `iren` bookkeeping. A plain class, not a
    MagicMock — a MagicMock answers every attribute, so the fallback never runs."""

    def __init__(self):
        self.style = object()
        self.interactor = MagicMock()
        self.interactor.GetInteractorStyle.return_value = self.style
        self.enable_rectangle_picking = MagicMock()
        self.disable_picking = MagicMock()


def _two_fragment_mol():
    """C0-C1 and a separate C2-C3, laid out along x at 0, 1, 5, 6."""
    rw = _Chem.RWMol()
    for _ in range(4):
        rw.AddAtom(_Chem.Atom(6))
    rw.AddBond(0, 1, _Chem.BondType.SINGLE)
    rw.AddBond(2, 3, _Chem.BondType.SINGLE)
    conf = _Chem.Conformer(4)
    for i, x in enumerate([0.0, 1.0, 5.0, 6.0]):
        conf.SetAtomPosition(i, _Point3D(x, 0.0, 0.0))
    rw.AddConformer(conf, assignId=True)
    mol = rw.GetMol()
    mol.UpdatePropertyCache(strict=False)
    return mol


class TestXYZBoxSelectionToggle:
    @pytest.fixture
    def win(self, qapp):
        ctx = _real_ctx(mol=_real_mol())
        ctx.plotter = MagicMock()
        w = _xyzrn.XYZEditorWindow(context=ctx)
        yield w
        w.box_select_btn.setChecked(False)
        w.update_timer.stop()
        w.destroy()

    def test_button_starts_off(self, win):
        assert win.box_select_btn.isCheckable()
        assert not win.box_select_btn.isChecked()
        assert win.box_select_btn.text() == "Box Selection: OFF"

    def test_enabling_starts_rectangle_picking(self, win):
        win.box_select_btn.setChecked(True)
        win.context.plotter.enable_rectangle_picking.assert_called_once()
        kwargs = win.context.plotter.enable_rectangle_picking.call_args[1]
        assert kwargs["callback"] == win._on_rectangle_picked
        assert kwargs["start"] is True
        assert win.box_select_btn.text() == "Box Selection: ON"

    def test_enabling_saves_original_style(self, win):
        style = object()
        win.context.plotter.interactor.GetInteractorStyle.return_value = style
        win.box_select_btn.setChecked(True)
        assert win._original_style is style

    def test_disabling_restores_style_and_stops_picking(self, win):
        style = object()
        win.context.plotter.interactor.GetInteractorStyle.return_value = style
        win.box_select_btn.setChecked(True)
        win.box_select_btn.setChecked(False)
        win.context.plotter.disable_picking.assert_called_once()
        assert win.context.plotter.iren.style is style
        assert win._original_style is None
        assert win.box_select_btn.text() == "Box Selection: OFF"

    def test_no_plotter_unchecks_button(self, qapp):
        ctx = _real_ctx(mol=_real_mol())
        ctx.plotter = None
        w = _xyzrn.XYZEditorWindow(context=ctx)
        w.box_select_btn.setChecked(True)
        assert not w.box_select_btn.isChecked()
        w.update_timer.stop()
        w.destroy()

    def test_close_leaves_box_mode(self, win):
        win.box_select_btn.setChecked(True)
        win.close()
        assert not win.box_select_btn.isChecked()
        win.context.plotter.disable_picking.assert_called_once()

    def test_style_restore_falls_back_to_interactor(self, win):
        """Older pyvista has no `iren` bookkeeping — fall back to the raw VTK call."""
        plotter = _NoIrenPlotter()
        win.context.plotter = plotter
        win.box_select_btn.setChecked(True)
        win.box_select_btn.setChecked(False)
        plotter.interactor.SetInteractorStyle.assert_called_once_with(plotter.style)
        assert win._original_style is None

    def test_disable_picking_failure_is_survived(self, win):
        win.box_select_btn.setChecked(True)
        win.context.plotter.disable_picking.side_effect = RuntimeError("boom")
        win.box_select_btn.setChecked(False)  # must not raise
        assert win.box_select_btn.text() == "Box Selection: OFF"


class TestXYZRectanglePicked:
    @pytest.fixture
    def win(self, qapp):
        ctx = _real_ctx(mol=_real_mol())
        ctx.plotter = MagicMock()
        ctx.plotter.renderer = _FakeRenderer()
        w = _xyzrn.XYZEditorWindow(context=ctx)
        yield w
        w.update_timer.stop()
        w.destroy()

    @staticmethod
    def _rows(w):
        return {i.row() for i in w.table.selectedIndexes()}

    def test_box_selects_enclosed_atoms(self, win):
        # atoms project to x = 0, 150, 250; the box stops short of the third
        win._on_rectangle_picked(_Sel((-10, -10, 200, 50)))
        assert self._rows(win) == {0, 1}

    def test_box_selection_replaces_previous_without_ctrl(self, win):
        win.table.selectRow(2)
        win._on_rectangle_picked(_Sel((-10, -10, 100, 50)))
        assert self._rows(win) == {0}

    def test_ctrl_adds_to_existing_selection(self, win, monkeypatch):
        from types import SimpleNamespace

        ctrl = _xyzrn.Qt.KeyboardModifier.ControlModifier
        monkeypatch.setattr(
            _xyzrn,
            "QApplication",
            SimpleNamespace(keyboardModifiers=lambda: ctrl),
        )
        win.table.selectRow(2)
        win._on_rectangle_picked(_Sel((-10, -10, 100, 50)))
        assert self._rows(win) == {0, 2}

    def test_tiny_box_clears_selection(self, win):
        win.table.selectRow(1)
        win._on_rectangle_picked(_Sel((10, 10, 20, 20)))
        assert self._rows(win) == set()

    def test_empty_box_leaves_selection_untouched(self, win):
        win.table.selectRow(1)
        win._on_rectangle_picked(_Sel((900, 900, 1200, 1200)))
        assert self._rows(win) == {1}

    def test_selection_without_viewport_is_ignored(self, win):
        win.table.selectRow(1)
        win._on_rectangle_picked(object())
        assert self._rows(win) == {1}

    def test_box_selection_highlights_in_3d(self, win):
        win.context.plotter.reset_mock()
        win._on_rectangle_picked(_Sel((-10, -10, 200, 50)))
        win.context.plotter.add_mesh.assert_called()
        assert win.context.plotter.add_mesh.call_args[1]["name"] == "xyz_selection"

    def test_atoms_missing_from_table_are_ignored(self, win):
        win.table.setRowCount(0)
        win._on_rectangle_picked(_Sel((-10, -10, 200, 50)))
        assert self._rows(win) == set()

    def test_renderer_failure_is_survived(self, win):
        win.table.selectRow(1)
        win.context.plotter.renderer = MagicMock(
            **{"SetWorldPoint.side_effect": RuntimeError("boom")}
        )
        win._on_rectangle_picked(_Sel((-10, -10, 200, 50)))  # must not raise
        assert self._rows(win) == {1}

    def test_no_molecule_is_ignored(self, win):
        win.context.current_mol = None
        win._on_rectangle_picked(_Sel((-10, -10, 200, 50)))  # must not raise
        assert self._rows(win) == set()

    def test_whole_molecule_mode_expands_to_fragment(self, qapp):
        ctx = _real_ctx(mol=_two_fragment_mol())
        ctx.plotter = MagicMock()
        ctx.plotter.renderer = _FakeRenderer()
        w = _xyzrn.XYZEditorWindow(context=ctx)
        w.whole_mol_cb.setChecked(True)
        # atoms project to x = 0, 100, 500, 600; the box catches only atom 0
        w._on_rectangle_picked(_Sel((-10, -10, 50, 50)))
        assert {i.row() for i in w.table.selectedIndexes()} == {0, 1}
        w.update_timer.stop()
        w.destroy()

    def test_whole_molecule_mode_off_selects_single_atom(self, qapp):
        ctx = _real_ctx(mol=_two_fragment_mol())
        ctx.plotter = MagicMock()
        ctx.plotter.renderer = _FakeRenderer()
        w = _xyzrn.XYZEditorWindow(context=ctx)
        w._on_rectangle_picked(_Sel((-10, -10, 50, 50)))
        assert {i.row() for i in w.table.selectedIndexes()} == {0}
        w.update_timer.stop()
        w.destroy()


@pytest.mark.parametrize('value', ['nan', 'inf', '-inf'])
def test_nonfinite_xyz_edit_preserves_molecule(qapp, value):
    ctx = _real_ctx(mol=_real_mol())
    win = _xyzrn.XYZEditorWindow(ctx)
    before = ctx.current_molecule
    win.table.blockSignals(True)
    win.table.item(0, 2).setText(value)
    win.table.blockSignals(False)
    win.apply_changes()
    assert ctx.current_molecule is before
    ctx.push_undo_checkpoint.assert_not_called()
    win.close()


def test_coordinate_edit_preserves_chemical_properties(qapp):
    mol = _Chem.AddHs(_Chem.MolFromSmiles('[13CH3][C@H](O)[NH3+]'))
    conf = _Chem.Conformer(mol.GetNumAtoms())
    for i in range(mol.GetNumAtoms()):
        conf.SetAtomPosition(i, _Point3D(i, 0, 0))
    mol.AddConformer(conf)
    mol.SetProp('_Name', 'charged chiral isotope')
    mol.SetIntProp('audit_number', 123)
    mol.GetAtomWithIdx(0).SetProp('audit_note', 'kept')
    mol.GetAtomWithIdx(0).SetAtomMapNum(7)
    before = _Chem.MolToSmiles(mol)
    ctx = _real_ctx(mol=mol)
    win = _xyzrn.XYZEditorWindow(ctx)
    win.apply_changes()
    changed = ctx.current_molecule
    assert _Chem.MolToSmiles(changed) == before
    assert changed.GetAtomWithIdx(0).GetProp('audit_note') == 'kept'
    assert changed.GetProp('_Name') == 'charged chiral isotope'
    assert changed.GetIntProp('audit_number') == 123
    win.close()


# ===========================================================================
# Editing next to aromatic rings: the rings that were not touched must stay
# ===========================================================================


def _xyz_like_mol(smiles):
    """3D molecule with explicit H and NoImplicit atoms, as read from an XYZ file."""
    from rdkit.Chem import AllChem

    mol = _Chem.AddHs(_Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    for atom in mol.GetAtoms():
        atom.SetNoImplicit(True)
    return mol


class TestXYZAromaticRingsSurviveEdits:
    @pytest.fixture
    def edit(self, qapp):
        windows = []

        def _open(mol):
            w = _xyzrn.XYZEditorWindow(context=_real_ctx(mol=mol))
            windows.append(w)
            return w

        yield _open
        for w in windows:
            w.update_timer.stop()
            w.destroy()

    @staticmethod
    def _aromatic_bonds(mol):
        return sum(b.GetIsAromatic() for b in mol.GetBonds())

    @staticmethod
    def _double_bonds(mol):
        return sum(b.GetBondType() == _Chem.BondType.DOUBLE for b in mol.GetBonds())

    @staticmethod
    def _remove_rows(win, rows):
        for row in sorted(rows, reverse=True):
            win.table.clearSelection()
            win.table.selectRow(row)
            win.remove_selected_rows()

    def test_deleting_a_ring_atom_keeps_the_other_ring(self, edit):
        # biphenyl: ring A is atoms 0-5, ring B atoms 6-11
        win = edit(_xyz_like_mol("c1ccccc1-c1ccccc1"))
        self._remove_rows(win, [0])
        win.apply_changes()
        mol = win.context.current_molecule
        ring_b = set(range(5, 11))
        in_b = [
            b
            for b in mol.GetBonds()
            if b.GetBeginAtomIdx() in ring_b and b.GetEndAtomIdx() in ring_b
        ]
        assert len(in_b) == 6 and all(b.GetIsAromatic() for b in in_b)
        assert not set(_radicals(mol)) & ring_b
        # The opened ring keeps its double bonds; it used to become a chain of
        # single bonds with a radical on every carbon.
        assert self._double_bonds(mol) == 2
        assert win.context.show_status_message.call_args.args == (
            "XYZ changes applied.",
        )

    def test_impossible_valence_keeps_bond_orders_and_is_reported(self, edit):
        """C-H changed to N with the H left in place: the H is the user's to remove."""
        win = edit(_xyz_like_mol("c1ccccc1-c1ccccc1"))
        win.table.blockSignals(True)
        win.table.item(0, 1).setText("N")
        win.table.blockSignals(False)
        win.apply_changes()
        mol = win.context.current_molecule
        assert self._double_bonds(mol) == 6
        assert _radicals(mol) == []
        assert "check bonds and hydrogens" in (
            win.context.show_status_message.call_args.args[0]
        )
        win.adjust_hydrogens()
        mol = win.context.current_molecule
        assert _Chem.MolToSmiles(_Chem.RemoveHs(mol)) == _Chem.CanonSmiles(
            "n1ccccc1-c1ccccc1"
        )

    def test_removing_the_nh_hydrogen_can_be_undone_by_adjust(self, edit):
        mol = _xyz_like_mol("c1ccc2[nH]ccc2c1")
        nitrogen = next(a for a in mol.GetAtoms() if a.GetAtomicNum() == 7)
        h = next(n.GetIdx() for n in nitrogen.GetNeighbors() if n.GetAtomicNum() == 1)
        win = edit(mol)
        self._remove_rows(win, [h])
        win.apply_changes()
        win.adjust_hydrogens()
        new_mol = win.context.current_molecule
        assert _Chem.MolToSmiles(_Chem.RemoveHs(new_mol)) == _Chem.CanonSmiles(
            "c1ccc2[nH]ccc2c1"
        )
        assert new_mol.GetNumAtoms() == mol.GetNumAtoms()

    def test_duplicating_part_of_a_ring_keeps_the_original_rings(self, edit):
        mol = _xyz_like_mol("c1ccccc1-c1ccccc1")
        win = edit(mol)
        win._select_rows({0, 1, 2}, False, 0)
        win.duplicate_atoms()
        new_mol = win.context.current_molecule
        assert new_mol.GetNumAtoms() == mol.GetNumAtoms() + 3
        assert self._aromatic_bonds(new_mol) == 12
        assert self._double_bonds(new_mol) == 1  # C-C=C copied, not C-C-C

    @pytest.mark.parametrize(
        "smiles",
        ["c1cc[nH]c1", "c1ccc2[nH]ccc2c1", "c1c[nH]cn1", "c1ccc2c(c1)[nH]c1ccccc12"],
    )
    def test_adjust_h_leaves_a_complete_aromatic_nh_alone(self, edit, smiles):
        mol = _xyz_like_mol(smiles)
        win = edit(mol)
        assert win._excess_hydrogen_indices(
            _xyzrn.kekulized_copy(mol), set(range(mol.GetNumAtoms()))
        ) == []
        win.adjust_hydrogens()
        assert win.context.current_molecule is mol
        assert "already consistent" in win.context.show_status_message.call_args.args[0]

    def test_kekulized_copy_returns_the_molecule_when_rdkit_cannot(self):
        broken = _Chem.MolFromSmiles("c1ccnc1", sanitize=False)
        assert _xyzrn.kekulized_copy(broken) is broken


# ===========================================================================
# What belongs to the atoms follows them: constraints, stereo, labels, charge
# ===========================================================================


class TestXYZEditKeepsWhatBelongsToTheAtoms:
    @pytest.fixture
    def edit(self, qapp, monkeypatch):
        windows = []
        monkeypatch.setattr(  # a modal box would block the offscreen run
            _xyzrn.QMessageBox,
            "critical",
            staticmethod(lambda _parent, _title, text: pytest.fail(text)),
        )

        def _open(mol, constraints=()):
            ctx = _real_ctx(mol=mol)
            main_window = SimpleNamespace(
                edit_3d_manager=SimpleNamespace(constraints_3d=list(constraints))
            )
            w = _xyzrn.XYZEditorWindow(context=ctx)
            ctx.get_main_window.return_value = main_window
            windows.append(w)
            return w

        yield _open
        for w in windows:
            w.update_timer.stop()
            w.destroy()

    @staticmethod
    def _constraints(w):
        return w.context.get_main_window().edit_3d_manager.constraints_3d

    def test_constraints_follow_a_deleted_atom(self, edit):
        """Regression: the host went on holding the old atom numbers."""
        w = edit(
            _real_mol(),
            [["Distance", [1, 2], 1.4, 1e5], ("Distance", (0, 1), 1.5)],
        )
        w.table.selectRow(0)
        w.remove_selected_rows()
        w.apply_changes()
        assert self._constraints(w) == [["Distance", [0, 1], 1.4, 1e5]]
        assert "1 3D constraint(s)" in w.context.show_status_message.call_args[0][0]

    def test_coordinate_edit_leaves_constraints_alone(self, edit):
        constraints = [["Distance", [0, 1], 1.5]]
        w = edit(_real_mol(), constraints)
        w.table.item(0, 2).setText("0.1")
        w.apply_changes()
        assert self._constraints(w) == constraints

    def test_constraints_follow_hydrogens_removed_by_adjust(self, edit):
        rw = _Chem.RWMol(_xyz_like_mol("CC"))
        rw.GetAtomWithIdx(0).SetAtomicNum(7)  # now has one H too many
        rw.UpdatePropertyCache(strict=False)
        last = rw.GetNumAtoms() - 1
        w = edit(rw.GetMol(), [["Distance", [1, last], 1.1]])
        w.adjust_hydrogens()
        mol = w.context.current_molecule
        assert mol.GetNumAtoms() == last
        assert self._constraints(w) == [["Distance", [1, last - 1], 1.1]]

    @pytest.mark.parametrize("smiles", ["C/C=C/C", "C/C=C\\C", "Cl/C=C\\Br"])
    def test_double_bond_stereo_can_be_edited(self, edit, smiles):
        """Regression: every Apply failed with an RDKit precondition error."""
        mol = _xyz_like_mol(smiles)
        before = _Chem.MolToSmiles(_Chem.RemoveHs(mol))
        w = edit(mol)
        w.table.item(0, 2).setText("0.12345")
        w.apply_changes()
        after = w.context.current_molecule
        assert after.GetConformer().GetAtomPosition(0).x == pytest.approx(0.12345)
        assert _Chem.MolToSmiles(_Chem.RemoveHs(after)) == before
        assert "/" in before

    @staticmethod
    def _with_ghost(label):
        rw = _Chem.RWMol(_real_mol())
        ghost = _Chem.Atom(0)
        ghost.SetProp("xyz_original_symbol", label)
        idx = rw.AddAtom(ghost)
        rw.GetConformer().SetAtomPosition(idx, _Point3D(5.0, 0.0, 0.0))
        rw.UpdatePropertyCache(strict=False)
        return rw.GetMol()

    @pytest.mark.parametrize("label", ["Bq", "X", "H:"])
    def test_ghost_label_of_a_loaded_file(self, edit, label):
        """Regression: shown, saved and copied as "*"."""
        w = edit(self._with_ghost(label))
        assert w.table.item(3, 1).text() == label
        w.table.item(0, 2).setText("0.1")
        w.apply_changes()
        assert w.table.item(3, 1).text() == label
        assert w.context.current_molecule.GetAtomWithIdx(3).GetAtomicNum() == 0

    def test_relabelled_ghost_becomes_the_element(self, edit):
        w = edit(self._with_ghost("Bq"))
        w.table.item(3, 1).setText("N")
        w.apply_changes()
        atom = w.context.current_molecule.GetAtomWithIdx(3)
        assert atom.GetAtomicNum() == 7
        assert not atom.HasProp("xyz_original_symbol")
        assert w.table.item(3, 1).text() == "N"

    def test_duplicated_ghost_keeps_its_label(self, edit):
        w = edit(self._with_ghost("Bq"))
        w.duplicate_atoms()
        assert w.table.item(7, 1).text() == "Bq"

    def test_stored_charge_follows_duplicated_and_deleted_ions(self, edit):
        """Regression: the XYZ title line still said chrg = 1 for two cations."""
        mol = _xyz_like_mol("[NH4+]")
        mol.SetIntProp("_xyz_charge", 1)
        w = edit(mol)
        w.duplicate_atoms()
        assert w.context.current_molecule.GetIntProp("_xyz_charge") == 2
        w.table.clearSelection()
        for row in range(5):
            w.table.selectRow(0)
            w.remove_selected_rows()
        w.apply_changes()
        assert w.context.current_molecule.GetIntProp("_xyz_charge") == 1

    def test_stored_charge_without_formal_charges_is_kept(self, edit):
        mol = _real_mol()
        mol.SetIntProp("_xyz_charge", -1)
        w = edit(mol)
        w.table.selectRow(0)
        w.remove_selected_rows()
        w.apply_changes()
        assert w.context.current_molecule.GetIntProp("_xyz_charge") == -1

    @pytest.mark.parametrize("ligand", ["O", "N"])
    def test_adjust_h_keeps_hydrogens_of_a_coordinated_ligand(self, edit, ligand):
        """Regression: the bond to the metal counted as valence of O or N."""
        rw = _Chem.RWMol(_xyz_like_mol(ligand))
        n_atoms = rw.GetNumAtoms()
        metal = rw.AddAtom(_Chem.Atom(30))
        rw.GetAtomWithIdx(metal).SetNoImplicit(True)
        rw.AddBond(0, metal, _Chem.BondType.SINGLE)
        rw.GetConformer().SetAtomPosition(metal, _Point3D(0.0, 0.0, 2.1))
        rw.UpdatePropertyCache(strict=False)
        w = edit(rw.GetMol())
        w.adjust_hydrogens()
        assert w.context.current_molecule.GetNumAtoms() == n_atoms + 1
