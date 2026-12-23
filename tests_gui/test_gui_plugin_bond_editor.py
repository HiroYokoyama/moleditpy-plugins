"""
Headless GUI tests for the Bond Editor plugin.

Covers: BondEditorWindow, _ClickFilter, bond-type label maps, initialize().

Real PySide6 is used (QT_QPA_PLATFORM=offscreen); chemistry libs are MagicMocked.
Run via: python tests_gui/run_gui_tests.py tests_gui/test_gui_plugin_bond_editor.py
"""

from __future__ import annotations

import contextlib
import sys
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import MagicMock

import pytest

from conftest import load_plugin_for_gui, mock_chemistry_imports
from gui_test_helpers import FakeAtom as _FakeAtom
from gui_test_helpers import FakeBond as _FakeBond
from gui_test_helpers import FakeMol as _FakeMol
from gui_test_helpers import ctx_no_mol as _ctx_no_mol

PLUGINS_DIR = Path(__file__).resolve().parents[1] / "plugins"

BOND_EDITOR_PATH = PLUGINS_DIR / "Bond_Editor" / "bond_editor.py"

with mock_chemistry_imports():
    _bond = load_plugin_for_gui(BOND_EDITOR_PATH)


# Import the real packages up front so they are already cached in
# sys.modules before _mock_chemistry_keep_real_chem() snapshots it below —
# otherwise the chemistry-blocking meta path finder would intercept the
# first-ever `import rdkit`/`import vtk` and hand back a MagicMock instead.
# Guarded so CI's bare test-gui job (only pytest+PySide6 installed) skips this
# real-library module instead of erroring at collection.
_np = pytest.importorskip("numpy")
_pv = pytest.importorskip("pyvista")
_vtk = pytest.importorskip("vtk")
_Chem = pytest.importorskip("rdkit.Chem")
_Point3D = pytest.importorskip("rdkit.Geometry").Point3D


@pytest.fixture(autouse=True)
def _no_modal_warning(monkeypatch):
    """Neutralise QMessageBox.warning for every test in this module.

    The editors now warn when RDKit's sanitize step overrides an edit. That is
    a real modal, and several tests below drive exactly those paths, so an
    unpatched warning blocks the offscreen run forever.
    """
    from PySide6.QtWidgets import QMessageBox

    calls = []
    monkeypatch.setattr(
        QMessageBox, "warning", staticmethod(lambda *a, **k: calls.append(a))
    )
    return calls


@contextlib.contextmanager
def _mock_chemistry_keep_real_chem():
    """Like mock_chemistry_imports(), but numpy/rdkit/pyvista/vtk resolve to the
    real packages (all installed in this environment).

    Needed so the plugin's real math (np.linalg.norm, RWMol sanitize, PolyData
    tube generation, vtkCellPicker) actually runs instead of chasing MagicMock
    attribute chains.
    """
    keep_prefixes = ("numpy", "rdkit", "pyvista", "pyvistaqt", "vtk", "vtkmodules")
    real_mods = {
        k: v for k, v in sys.modules.items() if k.split(".")[0] in keep_prefixes
    }
    with mock_chemistry_imports():
        sys.modules.update(real_mods)
        yield


# Second module instance with real chemistry libs, used for tests that drive
# real conformer/vector math and RDKit sanitize/undo behavior through the
# plugin's bound methods (separate from `_bond` above, which keeps everything
# mocked for the plain widget-construction tests).
with _mock_chemistry_keep_real_chem():
    _bondrn = load_plugin_for_gui(BOND_EDITOR_PATH)


def _real_mol(ring=False):
    """Real RDKit RWMol with a conformer: C0-C1(single)-C2=O(double), or a
    4-membered all-carbon ring when ring=True."""
    rw = _Chem.RWMol()
    if ring:
        for _ in range(4):
            rw.AddAtom(_Chem.Atom(6))
        rw.AddBond(0, 1, _Chem.BondType.SINGLE)
        rw.AddBond(1, 2, _Chem.BondType.SINGLE)
        rw.AddBond(2, 3, _Chem.BondType.SINGLE)
        rw.AddBond(3, 0, _Chem.BondType.SINGLE)
        n = 4
        coords = [(0, 0, 0), (1.5, 0, 0), (1.5, 1.5, 0), (0, 1.5, 0)]
    else:
        rw.AddAtom(_Chem.Atom(6))
        rw.AddAtom(_Chem.Atom(6))
        rw.AddAtom(_Chem.Atom(8))
        rw.AddBond(0, 1, _Chem.BondType.SINGLE)
        rw.AddBond(1, 2, _Chem.BondType.DOUBLE)
        n = 3
        coords = [(0, 0, 0), (1.5, 0, 0), (1.5, 1.2, 0)]
    conf = _Chem.Conformer(n)
    for i, (x, y, z) in enumerate(coords):
        conf.SetAtomPosition(i, _Point3D(x, y, z))
    rw.AddConformer(conf, assignId=True)
    mol = rw.GetMol()
    _Chem.SanitizeMol(mol)
    return mol


def _real_ctx(mol=None):
    ctx = MagicMock()
    # As on the real PluginContext, current_molecule is an alias of current_mol.
    # MagicMock gives each instance its own class, so the property stays local.
    type(ctx).current_molecule = property(
        lambda self: self.current_mol,
        lambda self, value: setattr(self, "current_mol", value),
    )
    ctx.get_main_window.return_value = None
    ctx.plotter = None
    ctx.current_mol = mol
    return ctx


def _ethane_like():
    return _FakeMol(
        atoms=[_FakeAtom(0), _FakeAtom(1), _FakeAtom(2, symbol="O")],
        bonds=[_FakeBond(0, 0, 1, "SINGLE"), _FakeBond(1, 1, 2, "DOUBLE")],
    )


# ===========================================================================
# Bond Editor — bond-type label maps (module functions)
# ===========================================================================


class TestAromaticBondTypeChangeIsReported:
    """SanitizeMol re-perceives aromaticity, so the edit must be reported."""

    @staticmethod
    def _benzene():
        mol = _Chem.AddHs(_Chem.MolFromSmiles("c1ccccc1"))
        conf = _Chem.Conformer(mol.GetNumAtoms())
        for i in range(mol.GetNumAtoms()):
            conf.SetAtomPosition(i, _Point3D(float(i), 0.0, 0.0))
        mol.AddConformer(conf, assignId=True)
        return mol

    def test_aromatic_bond_set_to_single_warns(self, qapp, _no_modal_warning):
        mol = self._benzene()
        ctx = _real_ctx(mol=mol)
        w = _bondrn.BondEditorWindow(context=ctx)
        try:
            row = next(
                r
                for r in range(w.table.rowCount())
                if w.table.item(r, w.COL_TYPE) is not None
                or w.table.cellWidget(r, w.COL_TYPE) is not None
            )
            pair = w._row_bond_atoms(row)
            bond = mol.GetBondBetweenAtoms(*pair)
            if bond.GetBondType() != _Chem.BondType.AROMATIC:
                pytest.skip("first row is not an aromatic bond")
            w.on_type_changed(row, "Single")
            got = ctx.current_molecule.GetBondBetweenAtoms(*pair).GetBondType()
            assert got == _Chem.BondType.AROMATIC
            assert _no_modal_warning, "aromatic bond reverted without warning"
            assert "aromatic" in _no_modal_warning[0][2]
        finally:
            w.update_timer.stop()
            w.destroy()

    def test_non_aromatic_bond_change_does_not_warn(self, qapp, _no_modal_warning):
        ctx = _real_ctx(mol=_real_mol())
        w = _bondrn.BondEditorWindow(context=ctx)
        try:
            w.on_type_changed(0, "Double")
            got = ctx.current_molecule.GetBondBetweenAtoms(0, 1).GetBondType()
            if got == _Chem.BondType.DOUBLE:
                assert not _no_modal_warning, "warned about a change that applied"
        finally:
            w.update_timer.stop()
            w.destroy()


class TestBondTypeMaps:
    def test_each_label_maps_to_distinct_bond_type(self):
        types = {lbl: _bond.bond_type_from_label(lbl) for lbl in _bond.BOND_TYPE_LABELS}
        assert types["Single"] is _bond.Chem.BondType.SINGLE
        assert types["Double"] is _bond.Chem.BondType.DOUBLE
        assert types["Triple"] is _bond.Chem.BondType.TRIPLE
        assert types["Aromatic"] is _bond.Chem.BondType.AROMATIC

    def test_unknown_label_defaults_to_single(self):
        assert _bond.bond_type_from_label("Quadruple") is _bond.Chem.BondType.SINGLE

    @pytest.mark.parametrize(
        "name,label",
        [
            ("SINGLE", "Single"),
            ("DOUBLE", "Double"),
            ("TRIPLE", "Triple"),
            ("AROMATIC", "Aromatic"),
        ],
    )
    def test_label_from_bond_type_names(self, name, label):
        assert _bond.label_from_bond_type(name) == label

    def test_label_from_qualified_rdkit_repr(self):
        assert _bond.label_from_bond_type("Chem.BondType.DOUBLE") == "Double"

    def test_label_from_unknown_type_is_single(self):
        assert _bond.label_from_bond_type("DATIVE") == "Single"

    def test_interactive_cycle_excludes_aromatic(self):
        assert _bond.INTERACTIVE_BOND_TYPE_LABELS == ["Single", "Double", "Triple"]

    def test_interactive_and_selected_colors_are_distinct(self):
        assert _bond.INTERACTIVE_MODE_COLOR != _bond.SELECTED_BOND_COLOR

    def test_bond_type_labels_constant(self):
        assert _bond.BOND_TYPE_LABELS == ["Single", "Double", "Triple", "Aromatic"]


# ===========================================================================
# Bond Editor — _ClickFilter with real QMouseEvents
# ===========================================================================


class TestClickFilter:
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

    def test_click_within_5px_invokes_callback(self, qapp):
        calls = []
        f = _bond._ClickFilter(lambda x, y, obj, mods: calls.append((x, y)))
        press, release = self._events((10, 10), (12, 13))
        obj = MagicMock()
        f.eventFilter(obj, press)
        f.eventFilter(obj, release)
        assert calls == [(12, 13)]

    def test_drag_beyond_5px_is_ignored(self, qapp):
        calls = []
        f = _bond._ClickFilter(lambda x, y, obj, mods: calls.append((x, y)))
        press, release = self._events((10, 10), (30, 30))
        obj = MagicMock()
        f.eventFilter(obj, press)
        f.eventFilter(obj, release)
        assert calls == []

    def test_consumes_editable_gesture_when_press_callback_claims_it(self, qapp):
        calls = []
        f = _bond._ClickFilter(
            lambda *args: calls.append("click"),
            press_callback=lambda *args: True,
        )
        press, release = self._events((10, 10), (30, 30))
        obj = MagicMock()
        assert f.eventFilter(obj, press) is True
        assert f.eventFilter(obj, release) is True
        assert calls == []

    def test_never_consumes_events(self, qapp):
        f = _bond._ClickFilter(lambda *a: None)
        press, release = self._events((0, 0), (0, 0))
        obj = MagicMock()
        assert f.eventFilter(obj, press) is False
        assert f.eventFilter(obj, release) is False

    def test_release_without_press_is_ignored(self, qapp):
        calls = []
        f = _bond._ClickFilter(lambda x, y, obj, mods: calls.append((x, y)))
        _, release = self._events((0, 0), (5, 5))
        f.eventFilter(MagicMock(), release)
        assert calls == []


# ===========================================================================
# BondEditorWindow — empty context
# ===========================================================================


class TestBondEditorWindowEmpty:
    @pytest.fixture
    def win(self, qapp):
        ctx = _ctx_no_mol()
        w = _bond.BondEditorWindow(context=ctx)
        yield w
        w.update_timer.stop()
        w.destroy()

    def test_window_title(self, win):
        assert win.windowTitle() == "Bond Editor"

    def test_table_columns(self, win):
        assert win.table.columnCount() == 5
        headers = [win.table.horizontalHeaderItem(i).text() for i in range(5)]
        assert headers == ["#", "Atom 1", "Atom 2", "Type", "Length (Å)"]

    def test_table_empty_without_molecule(self, win):
        assert win.table.rowCount() == 0

    def test_click_mode_combo_options(self, win):
        texts = [
            win.click_mode_combo.itemText(i)
            for i in range(win.click_mode_combo.count())
        ]
        assert texts == ["Select bond", "Create bond"]

    def test_add_type_combo_options(self, win):
        texts = [
            win.add_type_combo.itemText(i) for i in range(win.add_type_combo.count())
        ]
        assert texts == _bond.BOND_TYPE_LABELS

    def test_buttons_exist(self, win):
        assert win.delete_btn.text() == "Delete Selected Bonds"
        assert win.unselect_btn.text() == "Unselect"

    def test_update_timer_running(self, win):
        assert win.update_timer.isActive()

    def test_registers_main_panel_window(self, win):
        win.context.register_window.assert_any_call("main_panel", win)

    def test_no_click_filter_without_plotter(self, win):
        assert win._click_filter is None

    def test_row_bond_atoms_empty_table(self, win):
        assert win._row_bond_atoms(0) is None

    def test_add_bond_without_molecule_warns(self, win):
        win.add_bond(0, 1)
        msg = win.context.show_status_message.call_args[0][0]
        assert "No molecule" in msg

    def test_mode_change_resets_pick_and_reports(self, win):
        win._first_pick_idx = 3
        win.click_mode_combo.setCurrentText("Create bond")
        assert win._first_pick_idx is None
        msg = win.context.show_status_message.call_args[0][0]
        assert "two atoms" in msg

    def test_create_bond_pick_state_machine(self, win):
        win.click_mode_combo.blockSignals(True)
        win.click_mode_combo.setCurrentText("Create bond")
        win.click_mode_combo.blockSignals(False)
        win._create_bond_pick(3)
        assert win._first_pick_idx == 3
        assert win._picked_atoms == {"Atom 1": 3}
        # Picking the same atom cancels
        win._create_bond_pick(3)
        assert win._first_pick_idx is None
        assert win._picked_atoms == {}

    def test_second_pick_attempts_add_bond(self, win):
        win._create_bond_pick(0)
        win._create_bond_pick(1)  # no molecule → status message, pick cleared
        assert win._first_pick_idx is None
        msg = win.context.show_status_message.call_args[0][0]
        assert "No molecule" in msg

    def test_unselect_all_without_pick_is_noop(self, win):
        win.unselect_all()
        assert win._first_pick_idx is None

    def test_close_stops_timer_and_unregisters(self, qapp):
        ctx = _ctx_no_mol()
        w = _bond.BondEditorWindow(context=ctx)
        w.close()
        assert not w.update_timer.isActive()
        ctx.register_window.assert_called_with("main_panel", None)
        w.destroy()


# ===========================================================================
# BondEditorWindow — populated from a fake molecule
# ===========================================================================


class TestBondEditorWindowWithMol:
    @pytest.fixture
    def win(self, qapp):
        ctx = _ctx_no_mol()
        mol = _ethane_like()
        ctx.current_mol = mol
        ctx.current_molecule = mol
        w = _bond.BondEditorWindow(context=ctx)
        yield w
        w.update_timer.stop()
        w.destroy()

    def test_one_row_per_bond(self, win):
        assert win.table.rowCount() == 2

    def test_atom_labels_in_rows(self, win):
        assert win.table.item(0, win.COL_A1).text() == "0 (C)"
        assert win.table.item(1, win.COL_A2).text() == "2 (O)"

    def test_type_combo_reflects_bond_type(self, win):
        assert win.table.cellWidget(0, win.COL_TYPE).currentText() == "Single"
        assert win.table.cellWidget(1, win.COL_TYPE).currentText() == "Double"

    def test_length_na_without_conformer(self, win):
        assert win.table.item(0, win.COL_LEN).text() == "n/a"

    def test_row_bond_atoms_parses_labels(self, win):
        assert win._row_bond_atoms(0) == (0, 1)
        assert win._row_bond_atoms(1) == (1, 2)

    def test_signature_captured(self, win):
        assert win.last_seen_signature is not None
        assert win.last_seen_signature[1] == 3  # atoms
        assert win.last_seen_signature[2] == 2  # bonds

    def test_delete_with_no_selection_warns(self, win):
        win.context.show_status_message.reset_mock()
        win.delete_selected_bonds()
        msg = win.context.show_status_message.call_args[0][0]
        assert "No bonds selected" in msg

    def test_signature_changes_when_molecule_changes(self, win):
        sig_before = win.last_seen_signature
        bigger = _FakeMol(
            atoms=[_FakeAtom(i) for i in range(4)],
            bonds=[_FakeBond(0, 0, 1), _FakeBond(1, 1, 2), _FakeBond(2, 2, 3)],
        )
        assert win.get_mol_signature(bigger) != sig_before


# ===========================================================================
# Bond Editor — initialize()
# ===========================================================================


class TestBondEditorInitialize:
    def test_registers_menu_and_reset_handler(self, qapp):
        ctx = MagicMock()
        _bond.initialize(ctx)
        path = ctx.add_menu_action.call_args[0][0]
        assert path == "3D Edit/Bond Editor..."
        ctx.register_document_reset_handler.assert_called_once()

    def test_reset_handler_reloads_open_window(self, qapp):
        ctx = MagicMock()
        _bond.initialize(ctx)
        handler = ctx.register_document_reset_handler.call_args[0][0]
        fake_win = MagicMock()
        ctx.get_window.return_value = fake_win
        handler()
        fake_win.load_molecule.assert_called_once()

    def test_show_editor_creates_new_window(self, qapp):
        ctx = MagicMock()
        ctx.get_main_window.return_value = None
        ctx.get_window.return_value = None
        _bond.initialize(ctx)
        show_editor = ctx.add_menu_action.call_args[0][1]
        show_editor()
        win = ctx.register_window.call_args[0][1]
        assert isinstance(win, _bond.BondEditorWindow)
        win.close()
        win.destroy()

    def test_show_editor_reuses_existing_window(self, qapp):
        ctx = MagicMock()
        _bond.initialize(ctx)
        fake_win = MagicMock()
        ctx.get_window.return_value = fake_win
        show_editor = ctx.add_menu_action.call_args[0][1]
        show_editor()
        fake_win.show.assert_called_once()
        fake_win.raise_.assert_called_once()
        fake_win.activateWindow.assert_called_once()
        fake_win.load_molecule.assert_called_once()


# ===========================================================================
# Real RDKit / numpy / pyvista / vtk — conformer-dependent code paths
# ===========================================================================


class TestRealMolLoadAndSignature:
    @pytest.fixture
    def win(self, qapp):
        ctx = _real_ctx(mol=_real_mol())
        w = _bondrn.BondEditorWindow(context=ctx)
        yield w
        w.update_timer.stop()
        w.destroy()

    def test_bond_lengths_computed_from_conformer(self, win):
        assert win.table.item(0, win.COL_LEN).text() == "1.5000"
        # sqrt(0^2 + 1.2^2 + 0^2)
        assert win.table.item(1, win.COL_LEN).text() == "1.2000"

    def test_signature_includes_position_hash(self, win):
        sig = win.get_mol_signature(win.context.current_molecule)
        assert len(sig) == 5  # id, natoms, nbonds, bond_sig_hash, pos_hash

    def test_get_mol_signature_returns_none_on_error(self, win):
        broken = object()
        assert win.get_mol_signature(broken) is None

    def test_atom_label_uses_custom_symbol(self, win):
        mol = win.context.current_molecule
        mol.GetAtomWithIdx(0).SetProp("custom_symbol", "Cx")
        assert win._atom_label(mol, 0) == "0 (Cx)"

    def test_check_molecule_update_reloads_on_change(self, win):
        new_mol = _real_mol(ring=True)
        win.context.current_molecule = new_mol
        win.check_molecule_update()
        assert win.table.rowCount() == 4
        assert win.last_seen_signature == win.get_mol_signature(new_mol)

    def test_check_molecule_update_noop_when_unchanged(self, win):
        win.check_molecule_update()
        assert win.table.rowCount() == 2


class TestPlotterPickingRealInteractor:
    def test_enable_installs_event_filter_on_real_interactor(self, qapp):
        interactor = MagicMock()
        plotter = MagicMock()
        plotter.interactor = interactor
        ctx = _real_ctx(mol=None)
        ctx.plotter = plotter
        w = _bondrn.BondEditorWindow(context=ctx)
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
        w = _bondrn.BondEditorWindow(context=ctx)
        assert w._click_filter is None
        w.close()
        w.destroy()


class _FakePicker:
    """Stand-in for vtk.vtkCellPicker with a scripted result."""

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


class TestOnPlotterClick:
    @pytest.fixture
    def win(self, qapp):
        ctx = _real_ctx(mol=_real_mol())
        ctx.plotter = MagicMock()
        w = _bondrn.BondEditorWindow(context=ctx)  # parent must be None, not a Mock
        mw = MagicMock()
        mw.view_3d_manager = MagicMock()
        ctx.get_main_window.return_value = mw
        yield w
        w.update_timer.stop()
        w.destroy()

    def _widget(self, qapp):
        from PySide6.QtWidgets import QWidget

        widget = QWidget()
        widget.resize(400, 300)
        return widget

    def test_interactive_drag_uses_screen_picked_target_atom(
        self, win, qapp, monkeypatch
    ):
        win._interactive_mode = True
        win._drag_start_atom = 0
        monkeypatch.setattr(
            win,
            "_interactive_pick",
            lambda *args: (win.context.current_mol, (1.5, 0.0, 0.0), 1, None),
        )
        monkeypatch.setattr(win, "add_bond", MagicMock())
        win._on_plotter_drag(10, 10, self._widget(qapp), None, None)
        win.add_bond.assert_called_once_with(0, 1)

    def test_interactive_existing_bond_click_cycles_order(self, win, qapp, monkeypatch):
        from PySide6.QtCore import Qt

        widget = self._widget(qapp)
        win.context.get_main_window().view_3d_manager.atom_actor = object()
        monkeypatch.setattr(
            _vtk,
            "vtkCellPicker",
            lambda: _FakePicker(actor=object(), pos=(0.75, 0.0, 0.0)),
        )
        win._screen_atom_index = lambda *args: None
        win._interactive_mode = True
        win._interactive_click(10, 10, widget, Qt.MouseButton.LeftButton)
        assert (
            win.context.current_molecule.GetBondBetweenAtoms(0, 1).GetBondType()
            == _Chem.BondType.DOUBLE
        )

    def test_interactive_existing_bond_right_click_deletes(
        self, win, qapp, monkeypatch
    ):
        from PySide6.QtCore import Qt

        widget = self._widget(qapp)
        win.context.get_main_window().view_3d_manager.atom_actor = object()
        monkeypatch.setattr(
            _vtk,
            "vtkCellPicker",
            lambda: _FakePicker(actor=object(), pos=(0.75, 0.0, 0.0)),
        )
        win._screen_atom_index = lambda *args: None
        win._interactive_mode = True
        win._interactive_click(10, 10, widget, Qt.MouseButton.RightButton)
        assert win.context.current_molecule.GetBondBetweenAtoms(0, 1) is None

    def test_empty_space_click_select_mode_clears_selection(
        self, win, qapp, monkeypatch
    ):
        win.interactive_btn.setChecked(False)
        widget = self._widget(qapp)
        win.table.selectRow(0)
        monkeypatch.setattr(_vtk, "vtkCellPicker", lambda: _FakePicker(actor=None))
        win._on_plotter_click(10, 10, widget, None)
        assert len(win.table.selectedIndexes()) == 0

    def test_empty_space_click_create_mode_cancels_pick(self, win, qapp, monkeypatch):
        win.interactive_btn.setChecked(False)
        widget = self._widget(qapp)
        win.click_mode_combo.setCurrentText("Create bond")
        win._first_pick_idx = 0
        win._picked_atoms = {"Atom 1": 0}
        monkeypatch.setattr(_vtk, "vtkCellPicker", lambda: _FakePicker(actor=None))
        win._on_plotter_click(10, 10, widget, None)
        assert win._first_pick_idx is None

    def test_select_bond_mode_selects_nearest_bond(self, win, qapp, monkeypatch):
        win.interactive_btn.setChecked(False)
        widget = self._widget(qapp)
        # pick position on the C0-C1 bond axis (midpoint)
        monkeypatch.setattr(
            _vtk,
            "vtkCellPicker",
            lambda: _FakePicker(actor="something", pos=(0.75, 0.0, 0.0)),
        )
        win._on_plotter_click(10, 10, widget, None)
        selected_rows = sorted({i.row() for i in win.table.selectedIndexes()})
        assert selected_rows == [0]

    def test_create_bond_mode_picks_nearest_atom(self, win, qapp, monkeypatch):
        win.interactive_btn.setChecked(False)
        widget = self._widget(qapp)
        win.click_mode_combo.setCurrentText("Create bond")
        win.context.current_mol.GetAtomWithIdx  # sanity: real mol present
        monkeypatch.setattr(
            _vtk,
            "vtkCellPicker",
            lambda: _FakePicker(
                actor=win.context.get_main_window().view_3d_manager.atom_actor,
                pos=(0.0, 0.0, 0.0),
            ),
        )
        win._on_plotter_click(10, 10, widget, None)
        assert win._first_pick_idx == 0

    def test_create_bond_mode_wrong_actor_cancels_pick(self, win, qapp, monkeypatch):
        win.interactive_btn.setChecked(False)
        widget = self._widget(qapp)
        win.click_mode_combo.setCurrentText("Create bond")
        win._first_pick_idx = 1
        win._picked_atoms = {"Atom 1": 1}
        win.context.get_main_window().view_3d_manager.atom_actor = "atom-actor"
        monkeypatch.setattr(
            _vtk, "vtkCellPicker", lambda: _FakePicker(actor="other-actor")
        )
        win._on_plotter_click(10, 10, widget, None)
        assert win._first_pick_idx is None

    def test_no_molecule_returns_early(self, win, qapp, monkeypatch):
        win.interactive_btn.setChecked(False)
        widget = self._widget(qapp)
        win.context.current_mol = None
        monkeypatch.setattr(_vtk, "vtkCellPicker", lambda: _FakePicker(actor="x"))
        win._on_plotter_click(10, 10, widget, None)  # should not raise

    def test_no_view3d_manager_returns_early(self, win, qapp, monkeypatch):
        win.interactive_btn.setChecked(False)
        widget = self._widget(qapp)
        win.context.get_main_window.return_value.view_3d_manager = None
        monkeypatch.setattr(_vtk, "vtkCellPicker", lambda: _FakePicker(actor="x"))
        win._on_plotter_click(10, 10, widget, None)  # should not raise


class TestModeOverlayAndPickedLabels:
    @pytest.fixture
    def win(self, qapp):
        ctx = _real_ctx(mol=_real_mol())
        ctx.plotter = MagicMock()
        w = _bondrn.BondEditorWindow(context=ctx)
        yield w
        w.update_timer.stop()
        w.destroy()

    def test_overlay_select_mode_removes_label(self, win):
        win.click_mode_combo.setCurrentText("Select bond")
        win._update_mode_overlay()
        win.context.plotter.remove_actor.assert_any_call("bond_editor_mode_label")

    def test_overlay_create_mode_first_pick_pending(self, win):
        win.interactive_btn.setChecked(False)
        win.click_mode_combo.setCurrentText("Create bond")
        win._first_pick_idx = None
        win._update_mode_overlay()
        text = win.context.plotter.add_text.call_args[0][0]
        assert "click the first atom" in text

    def test_overlay_create_mode_second_pick_pending(self, win):
        win.interactive_btn.setChecked(False)
        win.click_mode_combo.setCurrentText("Create bond")
        win._first_pick_idx = 2
        win._update_mode_overlay()
        text = win.context.plotter.add_text.call_args[0][0]
        assert "atom 2 picked" in text

    def test_picked_atom_labels_added_for_picked_atoms(self, win):
        win._picked_atoms = {"Atom 1": 0, "Atom 2": 2}
        win._update_picked_atom_labels()
        args, kwargs = win.context.plotter.add_point_labels.call_args
        assert len(args[0]) == 2
        assert args[1] == ["0 (C)", "2 (O)"]
        assert kwargs["font_size"] == 10

    def test_picked_atom_labels_removed_when_empty(self, win):
        win._picked_atoms = {}
        win._update_picked_atom_labels()
        win.context.plotter.remove_actor.assert_any_call("bond_editor_atom_labels")

    def test_cancel_bond_pick_with_pending_pick(self, win):
        win._first_pick_idx = 1
        win._picked_atoms = {"Atom 1": 1}
        win._cancel_bond_pick()
        assert win._first_pick_idx is None
        msg = win.context.show_status_message.call_args[0][0]
        assert "cleared" in msg


class TestNearestHelpersDirect:
    @pytest.fixture
    def win(self, qapp):
        ctx = _real_ctx(mol=_real_mol())
        w = _bondrn.BondEditorWindow(context=ctx)
        yield w
        w.update_timer.stop()
        w.destroy()

    def test_nearest_atom_to_point(self, win):
        mol = win.context.current_molecule
        idx = win._nearest_atom_to_point(mol, (1.4, 0.0, 0.0))
        assert idx == 1

    def test_nearest_bond_to_point_within_tolerance(self, win):
        mol = win.context.current_molecule
        pair = win._nearest_bond_to_point(mol, (0.75, 0.0, 0.0))
        assert pair == (0, 1)

    def test_nearest_bond_to_point_out_of_range(self, win):
        mol = win.context.current_molecule
        pair = win._nearest_bond_to_point(mol, (50.0, 50.0, 50.0))
        assert pair is None

    def test_select_bond_row_by_pair_scrolls_and_reports(self, win):
        win._select_bond_row_by_pair((1, 2))
        selected_rows = sorted({i.row() for i in win.table.selectedIndexes()})
        assert selected_rows == [1]
        msg = win.context.show_status_message.call_args[0][0]
        assert "Selected bond 1-2" in msg

    def test_select_bond_row_by_pair_no_match(self, win):
        win.context.show_status_message.reset_mock()
        win._select_bond_row_by_pair((5, 6))
        assert len(win.table.selectedIndexes()) == 0


class TestEditOperationsRealChem:
    @pytest.fixture
    def win(self, qapp):
        ctx = _real_ctx(mol=_real_mol())
        w = _bondrn.BondEditorWindow(context=ctx)
        yield w
        w.update_timer.stop()
        w.destroy()

    def test_add_bond_success(self, win):
        win.add_bond(0, 2)
        new_mol = win.context.current_molecule
        assert new_mol.GetBondBetweenAtoms(0, 2) is not None
        win.context.push_undo_checkpoint.assert_called()

    def test_add_bond_self_bond_warns(self, win):
        win.context.show_status_message.reset_mock()
        win.add_bond(0, 0)
        msg = win.context.show_status_message.call_args[0][0]
        assert "itself" in msg

    def test_add_bond_existing_bond_warns(self, win):
        win.context.show_status_message.reset_mock()
        win.add_bond(0, 1)
        msg = win.context.show_status_message.call_args[0][0]
        assert "already exists" in msg

    def test_commit_redraws_once_and_keeps_camera(self, win):
        """The current_mol setter already redraws; no extra refresh or camera reset."""
        win.add_bond(0, 2)
        win.context.refresh_3d_view.assert_not_called()
        win.context.reset_3d_camera.assert_not_called()
        win.context.push_undo_checkpoint.assert_called_once()

    def test_add_bond_exception_shows_critical(self, win, qapp, monkeypatch):
        from PySide6.QtWidgets import QMessageBox

        calls = []
        monkeypatch.setattr(
            QMessageBox, "critical", lambda *a, **k: calls.append(a) or None
        )
        monkeypatch.setattr(
            _bondrn.Chem, "RWMol", MagicMock(side_effect=RuntimeError("boom"))
        )
        win.add_bond(0, 2)
        assert calls
        assert "Failed to add bond" in calls[0][2]

    def test_delete_selected_bonds(self, win):
        win.table.selectRow(0)
        win.delete_selected_bonds()
        new_mol = win.context.current_molecule
        assert new_mol.GetNumBonds() == 1

    def test_delete_selected_bonds_exception_shows_critical(
        self, win, qapp, monkeypatch
    ):
        from PySide6.QtWidgets import QMessageBox

        calls = []
        monkeypatch.setattr(
            QMessageBox, "critical", lambda *a, **k: calls.append(a) or None
        )
        monkeypatch.setattr(
            _bondrn.Chem, "RWMol", MagicMock(side_effect=RuntimeError("boom"))
        )
        win.table.selectRow(0)
        win.delete_selected_bonds()
        assert calls
        assert "Failed to delete bonds" in calls[0][2]

    def test_on_type_changed_updates_bond(self, win):
        win.on_type_changed(0, "Double")
        new_mol = win.context.current_molecule
        bond = new_mol.GetBondBetweenAtoms(0, 1)
        assert str(bond.GetBondType()).rsplit(".", 1)[-1] == "DOUBLE"

    def test_on_type_changed_aromatic_on_acyclic_bond_is_refused(
        self, win, qapp, monkeypatch
    ):
        """An acyclic bond cannot be aromatic, so the edit must not stick.

        It used to: sanitization failed, the fallback left atoms 0 and 1
        flagged aromatic while in no ring, and the molecule only blew up
        later in MolToMolBlock when the user pressed Optimize.
        """
        from PySide6.QtWidgets import QMessageBox

        warnings = []
        monkeypatch.setattr(
            QMessageBox, "warning", lambda *a, **k: warnings.append(a) or None
        )
        win.on_type_changed(0, "Aromatic")
        new_mol = win.context.current_molecule
        assert not new_mol.GetAtomWithIdx(0).GetIsAromatic()
        assert not new_mol.GetAtomWithIdx(1).GetIsAromatic()
        assert warnings, "the user must be told the bond type did not change"
        _Chem.MolToMolBlock(new_mol)  # the Optimize path must not raise

    def test_on_type_changed_no_pair_is_noop(self, win):
        win.table.setRowCount(0)
        win.on_type_changed(0, "Double")  # no exception

    def test_on_type_changed_exception_shows_critical(self, win, qapp, monkeypatch):
        from PySide6.QtWidgets import QMessageBox

        calls = []
        monkeypatch.setattr(
            QMessageBox, "critical", lambda *a, **k: calls.append(a) or None
        )
        monkeypatch.setattr(
            _bondrn.Chem, "RWMol", MagicMock(side_effect=RuntimeError("boom"))
        )
        win.on_type_changed(0, "Double")
        assert calls
        assert "Failed to change bond type" in calls[0][2]

    def test_commit_sanitize_fallback_on_bad_valence(self, win):
        rw = _Chem.RWMol()
        c = rw.AddAtom(_Chem.Atom(6))
        for _ in range(5):
            h = rw.AddAtom(_Chem.Atom(1))
            rw.AddBond(c, h, _Chem.BondType.SINGLE)
        win._commit(rw, "overvalent test")
        assert win.context.current_molecule.GetNumAtoms() == 6


class TestMovingSideAndBondLength:
    def test_moving_side_returns_none_for_ring_bond(self, qapp):
        ctx = _real_ctx(mol=_real_mol(ring=True))
        w = _bondrn.BondEditorWindow(context=ctx)
        mol = ctx.current_molecule
        assert w._moving_side(mol, 0, 1) is None
        w.update_timer.stop()
        w.destroy()

    def test_moving_side_non_ring_returns_far_side(self, qapp):
        ctx = _real_ctx(mol=_real_mol())
        w = _bondrn.BondEditorWindow(context=ctx)
        mol = ctx.current_molecule
        side = w._moving_side(mol, 0, 1)
        assert side == {1, 2}
        w.update_timer.stop()
        w.destroy()

    def test_on_item_changed_non_numeric_reloads(self, qapp):
        ctx = _real_ctx(mol=_real_mol())
        w = _bondrn.BondEditorWindow(context=ctx)
        item = w.table.item(0, w.COL_LEN)
        item.setText("abc")
        assert w.table.rowCount() == 2  # reload restores rows
        w.update_timer.stop()
        w.destroy()

    def test_on_item_changed_non_length_column_ignored(self, qapp):
        ctx = _real_ctx(mol=_real_mol())
        w = _bondrn.BondEditorWindow(context=ctx)
        item = w.table.item(0, w.COL_A1)
        w.on_item_changed(item)  # no exception, no-op
        w.update_timer.stop()
        w.destroy()

    def test_on_item_changed_negative_length_warns(self, qapp):
        ctx = _real_ctx(mol=_real_mol())
        w = _bondrn.BondEditorWindow(context=ctx)
        w.context.show_status_message.reset_mock()
        item = w.table.item(0, w.COL_LEN)
        item.setText("-1.0")
        msg = w.context.show_status_message.call_args[0][0]
        assert "positive" in msg
        w.update_timer.stop()
        w.destroy()

    def test_set_bond_length_moves_far_side(self, qapp):
        ctx = _real_ctx(mol=_real_mol())
        w = _bondrn.BondEditorWindow(context=ctx)
        w.set_bond_length(0, 2.0)
        new_mol = w.context.current_molecule
        conf = new_mol.GetConformer()
        p0 = conf.GetAtomPosition(0)
        p1 = conf.GetAtomPosition(1)
        dist = ((p0.x - p1.x) ** 2 + (p0.y - p1.y) ** 2 + (p0.z - p1.z) ** 2) ** 0.5
        assert dist == pytest.approx(2.0, abs=1e-6)
        w.update_timer.stop()
        w.destroy()

    def test_set_bond_length_ring_bond_refused(self, qapp):
        ctx = _real_ctx(mol=_real_mol(ring=True))
        w = _bondrn.BondEditorWindow(context=ctx)
        w.context.show_status_message.reset_mock()
        w.set_bond_length(0, 2.0)
        msg = w.context.show_status_message.call_args[0][0]
        assert "ring" in msg
        w.update_timer.stop()
        w.destroy()

    def test_set_bond_length_coincident_atoms_refused(self, qapp):
        mol = _real_mol()
        conf = mol.GetConformer()
        conf.SetAtomPosition(1, _Point3D(0.0, 0.0, 0.0))  # same as atom 0
        ctx = _real_ctx(mol=mol)
        w = _bondrn.BondEditorWindow(context=ctx)
        w.context.show_status_message.reset_mock()
        w.set_bond_length(0, 2.0)
        msg = w.context.show_status_message.call_args[0][0]
        assert "coincident" in msg
        w.update_timer.stop()
        w.destroy()

    def test_set_bond_length_no_conformer_returns_early(self, qapp):
        ctx = _real_ctx(
            mol=_FakeMol(atoms=[_FakeAtom(0), _FakeAtom(1)], bonds=[_FakeBond(0, 0, 1)])
        )
        w = _bondrn.BondEditorWindow(context=ctx)
        w.set_bond_length(0, 2.0)  # should not raise
        w.update_timer.stop()
        w.destroy()

    def test_set_bond_length_exception_shows_critical(self, qapp, monkeypatch):
        from PySide6.QtWidgets import QMessageBox

        ctx = _real_ctx(mol=_real_mol())
        w = _bondrn.BondEditorWindow(context=ctx)
        calls = []
        monkeypatch.setattr(
            QMessageBox, "critical", lambda *a, **k: calls.append(a) or None
        )
        monkeypatch.setattr(
            _bondrn.Chem, "RWMol", MagicMock(side_effect=RuntimeError("boom"))
        )
        w.set_bond_length(0, 2.0)
        assert calls
        assert "Failed to set bond length" in calls[0][2]
        w.update_timer.stop()
        w.destroy()


class TestHighlightSelectedBonds:
    @pytest.fixture
    def win(self, qapp):
        ctx = _real_ctx(mol=_real_mol())
        ctx.plotter = MagicMock()
        w = _bondrn.BondEditorWindow(context=ctx)
        yield w
        w.update_timer.stop()
        w.destroy()

    def test_no_selection_removes_actor(self, win):
        win.table.clearSelection()
        win.highlight_selected_bonds()
        win.context.plotter.remove_actor.assert_any_call("bond_editor_selection")

    def test_selection_adds_tube_mesh(self, win):
        win.table.selectRow(0)
        win.highlight_selected_bonds()
        assert win.context.plotter.add_mesh.called
        name = win.context.plotter.add_mesh.call_args[1]["name"]
        assert name == "bond_editor_selection"

    def test_camera_position_restored(self, win):
        win.context.plotter.camera_position = "cam-state"
        win.table.selectRow(0)
        win.highlight_selected_bonds()
        assert win.context.plotter.camera_position == "cam-state"

    def test_close_removes_all_actors(self, qapp):
        ctx = _real_ctx(mol=_real_mol())
        ctx.plotter = MagicMock()
        w = _bondrn.BondEditorWindow(context=ctx)
        w.close()
        ctx.plotter.remove_actor.assert_any_call("bond_editor_selection")
        ctx.plotter.remove_actor.assert_any_call("bond_editor_mode_label")
        ctx.plotter.remove_actor.assert_any_call("bond_editor_atom_labels")
        w.destroy()


# ===========================================================================
# Bond Editor — Button styles, Adjust H, Estimate from Coordinates, H-bond editing
# ===========================================================================


class TestInteractiveBtnAndEstimateBtnGUI:
    def test_interactive_btn_stylesheet_has_default_light_green_and_checked_color(
        self, qapp
    ):
        ctx = _real_ctx(mol=_real_mol())
        w = _bondrn.BondEditorWindow(context=ctx)
        sheet = w.interactive_btn.styleSheet()
        assert _bondrn.INTERACTIVE_MODE_COLOR in sheet
        assert _bondrn.INTERACTIVE_MODE_CHECKED_COLOR in sheet
        assert _bondrn.INTERACTIVE_MODE_PRESSED_COLOR in sheet
        assert "#d9f7e5" in sheet
        assert "#8ce99a" in sheet
        assert "#69db7c" in sheet
        # Interactive mode is enabled by default on launch
        assert w.interactive_btn.isChecked()
        assert w._interactive_mode is True
        assert not w.click_mode_combo.isEnabled()
        w.destroy()

    def test_estimate_btn_exists_and_connected(self, qapp):
        ctx = _real_ctx(mol=_real_mol())
        w = _bondrn.BondEditorWindow(context=ctx)
        assert hasattr(w, "estimate_btn")
        assert w.estimate_btn.text() == "Estimate Bonds"
        assert hasattr(w, "kekulize_btn")
        assert w.kekulize_btn.isCheckable()
        assert w.kekulize_btn.text() == "Kekulize"
        assert hasattr(w, "auto_kekulize_cb")
        assert w.auto_kekulize_cb.isChecked()
        assert w.auto_kekulize_cb.text() == "Auto-kekulize"
        w.destroy()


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


class TestAdjustHydrogensGUI:
    def test_adjust_hydrogens_removes_excess_with_largest_id(self, qapp):
        # Create ethane with 8 atoms (C0, C1, H2..H7)
        rw = _Chem.RWMol()
        rw.AddAtom(_Chem.Atom(6))  # 0
        rw.AddAtom(_Chem.Atom(6))  # 1
        for _ in range(6):
            rw.AddAtom(_Chem.Atom(1))  # 2, 3, 4, 5, 6, 7
        # C0 has H2, H3, H4. C1 has H5, H6, H7
        rw.AddBond(0, 1, _Chem.BondType.DOUBLE)  # Double bond makes each C over-valent!
        rw.AddBond(0, 2, _Chem.BondType.SINGLE)
        rw.AddBond(0, 3, _Chem.BondType.SINGLE)
        rw.AddBond(0, 4, _Chem.BondType.SINGLE)
        rw.AddBond(1, 5, _Chem.BondType.SINGLE)
        rw.AddBond(1, 6, _Chem.BondType.SINGLE)
        rw.AddBond(1, 7, _Chem.BondType.SINGLE)
        conf = _Chem.Conformer(8)
        for i in range(8):
            conf.SetAtomPosition(i, _Point3D(float(i), 0.0, 0.0))
        rw.AddConformer(conf, assignId=True)
        mol = rw.GetMol()

        ctx = _real_ctx(mol=mol)
        ctx.current_mol = mol
        w = _bondrn.BondEditorWindow(context=ctx)
        w.context.show_status_message.reset_mock()

        # Excess on C0 is 1 (largest H is 4), excess on C1 is 1 (largest H is 7)
        removed = w._excess_hydrogen_indices(mol)
        assert removed == [4, 7]

        w.adjust_hydrogens()
        new_mol = w.context.current_molecule
        assert new_mol.GetNumAtoms() == 6
        msg = w.context.show_status_message.call_args[0][0]
        assert "Hydrogens adjusted" in msg
        w.destroy()

    def test_adjust_hydrogens_adds_missing_hydrogens(self, qapp):
        # Molecule with C0-C1 single bond and no hydrogens
        rw = _Chem.RWMol()
        rw.AddAtom(_Chem.Atom(6))
        rw.AddAtom(_Chem.Atom(6))
        rw.AddBond(0, 1, _Chem.BondType.SINGLE)
        conf = _Chem.Conformer(2)
        conf.SetAtomPosition(0, _Point3D(0.0, 0.0, 0.0))
        conf.SetAtomPosition(1, _Point3D(1.5, 0.0, 0.0))
        rw.AddConformer(conf, assignId=True)
        mol = rw.GetMol()

        ctx = _real_ctx(mol=mol)
        ctx.current_mol = mol
        w = _bondrn.BondEditorWindow(context=ctx)
        w.adjust_hydrogens()
        new_mol = w.context.current_molecule
        # Ethane has 8 atoms (2 C + 6 H)
        assert new_mol.GetNumAtoms() == 8
        w.destroy()

    def test_adjust_hydrogens_already_explicit_shows_message(self, qapp):
        mol = _real_mol()
        mol = _Chem.AddHs(mol, addCoords=True)
        ctx = _real_ctx(mol=mol)
        ctx.current_mol = mol
        w = _bondrn.BondEditorWindow(context=ctx)
        w.context.show_status_message.reset_mock()
        w.adjust_hydrogens()
        msg = w.context.show_status_message.call_args[0][0]
        assert "Hydrogens are already explicit" in msg
        w.destroy()

    def test_adjust_hydrogens_refills_bond_deleted_radical(self, qapp):
        """Deleting a ring C-H bond, then Adjust Hydrogens, restores benzene."""
        mol = _benzene_with_deleted_ch_bonds(0)
        assert _radicals(mol) == [0]
        ctx = _real_ctx(mol=mol)
        w = _bondrn.BondEditorWindow(context=ctx)
        w.adjust_hydrogens()
        new_mol = w.context.current_mol
        assert _Chem.MolToSmiles(_Chem.RemoveHs(new_mol)) == "c1ccccc1"
        assert _radicals(new_mol) == []
        assert new_mol.GetNumAtoms() == 12
        assert len(_Chem.GetMolFrags(new_mol)) == 1
        assert "Hydrogens adjusted" in w.context.show_status_message.call_args[0][0]
        w.destroy()

    @pytest.mark.parametrize(
        "smiles",
        ["c1cc[nH]c1", "c1ccc2[nH]ccc2c1", "c1c[nH]cn1", "c1ccc2c(c1)[nH]c1ccccc12"],
    )
    @pytest.mark.parametrize("auto_kekulize", [True, False])
    def test_adjust_hydrogens_leaves_a_complete_aromatic_nh_alone(
        self, qapp, smiles, auto_kekulize
    ):
        """The N-H counted as valence 4 and lost its H, and every ring was saturated."""
        from rdkit.Chem import AllChem

        mol = _Chem.AddHs(_Chem.MolFromSmiles(smiles))
        AllChem.EmbedMolecule(mol, randomSeed=7)
        ctx = _real_ctx(mol=mol)
        w = _bondrn.BondEditorWindow(context=ctx)
        w.auto_kekulize_cb.setChecked(auto_kekulize)
        w.adjust_hydrogens()
        assert w.context.current_mol is mol
        msg = w.context.show_status_message.call_args[0][0]
        assert "already explicit" in msg
        w.destroy()

    def test_adjust_hydrogens_refills_a_ring_next_to_an_aromatic_nh(self, qapp):
        """A missing C-H is added, and the N-H and the rings stay as they were."""
        from rdkit.Chem import AllChem

        mol = _Chem.AddHs(_Chem.MolFromSmiles("c1ccc2[nH]ccc2c1"))
        AllChem.EmbedMolecule(mol, randomSeed=7)
        rw = _Chem.RWMol(mol)
        h = next(
            n.GetIdx()
            for n in rw.GetAtomWithIdx(0).GetNeighbors()
            if n.GetAtomicNum() == 1
        )
        rw.RemoveAtom(h)
        _Chem.SanitizeMol(rw)
        ctx = _real_ctx(mol=rw.GetMol())
        w = _bondrn.BondEditorWindow(context=ctx)
        w.adjust_hydrogens()
        new_mol = w.context.current_mol
        assert _Chem.MolToSmiles(_Chem.RemoveHs(new_mol)) == _Chem.CanonSmiles(
            "c1ccc2[nH]ccc2c1"
        )
        assert new_mol.GetNumAtoms() == mol.GetNumAtoms()
        w.destroy()

    def test_adjust_hydrogens_no_molecule_shows_message(self, qapp):
        ctx = _real_ctx(mol=None)
        ctx.current_mol = None
        w = _bondrn.BondEditorWindow(context=ctx)
        w.context.show_status_message.reset_mock()
        w.adjust_hydrogens()
        msg = w.context.show_status_message.call_args[0][0]
        assert "No 3D molecule" in msg
        w.destroy()


class TestEstimateFromCoordinatesGUI:
    def test_estimate_from_coordinates_real_rdkit(self, qapp):
        # Ethane geometry with corrupted bond (TRIPLE instead of SINGLE)
        rw = _Chem.RWMol()
        rw.AddAtom(_Chem.Atom(6))
        rw.AddAtom(_Chem.Atom(6))
        rw.AddBond(0, 1, _Chem.BondType.TRIPLE)
        conf = _Chem.Conformer(2)
        conf.SetAtomPosition(0, _Point3D(0.0, 0.0, 0.0))
        conf.SetAtomPosition(1, _Point3D(1.54, 0.0, 0.0))
        rw.AddConformer(conf, assignId=True)
        mol = rw.GetMol()

        ctx = _real_ctx(mol=mol)
        w = _bondrn.BondEditorWindow(context=ctx)
        w.context.show_status_message.reset_mock()
        w.estimate_from_coordinates()
        res_mol = w.context.current_molecule
        bond = res_mol.GetBondBetweenAtoms(0, 1)
        assert bond is not None
        # DetermineBonds determines SINGLE bond for C-C at 1.54 Å
        assert bond.GetBondType() == _Chem.BondType.SINGLE
        msg = w.context.show_status_message.call_args[0][0]
        assert "Estimated bonds from coordinates" in msg
        w.destroy()

    def test_estimate_from_coordinates_fallback_to_io_manager(self, qapp, monkeypatch):
        mol = _real_mol()
        ctx = _real_ctx(mol=mol)
        w = _bondrn.BondEditorWindow(context=ctx)
        mw = MagicMock()
        io = MagicMock()
        io.estimate_bonds_from_distances.return_value = 2
        mw.io_manager = io
        w.context.get_main_window = lambda: mw

        # Force DetermineBonds to fail so fallback is exercised
        from rdkit.Chem import rdDetermineBonds

        monkeypatch.setattr(
            rdDetermineBonds,
            "DetermineBonds",
            MagicMock(side_effect=RuntimeError("fail")),
        )

        w.estimate_from_coordinates()
        io.estimate_bonds_from_distances.assert_called_once()
        w.destroy()

    def test_estimate_from_coordinates_no_molecule(self, qapp):
        ctx = _real_ctx(mol=None)
        ctx.current_molecule = None
        w = _bondrn.BondEditorWindow(context=ctx)
        w.context.show_status_message.reset_mock()
        w.estimate_from_coordinates()
        msg = w.context.show_status_message.call_args[0][0]
        assert "No 3D molecule" in msg
        w.destroy()


class TestInteractiveHydrogenBondEditingGUI:
    def _make_ch_mol(self):
        # Carbon 0 at (0, 0, 0) and Hydrogen 1 at (1.09, 0, 0)
        rw = _Chem.RWMol()
        rw.AddAtom(_Chem.Atom(6))
        rw.AddAtom(_Chem.Atom(1))
        rw.AddBond(0, 1, _Chem.BondType.SINGLE)
        conf = _Chem.Conformer(2)
        conf.SetAtomPosition(0, _Point3D(0.0, 0.0, 0.0))
        conf.SetAtomPosition(1, _Point3D(1.09, 0.0, 0.0))
        rw.AddConformer(conf, assignId=True)
        mol = rw.GetMol()
        _Chem.SanitizeMol(mol)
        return mol

    def test_interactive_click_on_hydrogen_bond_cycles_order(self, qapp, monkeypatch):
        from PySide6.QtCore import Qt
        from PySide6.QtWidgets import QWidget

        mol = self._make_ch_mol()
        ctx = _real_ctx(mol=mol)
        ctx.current_mol = mol
        ctx.plotter = MagicMock()
        w = _bondrn.BondEditorWindow(context=ctx)

        widget = QWidget()
        widget.resize(400, 300)

        # Click halfway along the C-H bond: pos = (0.55, 0.0, 0.0)
        # The actor returned by the cell picker is the bond cylinder actor, NOT atom_actor
        bond_actor = object()
        atom_actor = object()
        mw = MagicMock()
        mw.view_3d_manager = MagicMock()
        mw.view_3d_manager.atom_actor = atom_actor
        w.context.get_main_window = lambda: mw
        monkeypatch.setattr(
            _vtk,
            "vtkCellPicker",
            lambda: _FakePicker(actor=bond_actor, pos=(0.55, 0.0, 0.0)),
        )

        w._interactive_mode = True
        w._interactive_click(10, 10, widget, Qt.MouseButton.LeftButton)

        # Bond between 0 and 1 should now be cycled from SINGLE to DOUBLE!
        bond = w.context.current_molecule.GetBondBetweenAtoms(0, 1)
        assert bond is not None
        assert bond.GetBondType() == _Chem.BondType.DOUBLE
        w.destroy()

    def test_interactive_right_click_on_hydrogen_bond_deletes(self, qapp, monkeypatch):
        from PySide6.QtCore import Qt
        from PySide6.QtWidgets import QWidget

        mol = self._make_ch_mol()
        ctx = _real_ctx(mol=mol)
        ctx.current_mol = mol
        ctx.plotter = MagicMock()
        w = _bondrn.BondEditorWindow(context=ctx)

        widget = QWidget()
        widget.resize(400, 300)

        bond_actor = object()
        atom_actor = object()
        mw = MagicMock()
        mw.view_3d_manager = MagicMock()
        mw.view_3d_manager.atom_actor = atom_actor
        w.context.get_main_window = lambda: mw
        monkeypatch.setattr(
            _vtk,
            "vtkCellPicker",
            lambda: _FakePicker(actor=bond_actor, pos=(0.55, 0.0, 0.0)),
        )

        w._interactive_mode = True
        w._interactive_click(10, 10, widget, Qt.MouseButton.RightButton)

        # Bond between 0 and 1 should be deleted!
        bond = w.context.current_molecule.GetBondBetweenAtoms(0, 1)
        assert bond is None
        w.destroy()


class TestKekulizeGUI:
    def _make_benzene(self):
        m = _Chem.MolFromSmiles("c1ccccc1")
        conf = _Chem.Conformer(6)
        for i in range(6):
            conf.SetAtomPosition(i, _Point3D(float(i), 0.0, 0.0))
        m.AddConformer(conf, assignId=True)
        return m

    def test_kekulize_and_aromatize_toggle(self, qapp):
        mol = self._make_benzene()
        ctx = _real_ctx(mol=mol)
        ctx.current_mol = mol
        w = _bondrn.BondEditorWindow(context=ctx)

        # Initially unchecked with label "Kekulize"
        assert not w.kekulize_btn.isChecked()
        assert w.kekulize_btn.text() == "Kekulize"

        # 1. Toggle Kekulize ON
        w.kekulize_btn.click()
        assert w.kekulize_btn.isChecked()
        assert w.kekulize_btn.text() == "Aromatize"
        mol_kek = w.context.current_molecule
        bond_types = {b.GetBondType() for b in mol_kek.GetBonds()}
        assert _Chem.BondType.AROMATIC not in bond_types
        assert _Chem.BondType.DOUBLE in bond_types
        assert _Chem.BondType.SINGLE in bond_types

        # 2. Toggle back to Aromatize
        w.kekulize_btn.click()
        assert not w.kekulize_btn.isChecked()
        assert w.kekulize_btn.text() == "Kekulize"
        mol_arom = w.context.current_molecule
        arom_types = {b.GetBondType() for b in mol_arom.GetBonds()}
        assert _Chem.BondType.AROMATIC in arom_types
        w.destroy()

    def test_kekulize_no_molecule(self, qapp):
        ctx = _real_ctx(mol=None)
        ctx.current_mol = None
        w = _bondrn.BondEditorWindow(context=ctx)
        w.context.show_status_message.reset_mock()
        w.kekulize()
        msg = w.context.show_status_message.call_args[0][0]
        assert "No molecule" in msg

        w.context.show_status_message.reset_mock()
        w.aromatize()
        msg = w.context.show_status_message.call_args[0][0]
        assert "No molecule" in msg
        w.destroy()

    def test_interactive_edit_auto_kekulizes_and_preserves_ring_double_bonds(
        self, qapp, monkeypatch
    ):
        from PySide6.QtCore import Qt
        from PySide6.QtWidgets import QWidget

        mol = self._make_benzene()
        ctx = _real_ctx(mol=mol)
        ctx.current_mol = mol
        ctx.plotter = MagicMock()
        w = _bondrn.BondEditorWindow(context=ctx)

        widget = QWidget()
        widget.resize(400, 300)

        # Click on bond 0-1
        bond_actor = object()
        atom_actor = object()
        mw = MagicMock()
        mw.view_3d_manager = MagicMock()
        mw.view_3d_manager.atom_actor = atom_actor
        w.context.get_main_window = lambda: mw
        monkeypatch.setattr(
            _vtk,
            "vtkCellPicker",
            lambda: _FakePicker(actor=bond_actor, pos=(0.5, 0.0, 0.0)),
        )

        w._interactive_mode = True
        assert w.auto_kekulize_cb.isChecked()
        w._interactive_click(10, 10, widget, Qt.MouseButton.RightButton)

        # After deleting one ring bond, the broken ring retains alternating double/single bonds!
        res_mol = w.context.current_molecule
        assert res_mol.GetNumBonds() == 5
        bond_types = {b.GetBondType() for b in res_mol.GetBonds()}
        assert _Chem.BondType.DOUBLE in bond_types
        assert _Chem.BondType.SINGLE in bond_types
        assert _Chem.BondType.AROMATIC not in bond_types
        w.destroy()

    def test_interactive_edit_without_auto_kekulize_demotes_to_single(
        self, qapp, monkeypatch
    ):
        from PySide6.QtCore import Qt
        from PySide6.QtWidgets import QWidget

        mol = self._make_benzene()
        ctx = _real_ctx(mol=mol)
        ctx.current_mol = mol
        ctx.plotter = MagicMock()
        w = _bondrn.BondEditorWindow(context=ctx)

        widget = QWidget()
        widget.resize(400, 300)

        bond_actor = object()
        atom_actor = object()
        mw = MagicMock()
        mw.view_3d_manager = MagicMock()
        mw.view_3d_manager.atom_actor = atom_actor
        w.context.get_main_window = lambda: mw
        monkeypatch.setattr(
            _vtk,
            "vtkCellPicker",
            lambda: _FakePicker(actor=bond_actor, pos=(0.5, 0.0, 0.0)),
        )

        w._interactive_mode = True
        w.auto_kekulize_cb.setChecked(False)
        w._interactive_click(10, 10, widget, Qt.MouseButton.RightButton)

        # Without auto-kekulize, all remaining bonds are demoted to SINGLE!
        res_mol = w.context.current_molecule
        assert res_mol.GetNumBonds() == 5
        bond_types = {b.GetBondType() for b in res_mol.GetBonds()}
        assert bond_types == {_Chem.BondType.SINGLE}
        w.destroy()


class TestInteractiveGestureDecisions:
    """The pick decides atom vs bond once; click/press/drag must honour it."""

    @pytest.fixture
    def win(self, qapp):
        ctx = _real_ctx(mol=_real_mol())
        ctx.plotter = MagicMock()
        w = _bondrn.BondEditorWindow(context=ctx)
        mw = MagicMock()
        mw.view_3d_manager.atom_actor = "atom-actor"
        ctx.get_main_window.return_value = mw
        w._screen_atom_index = lambda *args: None
        yield w
        w.update_timer.stop()
        w.destroy()

    @staticmethod
    def _widget():
        from PySide6.QtWidgets import QWidget

        widget = QWidget()
        widget.resize(400, 300)
        return widget

    @staticmethod
    def _types(mol):
        return [b.GetBondType() for b in mol.GetBonds()]

    def test_click_on_atom_leaves_its_bonds_alone(self, win, monkeypatch):
        from PySide6.QtCore import Qt

        before = self._types(win.context.current_mol)
        # Front surface of atom 1's sphere: within bond-picking range of C0-C1
        monkeypatch.setattr(
            _vtk,
            "vtkCellPicker",
            lambda: _FakePicker(actor="atom-actor", pos=(1.5, 0.0, 0.4)),
        )
        for button in (Qt.MouseButton.LeftButton, Qt.MouseButton.RightButton):
            win._interactive_click(10, 10, self._widget(), button)
        assert self._types(win.context.current_mol) == before
        win.context.push_undo_checkpoint.assert_not_called()

    def test_miss_away_from_bonds_changes_nothing(self, win, monkeypatch):
        from PySide6.QtCore import Qt

        before = self._types(win.context.current_mol)
        # Missed pick 0.6 A off the C0-C1 axis: outside the 0.4 A near-miss tolerance
        monkeypatch.setattr(
            _vtk,
            "vtkCellPicker",
            lambda: _FakePicker(actor=None, pos=(0.75, -0.6, 0.0)),
        )
        widget = self._widget()
        assert not win._on_plotter_press(
            10, 10, widget, None, Qt.MouseButton.LeftButton
        )
        win._interactive_click(10, 10, widget, Qt.MouseButton.LeftButton)
        assert self._types(win.context.current_mol) == before

    def test_near_miss_on_bond_still_cycles_it(self, win, monkeypatch):
        from PySide6.QtCore import Qt

        monkeypatch.setattr(
            _vtk,
            "vtkCellPicker",
            lambda: _FakePicker(actor=None, pos=(0.75, -0.3, 0.0)),
        )
        win._interactive_click(10, 10, self._widget(), Qt.MouseButton.LeftButton)
        bond = win.context.current_mol.GetBondBetweenAtoms(0, 1)
        assert bond.GetBondType() == _Chem.BondType.DOUBLE

    def test_camera_drag_after_atom_click_does_not_create_bond(self, win):
        from PySide6.QtCore import Qt

        widget = self._widget()
        win.add_bond = MagicMock()
        mol = win.context.current_mol
        # Click on atom 0: press claims it, release in place
        win._interactive_pick = lambda *a: (mol, (0, 0, 0), 0, None)
        assert win._on_plotter_press(10, 10, widget, None, Qt.MouseButton.LeftButton)
        win._on_plotter_click(10, 10, widget, None, Qt.MouseButton.LeftButton)
        # Camera drag from empty space that ends over atom 2
        win._interactive_pick = lambda *a: (mol, (5, 5, 5), None, None)
        assert not win._on_plotter_press(
            50, 50, widget, None, Qt.MouseButton.LeftButton
        )
        win._interactive_pick = lambda *a: (mol, (1.5, 1.2, 0), 2, None)
        win._on_plotter_drag(200, 200, widget, None, Qt.MouseButton.LeftButton)
        win.add_bond.assert_not_called()

    def test_drag_between_atoms_creates_bond(self, win):
        from PySide6.QtCore import Qt

        widget = self._widget()
        win.add_bond = MagicMock()
        mol = win.context.current_mol
        win._interactive_pick = lambda *a: (mol, (0, 0, 0), 0, None)
        assert win._on_plotter_press(10, 10, widget, None, Qt.MouseButton.LeftButton)
        win._interactive_pick = lambda *a: (mol, (1.5, 1.2, 0), 2, None)
        win._on_plotter_drag(200, 200, widget, None, Qt.MouseButton.LeftButton)
        win.add_bond.assert_called_once_with(0, 2)

    def test_right_press_on_atom_does_not_arm_drag(self, win):
        from PySide6.QtCore import Qt

        mol = win.context.current_mol
        win._interactive_pick = lambda *a: (mol, (0, 0, 0), 0, None)
        assert win._on_plotter_press(
            10, 10, self._widget(), None, Qt.MouseButton.RightButton
        )
        assert win._drag_start_atom is None

    def test_toggling_interactive_mode_drops_pending_create_pick(self, win):
        win.interactive_btn.setChecked(False)
        win.click_mode_combo.setCurrentText("Create bond")
        win._create_bond_pick(0)
        assert win._first_pick_idx == 0
        win.interactive_btn.setChecked(True)
        assert win._first_pick_idx is None
        assert win._picked_atoms == {}
        win.context.plotter.remove_actor.assert_any_call("bond_editor_mode_label")


def test_interactive_cycle_advances_kekule_single_ring_bond(qapp, monkeypatch):
    """Read from the aromatic molecule, every ring bond looked "aromatic" and
    went to single, so the Kekule single bonds could never be changed."""
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QWidget

    mol = _Chem.MolFromSmiles("c1ccccc1")
    conf = _Chem.Conformer(6)
    for i in range(6):
        conf.SetAtomPosition(i, _Point3D(float(i), 0.0, 0.0))
    mol.AddConformer(conf, assignId=True)
    kek = _Chem.RWMol(mol)
    _Chem.Kekulize(kek, clearAromaticFlags=True)
    single = next(b for b in kek.GetBonds() if b.GetBondType() == _Chem.BondType.SINGLE)
    pair = (single.GetBeginAtomIdx(), single.GetEndAtomIdx())

    ctx = _real_ctx(mol=mol)
    ctx.plotter = MagicMock()
    w = _bondrn.BondEditorWindow(context=ctx)
    try:
        assert w.auto_kekulize_cb.isChecked()
        w._interactive_pick = lambda *a: (mol, (0, 0, 0), None, pair)
        widget = QWidget()
        w._interactive_click(10, 10, widget, Qt.MouseButton.LeftButton)
        got = ctx.current_mol.GetBondBetweenAtoms(*pair).GetBondType()
        assert got == _Chem.BondType.DOUBLE
    finally:
        w.update_timer.stop()
        w.destroy()


@pytest.mark.parametrize('value', [float('nan'), float('inf'), -1.0, 0.0])
def test_invalid_bond_length_preserves_molecule(qapp, value):
    ctx = _real_ctx(mol=_real_mol())
    win = _bondrn.BondEditorWindow(ctx)
    before = ctx.current_molecule
    win.set_bond_length(0, value)
    assert ctx.current_molecule is before
    ctx.push_undo_checkpoint.assert_not_called()
    win.close()


# ===========================================================================
# Bond-creation preview (light blue dashed line)
# ===========================================================================


def _move_event(xy, buttons):
    from PySide6.QtCore import QEvent, QPointF, Qt
    from PySide6.QtGui import QMouseEvent

    return QMouseEvent(
        QEvent.Type.MouseMove,
        QPointF(*xy),
        QPointF(*xy),
        Qt.MouseButton.NoButton,
        buttons,
        Qt.KeyboardModifier.NoModifier,
    )


class TestClickFilterMoveCallbacks:
    def test_move_during_claimed_gesture_reaches_move_callback(self, qapp):
        from PySide6.QtCore import Qt

        moves, hovers = [], []
        f = _bond._ClickFilter(
            lambda *a: None,
            press_callback=lambda *a: True,
            move_callback=lambda x, y, obj: moves.append((x, y)),
            hover_callback=lambda x, y, obj: hovers.append((x, y)),
        )
        press, _ = TestClickFilter()._events((10, 10), (10, 10))
        obj = MagicMock()
        f.eventFilter(obj, press)
        assert f.eventFilter(obj, _move_event((40, 50), Qt.MouseButton.LeftButton))
        assert moves == [(40, 50)]
        assert hovers == []

    def test_move_during_camera_drag_is_not_reported(self, qapp):
        from PySide6.QtCore import Qt

        moves = []
        f = _bond._ClickFilter(
            lambda *a: None,
            press_callback=lambda *a: False,
            move_callback=lambda x, y, obj: moves.append((x, y)),
        )
        press, _ = TestClickFilter()._events((10, 10), (10, 10))
        obj = MagicMock()
        f.eventFilter(obj, press)
        assert not f.eventFilter(obj, _move_event((40, 50), Qt.MouseButton.LeftButton))
        assert moves == []

    def test_hover_reaches_hover_callback_and_passes_through(self, qapp):
        from PySide6.QtCore import Qt

        hovers = []
        f = _bond._ClickFilter(
            lambda *a: None, hover_callback=lambda x, y, obj: hovers.append((x, y))
        )
        assert not f.eventFilter(
            MagicMock(), _move_event((7, 8), Qt.MouseButton.NoButton)
        )
        assert hovers == [(7, 8)]


class TestDashedSegments:
    def test_dashes_cover_the_segment_and_stop_at_the_end(self):
        points, lines = _bondrn.BondEditorWindow._dashed_segments(
            (0, 0, 0), (1.0, 0, 0), dash=0.2, gap=0.1
        )
        # dashes start at 0, 0.3, 0.6, 0.9 -> 4 dashes, last one clipped to 1.0
        assert len(points) == 8
        assert list(lines[:3]) == [2, 0, 1]
        assert len(lines) == 12
        _np.testing.assert_allclose(points[0], (0, 0, 0))
        _np.testing.assert_allclose(points[1], (0.2, 0, 0))
        _np.testing.assert_allclose(points[-1], (1.0, 0, 0))
        assert all(0.0 <= p[0] <= 1.0 for p in points)

    def test_coincident_ends_give_no_dashes(self):
        assert _bondrn.BondEditorWindow._dashed_segments((1, 2, 3), (1, 2, 3)) is None


class _FakeRenderer:
    """Display<->world with a fixed depth and w=2, enough to check the wiring."""

    def __init__(self):
        self.display_point = None

    def SetWorldPoint(self, x, y, z, w):
        self._world = (x, y, z)

    def WorldToDisplay(self):
        pass

    def GetDisplayPoint(self):
        return (0.0, 0.0, 0.5)

    def SetDisplayPoint(self, x, y, z):
        self.display_point = (x, y, z)

    def DisplayToWorld(self):
        pass

    def GetWorldPoint(self):
        x, y, z = self.display_point
        return (2 * x, 2 * y, 2 * z, 2.0)


class TestBondPreview:
    @pytest.fixture
    def win(self, qapp):
        ctx = _real_ctx(mol=_real_mol())
        ctx.plotter = MagicMock()
        ctx.plotter.renderer = _FakeRenderer()
        w = _bondrn.BondEditorWindow(context=ctx)
        yield w
        w.update_timer.stop()
        w.destroy()

    @staticmethod
    def _widget():
        return TestInteractiveGestureDecisions._widget()

    @staticmethod
    def _preview_calls(plotter):
        return [
            c
            for c in plotter.add_mesh.call_args_list
            if c[1].get("name") == "bond_editor_bond_preview"
        ]

    def test_drag_from_atom_snaps_preview_to_hovered_atom(self, win):
        from PySide6.QtCore import Qt

        widget = self._widget()
        mol = win.context.current_mol
        win.add_bond = MagicMock()
        win._interactive_pick = lambda *a: (mol, (0, 0, 0), 0, None)
        assert win._on_plotter_press(10, 10, widget, None, Qt.MouseButton.LeftButton)
        win._interactive_pick = lambda *a: (mol, (1.5, 1.2, 0), 2, None)
        win._on_plotter_move(200, 200, widget)
        calls = self._preview_calls(win.context.plotter)
        assert len(calls) == 1
        kwargs = calls[0][1]
        assert kwargs["color"] == _bondrn.BOND_PREVIEW_COLOR
        assert kwargs["pickable"] is False
        assert kwargs["reset_camera"] is False
        pts = _np.asarray(calls[0][0][0].points)
        _np.testing.assert_allclose(pts[0], (0, 0, 0), atol=1e-6)
        _np.testing.assert_allclose(pts[-1], (1.5, 1.2, 0), atol=1e-6)
        assert len(pts) > 2  # dashed, not one solid segment

        win._on_plotter_drag(200, 200, widget, None, Qt.MouseButton.LeftButton)
        win.context.plotter.remove_actor.assert_any_call("bond_editor_bond_preview")
        assert win._preview_shown is False
        win.add_bond.assert_called_once_with(0, 2)

    def test_drag_over_empty_space_follows_pointer(self, win):
        widget = self._widget()
        mol = win.context.current_mol
        win._drag_start_atom = 0
        win._interactive_pick = lambda *a: (mol, (9, 9, 9), None, None)
        win._on_plotter_move(100, 100, widget)
        renderer = win.context.plotter.renderer
        ratio = widget.devicePixelRatioF()
        assert renderer.display_point == (
            100 * ratio,
            (widget.height() - 100) * ratio,
            0.5,
        )
        pts = _np.asarray(self._preview_calls(win.context.plotter)[0][0][0].points)
        _np.testing.assert_allclose(pts[-1], renderer.display_point, atol=1e-6)

    def test_no_preview_without_drag_or_on_the_start_atom(self, win):
        widget = self._widget()
        mol = win.context.current_mol
        # No drag armed: moving does nothing.
        win._on_plotter_move(100, 100, widget)
        # Pointer still on the start atom, projected onto the atom itself.
        win._drag_start_atom = 0
        win._interactive_pick = lambda *a: (mol, (0, 0, 0), 0, None)
        win._cursor_world_point = lambda *a: (0.0, 0.0, 0.0)
        win._on_plotter_move(10, 10, widget)
        assert self._preview_calls(win.context.plotter) == []

    def test_short_click_after_preview_clears_it(self, win):
        from PySide6.QtCore import Qt

        widget = self._widget()
        mol = win.context.current_mol
        win._interactive_pick = lambda *a: (mol, (0, 0, 0), 0, None)
        win._on_plotter_press(10, 10, widget, None, Qt.MouseButton.LeftButton)
        win._interactive_pick = lambda *a: (mol, (1.5, 1.2, 0), 2, None)
        win._on_plotter_move(12, 12, widget)
        assert win._preview_shown
        win._interactive_pick = lambda *a: (mol, (0, 0, 0), 0, None)
        win._on_plotter_click(12, 12, widget, None, Qt.MouseButton.LeftButton)
        assert not win._preview_shown
        assert win._drag_start_atom is None

    def test_create_mode_hover_previews_after_first_pick(self, win):
        widget = self._widget()
        mol = win.context.current_mol
        win.interactive_btn.setChecked(False)
        win.click_mode_combo.setCurrentText("Create bond")
        win._interactive_pick = lambda *a: (mol, (1.5, 1.2, 0), 2, None)
        win._on_plotter_hover(50, 50, widget)
        assert self._preview_calls(win.context.plotter) == []
        win._create_bond_pick(0)
        win._on_plotter_hover(50, 50, widget)
        assert len(self._preview_calls(win.context.plotter)) == 1
        win._create_bond_pick(2)
        assert not win._preview_shown
        assert win.context.current_mol.GetBondBetweenAtoms(0, 2) is not None

    def test_hover_ignored_in_interactive_and_select_modes(self, win):
        widget = self._widget()
        win._first_pick_idx = 0
        win._on_plotter_hover(50, 50, widget)  # interactive mode
        win.interactive_btn.setChecked(False)
        win.click_mode_combo.setCurrentText("Select bond")
        win._first_pick_idx = 0
        win._on_plotter_hover(50, 50, widget)
        assert self._preview_calls(win.context.plotter) == []

    def test_cancel_and_mode_toggle_clear_preview(self, win):
        widget = self._widget()
        mol = win.context.current_mol
        win.interactive_btn.setChecked(False)
        win.click_mode_combo.setCurrentText("Create bond")
        win._interactive_pick = lambda *a: (mol, (1.5, 1.2, 0), 2, None)
        win._create_bond_pick(0)
        win._on_plotter_hover(50, 50, widget)
        win._cancel_bond_pick()
        assert not win._preview_shown
        win._create_bond_pick(0)
        win._on_plotter_hover(50, 50, widget)
        assert win._preview_shown
        win.interactive_btn.setChecked(True)
        assert not win._preview_shown

    def test_clear_without_preview_does_not_render(self, win):
        win.context.plotter.render.reset_mock()
        win._clear_bond_preview()
        win.context.plotter.render.assert_not_called()

    def test_preview_failure_is_silenced(self, win):
        win._drag_start_atom = 0
        win._interactive_pick = MagicMock(side_effect=RuntimeError("boom"))
        win._on_plotter_move(10, 10, self._widget())
        assert not win._preview_shown

    def test_close_removes_preview_actor(self, win):
        win.close()
        win.context.plotter.remove_actor.assert_any_call("bond_editor_bond_preview")


class TestBondPreviewAtomLabels:
    """The start atom and a snapped target are annotated while bonding."""

    win = TestBondPreview.win

    @staticmethod
    def _labels(plotter):
        call = plotter.add_point_labels.call_args
        return call[0][1] if call else None

    def test_drag_labels_start_then_snapped_target_then_clears(self, win):
        from PySide6.QtCore import Qt

        widget = TestBondPreview._widget()
        mol = win.context.current_mol
        plotter = win.context.plotter
        win.add_bond = MagicMock()
        win._interactive_pick = lambda *a: (mol, (0, 0, 0), 0, None)
        win._on_plotter_press(10, 10, widget, None, Qt.MouseButton.LeftButton)
        # Off any atom: only the start atom is labelled.
        win._interactive_pick = lambda *a: (mol, (9, 9, 9), None, None)
        win._on_plotter_move(100, 100, widget)
        assert win._picked_atoms == {"Atom 1": 0}
        assert self._labels(plotter) == ["0 (C)"]
        # Snapped onto atom 2: both atoms labelled.
        win._interactive_pick = lambda *a: (mol, (1.5, 1.2, 0), 2, None)
        win._on_plotter_move(200, 200, widget)
        assert self._labels(plotter) == ["0 (C)", "2 (O)"]
        # Release clears the labels along with the line.
        plotter.remove_actor.reset_mock()
        win._on_plotter_drag(200, 200, widget, None, Qt.MouseButton.LeftButton)
        assert win._picked_atoms == {}
        plotter.remove_actor.assert_any_call("bond_editor_atom_labels")

    def test_unchanged_labels_are_not_redrawn(self, win):
        widget = TestBondPreview._widget()
        mol = win.context.current_mol
        win._drag_start_atom = 0
        win._interactive_pick = lambda *a: (mol, (1.5, 1.2, 0), 2, None)
        win._on_plotter_move(200, 200, widget)
        win._on_plotter_move(201, 201, widget)
        assert win.context.plotter.add_point_labels.call_count == 1

    def test_create_mode_hover_adds_and_drops_target_label(self, win):
        widget = TestBondPreview._widget()
        mol = win.context.current_mol
        win.interactive_btn.setChecked(False)
        win.click_mode_combo.setCurrentText("Create bond")
        win._create_bond_pick(0)
        win._interactive_pick = lambda *a: (mol, (1.5, 1.2, 0), 2, None)
        win._on_plotter_hover(50, 50, widget)
        assert win._picked_atoms == {"Atom 1": 0, "Atom 2": 2}
        win._interactive_pick = lambda *a: (mol, (9, 9, 9), None, None)
        win._on_plotter_hover(60, 60, widget)
        # The first pick stays labelled when the pointer leaves the target.
        assert win._picked_atoms == {"Atom 1": 0}


class TestEditsNextToAromaticRingsAndMetals:
    @pytest.fixture
    def edit(self, qapp, monkeypatch):
        windows = []
        self.warnings = []
        monkeypatch.setattr(
            _bondrn.QMessageBox,
            "warning",
            staticmethod(lambda *args, **kwargs: self.warnings.append(args)),
        )

        def _open(mol, constraints=()):
            ctx = _real_ctx(mol=mol)
            w = _bondrn.BondEditorWindow(context=ctx)
            ctx.get_main_window.return_value = SimpleNamespace(
                edit_3d_manager=SimpleNamespace(constraints_3d=list(constraints))
            )
            windows.append(w)
            return w

        yield _open
        for w in windows:
            w.update_timer.stop()
            w.destroy()

    @staticmethod
    def _embedded(smiles):
        from rdkit.Chem import AllChem

        mol = _Chem.AddHs(_Chem.MolFromSmiles(smiles))
        assert AllChem.EmbedMolecule(mol, randomSeed=7) == 0
        for atom in mol.GetAtoms():
            atom.SetNoImplicit(True)
        return mol

    def test_type_change_keeps_the_bond_orders_of_the_rings(self, edit):
        """Regression: C-O to Double made every ring of the molecule saturated."""
        mol = self._embedded("Oc1ccc(cc1)-c1ccccc1")
        w = edit(mol)
        bond = mol.GetBondBetweenAtoms(0, 1)
        row = next(
            r
            for r in range(w.table.rowCount())
            if set(w._row_bond_atoms(r)) == {bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()}
        )
        w.on_type_changed(row, "Double")
        after = w.context.current_molecule
        assert after.GetBondBetweenAtoms(0, 1).GetBondType() == _Chem.BondType.DOUBLE
        # three in each ring and the new C=O: no bond order is lost
        orders = [b.GetBondType() for b in after.GetBonds()]
        assert orders.count(_Chem.BondType.DOUBLE) == 7
        assert sum(a.GetNumRadicalElectrons() for a in after.GetAtoms()) == 0
        assert "RDKit does not accept" in w.context.show_status_message.call_args[0][0]

    def test_estimate_with_a_wrong_charge_says_bonds_are_single(self, edit):
        """Regression: reported as a success although the double bonds were lost."""
        mol = self._embedded("CC(=O)[O-]")
        for atom in mol.GetAtoms():
            atom.SetFormalCharge(0)
        mol.SetIntProp("_xyz_charge", 3)
        w = edit(mol)

        def _bonds(rw):
            for b, e in ((0, 1), (1, 2), (1, 3), (0, 4), (0, 5), (0, 6)):
                rw.AddBond(b, e, _Chem.BondType.SINGLE)
            return 6

        w.context.get_main_window().io_manager = SimpleNamespace(
            estimate_bonds_from_distances=_bonds
        )
        w.estimate_from_coordinates()
        assert "single" in w.context.show_status_message.call_args[0][0]
        assert "+3" in self.warnings[0][2]

    @pytest.mark.parametrize("ligand", ["O", "N"])
    def test_adjust_h_keeps_hydrogens_of_a_coordinated_ligand(self, edit, ligand):
        rw = _Chem.RWMol(self._embedded(ligand))
        n_atoms = rw.GetNumAtoms()
        metal = rw.AddAtom(_Chem.Atom(30))
        rw.GetAtomWithIdx(metal).SetNoImplicit(True)
        rw.AddBond(0, metal, _Chem.BondType.SINGLE)
        rw.GetConformer().SetAtomPosition(metal, _Point3D(0.0, 0.0, 2.1))
        rw.UpdatePropertyCache(strict=False)
        w = edit(rw.GetMol())
        w.adjust_hydrogens()
        assert w.context.current_molecule.GetNumAtoms() == n_atoms + 1

    def test_constraints_follow_hydrogens_removed_by_adjust(self, edit):
        rw = _Chem.RWMol(self._embedded("CC"))
        rw.GetAtomWithIdx(0).SetAtomicNum(7)  # now has one H too many
        rw.UpdatePropertyCache(strict=False)
        last = rw.GetNumAtoms() - 1
        w = edit(rw.GetMol(), [["Distance", [1, last], 1.1]])
        w.adjust_hydrogens()
        manager = w.context.get_main_window().edit_3d_manager
        assert manager.constraints_3d == [["Distance", [1, last - 1], 1.1]]
        assert "+0, -1" in w.context.show_status_message.call_args[0][0]
