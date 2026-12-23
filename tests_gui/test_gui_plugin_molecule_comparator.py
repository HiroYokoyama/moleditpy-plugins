"""
Headless GUI tests for the Molecule Comparator plugin.

Covers: MoleculeComparator.

Real PySide6 is used (QT_QPA_PLATFORM=offscreen); chemistry libs are MagicMocked.
Run via: python tests_gui/run_gui_tests.py tests_gui/test_gui_plugin_molecule_comparator.py
"""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace
from unittest.mock import MagicMock

import pytest

from conftest import load_plugin_for_gui, mock_chemistry_imports, patch_mock_attr

PLUGINS_DIR = Path(__file__).resolve().parents[1] / "plugins"

COMPARATOR_PATH = PLUGINS_DIR / "Molecule_Comparator" / "molecule_comparator.py"

with mock_chemistry_imports():
    _comparator = load_plugin_for_gui(COMPARATOR_PATH)


@pytest.fixture(autouse=True)
def _no_modal_dialogs(monkeypatch):
    """A real QMessageBox blocks the offscreen run forever; stub all of them.

    Tests that care about a dialog patch it again with their own mock.
    """
    for name in ("warning", "critical", "information", "question"):
        monkeypatch.setattr(_comparator.QMessageBox, name, MagicMock(), raising=False)


def _ctx_no_mol() -> MagicMock:
    """Context with no main window and no active molecule."""
    ctx = MagicMock()
    ctx.get_main_window.return_value = None
    ctx.current_mol = None
    ctx.current_molecule = None
    return ctx


# ===========================================================================
# MoleculeComparator  (visible plugin: "Molecule Comparator")
# ===========================================================================


class TestMoleculeComparator:
    """MoleculeComparator with no main window."""

    @pytest.fixture
    def comp(self, qapp):
        ctx = _ctx_no_mol()
        w = _comparator.MoleculeComparator(context=ctx)
        yield w
        w.destroy()

    def test_creates_without_error(self, comp):
        assert comp is not None

    def test_window_title(self, comp):
        assert comp.windowTitle() == "Molecule Comparator"

    def test_mol_list_initially_empty(self, comp):
        assert comp.mol_list.count() == 0

    def test_molecules_list_initially_empty(self, comp):
        assert comp.molecules == []

    def test_style_combo_default_sticks(self, comp):
        assert comp.combo_style.currentText() == "Sticks"

    def test_style_combo_has_four_options(self, comp):
        assert comp.combo_style.count() == 4

    def test_align_method_default(self, comp):
        assert comp.combo_align_method.currentText() == "Substructure (MCS)"

    def test_ignore_hydrogens_unchecked_by_default(self, comp):
        assert not comp.check_ignore_hs.isChecked()

    def test_wireframe_lighting_unchecked_by_default(self, comp):
        assert not comp.check_wireframe_lighting.isChecked()

    def test_add_current_button_exists(self, comp):
        assert comp.btn_add_current.text() == "Add Current"

    def test_align_button_exists(self, comp):
        assert comp.btn_align.text() == "Align & Calculate RMSD"


# ===========================================================================
# Helpers: comparator with visualization side effects stubbed out
# ===========================================================================


def _make_comp(qapp_unused=None):
    ctx = _ctx_no_mol()
    w = _comparator.MoleculeComparator(context=ctx)
    w.update_visualization = MagicMock()
    w.update_wireframe_lighting = MagicMock()
    w.reset_view = MagicMock()
    return w, ctx


def _fake_entry_mol(name=None):
    mol = MagicMock()
    mol.HasProp.return_value = name is not None
    mol.GetProp.return_value = name
    # The comparator refuses a molecule with no conformer to overlay.
    mol.GetNumConformers.return_value = 1
    return mol


def _add_mols(w, n):
    for i in range(n):
        w.molecules.append(
            {
                "name": f"M{i}",
                "mol": MagicMock(),
                "color": "#ff0000",
                "scope": "Carbon Only",
                "rms": None,
            }
        )
    w.update_list()


# ===========================================================================
# Molecule list management
# ===========================================================================


class TestComparatorListManagement:
    def test_add_current_without_molecule_warns(self, qapp):
        w, ctx = _make_comp()
        with pytest.MonkeyPatch.context() as mp:
            warned = MagicMock()
            mp.setattr(_comparator.QMessageBox, "warning", warned)
            w.add_current_molecule()
            warned.assert_called_once()
        assert w.molecules == []
        w.destroy()

    def test_add_current_uses_mol_name_prop(self, qapp):
        w, ctx = _make_comp()
        ctx.current_molecule = _fake_entry_mol("benzene")
        w.add_current_molecule()
        assert w.molecules[0]["name"] == "benzene"
        w.destroy()

    def test_add_current_falls_back_to_numbered_name(self, qapp):
        w, ctx = _make_comp()
        ctx.current_molecule = _fake_entry_mol(None)
        w.add_current_molecule()
        assert w.molecules[0]["name"] == "Mol 1"
        w.destroy()

    def test_add_current_cycles_default_colors(self, qapp):
        w, ctx = _make_comp()
        ctx.current_molecule = _fake_entry_mol(None)
        w.add_current_molecule()
        w.add_current_molecule()
        colors = _comparator.DEFAULT_COLORS
        assert w.molecules[0]["color"] == colors[0]
        assert w.molecules[1]["color"] == colors[1]
        w.destroy()

    def test_update_list_marks_reference_and_selects_last(self, qapp):
        w, ctx = _make_comp()
        _add_mols(w, 3)
        assert w.mol_list.item(0).text() == "M0 (Ref)"
        assert w.mol_list.item(1).text() == "M1"
        assert w.mol_list.currentRow() == 2
        w.destroy()

    def test_set_as_reference_moves_selected_to_top(self, qapp):
        w, ctx = _make_comp()
        _add_mols(w, 3)
        w.mol_list.setCurrentRow(2)
        w.set_as_reference()
        assert [m["name"] for m in w.molecules] == ["M2", "M0", "M1"]
        assert w.mol_list.item(0).text() == "M2 (Ref)"
        w.destroy()

    def test_set_as_reference_noop_for_reference_row(self, qapp):
        w, ctx = _make_comp()
        _add_mols(w, 2)
        w.mol_list.setCurrentRow(0)
        w.set_as_reference()
        assert [m["name"] for m in w.molecules] == ["M0", "M1"]
        w.destroy()

    def test_remove_molecule_removes_current_row(self, qapp):
        w, ctx = _make_comp()
        _add_mols(w, 2)
        w.mol_list.setCurrentRow(0)
        w.remove_molecule()
        assert [m["name"] for m in w.molecules] == ["M1"]
        w.destroy()

    def test_remove_molecule_noop_without_selection(self, qapp):
        w, ctx = _make_comp()
        w.remove_molecule()
        assert w.molecules == []
        w.destroy()


# ===========================================================================
# Selection-driven UI state
# ===========================================================================


class TestComparatorSelectionState:
    def test_invalid_row_disables_color_and_scope(self, qapp):
        w, ctx = _make_comp()
        w.on_selection_changed(-1)
        assert not w.btn_color.isEnabled()
        assert not w.combo_scope.isEnabled()
        w.destroy()

    def test_valid_row_enables_and_reflects_scope(self, qapp):
        w, ctx = _make_comp()
        _add_mols(w, 1)
        w.molecules[0]["scope"] = "All Atoms"
        w.on_selection_changed(0)
        assert w.btn_color.isEnabled()
        assert w.combo_scope.isEnabled()
        assert w.combo_scope.currentText() == "All Atoms"
        w.destroy()

    def test_change_scope_updates_entry(self, qapp):
        w, ctx = _make_comp()
        _add_mols(w, 1)
        w.mol_list.setCurrentRow(0)
        w.combo_scope.setCurrentText("All Atoms")
        w.change_scope()
        assert w.molecules[0]["scope"] == "All Atoms"
        w.destroy()

    def test_text_color_black_on_light_white_on_dark(self, qapp):
        w, ctx = _make_comp()
        assert w._get_text_color_for_background("#ffffff") == "black"
        assert w._get_text_color_for_background("#000000") == "white"
        assert w._get_text_color_for_background("garbage") == "black"
        w.destroy()


# ===========================================================================
# Results table / clipboard
# ===========================================================================


class TestComparatorResults:
    def test_results_table_formats_rms_states(self, qapp):
        w, ctx = _make_comp()
        _add_mols(w, 3)
        w.molecules[0]["rms"] = 0.0
        w.molecules[1]["rms"] = -1.0
        w.molecules[2]["rms"] = None
        w.update_results_table()
        assert w.table_results.item(0, 1).text() == "0.0000"
        assert w.table_results.item(1, 1).text() == "N/A"
        assert w.table_results.item(2, 1).text() == "-"
        w.destroy()

    def test_copy_results_noop_when_empty(self, qapp):
        from PySide6.QtWidgets import QApplication

        w, ctx = _make_comp()
        QApplication.clipboard().setText("sentinel")
        w.copy_results_to_clipboard()
        assert QApplication.clipboard().text() == "sentinel"
        w.destroy()

    def test_copy_results_writes_tsv(self, qapp):
        from PySide6.QtWidgets import QApplication

        w, ctx = _make_comp()
        _add_mols(w, 2)
        w.molecules[0]["rms"] = 0.0
        w.molecules[1]["rms"] = 1.23456
        w.copy_results_to_clipboard()
        text = QApplication.clipboard().text()
        assert text.splitlines() == [
            "Molecule\tRMSD (Å)\tMatched atoms",
            "M0\t0.0000\t-",
            "M1\t1.2346\t-",
        ]
        ctx.show_status_message.assert_called_with("Results copied to clipboard", 3000)
        w.destroy()

    def test_run_alignment_needs_two_molecules(self, qapp):
        w, ctx = _make_comp()
        _add_mols(w, 1)
        w.run_alignment()
        assert not hasattr(w, "progress_dialog")
        w.destroy()


# ===========================================================================
# Close / cleanup behavior
# ===========================================================================


class TestComparatorCleanup:
    def _closable(self):
        w, ctx = _make_comp()
        w.mw = MagicMock()  # cleanup path touches mw.view_3d_manager
        w.exit_3d_only_mode = MagicMock()
        ctx.draw_molecule_3d.reset_mock()  # construction already draws once
        return w, ctx

    def test_cleanup_redraws_current_molecule(self, qapp):
        w, ctx = self._closable()
        ctx.current_molecule = MagicMock()
        w.cleanup_and_close()
        ctx.draw_molecule_3d.assert_called_once_with(ctx.current_molecule)
        w.exit_3d_only_mode.assert_called_once()
        w.destroy()

    def test_cleanup_clears_plotter_without_molecule(self, qapp):
        w, ctx = self._closable()
        ctx.current_molecule = None
        w.cleanup_and_close()
        ctx.plotter.clear.assert_called_once()
        w.destroy()

    def test_cleanup_resets_color_overrides(self, qapp):
        w, ctx = self._closable()
        w.mw.view_3d_manager._plugin_color_overrides = {"stale": 1}
        w.cleanup_and_close()
        assert w.mw.view_3d_manager._plugin_color_overrides == {}
        w.destroy()

    def test_close_plugin_hides_window(self, qapp):
        w, ctx = self._closable()
        w.show()
        w.close_plugin()
        assert w.isHidden()
        w.destroy()


# ===========================================================================
# initialize() — document reset closes the window
# ===========================================================================


class TestComparatorInitialize:
    def test_registers_document_reset_handler(self, qapp):
        ctx = _ctx_no_mol()
        _comparator.initialize(ctx)
        ctx.register_document_reset_handler.assert_called_once()

    def test_reset_closes_open_comparator_window(self, qapp):
        ctx = _ctx_no_mol()
        handlers = []
        ctx.register_document_reset_handler.side_effect = handlers.append
        _comparator.initialize(ctx)
        mw = MagicMock()
        ctx.get_main_window.return_value = mw
        handlers[0]()
        mw.molecule_comparator_window.close.assert_called_once()


# ===========================================================================
# run(mw) module function
# ===========================================================================


class TestRunFunction:
    def test_run_noop_without_context(self, qapp):
        _comparator.PLUGIN_CONTEXT = None
        mw = MagicMock(spec=[])
        _comparator.run(mw)  # no window attribute created

    def _real_mw_namespace(self):
        # Must be a real QWidget: MoleculeComparator.__init__ passes it as the
        # Qt parent. enter_3d_only_mode() unconditionally touches
        # mw.ui_manager / mw.init_manager (no hasattr guard on those two), so
        # both must exist too.
        from PySide6.QtWidgets import QWidget

        mw = QWidget()
        mw.ui_manager = SimpleNamespace()
        mw.init_manager = SimpleNamespace()
        mw.view_3d_manager = MagicMock()  # touched by cleanup_and_close/change_style
        return mw

    def test_run_unwraps_host(self, qapp):
        ctx = _ctx_no_mol()
        ctx.get_main_window.return_value = self._real_mw_namespace()
        _comparator.PLUGIN_CONTEXT = ctx
        inner_mw = SimpleNamespace()
        wrapper = SimpleNamespace(host=inner_mw)
        _comparator.run(wrapper)
        assert hasattr(inner_mw, "molecule_comparator_window")
        win = inner_mw.molecule_comparator_window
        assert win.isVisible()
        win.destroy()

    def test_run_toggles_existing_window_closed(self, qapp):
        ctx = _ctx_no_mol()
        ctx.get_main_window.return_value = self._real_mw_namespace()
        _comparator.PLUGIN_CONTEXT = ctx
        mw = SimpleNamespace()
        _comparator.run(mw)  # creates + shows
        win = mw.molecule_comparator_window
        assert win.isVisible()
        _comparator.run(mw)  # second call closes it
        assert win.isHidden()
        win.destroy()


# ===========================================================================
# AlignmentWorker.run() — real QThread instance, run() called synchronously.
# rdkit is fully MagicMocked at the module level here, so Chem/AllChem/rdFMCS
# attributes are monkeypatched per-test with plain callables returning real
# python values so the arithmetic comparisons (`rms < best_rms`) behave.
# ===========================================================================


class _WAtom:
    def __init__(self, idx, z=6):
        self._idx = idx
        self._z = z

    def GetIdx(self):
        return self._idx

    def GetAtomicNum(self):
        return self._z

    def GetNumRadicalElectrons(self):
        # Real RDKit atoms always expose this; without it the
        # derivation raised into the dialog's silent except.
        return getattr(self, "_radicals", 0)


class _WMol:
    """Minimal fake rdkit Mol for AlignmentWorker.run()."""

    def __init__(self, atoms, matches=(), conformers=1, bonds=1):
        self._atoms = list(atoms)
        self._matches = matches
        self._conformers = conformers
        self._bonds = bonds

    def GetAtomWithIdx(self, idx):
        return self._atoms[idx]

    def GetAtoms(self):
        return list(self._atoms)

    def GetNumAtoms(self):
        return len(self._atoms)

    def GetNumConformers(self):
        return self._conformers

    def GetConformer(self):
        return SimpleNamespace(Is3D=lambda: True)

    def GetNumBonds(self):
        return self._bonds

    def GetSubstructMatches(self, patt, uniquify=False):
        return self._matches


def _run_worker(worker):
    received = {}
    errors = {}
    worker.finished_signal.connect(lambda r: received.setdefault("r", r))
    worker.error_signal.connect(lambda m: errors.setdefault("m", m))
    worker.run()
    return received.get("r"), errors.get("m")


class TestAlignmentWorkerAtomIds:
    def test_success_updates_mol_and_rms(self, qapp, monkeypatch):
        patch_mock_attr(monkeypatch, _comparator, "AllChem", "AlignMol", lambda *a, **k: 0.42)
        ref = _WMol([_WAtom(0), _WAtom(1), _WAtom(2)])
        probe = _WMol([_WAtom(0), _WAtom(1), _WAtom(2)])
        worker = _comparator.AlignmentWorker(ref, [(1, probe)], "Atom IDs", False)
        results, err = _run_worker(worker)
        assert err is None
        assert results[0]["rms"] == 0.42
        assert results[0]["index"] == 1

    def test_ignore_hs_uses_heavy_atom_map(self, qapp, monkeypatch):
        patch_mock_attr(monkeypatch, _comparator, "AllChem", "AlignMol", lambda *a, **k: 0.1)
        ref = _WMol([_WAtom(0, 6), _WAtom(1, 1), _WAtom(2, 8)])
        probe = _WMol([_WAtom(0, 6), _WAtom(1, 1), _WAtom(2, 8)])
        worker = _comparator.AlignmentWorker(ref, [(0, probe)], "Atom IDs", True)
        results, _err = _run_worker(worker)
        assert results[0]["rms"] == 0.1

    def test_mismatched_count_skips_alignment(self, qapp, monkeypatch):
        align = MagicMock()
        patch_mock_attr(monkeypatch, _comparator, "AllChem", "AlignMol", align)
        ref = _WMol([_WAtom(0), _WAtom(1)])
        probe = _WMol([_WAtom(0), _WAtom(1), _WAtom(2)])
        worker = _comparator.AlignmentWorker(ref, [(0, probe)], "Atom IDs", False)
        results, _err = _run_worker(worker)
        align.assert_not_called()
        assert results[0]["rms"] == -1.0

    def test_runtime_error_is_silenced(self, qapp, monkeypatch):
        def _boom(*a, **k):
            raise RuntimeError("no match")

        patch_mock_attr(monkeypatch, _comparator, "AllChem", "AlignMol", _boom)
        ref = _WMol([_WAtom(0), _WAtom(1)])
        probe = _WMol([_WAtom(0), _WAtom(1)])
        worker = _comparator.AlignmentWorker(ref, [(0, probe)], "Atom IDs", False)
        results, err = _run_worker(worker)
        assert err is None
        assert results[0]["rms"] == -1.0


class TestAlignmentWorkerMCS:
    def _patch_fmcs(self, monkeypatch, num_atoms, ref_matches, probe_matches):
        # AlignmentWorker.run() does a *local* `from rdkit.Chem import rdFMCS`
        # inside the MCS branch. Since rdkit is genuinely installed in this
        # environment and mock_chemistry_imports() only shadows it during the
        # plugin's module-load, that statement re-resolves against the real
        # installed `rdkit.Chem` package at call time -- patching the frozen
        # `_comparator.Chem` mock (used for the module-level `Chem` global
        # elsewhere) has no effect on it. Patch the real package instead.
        # importorskip so CI test-gui (no rdkit installed) skips these MCS
        # tests instead of failing; local runs still exercise them.
        _real_rdkit_chem = pytest.importorskip("rdkit.Chem")

        monkeypatch.setattr(
            _comparator,
            "rdFMCS",
            SimpleNamespace(
                AtomCompare=SimpleNamespace(CompareElements="elements"),
                BondCompare=SimpleNamespace(CompareAny="any"),
                FindMCS=lambda mols, **kw: SimpleNamespace(
                    numAtoms=num_atoms, smartsString="C"
                )
            ),
            raising=False,
        )
        patch_mock_attr(monkeypatch, _comparator, "Chem", "MolFromSmarts", lambda s: "PATT")

    def test_no_mcs_match_leaves_rms_sentinel(self, qapp, monkeypatch):
        self._patch_fmcs(monkeypatch, num_atoms=0, ref_matches=(), probe_matches=())
        ref = _WMol([_WAtom(0), _WAtom(1)], matches=())
        probe = _WMol([_WAtom(0), _WAtom(1)], matches=())
        worker = _comparator.AlignmentWorker(
            ref, [(0, probe)], "Substructure (MCS)", False
        )
        results, _err = _run_worker(worker)
        assert results[0]["rms"] == -1.0

    def test_best_match_selected_without_ignore_hs(self, qapp, monkeypatch):
        self._patch_fmcs(monkeypatch, num_atoms=3, ref_matches=None, probe_matches=None)
        ref = _WMol([_WAtom(0), _WAtom(1), _WAtom(2)], matches=((0, 1, 2),))
        probe = _WMol([_WAtom(0), _WAtom(1), _WAtom(2)], matches=((0, 1, 2), (2, 1, 0)))
        rms_values = iter([0.9, 0.3])
        patch_mock_attr(monkeypatch,
            _comparator, "AllChem", "AlignMol", lambda *a, **k: next(rms_values)
        )
        worker = _comparator.AlignmentWorker(
            ref, [(0, probe)], "Substructure (MCS)", False
        )
        results, _err = _run_worker(worker)
        assert results[0]["rms"] == pytest.approx(0.3)

    def test_ignore_hs_full_map_transform_applied(self, qapp, monkeypatch):
        self._patch_fmcs(monkeypatch, num_atoms=2, ref_matches=None, probe_matches=None)
        # Match indices are positions within the heavy-atom-only substructure
        # (as RemoveAllHs would produce), i.e. 0-based positions into p_heavy /
        # r_heavy — not original full-molecule atom indices.
        ref = _WMol([_WAtom(0, 6), _WAtom(1, 1), _WAtom(2, 8)], matches=((0, 1),))
        probe = _WMol([_WAtom(0, 6), _WAtom(1, 1), _WAtom(2, 8)], matches=((0, 1),))
        monkeypatch.setattr(_comparator.Chem, "RemoveAllHs", lambda m: m)
        patch_mock_attr(monkeypatch,_comparator, "AllChem", "AlignMol", lambda *a, **k: 0.05)
        worker = _comparator.AlignmentWorker(
            ref, [(0, probe)], "Substructure (MCS)", True
        )
        results, _err = _run_worker(worker)
        assert results[0]["rms"] == pytest.approx(0.05)

    def test_ignore_hs_transform_exception_keeps_rms_but_not_mol(
        self, qapp, monkeypatch
    ):
        self._patch_fmcs(monkeypatch, num_atoms=2, ref_matches=None, probe_matches=None)
        ref = _WMol([_WAtom(0, 6), _WAtom(1, 1)], matches=((0,),))
        probe = _WMol([_WAtom(0, 6), _WAtom(1, 1)], matches=((0,),))

        calls = {"n": 0}

        def _align(probe_arg, ref_arg, atomMap, reflect=False):
            calls["n"] += 1
            if calls["n"] == 1:
                return 0.5
            raise ValueError("full map alignment failed")

        monkeypatch.setattr(_comparator.Chem, "RemoveAllHs", lambda m: m)
        patch_mock_attr(monkeypatch,_comparator, "AllChem", "AlignMol", _align)
        worker = _comparator.AlignmentWorker(
            ref, [(0, probe)], "Substructure (MCS)", True
        )
        results, err = _run_worker(worker)
        assert err is None
        # best_rms was still recorded even though the transform application
        # raised and best_transform stayed None.
        assert results[0]["rms"] == pytest.approx(0.5)

    def test_max_combinations_limit_aborts_search(self, qapp, monkeypatch, capsys):
        self._patch_fmcs(monkeypatch, num_atoms=2, ref_matches=None, probe_matches=None)
        ref = _WMol([_WAtom(0), _WAtom(1)], matches=((0, 1), (1, 0)))
        probe = _WMol([_WAtom(0), _WAtom(1)], matches=((0, 1), (1, 0), (0, 0)))
        patch_mock_attr(monkeypatch,_comparator, "AllChem", "AlignMol", lambda *a, **k: 1.0)
        worker = _comparator.AlignmentWorker(
            ref, [(0, probe)], "Substructure (MCS)", False
        )
        worker.MAX_COMBINATIONS = 2
        results, _err = _run_worker(worker)
        assert results[0]["rms"] == pytest.approx(1.0)
        out = capsys.readouterr().out
        assert "Too many MCS matches" in out

    def test_progress_emitted_for_many_combinations(self, qapp, monkeypatch):
        self._patch_fmcs(monkeypatch, num_atoms=2, ref_matches=None, probe_matches=None)
        ref_matches = tuple((0, 1) for _ in range(5))
        probe_matches = tuple((0, 1) for _ in range(12))  # 60 combos > 50
        ref = _WMol([_WAtom(0), _WAtom(1)], matches=ref_matches)
        probe = _WMol([_WAtom(0), _WAtom(1)], matches=probe_matches)
        patch_mock_attr(monkeypatch,_comparator, "AllChem", "AlignMol", lambda *a, **k: 1.0)
        worker = _comparator.AlignmentWorker(
            ref, [(0, probe)], "Substructure (MCS)", False
        )
        progress_msgs = []
        worker.progress.connect(lambda i, t, msg: progress_msgs.append(msg))
        worker.run()
        assert any("%" in m for m in progress_msgs)

    def test_interruption_breaks_inner_and_outer_loop(self, qapp, monkeypatch):
        self._patch_fmcs(monkeypatch, num_atoms=2, ref_matches=None, probe_matches=None)
        ref = _WMol([_WAtom(0), _WAtom(1)], matches=((0, 1),))
        probe = _WMol([_WAtom(0), _WAtom(1)], matches=((0, 1), (1, 0)))
        patch_mock_attr(monkeypatch,_comparator, "AllChem", "AlignMol", lambda *a, **k: 1.0)
        worker = _comparator.AlignmentWorker(
            ref, [(0, probe)], "Substructure (MCS)", False
        )

        state = {"n": 0}

        def _fake_check():
            state["n"] += 1
            return state["n"] > 2

        worker.isInterruptionRequested = _fake_check
        results, _err = _run_worker(worker)
        assert results[0]["rms"] == pytest.approx(1.0)

    def test_outer_interruption_stops_before_targets(self, qapp, monkeypatch):
        ref = _WMol([_WAtom(0)])
        probe = _WMol([_WAtom(0)])
        worker = _comparator.AlignmentWorker(
            ref, [(0, probe)], "Substructure (MCS)", False
        )
        worker.isInterruptionRequested = lambda: True
        results, _err = _run_worker(worker)
        assert results == []

    def test_exception_reports_via_error_signal(self, qapp):
        ref = _WMol([_WAtom(0)])
        worker = _comparator.AlignmentWorker(ref, [(0, None)], "Atom IDs", False)
        results, err = _run_worker(worker)
        assert results is None
        assert err is not None


# ===========================================================================
# run_alignment / update_progress / on_alignment_finished / on_alignment_error
# — full plumbing, worker.start() monkeypatched to run() synchronously so no
# real QThread is spawned (repo convention, see symmetry_analyzer tests).
# ===========================================================================


class TestRunAlignmentIntegration:
    def _comp_with_two_mols(self, monkeypatch):
        monkeypatch.setattr(
            _comparator.AlignmentWorker, "start", _comparator.AlignmentWorker.run
        )
        w, ctx = _make_comp()
        w.molecules = [
            {
                "name": "ref",
                "mol": _WMol([_WAtom(0), _WAtom(1)]),
                "color": "#ff0000",
                "scope": "Carbon Only",
                "rms": None,
            },
            {
                "name": "probe",
                "mol": _WMol([_WAtom(0), _WAtom(1)]),
                "color": "#00ff00",
                "scope": "Carbon Only",
                "rms": None,
            },
        ]
        w.combo_align_method.setCurrentText("Atom IDs")
        return w, ctx

    def test_needs_two_molecules_early_return(self, qapp):
        w, _ctx = _make_comp()
        _add_mols(w, 1)
        w.run_alignment()
        assert not hasattr(w, "progress_dialog")
        w.destroy()

    def test_full_run_updates_results_table(self, qapp, monkeypatch):
        patch_mock_attr(monkeypatch, _comparator, "AllChem", "AlignMol", lambda *a, **k: 0.77)
        w, ctx = self._comp_with_two_mols(monkeypatch)
        w.run_alignment()
        assert w.molecules[0]["rms"] == 0.0
        assert w.molecules[1]["rms"] == 0.77
        assert w.table_results.item(1, 1).text() == "0.7700"
        w.destroy()

    def test_error_signal_shows_critical_dialog(self, qapp, monkeypatch):
        patch_mock_attr(monkeypatch, _comparator, "AllChem", "AlignMol", lambda *a, **k: 0.5)
        w, ctx = self._comp_with_two_mols(monkeypatch)
        w.molecules[1]["mol"] = None  # forces AttributeError -> error_signal
        critical = MagicMock()
        monkeypatch.setattr(_comparator.QMessageBox, "critical", critical)
        w.run_alignment()
        critical.assert_called_once()
        w.destroy()

    def test_update_progress_ignored_when_cancelled(self, qapp):
        w, _ctx = _make_comp()
        _add_mols(w, 2)
        w.progress_dialog = MagicMock()
        w.progress_dialog.wasCanceled.return_value = False
        w.progress_dialog.wasCanceled.return_value = True
        w.update_progress(1, 2, "msg")
        w.progress_dialog.setValue.assert_not_called()
        w.destroy()

    def test_update_progress_updates_dialog(self, qapp):
        w, _ctx = _make_comp()
        w.progress_dialog = MagicMock()
        w.progress_dialog.wasCanceled.return_value = False
        w.progress_dialog.wasCanceled.return_value = False
        w.update_progress(1, 5, "halfway")
        w.progress_dialog.setValue.assert_called_once_with(1)
        w.progress_dialog.setLabelText.assert_called_once_with("halfway")
        w.destroy()


# ===========================================================================
# change_color / change_scope early-return / redraw_visualization
# ===========================================================================


class TestChangeColorAndScope:
    def test_change_color_noop_without_selection(self, qapp):
        w, _ctx = _make_comp()
        w.change_color()  # no selection, no molecules -> currentRow() == -1
        w.destroy()

    def test_change_color_updates_entry_on_valid_pick(self, qapp, monkeypatch):
        from PySide6.QtGui import QColor

        w, _ctx = _make_comp()
        _add_mols(w, 1)
        w.mol_list.setCurrentRow(0)
        monkeypatch.setattr(
            _comparator.QColorDialog, "getColor", lambda *a, **k: QColor("#123456")
        )
        w.change_color()
        assert w.molecules[0]["color"] == "#123456"
        w.update_visualization.assert_called()
        w.destroy()

    def test_change_color_ignores_invalid_pick(self, qapp, monkeypatch):
        from PySide6.QtGui import QColor

        w, _ctx = _make_comp()
        _add_mols(w, 1)
        w.mol_list.setCurrentRow(0)
        original = w.molecules[0]["color"]
        monkeypatch.setattr(
            _comparator.QColorDialog, "getColor", lambda *a, **k: QColor()
        )
        w.change_color()
        assert w.molecules[0]["color"] == original
        w.destroy()

    def test_change_scope_noop_without_selection(self, qapp):
        w, _ctx = _make_comp()
        w.change_scope()  # no molecules -> currentRow() == -1
        w.destroy()

    def test_redraw_visualization_calls_both_updates(self, qapp):
        w, _ctx = _make_comp()
        w.redraw_visualization()
        w.update_visualization.assert_called_once()
        w.update_wireframe_lighting.assert_called_once()
        w.destroy()


# ===========================================================================
# load_from_file / add_molecule_from_path / drag & drop
# ===========================================================================


class TestLoadAndDrop:
    def test_load_from_file_cancel_is_noop(self, qapp, monkeypatch):
        from PySide6.QtWidgets import QFileDialog

        w, _ctx = _make_comp()
        monkeypatch.setattr(QFileDialog, "getOpenFileNames", lambda *a, **k: ([], ""))
        w.add_molecules_from_paths = MagicMock()
        w.load_from_file()
        w.add_molecules_from_paths.assert_not_called()
        w.destroy()

    def test_load_from_file_takes_every_selected_file(
        self, qapp, monkeypatch, tmp_path
    ):
        from PySide6.QtWidgets import QFileDialog

        w, _ctx = _make_comp()
        paths = [str(tmp_path / "a.mol"), str(tmp_path / "b.xyz")]
        monkeypatch.setattr(
            QFileDialog, "getOpenFileNames", lambda *a, **k: (paths, "")
        )
        w.add_molecules_from_paths = MagicMock()
        w.load_from_file()
        w.add_molecules_from_paths.assert_called_once_with(paths)
        w.destroy()

    def test_add_molecule_from_path_mol_success(self, qapp, monkeypatch, tmp_path):
        w, _ctx = _make_comp()
        f = tmp_path / "a.mol"
        f.write_text("dummy")
        fake_mol = _WMol([_WAtom(0)])
        patch_mock_attr(monkeypatch,
            _comparator, "Chem", "MolFromMolFile", lambda *a, **k: fake_mol
        )
        patch_mock_attr(monkeypatch, _comparator, "Chem", "SanitizeMol", lambda m: None)
        w.add_molecule_from_path(str(f))
        assert len(w.molecules) == 1
        assert w.molecules[0]["name"] == "a.mol"
        w.update_visualization.assert_called_once()
        w.destroy()

    def test_add_molecule_from_path_pdb_success(self, qapp, monkeypatch, tmp_path):
        w, _ctx = _make_comp()
        f = tmp_path / "b.pdb"
        f.write_text("dummy")
        fake_mol = _WMol([_WAtom(0)])
        patch_mock_attr(monkeypatch,
            _comparator, "Chem", "MolFromPDBFile", lambda *a, **k: fake_mol
        )
        patch_mock_attr(monkeypatch, _comparator, "Chem", "SanitizeMol", lambda m: None)
        w.add_molecule_from_path(str(f))
        assert len(w.molecules) == 1
        w.destroy()

    def test_add_molecule_from_path_xyz_success_with_bond_perception(
        self, qapp, monkeypatch, tmp_path
    ):
        w, _ctx = _make_comp()
        f = tmp_path / "c.xyz"
        f.write_text("dummy")
        fake_mol = MagicMock()
        fake_mol.GetNumBonds.return_value = 0
        fake_mol.GetNumConformers.return_value = 1
        monkeypatch.setattr(_comparator, "mol_from_xyz_lines", lambda s: fake_mol)
        patch_mock_attr(monkeypatch, _comparator, "Chem", "SanitizeMol", lambda m: None)
        determine = MagicMock()
        monkeypatch.setattr(_comparator, "rdDetermineBonds", determine)
        w.add_molecule_from_path(str(f))
        assert len(w.molecules) == 1
        determine.DetermineConnectivity.assert_called_once_with(fake_mol)
        determine.DetermineBondOrders.assert_called_once_with(fake_mol)
        w.destroy()

    def test_add_molecule_from_path_xyz_bond_perception_failure_silenced(
        self, qapp, monkeypatch, tmp_path
    ):
        w, _ctx = _make_comp()
        f = tmp_path / "d.xyz"
        f.write_text("dummy")
        fake_mol = MagicMock()
        fake_mol.GetNumBonds.return_value = 0
        fake_mol.GetNumConformers.return_value = 1
        monkeypatch.setattr(_comparator, "mol_from_xyz_lines", lambda s: fake_mol)
        patch_mock_attr(monkeypatch, _comparator, "Chem", "SanitizeMol", lambda m: None)
        determine = MagicMock()
        determine.DetermineConnectivity.side_effect = ValueError("boom")
        monkeypatch.setattr(_comparator, "rdDetermineBonds", determine)
        w.add_molecule_from_path(str(f))
        assert len(w.molecules) == 1  # failure is swallowed, mol still added
        w.destroy()

    def test_add_molecule_from_path_load_failure_warns(
        self, qapp, monkeypatch, tmp_path
    ):
        w, _ctx = _make_comp()
        f = tmp_path / "e.mol"
        f.write_text("dummy")
        patch_mock_attr(monkeypatch, _comparator, "Chem", "MolFromMolFile", lambda *a, **k: None)
        warned = MagicMock()
        monkeypatch.setattr(_comparator.QMessageBox, "warning", warned)
        w.add_molecule_from_path(str(f))
        warned.assert_called_once()
        assert w.molecules == []
        w.destroy()

    def test_add_molecule_from_path_sanitize_failure_silenced(
        self, qapp, monkeypatch, tmp_path
    ):
        w, _ctx = _make_comp()
        f = tmp_path / "f.mol"
        f.write_text("dummy")
        fake_mol = _WMol([_WAtom(0)])
        patch_mock_attr(monkeypatch,
            _comparator, "Chem", "MolFromMolFile", lambda *a, **k: fake_mol
        )

        def _sanitize_boom(m):
            raise ValueError("bad valence")

        monkeypatch.setattr(_comparator.Chem, "SanitizeMol", _sanitize_boom)
        w.add_molecule_from_path(str(f))
        assert len(w.molecules) == 1  # sanitize failure is swallowed
        w.destroy()

    def test_add_molecule_from_path_outer_exception_shows_critical(
        self, qapp, monkeypatch, tmp_path
    ):
        w, _ctx = _make_comp()
        f = tmp_path / "g.mol"
        f.write_text("dummy")

        def _boom(*a, **k):
            raise ValueError("catastrophic")

        patch_mock_attr(monkeypatch, _comparator, "Chem", "MolFromMolFile", _boom)
        warned = MagicMock()
        monkeypatch.setattr(_comparator.QMessageBox, "warning", warned)
        w.add_molecule_from_path(str(f))
        warned.assert_called_once()
        assert "catastrophic" in warned.call_args[0][2]
        assert w.molecules == []
        w.destroy()

    def test_add_molecule_from_path_unsupported_extension_warns(
        self, qapp, monkeypatch, tmp_path
    ):
        w, _ctx = _make_comp()
        f = tmp_path / "h.foobar"
        f.write_text("dummy")
        warned = MagicMock()
        monkeypatch.setattr(_comparator.QMessageBox, "warning", warned)
        w.add_molecule_from_path(str(f))
        warned.assert_called_once()
        w.destroy()

    def test_drag_enter_accepts_urls(self, qapp):
        w, _ctx = _make_comp()
        event = MagicMock()
        event.mimeData.return_value.hasUrls.return_value = True
        w.dragEnterEvent(event)
        event.accept.assert_called_once()
        w.destroy()

    def test_drag_enter_ignores_without_urls(self, qapp):
        w, _ctx = _make_comp()
        event = MagicMock()
        event.mimeData.return_value.hasUrls.return_value = False
        w.dragEnterEvent(event)
        event.accept.assert_not_called()
        w.destroy()

    def test_drop_event_loads_local_files(self, qapp, monkeypatch, tmp_path):
        f = tmp_path / "dropped.mol"
        f.write_text("dummy")
        w, _ctx = _make_comp()
        w.add_molecules_from_paths = MagicMock()
        url = MagicMock()
        url.toLocalFile.return_value = str(f)
        event = MagicMock()
        event.mimeData.return_value.urls.return_value = [url]
        w.dropEvent(event)
        w.add_molecules_from_paths.assert_not_called()
        qapp.processEvents()
        w.add_molecules_from_paths.assert_called_once_with([str(f)])
        event.accept.assert_called_once()
        w.destroy()

    def test_drop_event_skips_missing_files(self, qapp):
        w, _ctx = _make_comp()
        w.add_molecule_from_path = MagicMock()
        url = MagicMock()
        url.toLocalFile.return_value = "/nonexistent/path/x.mol"
        event = MagicMock()
        event.mimeData.return_value.urls.return_value = [url]
        w.dropEvent(event)
        w.add_molecule_from_path.assert_not_called()
        w.destroy()


# ===========================================================================
# show_results_context_menu / export_molecule_coords
# ===========================================================================


class TestResultsContextMenu:
    def test_no_item_at_pos_is_noop(self, qapp):
        from PySide6.QtCore import QPoint

        w, _ctx = _make_comp()
        assert w.table_results.itemAt(QPoint(5, 5)) is None
        w.show_results_context_menu(QPoint(5, 5))  # must not raise
        w.destroy()

    def test_menu_shown_for_valid_row(self, qapp, monkeypatch):
        from PySide6.QtCore import QPoint

        w, _ctx = _make_comp()
        _add_mols(w, 2)
        w.update_results_table()
        item = MagicMock()
        item.row.return_value = 0
        monkeypatch.setattr(w.table_results, "itemAt", lambda pos: item)
        exec_mock = MagicMock()
        menu = _comparator.QMenu(w)
        monkeypatch.setattr(menu, "exec", exec_mock)
        monkeypatch.setattr(_comparator, "QMenu", lambda *_args: menu)
        w.show_results_context_menu(QPoint(1, 1))
        exec_mock.assert_called_once()
        w.destroy()

    def test_menu_out_of_range_row_is_noop(self, qapp, monkeypatch):
        from PySide6.QtCore import QPoint

        w, _ctx = _make_comp()
        item = MagicMock()
        item.row.return_value = 5  # no molecules loaded
        monkeypatch.setattr(w.table_results, "itemAt", lambda pos: item)
        exec_mock = MagicMock()
        menu = _comparator.QMenu(w)
        monkeypatch.setattr(menu, "exec", exec_mock)
        monkeypatch.setattr(_comparator, "QMenu", lambda *_args: menu)
        w.show_results_context_menu(QPoint(1, 1))
        exec_mock.assert_not_called()
        w.destroy()

    def test_export_molecule_coords_out_of_range_is_noop(self, qapp):
        w, _ctx = _make_comp()
        w.export_molecule_coords(3, "mol")  # no molecules
        w.destroy()

    def test_export_molecule_coords_mol_writes_file(self, qapp, monkeypatch, tmp_path):
        from PySide6.QtWidgets import QFileDialog

        w, _ctx = _make_comp()
        _add_mols(w, 1)
        out = tmp_path / "out.mol"
        monkeypatch.setattr(
            QFileDialog, "getSaveFileName", lambda *a, **k: (str(out), "")
        )
        patch_mock_attr(monkeypatch,
            _comparator, "Chem", "MolToMolBlock", lambda m: "MOLBLOCK-DATA"
        )
        info = MagicMock()
        monkeypatch.setattr(_comparator.QMessageBox, "information", info)
        w.export_molecule_coords(0, "mol")
        assert "MOLBLOCK-DATA" in out.read_text()
        info.assert_called_once()
        w.destroy()

    def test_export_molecule_coords_xyz_writes_file(self, qapp, monkeypatch, tmp_path):
        from PySide6.QtWidgets import QFileDialog

        w, _ctx = _make_comp()
        _add_mols(w, 1)
        out = tmp_path / "out.xyz"
        monkeypatch.setattr(
            QFileDialog, "getSaveFileName", lambda *a, **k: (str(out), "")
        )
        patch_mock_attr(monkeypatch, _comparator, "Chem", "MolToXYZBlock", lambda m: "XYZ-DATA")
        info = MagicMock()
        monkeypatch.setattr(_comparator.QMessageBox, "information", info)
        w.export_molecule_coords(0, "xyz")
        assert "XYZ-DATA" in out.read_text()
        w.destroy()

    def test_export_molecule_coords_cancel_is_noop(self, qapp, monkeypatch):
        from PySide6.QtWidgets import QFileDialog

        w, _ctx = _make_comp()
        _add_mols(w, 1)
        monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **k: ("", ""))
        w.export_molecule_coords(0, "mol")
        w.destroy()

    def test_export_molecule_coords_write_error_shows_critical(
        self, qapp, monkeypatch, tmp_path
    ):
        from PySide6.QtWidgets import QFileDialog

        w, _ctx = _make_comp()
        _add_mols(w, 1)
        bad_path = str(tmp_path / "nonexistent_dir" / "out.mol")
        monkeypatch.setattr(
            QFileDialog, "getSaveFileName", lambda *a, **k: (bad_path, "")
        )
        patch_mock_attr(monkeypatch, _comparator, "Chem", "MolToMolBlock", lambda m: "X")
        critical = MagicMock()
        monkeypatch.setattr(_comparator.QMessageBox, "critical", critical)
        w.export_molecule_coords(0, "mol")
        critical.assert_called_once()
        w.destroy()


# ===========================================================================
# save_results_to_file / export_as_png
# ===========================================================================


class TestSaveResultsAndExportPng:
    def test_save_results_no_molecules_warns(self, qapp, monkeypatch):
        w, _ctx = _make_comp()
        warned = MagicMock()
        monkeypatch.setattr(_comparator.QMessageBox, "warning", warned)
        w.save_results_to_file()
        warned.assert_called_once()
        w.destroy()

    def test_save_results_cancel_is_noop(self, qapp, monkeypatch):
        from PySide6.QtWidgets import QFileDialog

        w, _ctx = _make_comp()
        _add_mols(w, 1)
        monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **k: ("", ""))
        w.save_results_to_file()
        w.destroy()

    def test_save_results_writes_csv(self, qapp, monkeypatch, tmp_path):
        from PySide6.QtWidgets import QFileDialog

        w, _ctx = _make_comp()
        _add_mols(w, 2)
        w.molecules[0]["rms"] = 0.5
        w.molecules[1]["name"] = "M1, extra"
        out = tmp_path / "results.csv"
        monkeypatch.setattr(
            QFileDialog, "getSaveFileName", lambda *a, **k: (str(out), "")
        )
        info = MagicMock()
        monkeypatch.setattr(_comparator.QMessageBox, "information", info)
        w.save_results_to_file()
        content = out.read_text(encoding="utf-8")
        assert "0.5000" in content
        assert '"M1, extra"' in content
        info.assert_called_once()
        w.destroy()

    def test_save_results_write_error_shows_critical(self, qapp, monkeypatch, tmp_path):
        from PySide6.QtWidgets import QFileDialog

        w, _ctx = _make_comp()
        _add_mols(w, 1)
        bad_path = str(tmp_path / "missing_dir" / "out.csv")
        monkeypatch.setattr(
            QFileDialog, "getSaveFileName", lambda *a, **k: (bad_path, "")
        )
        critical = MagicMock()
        monkeypatch.setattr(_comparator.QMessageBox, "critical", critical)
        w.save_results_to_file()
        critical.assert_called_once()
        w.destroy()

    def test_export_png_no_molecules_warns(self, qapp, monkeypatch):
        w, _ctx = _make_comp()
        warned = MagicMock()
        monkeypatch.setattr(_comparator.QMessageBox, "warning", warned)
        w.export_as_png()
        warned.assert_called_once()
        w.destroy()

    def test_export_png_dialog_rejected_is_noop(self, qapp, monkeypatch):
        from PySide6.QtWidgets import QDialog

        w, _ctx = _make_comp()
        _add_mols(w, 1)
        monkeypatch.setattr(QDialog, "exec", lambda self: QDialog.DialogCode.Rejected)
        w.export_as_png()
        w.destroy()

    def test_export_png_cancel_after_settings_is_noop(self, qapp, monkeypatch):
        from PySide6.QtWidgets import QDialog, QFileDialog

        w, _ctx = _make_comp()
        _add_mols(w, 1)
        monkeypatch.setattr(QDialog, "exec", lambda self: QDialog.DialogCode.Accepted)
        monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **k: ("", ""))
        w.export_as_png()
        w.destroy()

    def test_export_png_success_appends_extension(self, qapp, monkeypatch, tmp_path):
        from PySide6.QtWidgets import QDialog, QFileDialog

        w, ctx = _make_comp()
        _add_mols(w, 1)
        out = tmp_path / "shot"  # no .png extension
        monkeypatch.setattr(QDialog, "exec", lambda self: QDialog.DialogCode.Accepted)
        monkeypatch.setattr(
            QFileDialog, "getSaveFileName", lambda *a, **k: (str(out), "")
        )
        info = MagicMock()
        monkeypatch.setattr(_comparator.QMessageBox, "information", info)
        w.export_as_png()
        ctx.plotter.screenshot.assert_called_once()
        args, kwargs = ctx.plotter.screenshot.call_args
        assert args[0].endswith(".png")
        info.assert_called_once()
        w.destroy()

    def test_export_png_screenshot_error_shows_critical(
        self, qapp, monkeypatch, tmp_path
    ):
        from PySide6.QtWidgets import QDialog, QFileDialog

        w, ctx = _make_comp()
        _add_mols(w, 1)
        out = tmp_path / "shot.png"
        monkeypatch.setattr(QDialog, "exec", lambda self: QDialog.DialogCode.Accepted)
        monkeypatch.setattr(
            QFileDialog, "getSaveFileName", lambda *a, **k: (str(out), "")
        )
        ctx.plotter.screenshot.side_effect = RuntimeError("no plotter")
        critical = MagicMock()
        monkeypatch.setattr(_comparator.QMessageBox, "critical", critical)
        w.export_as_png()
        critical.assert_called_once()
        w.destroy()


# ===========================================================================
# update_visualization — combined-molecule build + color application
# ===========================================================================


class _VAtom:
    def __init__(self, idx, z):
        self._idx = idx
        self._z = z

    def GetIdx(self):
        return self._idx

    def GetAtomicNum(self):
        return self._z

    def GetNumRadicalElectrons(self):
        # Real RDKit atoms always expose this; without it the
        # derivation raised into the dialog's silent except.
        return getattr(self, "_radicals", 0)


class _VMol:
    def __init__(self, atoms):
        self._atoms = list(atoms)

    def GetAtomWithIdx(self, idx):
        return self._atoms[idx]

    def GetAtoms(self):
        return list(self._atoms)

    def GetNumAtoms(self):
        return len(self._atoms)


def _patch_chem_combine(monkeypatch):
    def fake_mol_ctor(*args):
        if not args:
            return _VMol([])
        return _VMol(args[0].GetAtoms())

    def fake_combine(a, b):
        return _VMol(a.GetAtoms() + b.GetAtoms())

    patch_mock_attr(monkeypatch, _comparator, "Chem", "Mol", fake_mol_ctor)
    patch_mock_attr(monkeypatch, _comparator, "Chem", "CombineMols", fake_combine)


class TestUpdateVisualization:
    def test_no_molecules_draws_none(self, qapp):
        ctx = _ctx_no_mol()
        w = _comparator.MoleculeComparator(context=ctx)
        ctx.draw_molecule_3d.reset_mock()
        w.update_visualization()
        ctx.draw_molecule_3d.assert_called_once_with(None)
        w.destroy()

    def _host_like_ctx(self, mol):
        """A context that, like the host, forgets its molecule when None is drawn."""
        ctx = _ctx_no_mol()
        ctx.current_molecule = mol

        def draw(drawn):
            if drawn is None:
                ctx.current_molecule = None

        ctx.draw_molecule_3d.side_effect = draw
        return ctx

    def test_opening_window_keeps_main_window_molecule(self, qapp):
        mol = _fake_entry_mol("imported")
        ctx = self._host_like_ctx(mol)
        w = _comparator.MoleculeComparator(context=ctx)
        assert ctx.current_molecule is mol
        ctx.draw_molecule_3d.assert_called_with(mol)
        w.add_current_molecule()
        assert [m["name"] for m in w.molecules] == ["imported"]
        w.destroy()

    def test_removing_last_entry_shows_main_window_molecule(self, qapp):
        mol = _fake_entry_mol("imported")
        ctx = self._host_like_ctx(mol)
        w = _comparator.MoleculeComparator(context=ctx)
        w.mw = MagicMock()
        w.mw.view_3d_manager._plugin_color_overrides = {0: "#ff0000"}
        _add_mols(w, 1)
        w.mol_list.setCurrentRow(0)
        w.remove_molecule()
        assert w.molecules == []
        assert ctx.current_molecule is mol
        assert ctx.draw_molecule_3d.call_args.args == (mol,)
        # The overlay's colors must not stay on the user's molecule.
        assert w.mw.view_3d_manager._plugin_color_overrides == {}
        w.destroy()

    def test_controller_path_applies_colors_by_scope(self, qapp, monkeypatch):
        _patch_chem_combine(monkeypatch)
        w, ctx = _make_comp()
        w.update_visualization = (
            _comparator.MoleculeComparator.update_visualization.__get__(w)
        )
        w.molecules = [
            {
                "name": "A",
                "mol": _VMol([_VAtom(0, 6), _VAtom(1, 1)]),
                "color": "#ff0000",
                "scope": "Carbon Only",
                "rms": None,
            },
            {
                "name": "B",
                "mol": _VMol([_VAtom(0, 8)]),
                "color": "#00ff00",
                "scope": "All Atoms",
                "rms": None,
            },
        ]
        controller = MagicMock()
        ctx.get_3d_controller.return_value = controller
        w.update_visualization()
        # Carbon-only entry colors only the carbon (global idx 0); All-Atoms
        # entry colors its single oxygen atom (global idx 2).
        # They go in one call, because every call redraws the 3D view.
        controller.set_atom_colors.assert_called_once_with(
            {0: "#ff0000", 2: "#00ff00"}
        )
        w.destroy()

    def test_controller_set_atom_colors_exception_is_silenced(self, qapp, monkeypatch):
        _patch_chem_combine(monkeypatch)
        w, ctx = _make_comp()
        w.update_visualization = (
            _comparator.MoleculeComparator.update_visualization.__get__(w)
        )
        w.molecules = [
            {
                "name": "A",
                "mol": _VMol([_VAtom(0, 6)]),
                "color": "#ff0000",
                "scope": "All Atoms",
                "rms": None,
            }
        ]
        controller = MagicMock()
        controller.set_atom_colors.side_effect = RuntimeError("no atom")
        ctx.get_3d_controller.return_value = controller
        w.update_visualization()  # must not raise
        w.destroy()

    def test_fallback_path_sets_color_overrides(self, qapp, monkeypatch):
        _patch_chem_combine(monkeypatch)
        w, ctx = _make_comp()
        w.update_visualization = (
            _comparator.MoleculeComparator.update_visualization.__get__(w)
        )
        w.mw = MagicMock()
        ctx.get_3d_controller.return_value = None
        w.molecules = [
            {
                "name": "A",
                "mol": _VMol([_VAtom(0, 6)]),
                "color": "#ff0000",
                "scope": "All Atoms",
                "rms": None,
            }
        ]
        w.update_visualization()
        assert w.mw.view_3d_manager._plugin_color_overrides == {0: "#ff0000"}
        w.destroy()


# ===========================================================================
# _find_style_tool_button / _find_style_actions / change_style — real
# QToolButton/QAction children so findChildren() works without mocking.
# ===========================================================================


class TestStyleHelpers:
    def _real_mw_with_actions(self):
        from PySide6.QtWidgets import QWidget, QToolButton

        mw = QWidget()
        btn = QToolButton(mw)
        btn.setText("3D Style")
        actions = [
            _comparator.QAction("CPK", mw),
            _comparator.QAction("Sticks (Stick)", mw),
            _comparator.QAction("Ball && Stick", mw),
            _comparator.QAction("Wireframe", mw),
        ]
        for a in actions:
            a.setCheckable(True)  # setChecked() is a no-op otherwise
        return mw, btn, actions

    def test_find_style_tool_button_found(self, qapp):
        w, _ctx = _make_comp()
        mw, btn, _actions = self._real_mw_with_actions()
        w.mw = mw
        found = w._find_style_tool_button()
        assert found is btn
        w.destroy()

    def test_find_style_tool_button_missing_returns_none(self, qapp):
        from PySide6.QtWidgets import QWidget

        w, _ctx = _make_comp()
        w.mw = QWidget()
        assert w._find_style_tool_button() is None
        w.destroy()

    def test_find_style_actions_matches_all_kinds(self, qapp):
        w, _ctx = _make_comp()
        mw, _btn, actions = self._real_mw_with_actions()
        w.mw = mw
        found = w._find_style_actions()
        assert len(found) == len(actions)
        w.destroy()

    def test_change_style_checks_matching_action_and_updates(self, qapp):
        w, _ctx = _make_comp()
        mw, _btn, actions = self._real_mw_with_actions()
        w.mw = mw
        w.mw.view_3d_manager = MagicMock()
        w.change_style("CPK")
        assert actions[0].isChecked()
        w.update_visualization.assert_called_once()
        w.mw.view_3d_manager.set_3d_style.assert_called_once_with("cpk")
        w.destroy()

    def test_change_style_ball_and_stick_matches(self, qapp):
        w, _ctx = _make_comp()
        mw, _btn, actions = self._real_mw_with_actions()
        w.mw = mw
        w.mw.view_3d_manager = MagicMock()
        w.change_style("Ball and Stick")
        assert actions[2].isChecked()
        w.destroy()

    def test_change_style_without_view_3d_manager(self, qapp):
        from PySide6.QtWidgets import QWidget

        w, _ctx = _make_comp()
        w.mw = QWidget()  # no view_3d_manager attribute
        w.change_style("Wireframe")  # must not raise
        w.destroy()


# ===========================================================================
# update_wireframe_lighting / reset_view
# ===========================================================================


class _FakeProp:
    def __init__(self):
        self.lighting = None

    def SetLighting(self, v):
        self.lighting = v


class _FakeActor:
    def __init__(self):
        self._prop = _FakeProp()

    def GetProperty(self):
        return self._prop


class _FakeActorCollection:
    def __init__(self, actors):
        self._actors = list(actors)
        self._i = 0

    def __bool__(self):
        return bool(self._actors)

    def InitTraversal(self):
        self._i = 0

    def GetNumberOfItems(self):
        return len(self._actors)

    def GetNextItem(self):
        item = self._actors[self._i]
        self._i += 1
        return item


def _raw_comp():
    """MoleculeComparator with NO methods stubbed out (unlike _make_comp())."""
    ctx = _ctx_no_mol()
    w = _comparator.MoleculeComparator(context=ctx)
    return w, ctx


class TestUpdateWireframeLighting:
    def test_wireframe_style_uses_checkbox_state(self, qapp):
        w, _ctx = _raw_comp()
        w.combo_style.setCurrentText("Wireframe")
        w.check_wireframe_lighting.setChecked(True)
        actor = _FakeActor()
        w.context.plotter.renderer.GetActors.return_value = _FakeActorCollection(
            [actor]
        )
        w.context.plotter.render.reset_mock()
        w.update_wireframe_lighting()
        assert actor._prop.lighting is True
        w.context.plotter.render.assert_called_once()
        w.destroy()

    def test_non_wireframe_style_forces_lighting_on(self, qapp):
        w, _ctx = _raw_comp()
        w.combo_style.setCurrentText("Sticks")
        actor = _FakeActor()
        w.context.plotter.renderer.GetActors.return_value = _FakeActorCollection(
            [actor]
        )
        w.update_wireframe_lighting()
        assert actor._prop.lighting is True
        w.destroy()

    def test_no_actors_is_noop(self, qapp):
        w, _ctx = _raw_comp()
        w.context.plotter.renderer.GetActors.return_value = _FakeActorCollection([])
        w.update_wireframe_lighting()  # must not raise
        w.destroy()

    def test_plotter_exception_is_silenced(self, qapp):
        w, _ctx = _raw_comp()
        w.context.plotter.renderer.GetActors.side_effect = RuntimeError("no vtk")
        w.update_wireframe_lighting()  # must not raise
        w.destroy()


class TestResetView:
    def test_reset_view_calls_camera_reset(self, qapp, monkeypatch):
        w, ctx = _raw_comp()
        ctx.reset_3d_camera.reset_mock()
        ctx.plotter.render.reset_mock()
        monkeypatch.setattr(
            _comparator.QTimer, "singleShot", lambda ms, owner, fn: fn()
        )
        w.reset_view()
        ctx.reset_3d_camera.assert_called_once()
        ctx.plotter.render.assert_called_once()
        w.destroy()

    def test_reset_view_exception_is_silenced(self, qapp, monkeypatch):
        w, ctx = _raw_comp()
        ctx.reset_3d_camera.side_effect = RuntimeError("no camera")
        monkeypatch.setattr(
            _comparator.QTimer, "singleShot", lambda ms, owner, fn: fn()
        )
        w.reset_view()  # must not raise
        w.destroy()


# ===========================================================================
# enter_3d_only_mode / exit_3d_only_mode
# ===========================================================================


class _FakeSplitter:
    def __init__(self, sizes):
        self._sizes = sizes
        self.set_calls = []

    def sizes(self):
        return self._sizes

    def setSizes(self, s):
        self.set_calls.append(list(s))
        self._sizes = s


class TestEnter3DOnlyMode:
    def _mw_with_splitter(self, initial_sizes):
        mw = SimpleNamespace()
        mw.splitter = True  # only presence checked via hasattr
        splitter = _FakeSplitter(initial_sizes)
        edit_action = MagicMock()
        mw.init_manager = SimpleNamespace(splitter=splitter, edit_3d_action=edit_action)
        mw.ui_manager = SimpleNamespace(toggle_3d_edit_mode=MagicMock())
        return mw, splitter, edit_action

    def test_enter_collapses_visible_left_pane(self, qapp):
        w, _ctx = _make_comp()
        mw, splitter, edit_action = self._mw_with_splitter([200, 400])
        w.mw = mw
        w.enter_3d_only_mode()
        assert splitter.set_calls[-1] == [0, 10000]
        assert w.saved_splitter_sizes == [200, 400]
        mw.ui_manager.toggle_3d_edit_mode.assert_called_once_with(False)
        edit_action.setEnabled.assert_called_once_with(False)
        w.destroy()

    def test_enter_noop_when_already_collapsed(self, qapp):
        w, _ctx = _make_comp()
        mw, splitter, _edit_action = self._mw_with_splitter([0, 600])
        w.mw = mw
        w.enter_3d_only_mode()
        assert splitter.set_calls == []
        w.destroy()

    def test_enter_without_splitter_attribute(self, qapp):
        w, _ctx = _make_comp()
        # No `splitter` attr -> the collapse branch is skipped entirely, but
        # ui_manager/init_manager are touched unconditionally (no hasattr
        # guard on those two) so they must still be present.
        mw = SimpleNamespace(
            ui_manager=SimpleNamespace(), init_manager=SimpleNamespace()
        )
        w.mw = mw
        w.enter_3d_only_mode()  # must not raise
        w.destroy()

    def test_exit_restores_saved_splitter_sizes(self, qapp):
        w, _ctx = _make_comp()
        mw, splitter, edit_action = self._mw_with_splitter([200, 400])
        w.mw = mw
        w.enter_3d_only_mode()
        w.exit_3d_only_mode()
        assert splitter.set_calls[-1] == [200, 400]
        assert w.saved_splitter_sizes is None
        edit_action.setEnabled.assert_called_with(True)
        w.destroy()

    def test_exit_without_saved_sizes_is_noop(self, qapp):
        w, _ctx = _make_comp()
        mw, _splitter, edit_action = self._mw_with_splitter([200, 400])
        w.mw = mw
        w.exit_3d_only_mode()  # no enter() call first -> saved_splitter_sizes unset
        edit_action.setEnabled.assert_called_once_with(True)
        w.destroy()


# ===========================================================================
# XYZ import: the host importer first, then RDKit, then a hand parse
# ===========================================================================


class TestXyzParsing:
    def test_headed_file_reads_its_atoms(self):
        text = "2\ntitle line\nC 0.0 0.0 0.0\nO 1.2 0.0 0.0\n"
        assert _comparator.parse_xyz_rows(text) == [
            ("C", 0.0, 0.0, 0.0),
            ("O", 1.2, 0.0, 0.0),
        ]

    def test_headerless_file_still_reads(self):
        text = "C 0 0 0\nH 1 0 0\n"
        assert len(_comparator.parse_xyz_rows(text)) == 2

    def test_trajectory_stops_after_the_first_frame(self):
        text = "2\nframe 1\nC 0 0 0\nO 1 0 0\n2\nframe 2\nC 0 0 9\nO 1 0 9\n"
        rows = _comparator.parse_xyz_rows(text)
        assert len(rows) == 2
        assert rows[0][3] == 0.0

    def test_comments_blank_lines_and_junk_rows_are_skipped(self):
        text = "C 0 0 0\n\n# a comment\nnot-an-atom\nO 1 0 0\n"
        assert len(_comparator.parse_xyz_rows(text)) == 2

    def test_wrong_atom_count_loads_the_rows_that_exist(self):
        text = "5\ntitle\nC 0 0 0\nO 1 0 0\n"
        assert len(_comparator.parse_xyz_rows(text)) == 2

    def test_extra_columns_after_the_coordinates_are_ignored(self):
        text = "1\ntitle\nC 0.0 1.0 2.0 -0.31 charge\n"
        assert _comparator.parse_xyz_rows(text) == [("C", 0.0, 1.0, 2.0)]

    def test_empty_text_has_no_rows(self):
        assert _comparator.parse_xyz_rows("") == []


class TestReadTextFlexible:
    def test_utf8_with_bom(self, tmp_path):
        f = tmp_path / "a.xyz"
        f.write_bytes("\ufeff1\ntitle\nC 0 0 0\n".encode("utf-8"))
        assert _comparator.read_text_flexible(str(f)).startswith("1")

    def test_shift_jis_comment_does_not_refuse_the_file(self, tmp_path):
        f = tmp_path / "b.xyz"
        f.write_bytes("1\n\u6c34\u5206\u5b50\nO 0 0 0\n".encode("cp932"))
        text = _comparator.read_text_flexible(str(f))
        assert "O 0 0 0" in text


class TestMolFromXyzText:
    def test_host_importer_is_preferred(self):
        mol = MagicMock()
        mol.GetNumAtoms.return_value = 3
        mol.GetNumBonds.return_value = 2
        host = SimpleNamespace(io_manager=SimpleNamespace(load_xyz_block=lambda t: mol))
        assert _comparator.mol_from_xyz_text("C 0 0 0", host) is mol

    def test_host_failure_falls_back_to_the_hand_parse(self, monkeypatch):
        def _boom(_text):
            raise RuntimeError("charge dialog exploded")

        fallback = MagicMock()
        fallback.GetNumAtoms.return_value = 1
        fallback.GetNumBonds.return_value = 1
        monkeypatch.setattr(_comparator, "mol_from_xyz_lines", lambda t: fallback)
        host = SimpleNamespace(io_manager=SimpleNamespace(load_xyz_block=_boom))
        assert _comparator.mol_from_xyz_text("C 0 0 0", host) is fallback

    def test_host_returning_none_falls_back_to_the_hand_parse(self, monkeypatch):
        fallback = MagicMock()
        fallback.GetNumAtoms.return_value = 1
        fallback.GetNumBonds.return_value = 1
        monkeypatch.setattr(_comparator, "mol_from_xyz_lines", lambda t: fallback)
        host = SimpleNamespace(
            io_manager=SimpleNamespace(load_xyz_block=lambda t: None)
        )
        assert _comparator.mol_from_xyz_text("C 0 0 0", host) is fallback

    def test_rdkit_xyz_reader_is_never_used(self, monkeypatch):
        # MolFromXYZBlock drops fractional coordinates under a comma-decimal
        # numeric locale (HiroYokoyama/python_molecular_editor#185).
        def _forbidden(_text):
            raise AssertionError("MolFromXYZBlock must not be called")

        patch_mock_attr(monkeypatch, _comparator, "Chem", "MolFromXYZBlock", _forbidden)
        built = MagicMock()
        built.GetNumBonds.return_value = 1
        monkeypatch.setattr(_comparator, "mol_from_xyz_lines", lambda t: built)
        assert _comparator.mol_from_xyz_text("C 0 0 0", None) is built

    def test_returns_none_when_nothing_can_read_it(self, monkeypatch):
        monkeypatch.setattr(_comparator, "mol_from_xyz_lines", lambda t: None)
        assert _comparator.mol_from_xyz_text("garbage", None) is None

    def test_bond_free_result_gets_bonds_perceived(self, monkeypatch):
        mol = MagicMock()
        mol.GetNumAtoms.return_value = 2
        mol.GetNumBonds.return_value = 0
        monkeypatch.setattr(_comparator, "mol_from_xyz_lines", lambda t: mol)
        determine = MagicMock()
        monkeypatch.setattr(_comparator, "rdDetermineBonds", determine)
        _comparator.mol_from_xyz_text("C 0 0 0", None)
        determine.DetermineConnectivity.assert_called_once_with(mol)

    def test_bond_orders_are_skipped_when_connectivity_fails(self, monkeypatch):
        mol = MagicMock()
        mol.GetNumBonds.return_value = 0
        determine = MagicMock()
        determine.DetermineConnectivity.side_effect = ValueError("no")
        monkeypatch.setattr(_comparator, "rdDetermineBonds", determine)
        _comparator.perceive_bonds(mol)
        determine.DetermineBondOrders.assert_not_called()

    def test_failing_bond_orders_keep_the_molecule(self, monkeypatch):
        mol = MagicMock()
        determine = MagicMock()
        determine.DetermineBondOrders.side_effect = ValueError("charge unknown")
        monkeypatch.setattr(_comparator, "rdDetermineBonds", determine)
        assert _comparator.perceive_bonds(mol) is mol

    def test_no_rddeterminebonds_returns_the_molecule_unchanged(self, monkeypatch):
        mol = MagicMock()
        monkeypatch.setattr(_comparator, "rdDetermineBonds", None)
        assert _comparator.perceive_bonds(mol) is mol


class TestHas3dCoords:
    def test_true_with_a_conformer(self):
        mol = MagicMock()
        mol.GetNumConformers.return_value = 1
        assert _comparator.has_3d_coords(mol) is True

    def test_false_without_one(self):
        mol = MagicMock()
        mol.GetNumConformers.return_value = 0
        assert _comparator.has_3d_coords(mol) is False

    def test_false_for_an_object_that_cannot_answer(self):
        assert _comparator.has_3d_coords(object()) is False


# ===========================================================================
# Multi-file / multi-record loading and the guards around it
# ===========================================================================


class TestLoadingGuards:
    def test_sdf_adds_every_record(self, qapp, monkeypatch, tmp_path):
        w, _ctx = _make_comp()
        f = tmp_path / "set.sdf"
        f.write_text("dummy")
        first = _WMol([_WAtom(0)])
        second = _WMol([_WAtom(0)])
        for mol, name in ((first, "one"), (second, "two")):
            mol.HasProp = lambda _k, _n=name: True
            mol.GetProp = lambda _k, _n=name: _n
        patch_mock_attr(monkeypatch,
            _comparator, "Chem", "SDMolSupplier", lambda *a, **k: [first, None, second]
        )
        patch_mock_attr(monkeypatch, _comparator, "Chem", "SanitizeMol", lambda m: None)
        w.add_molecule_from_path(str(f))
        assert [entry["name"] for entry in w.molecules] == ["one", "two"]
        w.destroy()

    def test_single_record_sdf_is_named_after_the_file(
        self, qapp, monkeypatch, tmp_path
    ):
        w, _ctx = _make_comp()
        f = tmp_path / "only.sdf"
        f.write_text("dummy")
        mol = _WMol([_WAtom(0)])
        mol.HasProp = lambda _k: False
        patch_mock_attr(monkeypatch, _comparator, "Chem", "SDMolSupplier", lambda *a, **k: [mol])
        monkeypatch.setattr(_comparator.Chem, "SanitizeMol", lambda m: None)
        w.add_molecule_from_path(str(f))
        assert w.molecules[0]["name"] == "only.sdf"
        w.destroy()

    def test_unknown_extension_is_tried_as_xyz(self, qapp, monkeypatch, tmp_path):
        w, _ctx = _make_comp()
        f = tmp_path / "geometry.txt"
        f.write_text("1\ntitle\nC 0 0 0\n")
        mol = _WMol([_WAtom(0)])
        monkeypatch.setattr(_comparator, "mol_from_xyz_text", lambda *a: mol)
        patch_mock_attr(monkeypatch, _comparator, "Chem", "SanitizeMol", lambda m: None)
        w.add_molecule_from_path(str(f))
        assert len(w.molecules) == 1
        w.destroy()

    def test_molecule_without_coordinates_is_refused_with_a_reason(
        self, qapp, monkeypatch, tmp_path
    ):
        w, _ctx = _make_comp()
        f = tmp_path / "flat.mol"
        f.write_text("dummy")
        mol = _WMol([_WAtom(0)], conformers=0)
        patch_mock_attr(monkeypatch, _comparator, "Chem", "MolFromMolFile", lambda *a, **k: mol)
        monkeypatch.setattr(_comparator.Chem, "SanitizeMol", lambda m: None)
        warned = MagicMock()
        monkeypatch.setattr(_comparator.QMessageBox, "warning", warned)
        w.add_molecule_from_path(str(f))
        assert w.molecules == []
        assert "no 3D coordinates" in warned.call_args[0][2]
        w.destroy()

    def test_one_bad_file_does_not_lose_the_good_one(self, qapp, monkeypatch, tmp_path):
        w, _ctx = _make_comp()
        good = tmp_path / "good.mol"
        good.write_text("dummy")
        bad = tmp_path / "bad.mol"
        bad.write_text("dummy")
        mol = _WMol([_WAtom(0)])

        def _reader(path, **kwargs):
            return None if path.endswith("bad.mol") else mol

        patch_mock_attr(monkeypatch, _comparator, "Chem", "MolFromMolFile", _reader)
        monkeypatch.setattr(_comparator.Chem, "SanitizeMol", lambda m: None)
        warned = MagicMock()
        monkeypatch.setattr(_comparator.QMessageBox, "warning", warned)
        w.add_molecules_from_paths([str(good), str(bad)])
        assert len(w.molecules) == 1
        assert "bad.mol" in warned.call_args[0][2]
        w.destroy()

    def test_add_current_refuses_a_molecule_without_coordinates(
        self, qapp, monkeypatch
    ):
        w, ctx = _make_comp()
        mol = MagicMock()
        mol.GetNumConformers.return_value = 0
        ctx.current_molecule = mol
        warned = MagicMock()
        monkeypatch.setattr(_comparator.QMessageBox, "warning", warned)
        w.add_current_molecule()
        assert w.molecules == []
        warned.assert_called_once()
        w.destroy()

    def test_drop_of_a_directory_is_ignored(self, qapp, tmp_path):
        w, _ctx = _make_comp()
        w.add_molecules_from_paths = MagicMock()
        url = MagicMock()
        url.toLocalFile.return_value = str(tmp_path)
        event = MagicMock()
        event.mimeData.return_value.urls.return_value = [url]
        w.dropEvent(event)
        w.add_molecules_from_paths.assert_not_called()
        event.ignore.assert_called_once()
        w.destroy()

    def test_drag_move_accepts_urls(self, qapp):
        w, _ctx = _make_comp()
        event = MagicMock()
        event.mimeData.return_value.hasUrls.return_value = True
        w.dragMoveEvent(event)
        event.accept.assert_called_once()
        w.destroy()

    def test_queued_reset_is_dropped_after_close(self, qapp):
        w, ctx = _make_comp()
        del w.reset_view  # use the real implementation
        w._closing = True
        w.reset_view()
        qapp.processEvents()
        ctx.reset_3d_camera.assert_not_called()
        w.destroy()


class TestWindowReuse:
    def test_dead_window_is_replaced_instead_of_reused(self, qapp, monkeypatch):
        mw = SimpleNamespace()
        dead = MagicMock()
        dead.isVisible.side_effect = RuntimeError("wrapped C/C++ object deleted")
        mw.molecule_comparator_window = dead

        fresh = MagicMock()
        fresh.isVisible.return_value = False
        monkeypatch.setattr(_comparator, "MoleculeComparator", lambda ctx: fresh)
        monkeypatch.setattr(_comparator, "PLUGIN_CONTEXT", MagicMock())
        _comparator.run(mw)
        assert mw.molecule_comparator_window is fresh
        fresh.show.assert_called_once()

    def test_reset_handler_tolerates_a_dead_window(self, qapp):
        ctx = MagicMock()
        mw = SimpleNamespace()
        dead = MagicMock()
        dead.isVisible.side_effect = RuntimeError("gone")
        mw.molecule_comparator_window = dead
        ctx.get_main_window.return_value = mw
        _comparator.initialize(ctx)
        handler = ctx.register_document_reset_handler.call_args[0][0]
        handler()  # must not raise
        dead.close.assert_not_called()


class TestAlignmentWorkerBondFreeFallback:
    """An XYZ import can have no bonds at all, and MCS then matches nothing."""

    def test_bond_free_pair_falls_back_to_atom_order(self, qapp, monkeypatch):
        align = MagicMock(return_value=0.25)
        patch_mock_attr(monkeypatch, _comparator, "AllChem", "AlignMol", align)
        ref = _WMol([_WAtom(0), _WAtom(1)], bonds=0)
        probe = _WMol([_WAtom(0), _WAtom(1)], bonds=0)
        worker = _comparator.AlignmentWorker(
            ref, [(0, probe)], "Substructure (MCS)", False
        )
        results, err = _run_worker(worker)
        assert err is None
        assert results[0]["rms"] == 0.25
        assert results[0]["fallback"] == "Atom IDs"

    def test_bond_free_pair_of_different_sizes_reports_na(self, qapp, monkeypatch):
        align = MagicMock()
        patch_mock_attr(monkeypatch, _comparator, "AllChem", "AlignMol", align)
        ref = _WMol([_WAtom(0)], bonds=0)
        probe = _WMol([_WAtom(0), _WAtom(1)], bonds=0)
        worker = _comparator.AlignmentWorker(
            ref, [(0, probe)], "Substructure (MCS)", False
        )
        results, _err = _run_worker(worker)
        align.assert_not_called()
        assert results[0]["rms"] == -1.0

    def test_finished_reports_the_fallback_on_the_status_bar(self, qapp, monkeypatch):
        w, ctx = _make_comp()
        _add_mols(w, 2)
        w.progress_dialog = MagicMock()
        w.progress_dialog.wasCanceled.return_value = False
        w.on_alignment_finished(
            [{"index": 1, "mol": MagicMock(), "rms": 0.5, "fallback": "Atom IDs"}]
        )
        message = ctx.show_status_message.call_args[0][0]
        assert "Aligned 1 of 1" in message
        assert "no bonds to compare" in message
        w.destroy()

    def test_finished_points_at_the_other_method_when_a_pair_fails(self, qapp):
        w, ctx = _make_comp()
        _add_mols(w, 2)
        w.progress_dialog = MagicMock()
        w.progress_dialog.wasCanceled.return_value = False
        w.on_alignment_finished([{"index": 1, "mol": MagicMock(), "rms": -1.0}])
        message = ctx.show_status_message.call_args[0][0]
        assert "Atom IDs" in message


class TestAlignmentSafety:
    def test_pending_close_discards_results_and_finishes_after_thread_exit(self, qapp):
        comp, _ctx = _make_comp()
        _add_mols(comp, 2)
        original = comp.molecules[1]["mol"]
        comp.progress_dialog = MagicMock()
        comp.worker = MagicMock()
        comp.worker.isRunning.return_value = True
        comp.show()
        comp.close()
        comp.on_alignment_finished([{"index": 1, "mol": object(), "rms": 0.0}])
        assert comp.molecules[1]["mol"] is original
        comp.update_visualization.assert_not_called()
        comp.worker.isRunning.return_value = False
        comp._alignment_stopped()
        qapp.processEvents()
        assert not comp.isVisible()
        comp.destroy()

    def test_mcs_ignores_isotope_hydrogens_without_losing_atom_mapping(
        self, qapp, monkeypatch
    ):
        from rdkit import Chem
        from rdkit.Chem import AllChem, rdFMCS

        monkeypatch.setattr(_comparator, "Chem", Chem)
        monkeypatch.setattr(_comparator, "AllChem", AllChem)
        monkeypatch.setattr(_comparator, "rdFMCS", rdFMCS)
        mol = Chem.MolFromSmiles("[2H]C(O)C")
        conf = Chem.Conformer(mol.GetNumAtoms())
        for index in range(mol.GetNumAtoms()):
            conf.SetAtomPosition(index, (float(index), float(index % 2), 0.0))
        mol.AddConformer(conf)
        worker = _comparator.AlignmentWorker(
            mol, [(1, mol)], "Substructure (MCS)", True
        )
        results, errors = [], []
        worker.finished_signal.connect(results.extend)
        worker.error_signal.connect(errors.append)
        worker.run()
        assert errors == []
        assert results[0]["rms"] == pytest.approx(0.0, abs=1e-6)
        assert results[0]["mol"].GetNumAtoms() == mol.GetNumAtoms()

    def test_close_requests_stop_and_keeps_running_worker_alive(self, qapp):
        comp, ctx = _make_comp()
        comp.worker = MagicMock()
        comp.worker.isRunning.return_value = True
        comp.show()
        assert comp.close() is False
        comp.worker.requestInterruption.assert_called_once()
        assert comp.isVisible()
        comp.worker.isRunning.return_value = False
        comp.close()

    def test_reentry_and_list_mutations_blocked_while_running(self, qapp):
        comp, ctx = _make_comp()
        _add_mols(comp, 2)
        entries = list(comp.molecules)
        worker = MagicMock()
        worker.isRunning.return_value = True
        comp.worker = worker
        comp.run_alignment()
        comp.remove_molecule()
        comp.add_current_molecule()
        comp.add_molecules_from_paths(["bad.xyz"])
        assert comp.worker is worker
        assert comp.molecules == entries
        worker.isRunning.return_value = False
        comp.close()

    def test_stale_alignment_results_discarded(self, qapp):
        comp, ctx = _make_comp()
        _add_mols(comp, 2)
        comp._alignment_entries = tuple(comp.molecules)
        comp.molecules[1] = dict(comp.molecules[1])
        original = comp.molecules[1]["mol"]
        comp.progress_dialog = MagicMock()
        comp.progress_dialog.wasCanceled.return_value = False
        comp.on_alignment_finished([dict(index=1, mol=object(), rms=1.0)])
        assert comp.molecules[1]["mol"] is original
        comp.close()

    @pytest.mark.parametrize("coord", ["nan", "inf", "-inf"])
    def test_nonfinite_xyz_rejected(self, qapp, coord):
        with pytest.raises(ValueError, match="finite"):
            _comparator.parse_xyz_rows("1\ncomment\nC " + coord + " 0 0")
        assert _comparator.parse_xyz_rows("0\ncomment\nC 0 0 0") == []

    def test_csv_escapes_quotes_and_newlines(self, qapp, tmp_path, monkeypatch):
        import csv

        comp, ctx = _make_comp()
        _add_mols(comp, 1)
        comp.molecules[0]["name"] = 'quoted "name",\nnext'
        target = tmp_path / "results.csv"
        monkeypatch.setattr(
            _comparator.QFileDialog, "getSaveFileName", lambda *a: (str(target), "")
        )
        comp.save_results_to_file()
        with target.open(encoding="utf-8", newline="") as handle:
            rows = list(csv.reader(handle))
        assert rows[1][0] == comp.molecules[0]["name"]
        comp.close()


# ===========================================================================
# MCS coverage (2026.11.13)
#
# Regression: for structures without hydrogens the strict MCS collapsed to a
# handful of atoms, and the plugin reported a ~0 A RMSD for a displaced overlay
# with no hint of how little had been matched.
# ===========================================================================


class TestMcsCoverage:
    def _fmcs(self, monkeypatch, strict, loose):
        calls = []

        def find(mols, **kw):
            calls.append(kw)
            n = loose if "atomCompare" in kw else strict
            return SimpleNamespace(numAtoms=n, smartsString="C")

        monkeypatch.setattr(
            _comparator,
            "rdFMCS",
            SimpleNamespace(
                FindMCS=find,
                AtomCompare=SimpleNamespace(CompareElements="elements"),
                BondCompare=SimpleNamespace(CompareAny="any"),
            ),
            raising=False,
        )
        patch_mock_attr(monkeypatch, _comparator, "Chem", "MolFromSmarts", lambda s: "PATT")
        patch_mock_attr(monkeypatch, _comparator, "AllChem", "AlignMol", lambda *a, **k: 0.3)
        return calls

    def _run(self, n_atoms, match):
        ref = _WMol([_WAtom(i) for i in range(n_atoms)], matches=(match,))
        probe = _WMol([_WAtom(i) for i in range(n_atoms)], matches=(match,))
        worker = _comparator.AlignmentWorker(
            ref, [(1, probe)], "Substructure (MCS)", False
        )
        results, err = _run_worker(worker)
        assert err is None
        return results[0]

    def test_strict_match_records_coverage(self, qapp, monkeypatch):
        calls = self._fmcs(monkeypatch, strict=3, loose=0)
        entry = self._run(4, (0, 1, 2))
        assert (entry["matched"], entry["of"], entry["loose"]) == (3, 4, False)
        assert len(calls) == 1

    def test_small_strict_match_falls_back_to_loose(self, qapp, monkeypatch):
        calls = self._fmcs(monkeypatch, strict=1, loose=3)
        entry = self._run(4, (0, 1, 2))
        assert (entry["matched"], entry["of"], entry["loose"]) == (3, 4, True)
        assert len(calls) == 2
        assert calls[1]["matchValences"] is False

    def test_results_table_has_matched_atoms_column(self, qapp):
        w, _ctx = _make_comp()
        assert w.table_results.columnCount() == 3
        assert w.table_results.horizontalHeaderItem(2).text() == "Matched atoms"
        _add_mols(w, 3)
        w.molecules[1].update(rms=0.36, matched=72, of=74, loose=True)
        w.molecules[2].update(rms=0.02, matched=4, of=74, loose=False)
        w.update_results_table()
        assert w.table_results.item(0, 2).text() == "-"
        assert w.table_results.item(1, 2).text() == "72/74 (loose)"
        assert w.table_results.item(2, 2).text().startswith("4/74")
        w.destroy()

    def _finish(self, w, results):
        w.progress_dialog = MagicMock()
        w.progress_dialog.wasCanceled.return_value = False
        w.on_alignment_finished(results)

    def test_low_coverage_warns_naming_the_molecule(self, qapp):
        w, ctx = _make_comp()
        _add_mols(w, 3)
        self._finish(
            w,
            [
                {"index": 1, "mol": MagicMock(), "rms": 0.02, "matched": 4, "of": 74, "loose": False},
                {"index": 2, "mol": MagicMock(), "rms": 0.36, "matched": 72, "of": 74, "loose": True},
            ],
        )
        warning = _comparator.QMessageBox.warning
        warning.assert_called_once()
        title, text = warning.call_args[0][1], warning.call_args[0][2]
        assert title == "Low MCS coverage"
        assert "M1" in text and "M2" not in text
        status = ctx.show_status_message.call_args[0][0]
        assert "1 matched ignoring valence/bond order" in status
        w.destroy()

    def test_adequate_coverage_does_not_warn(self, qapp):
        w, ctx = _make_comp()
        _add_mols(w, 2)
        self._finish(
            w,
            [{"index": 1, "mol": MagicMock(), "rms": 0.4, "matched": 3, "of": 6, "loose": False}],
        )
        _comparator.QMessageBox.warning.assert_not_called()
        assert "ignoring valence" not in ctx.show_status_message.call_args[0][0]
        w.destroy()

    def test_atom_ids_result_without_coverage_does_not_warn(self, qapp):
        w, _ctx = _make_comp()
        _add_mols(w, 2)
        self._finish(w, [{"index": 1, "mol": MagicMock(), "rms": 0.4}])
        _comparator.QMessageBox.warning.assert_not_called()
        assert w.molecules[1]["matched"] is None
        w.destroy()


class TestAlignmentRealRDKit:
    @pytest.fixture
    def rdkit(self, monkeypatch):
        chem = pytest.importorskip("rdkit.Chem")
        from rdkit.Chem import AllChem, rdFMCS

        monkeypatch.setattr(_comparator, "Chem", chem)
        monkeypatch.setattr(_comparator, "AllChem", AllChem)
        monkeypatch.setattr(_comparator, "rdFMCS", rdFMCS)
        return SimpleNamespace(Chem=chem, AllChem=AllChem)

    @staticmethod
    def _embed(rdkit, smiles):
        mol = rdkit.Chem.AddHs(rdkit.Chem.MolFromSmiles(smiles))
        assert rdkit.AllChem.EmbedMolecule(mol, randomSeed=7) == 0
        return mol

    @staticmethod
    def _shuffled(rdkit, mol):
        import random

        order = list(range(mol.GetNumAtoms()))
        random.Random(3).shuffle(order)
        return rdkit.Chem.RenumberAtoms(mol, order)

    def _align(self, ref, probe, method="Substructure (MCS)", ignore_hs=False):
        worker = _comparator.AlignmentWorker(ref, [(1, probe)], method, ignore_hs)
        results, error = _run_worker(worker)
        assert error is None
        return results[0]

    @pytest.mark.parametrize("smiles", ["CC(C)(C)C", "CC(C)(C)c1ccccc1", "CCCCCCCCCCO"])
    def test_renumbered_copy_with_many_equivalent_hydrogens(self, qapp, rdkit, smiles):
        """Regression: only the first 1000 hydrogen permutations were tried."""
        ref = self._embed(rdkit, smiles)
        probe = self._shuffled(rdkit, ref)
        entry = self._align(ref, probe)
        assert entry["rms"] == pytest.approx(0.0, abs=1e-3)
        assert entry["matched"] == ref.GetNumAtoms()
        assert not entry["limited"]
        # the stored molecule is the fitted one
        copy = rdkit.Chem.RenumberAtoms(
            entry["mol"], list(entry["mol"].GetSubstructMatch(ref))
        )
        assert copy.GetNumAtoms() == ref.GetNumAtoms()

    def test_reached_limit_is_marked(self, qapp, rdkit):
        """Heavy atoms alone can have too many equivalent matches as well."""
        ref = self._embed(rdkit, "CC(C)(C)C(C(C)(C)C)C(C)(C)C")  # 6**3 * 6 = 1296
        entry = self._align(ref, self._shuffled(rdkit, ref), ignore_hs=True)
        assert entry["limited"] is True
        assert "too high" in _comparator.mcs_coverage_text(entry)

    @pytest.mark.parametrize("ignore_hs", [True, False])
    def test_atom_ids_need_the_same_elements(self, qapp, rdkit, ignore_hs):
        """Regression: C was laid over O and got an RMSD."""
        ref = self._embed(rdkit, "CCO")
        probe = self._embed(rdkit, "COC")
        entry = self._align(ref, probe, "Atom IDs", ignore_hs)
        assert entry["rms"] == -1.0

    def test_one_unreadable_molecule_does_not_stop_the_others(self, qapp, rdkit):
        ref = self._embed(rdkit, "CCO")
        bad = rdkit.Chem.RWMol(ref)
        for _ in range(3):  # an oxygen with five bonds
            bad.AddBond(2, bad.AddAtom(rdkit.Chem.Atom(6)), rdkit.Chem.BondType.SINGLE)
        worker = _comparator.AlignmentWorker(
            ref, [(1, bad.GetMol()), (2, rdkit.Chem.Mol(ref))], "Substructure (MCS)", True
        )
        results, error = _run_worker(worker)
        assert error is None
        assert results[0]["rms"] == -1.0 and results[0]["error"]
        assert results[1]["rms"] == pytest.approx(0.0, abs=1e-3)

    def test_unreadable_reference_is_named(self, qapp, rdkit):
        ref = self._embed(rdkit, "CCO")
        bad = rdkit.Chem.RWMol(ref)
        for _ in range(3):
            bad.AddBond(2, bad.AddAtom(rdkit.Chem.Atom(6)), rdkit.Chem.BondType.SINGLE)
        worker = _comparator.AlignmentWorker(
            bad.GetMol(), [(1, ref)], "Substructure (MCS)", True
        )
        results, error = _run_worker(worker)
        assert results is None
        assert "reference" in error

    def test_flat_drawing_is_not_a_3d_structure(self, qapp, rdkit):
        flat = rdkit.Chem.MolFromSmiles("CCO")
        rdkit.AllChem.Compute2DCoords(flat)
        assert _comparator.has_3d_coords(flat) is False
        assert _comparator.has_3d_coords(self._embed(rdkit, "CCO")) is True

    def test_unreadable_sdf_records_are_reported(self, qapp, rdkit, monkeypatch, tmp_path):
        good = rdkit.Chem.MolToMolBlock(self._embed(rdkit, "CCO"))
        bad = "bad\n\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\nrubbish\nM  END\n"
        path = tmp_path / "set.sdf"
        path.write_text("$$$$\n".join([good, bad, good, ""]), encoding="utf-8")
        warned = MagicMock()
        monkeypatch.setattr(_comparator.QMessageBox, "warning", warned)
        w, _ctx = _make_comp()
        w.add_molecule_from_path(str(path))
        assert len(w.molecules) == 2
        assert "1 of 3 records" in warned.call_args[0][2]
        assert "set.sdf #2" in warned.call_args[0][2]
        w.destroy()


class TestResultsFollowTheList:
    def _aligned(self):
        w, _ctx = _make_comp()
        _add_mols(w, 3)
        w.molecules[0]["rms"] = 0.0
        w.molecules[1].update(rms=0.5, matched=5, of=5)
        w.molecules[2].update(rms=1.23, matched=5, of=5)
        w.update_results_table()
        return w

    @staticmethod
    def _table(w):
        return [
            (w.table_results.item(r, 0).text(), w.table_results.item(r, 1).text())
            for r in range(w.table_results.rowCount())
        ]

    def test_new_reference_clears_the_old_values(self, qapp):
        """Regression: C kept 1.23 and A 0.0000, both relative to A."""
        w = self._aligned()
        names = [m["name"] for m in w.molecules]
        w.mol_list.setCurrentRow(2)
        w.set_as_reference()
        assert self._table(w) == [(names[2], "-"), (names[0], "-"), (names[1], "-")]
        w.destroy()

    def test_removing_a_molecule_updates_the_table(self, qapp):
        w = self._aligned()
        names = [m["name"] for m in w.molecules]
        w.mol_list.setCurrentRow(1)
        w.remove_molecule()
        assert self._table(w) == [(names[0], "0.0000"), (names[2], "1.2300")]
        w.mol_list.setCurrentRow(0)  # the reference itself
        w.remove_molecule()
        assert self._table(w) == [(names[2], "-")]
        w.destroy()
