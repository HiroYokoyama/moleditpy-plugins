"""
Headless GUI tests for the Symmetry Analyzer plugin.

Covers: SymmetryAnalysisPlugin.

Real PySide6 is used (QT_QPA_PLATFORM=offscreen); chemistry libs are MagicMocked.
Run via: python tests_gui/run_gui_tests.py tests_gui/test_gui_plugin_symmetry_analyzer.py
"""

from __future__ import annotations

import contextlib
import logging
import math
import sys
import threading
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import MagicMock

import pytest
from PySide6.QtCore import QCoreApplication, QEvent, Qt
from shiboken6 import isValid
from PySide6.QtTest import QTest

# Guarded so CI's bare test-gui job (only pytest+PySide6 installed) skips this
# real-numpy module instead of erroring at collection.
np = pytest.importorskip("numpy")

from conftest import load_plugin_for_gui, mock_chemistry_imports

PLUGINS_DIR = Path(__file__).resolve().parents[1] / "plugins"

SYMMETRY_PATH = PLUGINS_DIR / "Symmetry_Analyzer" / "symmetry_analyzer.py"

def _bind_mocked_libraries(module):
    """Point the plugin's pymatgen/SciPy names at this block's mocks.

    The plugin imports them on first use, which would otherwise happen after
    the mocks are gone and reach the real (possibly absent) packages.
    """
    import pymatgen.core
    import pymatgen.symmetry.analyzer
    import scipy.optimize

    module.Molecule = pymatgen.core.Molecule
    module.PointGroupAnalyzer = pymatgen.symmetry.analyzer.PointGroupAnalyzer
    module.linear_sum_assignment = scipy.optimize.linear_sum_assignment


with mock_chemistry_imports():
    _symmetry = load_plugin_for_gui(SYMMETRY_PATH)
    _bind_mocked_libraries(_symmetry)


@contextlib.contextmanager
def _mock_chemistry_keep_numpy():
    """Like mock_chemistry_imports(), but numpy resolves to the real package.

    Needed so the plugin's real math (np.linalg.eig, np.arange, ...) actually
    runs instead of chasing MagicMock attribute chains.
    """
    real_np_mods = {
        k: v for k, v in sys.modules.items() if k == "numpy" or k.startswith("numpy.")
    }
    with mock_chemistry_imports():
        sys.modules.update(real_np_mods)
        yield


# Second module instance with real numpy, used for tests that drive real
# vector math through the plugin's bound methods (separate from `_symmetry`
# above, which keeps numpy mocked for the plain widget-construction tests).
with _mock_chemistry_keep_numpy():
    _symnp = load_plugin_for_gui(SYMMETRY_PATH)
    _bind_mocked_libraries(_symnp)


def _ctx_no_mol() -> MagicMock:
    """Context with no main window and no active molecule."""
    ctx = MagicMock()
    ctx.get_main_window.return_value = None
    ctx.current_mol = None
    ctx.current_molecule = None
    return ctx


# ===========================================================================
# SymmetryAnalysisPlugin  (visible plugin: "Symmetry Analyzer")
# ===========================================================================


class TestSymmetryAnalysisPlugin:
    """SymmetryAnalysisPlugin — pymatgen is mocked so HAS_PYMATGEN=True."""

    @pytest.fixture
    def dlg(self, qapp):
        ctx = _ctx_no_mol()
        d = _symmetry.SymmetryAnalysisPlugin(context=ctx)
        yield d
        if isValid(d):
            d.close()
            d.deleteLater()
            QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)

    def test_creates_without_error(self, dlg):
        assert dlg is not None

    def test_window_title(self, dlg):
        assert "Symmetry" in dlg.windowTitle() or dlg.windowTitle() == ""

    def test_groups_list_is_empty_initially(self, dlg):
        assert dlg.groups_list.count() == 0

    def test_ops_list_is_empty_initially(self, dlg):
        assert dlg.ops_list.count() == 0

    def test_point_group_label_default(self, dlg):
        assert dlg.selected_group_label.text() == "Point Group: -"

    def test_op_details_is_readonly(self, dlg):
        assert dlg.op_details.isReadOnly()

    def test_max_tol_spin_default(self, dlg):
        # Beyond ~0.7 A distinct atoms merge and every reported group is an
        # artefact, so the default scan stops well short of that.
        assert dlg.max_tol_spin.value() == pytest.approx(0.5)

    def test_min_tol_spin_default(self, dlg):
        """Issue #9: the floor used to be hard-coded at 0.05 A, which reported
        D2 for a C2 molecule whose true C2 window was 0.02-0.04 A."""
        assert dlg.min_tol_spin.value() == pytest.approx(0.01)
        assert dlg.min_tol_spin.minimum() > 0.0

    def test_symmetrize_button_initially_disabled(self, dlg):
        assert not dlg.sym_btn.isEnabled()

    def test_analyze_button_exists(self, dlg):
        assert dlg.calc_btn is not None


# ===========================================================================
# Shared fakes for the real-numpy tests below (module `_symnp`)
# ===========================================================================


class _P3:
    """Minimal RDKit-Point3D-like: .x/.y/.z + sequence unpacking."""

    def __init__(self, x, y, z):
        self.x, self.y, self.z = float(x), float(y), float(z)

    def __iter__(self):
        return iter((self.x, self.y, self.z))


class _NPAtom:
    #: Average atomic weights by Z, for the mass-weighted centre of mass.
    _MASSES = {1: 1.008, 6: 12.011, 7: 14.007, 8: 15.999, 9: 18.998}

    def __init__(self, z):
        self._z = z

    def GetAtomicNum(self):
        return self._z

    def GetNumRadicalElectrons(self):
        # Real RDKit atoms always expose this; without it the
        # derivation raised into the dialog's silent except.
        return getattr(self, '_radicals', 0)

    def GetMass(self):
        return self._MASSES.get(self._z, 12.011)


class _NPConf:
    def __init__(self, coords):
        self._pts = [_P3(*c) for c in coords]

    def GetAtomPosition(self, i):
        return self._pts[i]

    def SetAtomPosition(self, i, p):
        self._pts[i] = p


class _NPMol:
    """rdkit-Mol-like stand-in built from atomic numbers + 3D coords."""

    def __init__(self, atomic_nums, coords):
        self._atoms = [_NPAtom(z) for z in atomic_nums]
        self._conf = _NPConf(coords)

    def GetAtoms(self):
        return list(self._atoms)

    def GetNumAtoms(self):
        return len(self._atoms)

    def GetConformer(self):
        return self._conf


class _NPMolNoConformer(_NPMol):
    def GetConformer(self):
        raise ValueError("no conformer")


class _Species:
    _MASSES = {"H": 1.008, "C": 12.011, "N": 14.007, "O": 15.999, "F": 18.998}

    def __init__(self, symbol):
        self.symbol = symbol
        self.mass = self._MASSES.get(symbol, 12.011)


class _FakePlotter:
    def __init__(self):
        self.added = []
        self.removed = []

    def add_mesh(self, mesh, **kwargs):
        actor = SimpleNamespace(mesh=mesh, kwargs=kwargs)
        self.added.append(actor)
        return actor

    def remove_actor(self, actor):
        self.removed.append(actor)

    def render(self):
        pass


def _op(matrix, translation=None):
    tv = translation if translation is not None else np.zeros(3)
    return SimpleNamespace(rotation_matrix=matrix, translation_vector=tv, as_xyz_str=lambda: "x, y, z")


_S3 = math.sqrt(3.0) / 2.0
_MAT_E = np.eye(3)
_MAT_C2 = np.array([[-1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, 1.0]])
_MAT_C3 = np.array([[-0.5, -_S3, 0.0], [_S3, -0.5, 0.0], [0.0, 0.0, 1.0]])
_MAT_SIGMA = np.diag([1.0, 1.0, -1.0])
_MAT_INV = -np.eye(3)
_MAT_S4 = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, -1.0]])


class _SymOp:
    """pymatgen SymmOp stand-in: real rotation about the origin."""

    def __init__(self, matrix):
        self.matrix = np.array(matrix, dtype=float)

    def operate(self, p):
        return self.matrix @ np.asarray(p, dtype=float)


def _rot_z(deg):
    th = np.radians(deg)
    c, s = np.cos(th), np.sin(th)
    return np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])


def _refl(axis):
    d = [1.0, 1.0, 1.0]
    d[axis] = -1.0
    return np.diag(d)


_WATER_COORDS = [(0.0, 0.0, 0.3), (0.8, 0.0, -0.3), (-0.8, 0.0, -0.3)]
_WATER_SPECIES = ["O", "H", "H"]
_WATER_OPS = [
    _SymOp(np.eye(3)),
    _SymOp(_rot_z(180)),
    _SymOp(_refl(1)),
    _SymOp(_refl(0)),
]


@pytest.fixture
def dlgnp(qapp, monkeypatch):
    """SymmetryAnalysisPlugin built from the real-numpy module `_symnp`."""
    monkeypatch.setattr(_symnp, "linear_sum_assignment", None)
    ctx = _ctx_no_mol()
    d = _symnp.SymmetryAnalysisPlugin(context=ctx)
    yield d
    if isValid(d):
        d.close()
        d.deleteLater()
        QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)


def _no_block_msgbox(monkeypatch):
    """QMessageBox.* pop up modal dialogs that block exec() under offscreen
    Qt with no user interaction; replace with recording stubs."""
    calls = {"warning": [], "information": [], "critical": []}
    for kind in calls:
        monkeypatch.setattr(
            _symnp.QMessageBox, kind,
            staticmethod(lambda *a, _k=kind, **kw: calls[_k].append(a)),
        )

    # question() blocks the same way, and unlike the others its RETURN VALUE
    # drives control flow, so it must answer rather than just record. Default
    # to Yes so the code under test proceeds and stays observable.
    calls["question"] = []

    def _question(*a, **kw):
        calls["question"].append(a)
        return _symnp.QMessageBox.StandardButton.Yes

    monkeypatch.setattr(_symnp.QMessageBox, "question", staticmethod(_question))
    return calls


# ===========================================================================
# get_pymatgen_molecule
# ===========================================================================


class TestGetPymatgenMoleculeReal:
    def test_no_current_molecule_returns_none(self, dlgnp):
        dlgnp.context.current_molecule = None
        assert dlgnp.get_pymatgen_molecule() is None

    def test_no_conformer_returns_none(self, dlgnp):
        dlgnp.context.current_molecule = _NPMolNoConformer([8, 1, 1], _WATER_COORDS)
        assert dlgnp.get_pymatgen_molecule() is None

    def test_species_and_coords_passed_to_molecule(self, dlgnp, monkeypatch):
        captured = {}

        def fake_molecule(species, coords):
            captured["species"] = species
            captured["coords"] = coords
            return "MOL"

        monkeypatch.setattr(_symnp, "Molecule", fake_molecule)
        dlgnp.context.current_molecule = _NPMol([8, 1, 1], _WATER_COORDS)
        result = dlgnp.get_pymatgen_molecule()
        assert result == "MOL"
        assert captured["species"] == [8, 1, 1]
        assert [list(c) for c in captured["coords"]] == [list(c) for c in _WATER_COORDS]


# ===========================================================================
# SymmetryAnalysisWorker.run() — real numpy tolerance scan
# ===========================================================================


class _FakeAnalyzer:
    def __init__(self, tol):
        self.tol = tol
        self.sch_symbol = "C2v" if tol < 0.15 else "Cs"

    def get_symmetry_operations(self):
        return [_op(np.eye(3))]


class TestWorkerRunReal:
    def test_run_emits_real_group_data(self, monkeypatch):
        monkeypatch.setattr(_symnp, "PointGroupAnalyzer", lambda mol, tolerance: _FakeAnalyzer(tolerance))
        worker = _symnp.SymmetryAnalysisWorker(mol_pmg=MagicMock(), min_tol=0.0, max_tol=0.2)
        received = {}
        worker.analysis_finished.connect(lambda gd, fa: received.update(group_data=gd, found_any=fa))
        worker.run()
        assert received["found_any"] is True
        assert set(received["group_data"].keys()) == {"C2v", "Cs"}
        # The refinement pass bisects the C2v/Cs transition, so the boundary is
        # located to ~1e-4 A rather than to the nearest grid step.
        highest_c2v = max(received["group_data"]["C2v"]["tols"])
        assert 0.1499 <= highest_c2v < 0.15
        assert min(received["group_data"]["Cs"]["tols"]) == pytest.approx(0.15)
        assert received["group_data"]["C2v"]["bands"] == [(0.0, highest_c2v)]
        assert len(received["group_data"]["Cs"]["bands"]) == 1

    def test_run_tolerates_analyzer_exceptions(self, monkeypatch):
        def _boom(mol, tolerance):
            raise ValueError("bad tolerance")

        monkeypatch.setattr(_symnp, "PointGroupAnalyzer", _boom)
        worker = _symnp.SymmetryAnalysisWorker(mol_pmg=MagicMock(), min_tol=0.0, max_tol=0.1)
        received = {}
        worker.analysis_finished.connect(lambda gd, fa: received.update(group_data=gd, found_any=fa))
        worker.run()
        assert received["found_any"] is False
        assert received["group_data"] == {}


# ===========================================================================
# analyze_symmetry / on_analysis_finished — real UI wiring, synchronous worker
# ===========================================================================


class TestAnalyzeSymmetryReal:
    def test_no_molecule_warns(self, dlgnp, monkeypatch):
        calls = _no_block_msgbox(monkeypatch)
        dlgnp.context.current_molecule = None
        dlgnp.analyze_symmetry()
        assert len(calls["warning"]) == 1

    def test_full_scan_populates_groups_and_selects_row(self, dlgnp, monkeypatch):
        _no_block_msgbox(monkeypatch)
        monkeypatch.setattr(_symnp, "PointGroupAnalyzer", lambda mol, tolerance: _FakeAnalyzer(tolerance))
        # Run the worker synchronously (in-thread) instead of spawning a real
        # QThread, so the test is deterministic (see repo test-writing gotchas).
        monkeypatch.setattr(_symnp.SymmetryAnalysisWorker, "start", _symnp.SymmetryAnalysisWorker.run)

        dlgnp.context.current_molecule = _NPMol([8, 1, 1], _WATER_COORDS)
        dlgnp.max_tol_spin.setValue(0.2)
        dlgnp.analyze_symmetry()

        assert dlgnp.calc_btn.isEnabled()
        assert dlgnp.calc_btn.text() == "Analyze (Scan)"
        assert dlgnp.groups_list.count() == 2  # C2v, Cs
        # on_group_selected fires via the real itemSelectionChanged signal.
        assert dlgnp.sym_btn.isEnabled()


# ===========================================================================
# on_group_selected / update_ops_list / _get_op_sort_key / _get_op_label /
# _format_symmetry_symbol — direct calls on the real bound methods
# ===========================================================================


class TestOnGroupSelectedReal:
    def test_selects_group_sorts_ops_and_labels_them(self, dlgnp):
        analyzer = SimpleNamespace(
            sch_symbol="Td",
            get_symmetry_operations=lambda: [_op(_MAT_S4), _op(_MAT_E), _op(_MAT_C2)],
        )
        dlgnp.group_data = {"Td": {"analyzer": analyzer}}
        dlgnp.groups_list.addItem("Td  (Tol: 0.10 - 1.00 Å)")
        dlgnp.groups_list.setCurrentRow(0)

        assert dlgnp.analyzer is analyzer
        mats = [op.rotation_matrix for op in dlgnp.symmetry_ops]
        assert np.allclose(mats[0], _MAT_E)
        assert np.allclose(mats[1], _MAT_C2)
        assert np.allclose(mats[2], _MAT_S4)
        assert dlgnp.sym_btn.isEnabled()
        assert dlgnp.ops_list.count() == 3
        assert dlgnp.ops_list.item(0).text() == "#1: E (Identity)"
        assert dlgnp.ops_list.item(1).text() == "#2: C₂ (Rotation)"
        assert dlgnp.ops_list.item(2).text() == "#3: S₄ (Improper Rotation)"
        assert "Point Group:" in dlgnp.selected_group_label.text()
        assert "<i>T</i>" in dlgnp.selected_group_label.text()

    def test_no_current_item_is_noop(self, dlgnp):
        dlgnp.on_group_selected()  # nothing selected -> should not raise

    def test_symbol_not_in_group_data(self, dlgnp):
        dlgnp.group_data = {}
        dlgnp.groups_list.addItem("No point groups found.")
        dlgnp.groups_list.setCurrentRow(0)
        assert not dlgnp.sym_btn.isEnabled()


class TestFormatSymmetrySymbolReal:
    def test_c2v(self, dlgnp):
        assert dlgnp._format_symmetry_symbol("C2v") == "<html><i>C</i><sub>2v</sub></html>"

    def test_infinity_axis(self, dlgnp):
        assert dlgnp._format_symmetry_symbol("C*v") == "<html><i>C</i><sub>∞v</sub></html>"

    def test_non_matching_symbol(self, dlgnp):
        assert dlgnp._format_symmetry_symbol("1?") == "1?"


# ===========================================================================
# on_op_selection_changed / _display_single_op_details / visualize_ops /
# _add_op_visualization — real numpy vector math
# ===========================================================================


class TestOnOpSelectionChangedReal:
    def _setup(self, dlgnp, n_ops):
        dlgnp.context.plotter = None  # skip real visualize_ops draw path here
        dlgnp.symmetry_ops = [_op(_MAT_E) for _ in range(n_ops)]
        for i in range(n_ops):
            dlgnp.ops_list.addItem(f"#{i + 1}: E (Identity)")

    def test_zero_selected_clears_details(self, dlgnp):
        self._setup(dlgnp, 3)
        dlgnp.on_op_selection_changed()
        assert dlgnp.op_details.toPlainText() == ""

    def test_one_selected_shows_matrix_details(self, dlgnp):
        self._setup(dlgnp, 3)
        dlgnp.ops_list.item(1).setSelected(True)
        dlgnp.on_op_selection_changed()
        assert "Rotation Matrix" in dlgnp.op_details.toPlainText()

    def test_multiple_selected_shows_count(self, dlgnp):
        self._setup(dlgnp, 3)
        dlgnp.ops_list.item(0).setSelected(True)
        dlgnp.ops_list.item(2).setSelected(True)
        dlgnp.on_op_selection_changed()
        assert "2 operations selected" in dlgnp.op_details.toPlainText()


class TestVisualizeOpsReal:
    # visualize_ops builds real pyvista meshes (Sphere/Line/Disc); with pyvista
    # mocked those calls return MagicMocks and the drawn-actor assertions no
    # longer hold. These tests are only meaningful with a real pyvista/vtk build
    # installed (CI test-gui deliberately omits them), so skip otherwise.
    @pytest.fixture(autouse=True)
    def _need_real_pyvista(self):
        pytest.importorskip("pyvista")
        pytest.importorskip("vtk")

    def test_no_plotter_returns_immediately(self, dlgnp):
        dlgnp.context.plotter = None
        dlgnp.visualize_ops([_op(_MAT_E)])  # should not raise

    def test_empty_ops_clears_and_renders(self, dlgnp):
        plotter = _FakePlotter()
        dlgnp.context.plotter = plotter
        dlgnp.vis_actors = ["stub"]
        dlgnp.visualize_ops([])
        assert dlgnp.vis_actors == []
        assert plotter.removed == ["stub"]

    def test_identity_inversion_rotation_and_mirror_all_draw(self, dlgnp):
        # visualize_ops does `import pyvista as pv` lazily at call time, so
        # whatever real pyvista build is installed is used for mesh creation;
        # only self.context.plotter (our fake) is under test-control here.
        plotter = _FakePlotter()
        dlgnp.context.plotter = plotter
        dlgnp.context.current_molecule = _NPMol([8, 1, 1], _WATER_COORDS)
        ops = [_op(_MAT_E), _op(_MAT_INV), _op(_rot_z(180)), _op(np.diag([1.0, 1.0, -1.0]))]
        dlgnp.visualize_ops(ops)
        # Identity contributes nothing; inversion=sphere(orange), rotation=line(cyan), mirror=disc(magenta).
        colors = [a.kwargs.get("color") for a in plotter.added]
        assert "orange" in colors
        assert "cyan" in colors
        assert "magenta" in colors
        assert len(plotter.added) == 3

    def test_improper_rotation_draws_its_axis(self, dlgnp):
        """S_n is neither a plane nor an inversion; it used to fall through
        both branches undrawn and methane lost all 6 of its S4 operations."""
        plotter = _FakePlotter()
        dlgnp.context.plotter = plotter
        dlgnp.context.current_molecule = _NPMol([8, 1, 1], _WATER_COORDS)
        s4 = np.array([[0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, -1.0]])
        dlgnp.visualize_ops([_op(s4)])
        assert [a.kwargs.get("color") for a in plotter.added] == ["yellow"]
        assert dlgnp.vis_actors == plotter.added

    def test_a_second_selection_replaces_the_previous_actors(self, dlgnp):
        plotter = _FakePlotter()
        dlgnp.context.plotter = plotter
        dlgnp.context.current_molecule = _NPMol([8, 1, 1], _WATER_COORDS)
        dlgnp.visualize_ops([_op(_rot_z(180))])
        first = list(dlgnp.vis_actors)
        dlgnp.visualize_ops([_op(_MAT_INV)])
        assert plotter.removed == first
        assert dlgnp.vis_actors != first

    def test_visualization_without_a_molecule_still_draws(self, dlgnp):
        """No molecule means no centre of mass; the elements fall back to the
        origin rather than raising."""
        plotter = _FakePlotter()
        dlgnp.context.plotter = plotter
        dlgnp.context.current_molecule = None
        dlgnp.visualize_ops([_op(_rot_z(180))])
        assert len(plotter.added) == 1


# ===========================================================================
# symmetrize_structure / update_rdkit_coords
# ===========================================================================


def _mol_pmg_stub(coords, species):
    """Bypasses get_pymatgen_molecule (pymatgen itself stays MagicMock even
    in `_symnp`) with a stand-in exposing real numpy cart_coords/species."""
    arr = np.array(coords, dtype=float)
    masses = np.array([_Species(s).mass for s in species], dtype=float)
    return SimpleNamespace(
        cart_coords=arr,
        species=[_Species(s) for s in species],
        # pymatgen centres on the centre of mass, which is the frame its
        # symmetry operations are expressed in.
        center_of_mass=(arr * masses[:, None]).sum(axis=0) / masses.sum(),
    )


class TestSymmetrizeStructureReal:
    def test_no_analyzer_is_noop(self, dlgnp):
        dlgnp.analyzer = None
        dlgnp.symmetrize_structure()  # should not raise / not touch anything

    def test_no_symmetry_ops_changes_nothing_and_says_so(self, dlgnp, monkeypatch):
        calls = _no_block_msgbox(monkeypatch)
        dlgnp.analyzer = SimpleNamespace(get_symmetry_operations=lambda: [], sch_symbol="C1")
        recorded = []
        monkeypatch.setattr(dlgnp, "update_rdkit_coords", lambda c: recorded.append(c))
        monkeypatch.setattr(dlgnp, "get_pymatgen_molecule", lambda: _mol_pmg_stub(_WATER_COORDS, _WATER_SPECIES))
        dlgnp.symmetrize_structure()
        assert recorded == []
        assert len(calls["warning"]) == 1

    def test_exact_symmetric_geometry_reproduced(self, dlgnp, monkeypatch):
        _no_block_msgbox(monkeypatch)
        dlgnp.analyzer = SimpleNamespace(
            get_symmetry_operations=lambda: _WATER_OPS, sch_symbol="C2v",
        )
        monkeypatch.setattr(dlgnp, "get_pymatgen_molecule", lambda: _mol_pmg_stub(_WATER_COORDS, _WATER_SPECIES))
        recorded = []
        monkeypatch.setattr(dlgnp, "update_rdkit_coords", lambda c: recorded.append(c))
        dlgnp.symmetrize_structure()
        assert len(recorded) == 1
        assert np.allclose(recorded[0], np.array(_WATER_COORDS), atol=1e-8)

    def test_symmetrizes_without_scipy(self, dlgnp, monkeypatch):
        _no_block_msgbox(monkeypatch)
        monkeypatch.setitem(sys.modules, "scipy", None)
        monkeypatch.setitem(sys.modules, "scipy.optimize", None)
        dlgnp.analyzer = SimpleNamespace(
            get_symmetry_operations=lambda: _WATER_OPS, sch_symbol="C2v",
        )
        monkeypatch.setattr(dlgnp, "get_pymatgen_molecule", lambda: _mol_pmg_stub(_WATER_COORDS, _WATER_SPECIES))
        recorded = []
        monkeypatch.setattr(dlgnp, "update_rdkit_coords", lambda c: recorded.append(c))
        dlgnp.symmetrize_structure()
        assert len(recorded) == 1
        assert np.allclose(recorded[0], np.array(_WATER_COORDS), atol=1e-8)

    def test_missing_scipy_is_logged_not_printed(self, dlgnp, monkeypatch, caplog):
        """A GUI plugin printing to stdout tells the user nothing."""
        _no_block_msgbox(monkeypatch)
        monkeypatch.setitem(sys.modules, "scipy", None)
        monkeypatch.setitem(sys.modules, "scipy.optimize", None)
        dlgnp.analyzer = SimpleNamespace(
            get_symmetry_operations=lambda: _WATER_OPS, sch_symbol="C2v",
        )
        monkeypatch.setattr(dlgnp, "get_pymatgen_molecule", lambda: _mol_pmg_stub(_WATER_COORDS, _WATER_SPECIES))
        monkeypatch.setattr(dlgnp, "update_rdkit_coords", MagicMock())
        with caplog.at_level(logging.WARNING):
            dlgnp.symmetrize_structure()
        assert any("scipy" in r.message for r in caplog.records)

    def test_greedy_fallback_flags_an_atom_it_cannot_map(self, dlgnp, monkeypatch):
        """Without scipy an atom with no partner within 1 A is left unmapped,
        which averages in the wrong site -- it must reach the confirmation."""
        calls = _no_block_msgbox(monkeypatch)
        monkeypatch.setitem(sys.modules, "scipy", None)
        monkeypatch.setitem(sys.modules, "scipy.optimize", None)
        spread = [(0.0, 0.0, 0.0), (3.0, 0.0, 0.0), (0.0, 3.0, 0.0)]
        dlgnp.analyzer = SimpleNamespace(
            get_symmetry_operations=lambda: [_SymOp(np.eye(3)), _SymOp(_rot_z(180))],
            sch_symbol="C2",
        )
        monkeypatch.setattr(dlgnp, "get_pymatgen_molecule", lambda: _mol_pmg_stub(spread, ["H", "H", "H"]))
        monkeypatch.setattr(dlgnp, "update_rdkit_coords", MagicMock())
        dlgnp.symmetrize_structure()
        assert len(calls["question"]) == 1

    def test_mismatched_op_on_chiral_geometry_warns(self, dlgnp, monkeypatch):
        calls = _no_block_msgbox(monkeypatch)
        chiral_coords = [(0.0, 0.0, 0.0), (2.0, 0.0, 0.5), (0.0, 2.0, 1.5), (-2.0, -0.8, 2.0)]
        chiral_species = ["C", "H", "H", "H"]
        bad_ops = [_SymOp(np.eye(3)), _SymOp(_rot_z(180))]
        dlgnp.analyzer = SimpleNamespace(get_symmetry_operations=lambda: bad_ops, sch_symbol="C1")
        monkeypatch.setattr(dlgnp, "get_pymatgen_molecule", lambda: _mol_pmg_stub(chiral_coords, chiral_species))
        applied = MagicMock()
        monkeypatch.setattr(dlgnp, "update_rdkit_coords", applied)
        dlgnp.symmetrize_structure()
        # Unmapped atoms now prompt before overwriting the geometry, rather
        # than warning and applying a possibly scrambled structure anyway.
        assert len(calls["question"]) == 1
        applied.assert_called_once()  # the stub answers Yes

    def test_declining_the_prompt_leaves_the_geometry_alone(self, dlgnp, monkeypatch):
        calls = _no_block_msgbox(monkeypatch)
        monkeypatch.setattr(
            _symnp.QMessageBox, "question",
            staticmethod(
                lambda *a, **kw: (
                    calls["question"].append(a),
                    _symnp.QMessageBox.StandardButton.No,
                )[1]
            ),
        )
        chiral_coords = [(0.0, 0.0, 0.0), (2.0, 0.0, 0.5), (0.0, 2.0, 1.5), (-2.0, -0.8, 2.0)]
        dlgnp.analyzer = SimpleNamespace(
            get_symmetry_operations=lambda: [_SymOp(np.eye(3)), _SymOp(_rot_z(180))],
            sch_symbol="C1",
        )
        monkeypatch.setattr(
            dlgnp, "get_pymatgen_molecule",
            lambda: _mol_pmg_stub(chiral_coords, ["C", "H", "H", "H"]),
        )
        applied = MagicMock()
        monkeypatch.setattr(dlgnp, "update_rdkit_coords", applied)
        dlgnp.symmetrize_structure()
        assert len(calls["question"]) == 1
        applied.assert_not_called()


class TestUpdateRdkitCoordsReal:
    def test_no_molecule_is_noop(self, dlgnp):
        dlgnp.context.current_molecule = None
        dlgnp.update_rdkit_coords(np.zeros((0, 3)))  # should not raise

    def test_updates_conformer_and_refreshes_view(self, dlgnp, monkeypatch):
        # Point3D comes from mocked rdkit even in `_symnp`; swap in a real
        # x/y/z-capturing stand-in so the written-back positions are assertable.
        monkeypatch.setattr(_symnp, "Point3D", _P3)
        mol = _NPMol([8, 1], _WATER_COORDS[:2])
        dlgnp.context.current_molecule = mol
        refreshed = []
        dlgnp.context.refresh_3d_view = lambda: refreshed.append(True)
        coords = np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]])
        dlgnp.update_rdkit_coords(coords)
        assert list(mol._conf.GetAtomPosition(0)) == [1.0, 2.0, 3.0]
        assert list(mol._conf.GetAtomPosition(1)) == [4.0, 5.0, 6.0]
        assert dlgnp.context.current_mol is mol
        assert refreshed == [True]


# ===========================================================================
# closeEvent
# ===========================================================================


class TestCloseEventReal:
    def test_close_resets_ui_state(self, dlgnp):
        dlgnp.group_data = {"x": 1}
        dlgnp.symmetry_ops = [1, 2]
        dlgnp.analyzer = object()
        dlgnp.close()
        assert dlgnp.group_data == {}
        assert dlgnp.symmetry_ops == []
        assert dlgnp.analyzer is None
        assert not dlgnp.sym_btn.isEnabled()

    def test_close_stops_running_worker(self, dlgnp):
        worker = MagicMock()
        worker.isRunning.side_effect = [True, False]
        dlgnp.worker = worker
        dlgnp.close()
        worker.abort.assert_called_once()
        worker.wait.assert_not_called()
        dlgnp._worker_stopped()
        worker.terminate.assert_not_called()

    def test_escape_runs_the_same_cleanup_as_close(self, dlgnp):
        """Issue #10: Esc rejects a QDialog without delivering a close event,
        so the 3D overlay and the scan thread used to survive it."""
        plotter = _FakePlotter()
        dlgnp.context.plotter = plotter
        dlgnp.vis_actors = ["axis", "plane"]
        dlgnp.group_data = {"D2": {}}
        dlgnp.analyzer = object()
        worker = MagicMock()
        worker.isRunning.side_effect = [True, False]
        dlgnp.worker = worker

        dlgnp.show()
        QTest.keyClick(dlgnp, Qt.Key.Key_Escape)

        assert dlgnp.isVisible()
        dlgnp._worker_stopped()
        assert not dlgnp.isVisible()
        assert plotter.removed == ["axis", "plane"]
        assert dlgnp.group_data == {}
        assert dlgnp.analyzer is None
        worker.abort.assert_called_once()

    def test_close_after_escape_does_not_recurse(self, dlgnp):
        """QDialog.closeEvent routes back through reject(); the two paths must
        not call each other (ORCA Result Analyzer v3.10.2 recursed here)."""
        dlgnp.show()
        QTest.keyClick(dlgnp, Qt.Key.Key_Escape)
        dlgnp.close()  # must simply return
        assert not dlgnp.isVisible()

    def test_close_retains_worker_until_native_completion(self, dlgnp):
        worker = MagicMock()
        worker.isRunning.return_value = True
        dlgnp.worker = worker
        dlgnp.close()
        worker.terminate.assert_not_called()
        worker.wait.assert_not_called()
        assert dlgnp.worker is worker
        dlgnp._worker_stopped()
        assert dlgnp.worker is None

    def test_close_removes_visualization_actors(self, dlgnp):
        plotter = _FakePlotter()
        dlgnp.context.plotter = plotter
        dlgnp.vis_actors = ["a1", "a2"]
        dlgnp.close()
        assert plotter.removed == ["a1", "a2"]


# ===========================================================================
# Analysis freshness: fingerprint guard + document reset
# ===========================================================================


class TestAnalysisFreshness:
    def test_document_reset_handler_is_registered(self, dlgnp):
        """File->New must not leave the previous molecule's groups on screen."""
        handlers = [
            c.args[0]
            for c in dlgnp.context.register_document_reset_handler.call_args_list
        ]
        assert dlgnp._invalidate_analysis in handlers

    def test_invalidate_clears_results_and_overlay(self, dlgnp):
        plotter = _FakePlotter()
        dlgnp.context.plotter = plotter
        dlgnp.vis_actors = ["axis"]
        dlgnp.group_data = {"C2": {}}
        dlgnp.analyzer = object()
        dlgnp.symmetry_ops = [1]
        dlgnp._scanned_fingerprint = "something"
        dlgnp.sym_btn.setEnabled(True)

        dlgnp._invalidate_analysis()

        assert plotter.removed == ["axis"]
        assert dlgnp.group_data == {}
        assert dlgnp.symmetry_ops == []
        assert dlgnp.analyzer is None
        assert dlgnp._scanned_fingerprint is None
        assert not dlgnp.sym_btn.isEnabled()
        assert dlgnp.selected_group_label.text() == "Point Group: -"

    def test_fingerprint_tracks_coordinates(self, dlgnp):
        dlgnp.context.current_molecule = _NPMol([8, 1, 1], _WATER_COORDS)
        first = dlgnp._molecule_fingerprint()
        moved = [(0.0, 0.0, 0.5)] + list(_WATER_COORDS[1:])
        dlgnp.context.current_molecule = _NPMol([8, 1, 1], moved)
        assert dlgnp._molecule_fingerprint() != first

    def test_fingerprint_tracks_elements(self, dlgnp):
        dlgnp.context.current_molecule = _NPMol([8, 1, 1], _WATER_COORDS)
        first = dlgnp._molecule_fingerprint()
        dlgnp.context.current_molecule = _NPMol([16, 1, 1], _WATER_COORDS)
        assert dlgnp._molecule_fingerprint() != first

    def test_fingerprint_is_none_without_a_molecule(self, dlgnp):
        dlgnp.context.current_molecule = None
        assert dlgnp._molecule_fingerprint() is None

    def test_scan_records_the_fingerprint_it_ran_against(self, dlgnp, monkeypatch):
        _no_block_msgbox(monkeypatch)
        monkeypatch.setattr(
            _symnp, "PointGroupAnalyzer", lambda mol, tolerance: _FakeAnalyzer(tolerance)
        )
        monkeypatch.setattr(
            _symnp.SymmetryAnalysisWorker, "start", _symnp.SymmetryAnalysisWorker.run
        )
        mol = _NPMol([8, 1, 1], _WATER_COORDS)
        dlgnp.context.current_molecule = mol
        dlgnp.analyze_symmetry()
        assert dlgnp._scanned_fingerprint == dlgnp._molecule_fingerprint()

    def test_symmetrize_refuses_a_molecule_the_scan_never_saw(
        self, dlgnp, monkeypatch
    ):
        """Issue #11: water's C2v used to be applied to whatever was loaded."""
        calls = _no_block_msgbox(monkeypatch)
        dlgnp.analyzer = SimpleNamespace(
            sch_symbol="C2v", get_symmetry_operations=lambda: _WATER_OPS
        )
        dlgnp.context.current_molecule = _NPMol([8, 1, 1], _WATER_COORDS)
        dlgnp._scanned_fingerprint = "a molecule that is no longer loaded"
        dlgnp.context.push_undo_checkpoint.reset_mock()

        dlgnp.symmetrize_structure()

        assert len(calls["warning"]) == 1
        assert not calls["information"]
        dlgnp.context.push_undo_checkpoint.assert_not_called()
        assert dlgnp.analyzer is None
        assert not dlgnp.sym_btn.isEnabled()


# ===========================================================================
# Atomless molecule / placeholder row
# ===========================================================================


class TestDegenerateInputs:
    def test_atomless_molecule_is_not_handed_to_pymatgen(self, dlgnp):
        """pymatgen's Molecule([], []) raises IndexError."""
        dlgnp.context.current_molecule = _NPMol([], [])
        assert dlgnp.get_pymatgen_molecule() is None

    def test_atomless_molecule_warns_instead_of_scanning(self, dlgnp, monkeypatch):
        calls = _no_block_msgbox(monkeypatch)
        dlgnp.context.current_molecule = _NPMol([], [])
        dlgnp.analyze_symmetry()
        assert len(calls["warning"]) == 1
        assert dlgnp.worker is None

    def test_selecting_the_placeholder_row_is_ignored(self, dlgnp, monkeypatch):
        _no_block_msgbox(monkeypatch)
        dlgnp.context.current_molecule = _NPMol([8, 1, 1], _WATER_COORDS)
        dlgnp._scanned_fingerprint = dlgnp._molecule_fingerprint()
        dlgnp.on_analysis_finished({}, False)
        dlgnp.groups_list.setCurrentRow(0)
        assert dlgnp.groups_list.item(0).text() == "No point groups found."
        assert dlgnp.selected_group_label.text() == "Point Group: -"
        assert not dlgnp.sym_btn.isEnabled()


# ===========================================================================
# Stopping a running scan
# ===========================================================================


class TestStopScan:
    def test_button_starts_a_scan_when_idle(self, dlgnp, monkeypatch):
        started = []
        monkeypatch.setattr(dlgnp, "analyze_symmetry", lambda: started.append(1))
        dlgnp.worker = None
        dlgnp.on_analyze_clicked()
        assert started == [1]

    def test_button_stops_the_scan_while_it_runs(self, dlgnp, monkeypatch):
        monkeypatch.setattr(
            dlgnp, "analyze_symmetry", lambda: pytest.fail("started a second scan")
        )
        worker = MagicMock()
        worker.isRunning.return_value = True
        dlgnp.worker = worker

        dlgnp.on_analyze_clicked()

        worker.abort.assert_called_once()
        assert dlgnp.calc_btn.text() == "Stopping..."
        assert not dlgnp.calc_btn.isEnabled()

    def test_stop_is_a_no_op_without_a_running_scan(self, dlgnp):
        worker = MagicMock()
        worker.isRunning.return_value = False
        dlgnp.worker = worker
        dlgnp.stop_analysis()
        worker.abort.assert_not_called()
        assert dlgnp.calc_btn.text() == "Analyze (Scan)"

    def test_button_offers_stop_while_scanning(self, dlgnp, monkeypatch):
        _no_block_msgbox(monkeypatch)
        monkeypatch.setattr(_symnp.SymmetryAnalysisWorker, "start", lambda self: None)
        dlgnp.context.current_molecule = _NPMol([8, 1, 1], _WATER_COORDS)
        dlgnp.analyze_symmetry()
        assert dlgnp.calc_btn.text() == "Stop"
        assert dlgnp.calc_btn.isEnabled()

    def test_a_stopped_scan_still_reports_what_it_found(self, dlgnp, monkeypatch):
        """Aborting is not cancelling: the partial bands are still useful."""
        _no_block_msgbox(monkeypatch)

        def pga(mol, tolerance):
            worker_ref["w"]._abort = True
            return _FakeAnalyzer(tolerance)

        worker_ref = {}
        real_start = _symnp.SymmetryAnalysisWorker.run

        def start(self):
            worker_ref["w"] = self
            real_start(self)

        monkeypatch.setattr(_symnp, "PointGroupAnalyzer", pga)
        monkeypatch.setattr(_symnp.SymmetryAnalysisWorker, "start", start)
        dlgnp.context.current_molecule = _NPMol([8, 1, 1], _WATER_COORDS)
        dlgnp.analyze_symmetry()

        assert dlgnp.groups_list.count() >= 1
        assert dlgnp.calc_btn.text() == "Analyze (Scan)"
        assert dlgnp.calc_btn.isEnabled()

    def test_tolerance_range_reaches_the_worker(self, dlgnp, monkeypatch):
        _no_block_msgbox(monkeypatch)
        captured = {}
        monkeypatch.setattr(
            _symnp.SymmetryAnalysisWorker,
            "start",
            lambda self: captured.update(lo=self.min_tol, hi=self.max_tol),
        )
        dlgnp.context.current_molecule = _NPMol([8, 1, 1], _WATER_COORDS)
        dlgnp.min_tol_spin.setValue(0.005)
        dlgnp.max_tol_spin.setValue(0.3)
        dlgnp.analyze_symmetry()
        assert captured == pytest.approx({"lo": 0.005, "hi": 0.3})

    def test_no_step_control_is_offered(self, dlgnp):
        """The refinement pass makes the result step-independent, so a Step
        setting only looked like it did nothing."""
        assert not hasattr(dlgnp, "step_spin")


@pytest.mark.parametrize("angle, expected", [(144, "C₅"), (135, "C₈"), (120, "C₃")])
def test_rotation_powers_keep_their_order(dlgnp, angle, expected):
    op = _op(_rot_z(angle))
    assert expected in dlgnp._get_op_label(op, 0)
    assert dlgnp._get_op_sort_key(op) == (1, -{144: 5, 135: 8, 120: 3}[angle])


def test_scan_includes_requested_upper_endpoint(monkeypatch):
    seen = []
    monkeypatch.setattr(_symnp, "PointGroupAnalyzer",
                        lambda mol, tolerance: (seen.append(tolerance), _FakeAnalyzer(tolerance))[1])
    worker = _symnp.SymmetryAnalysisWorker(MagicMock(), 0.015, 0.02)
    worker.run()
    assert seen == [0.015, 0.02]


@pytest.mark.parametrize("coords", [[[float("nan"), 0, 0]], [[0, float("inf"), 0]]])
def test_scan_rejects_nonfinite_geometry(dlgnp, monkeypatch, coords):
    messages = _no_block_msgbox(monkeypatch)
    dlgnp.context.current_molecule = _NPMol([6], coords)
    dlgnp.analyze_symmetry()
    assert messages["warning"]
    assert dlgnp.worker is None


def test_scan_rejects_dummy_atoms(dlgnp, monkeypatch):
    messages = _no_block_msgbox(monkeypatch)
    dlgnp.context.current_molecule = _NPMol([0], [(0, 0, 0)])
    dlgnp.analyze_symmetry()
    assert messages["warning"]
    assert dlgnp.worker is None


@pytest.mark.parametrize("coords", [np.zeros((1, 3)), [[1, 2, 3], [4, float("nan"), 6]]])
def test_invalid_output_does_not_partially_update_atoms(dlgnp, coords):
    mol = _NPMol([6, 1], [(0, 0, 0), (1, 0, 0)])
    dlgnp.context.current_molecule = mol
    before = [list(mol.GetConformer().GetAtomPosition(i)) for i in range(2)]
    with pytest.raises(ValueError):
        dlgnp.update_rdkit_coords(coords)
    assert [list(mol.GetConformer().GetAtomPosition(i)) for i in range(2)] == before
    dlgnp.context.push_undo_checkpoint.assert_not_called()


def test_document_reset_rejects_late_scan_results(dlgnp):
    dlgnp.context.current_molecule = _NPMol([8, 1, 1], _WATER_COORDS)
    dlgnp._scanned_fingerprint = dlgnp._molecule_fingerprint()
    dlgnp._invalidate_analysis()
    dlgnp.on_analysis_finished({"C2v": {"analyzer": _FakeAnalyzer(0.1), "tols": [0.1]}}, True)
    assert dlgnp.group_data == {}
    assert dlgnp.groups_list.count() == 0
    assert not dlgnp.sym_btn.isEnabled()


def test_pending_native_completion_blocks_scan_reentry(dlgnp, monkeypatch):
    worker = MagicMock()
    worker.isRunning.return_value = False
    dlgnp.worker = worker
    get_mol = MagicMock()
    monkeypatch.setattr(dlgnp, "get_pymatgen_molecule", get_mol)
    dlgnp.analyze_symmetry()
    get_mol.assert_not_called()
    assert dlgnp.worker is worker
    dlgnp.worker = None


@pytest.mark.parametrize("action", ["close", "reject", "accept"])
def test_real_worker_close_is_cooperative(dlgnp, qapp, action):
    entered = threading.Event()
    release = threading.Event()

    class Worker(_symnp.SymmetryAnalysisWorker):
        def run(self):
            entered.set()
            release.wait(3)
            self.analysis_finished.emit({"C2v": {"analyzer": _FakeAnalyzer(0.1), "tols": [0.1]}}, True)

    worker = Worker(MagicMock(), 0.01, 0.1)
    worker.setParent(dlgnp)
    dlgnp.worker = worker
    worker.analysis_finished.connect(dlgnp.on_analysis_finished)
    worker.finished.connect(dlgnp._worker_stopped)
    dlgnp.show()
    worker.start()
    try:
        assert entered.wait(1)
        getattr(dlgnp, action)()
        assert worker._abort
        assert dlgnp.worker is worker
        assert dlgnp.isVisible()
        QTest.qWait(20)
    finally:
        release.set()
        assert worker.wait(1500)
        qapp.processEvents()
    assert dlgnp.worker is None
    assert not dlgnp.isVisible()
    assert dlgnp.group_data == {}


def test_overlay_is_removed_from_its_original_plotter(dlgnp):
    old, new = _FakePlotter(), _FakePlotter()
    dlgnp.vis_actors = ["axis"]
    dlgnp._vis_plotter = old
    dlgnp.context.plotter = new
    dlgnp._invalidate_analysis()
    assert old.removed == ["axis"]
    assert new.removed == []


def test_stale_renderer_does_not_interrupt_cleanup_or_worker_cancellation(dlgnp):
    plotter = MagicMock()
    plotter.remove_actor.side_effect = RuntimeError("stale actor")
    plotter.render.side_effect = RuntimeError("closed renderer")
    dlgnp._vis_plotter = plotter
    dlgnp.vis_actors = [object()]
    worker = MagicMock()
    worker.isRunning.return_value = True
    dlgnp.worker = worker
    assert dlgnp._cleanup() is False
    assert dlgnp.worker is worker
    worker.abort.assert_called_once()
    assert dlgnp.vis_actors == []
    assert dlgnp.analyzer is None
    dlgnp.worker = None


def test_visualization_uses_analyzers_center_for_isotopes(dlgnp, monkeypatch):
    plotter = _FakePlotter()
    dlgnp.context.plotter = plotter
    dlgnp.context.current_molecule = _NPMol([8, 1, 1], _WATER_COORDS)
    center = np.array([0.0, 0.0, 0.23])
    dlgnp.analyzer = SimpleNamespace(mol=SimpleNamespace(center_of_mass=center))
    captured = []
    monkeypatch.setattr(dlgnp, "_add_op_visualization", lambda plotter, op, com, pv, scale: captured.append(com))
    dlgnp.visualize_ops([_op(_MAT_C2)])
    assert np.allclose(captured[0], center)


def test_real_pymatgen_water_projection_preserves_translation(dlgnp, monkeypatch):
    Molecule = pytest.importorskip("pymatgen.core").Molecule
    PointGroupAnalyzer = pytest.importorskip("pymatgen.symmetry.analyzer").PointGroupAnalyzer
    linear_sum_assignment = pytest.importorskip("scipy.optimize").linear_sum_assignment
    _no_block_msgbox(monkeypatch)
    coords = np.array(_WATER_COORDS) + [5, -3, 7]
    mol = _NPMol([8, 1, 1], coords)
    dlgnp.context.current_molecule = mol
    monkeypatch.setattr(_symnp, "Molecule", Molecule)
    monkeypatch.setattr(_symnp, "Point3D", _P3)
    monkeypatch.setattr(_symnp, "linear_sum_assignment", linear_sum_assignment)
    dlgnp.analyzer = PointGroupAnalyzer(Molecule([8, 1, 1], coords), tolerance=0.05)
    dlgnp._scanned_fingerprint = dlgnp._molecule_fingerprint()
    assert dlgnp.analyzer.sch_symbol == "C2v"
    dlgnp.symmetrize_structure()
    actual = np.array([list(mol.GetConformer().GetAtomPosition(i)) for i in range(3)])
    assert np.allclose(actual, coords, atol=1e-8)
    dlgnp.context.push_undo_checkpoint.assert_called_once()



def test_empty_document_rejects_late_scan_results(dlgnp):
    dlgnp._invalidate_analysis()
    dlgnp.context.current_molecule = None
    dlgnp.on_analysis_finished({"C2v": {"analyzer": _FakeAnalyzer(0.1), "tols": [0.1]}}, True)
    assert dlgnp.groups_list.count() == 0
    assert dlgnp.analyzer is None


def test_symmetrization_rejects_invalid_current_geometry(dlgnp, monkeypatch):
    messages = _no_block_msgbox(monkeypatch)
    dlgnp.context.current_molecule = _NPMol([6], [(float("nan"), 0, 0)])
    dlgnp.analyzer = _FakeAnalyzer(0.1)
    dlgnp.symmetrize_structure()
    assert messages["warning"]
    assert dlgnp.analyzer is None
    dlgnp.context.push_undo_checkpoint.assert_not_called()


# ===========================================================================
# Real pymatgen: thin molecules, linear molecules, closed operation lists
# ===========================================================================


def _real_libraries(monkeypatch):
    Molecule = pytest.importorskip("pymatgen.core").Molecule
    analyzer = pytest.importorskip("pymatgen.symmetry.analyzer").PointGroupAnalyzer
    assign = pytest.importorskip("scipy.optimize").linear_sum_assignment
    monkeypatch.setattr(_symnp, "Molecule", Molecule)
    monkeypatch.setattr(_symnp, "PointGroupAnalyzer", analyzer)
    monkeypatch.setattr(_symnp, "linear_sum_assignment", assign)
    monkeypatch.setattr(_symnp, "Point3D", _P3)
    return Molecule


def _scan(mol, min_tol=0.01, max_tol=0.5):
    worker = _symnp.SymmetryAnalysisWorker(mol, min_tol, max_tol)
    found = {}
    worker.analysis_finished.connect(lambda groups, _any: found.update(groups))
    worker.run()
    return found


def _octatriyne():
    """2,4,6-Octatriyne, staggered methyl groups (D3d)."""
    species, coords = [], []
    for sign in (1, -1):
        for z in (0.605, 1.975, 3.185, 4.645):
            species.append("C")
            coords.append((0.0, 0.0, sign * z))
        for k in range(3):
            phi = np.radians(120 * k + (60 if sign < 0 else 0))
            species.append("H")
            coords.append((1.02 * np.cos(phi), 1.02 * np.sin(phi), sign * 5.015))
    return species, coords


def _zigzag_alkane(n):
    species, coords = [], []
    for i in range(n):
        side = 1 if i % 2 else -1
        x, y = 1.27 * i, 0.42 * side
        species += ["C", "H", "H"]
        coords += [(x, y, 0.0), (x, y + 0.63 * side, 0.89), (x, y + 0.63 * side, -0.89)]
        if i in (0, n - 1):
            species.append("H")
            coords.append((x + (0.89 if i else -0.89), y - 0.63 * side, 0.0))
    return species, coords


@pytest.mark.parametrize(
    "geometry, expected",
    [(_octatriyne(), "D3d"), (_zigzag_alkane(20), "C2h"), (_zigzag_alkane(21), "C2v")],
)
def test_long_thin_molecules_are_not_called_linear(qapp, monkeypatch, geometry, expected):
    Molecule = _real_libraries(monkeypatch)
    assert set(_scan(Molecule(*geometry))) == {expected}


def _water(delta):
    phi = np.radians(104.5)
    r = 0.96 + delta
    return [(0, 0, 0), (0.96, 0, 0), (r * np.cos(phi), r * np.sin(phi), 0)]


@pytest.mark.parametrize("delta", [0.05, 0.01, 0.003])
def test_distorted_water_lists_four_operations(qapp, monkeypatch, delta):
    Molecule = _real_libraries(monkeypatch)
    groups = _scan(Molecule(["O", "H", "H"], _water(delta)))
    operations = _symnp._symmetry_operations(groups["C2v"]["analyzer"])
    assert len(operations) == 4
    assert sorted(round(np.linalg.det(op.rotation_matrix)) for op in operations) == [-1, -1, 1, 1]


def test_rotoreflection_group_lists_all_its_operations(qapp, monkeypatch):
    Molecule = _real_libraries(monkeypatch)
    s4 = np.array([[0, -1, 0], [1, 0, 0], [0, 0, -1.0]])
    species, coords = ["C"], [np.zeros(3)]
    for vector, element in (((1.2, 0.5, 0.8), "F"), ((1.9, 1.1, 0.3), "H")):
        for power in range(4):
            species.append(element)
            coords.append(np.linalg.matrix_power(s4, power) @ np.array(vector))
    groups = _scan(Molecule(species, coords), max_tol=0.05)
    assert set(groups) == {"S4"}
    operations = _symnp._symmetry_operations(groups["S4"]["analyzer"])
    assert len(operations) == 4
    assert any(np.allclose(op.rotation_matrix, s4) for op in operations)


@pytest.mark.parametrize(
    "symbol, order",
    [("C1", 1), ("Cs", 2), ("Ci", 2), ("C3", 3), ("C2v", 4), ("C3h", 6), ("D3", 6),
     ("D2d", 8), ("D6h", 24), ("S4", 4), ("Td", 24), ("Oh", 48), ("Ih", 120),
     ("C*v", None), ("D*h", None), ("Kh", None)],
)
def test_group_orders(symbol, order):
    assert _symnp._group_order(symbol) == order


def test_operations_that_do_not_close_are_not_offered():
    normal = np.array([np.cos(np.radians(20)), 0.0, np.sin(np.radians(20))])
    mirror = np.eye(3) - 2 * np.outer(normal, normal)
    assert _symnp._close_operations([_rot_z(180), _refl(0)], 4, 0.1) is not None
    assert _symnp._close_operations([_rot_z(180), mirror], 4, 0.1) is None


def _symmetrize(dlgnp, monkeypatch, numbers, coords, tolerance):
    _real_libraries(monkeypatch)
    calls = _no_block_msgbox(monkeypatch)
    mol = _NPMol(numbers, np.array(coords, dtype=float))
    dlgnp.context.current_molecule = mol
    pmg = dlgnp.get_pymatgen_molecule()
    dlgnp.analyzer = _scan(pmg, tolerance, tolerance).popitem()[1]["analyzer"]
    dlgnp._scanned_fingerprint = dlgnp._molecule_fingerprint()
    dlgnp.symmetrize_structure()
    result = [list(mol.GetConformer().GetAtomPosition(i)) for i in range(len(numbers))]
    return np.array(result), calls


def test_symmetrizing_distorted_water_equalises_the_bonds(dlgnp, monkeypatch):
    actual, calls = _symmetrize(dlgnp, monkeypatch, [8, 1, 1], _water(0.05), 0.2)
    first, second = np.linalg.norm(actual[1:] - actual[0], axis=1)
    assert first == pytest.approx(second, abs=2e-3)
    assert first == pytest.approx(0.985, abs=5e-3)
    assert calls["question"] == []


@pytest.mark.parametrize(
    "numbers, coords",
    [([8, 6, 8], [(-1.18, 0.03, 0), (0, 0, 0), (1.14, 0.03, 0)]),
     ([1, 6, 7], [(-1.06, 0.05, 0), (0, 0, 0), (1.15, 0, 0)])],
)
def test_symmetrizing_a_bent_linear_molecule_straightens_it(dlgnp, monkeypatch, numbers, coords):
    actual, _calls = _symmetrize(dlgnp, monkeypatch, numbers, coords, 0.1)
    left, right = actual[0] - actual[1], actual[2] - actual[1]
    assert np.linalg.norm(np.cross(left, right)) == pytest.approx(0.0, abs=1e-8)
    if numbers[0] == numbers[2]:
        assert np.linalg.norm(left) == pytest.approx(np.linalg.norm(right), abs=1e-8)


def test_undo_checkpoint_sees_the_symmetrized_coordinates(dlgnp, monkeypatch):
    monkeypatch.setattr(_symnp, "Point3D", _P3)
    mol = _NPMol([1], [[0.0, 0.0, 0.0]])
    dlgnp.context.current_molecule = mol
    seen = []
    dlgnp.context.push_undo_checkpoint.side_effect = lambda: seen.append(
        list(mol.GetConformer().GetAtomPosition(0))
    )
    assert dlgnp.update_rdkit_coords([[1.0, 2.0, 3.0]])
    assert seen == [[1.0, 2.0, 3.0]]
