"""Real VTK interpolation and Qt lifecycle checks for the Cube viewers."""

import importlib.util
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import MagicMock

import pytest
from PySide6.QtWidgets import QFileDialog, QMessageBox, QWidget

np = pytest.importorskip("numpy")
pv = pytest.importorskip("pyvista")
pytest.importorskip("rdkit")

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def module():
    path = ROOT / "plugins/Mapped_Cube_Viewer/mapped_cube_viewer.py"
    spec = importlib.util.spec_from_file_location("mapped_cube_real_data", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def grids():
    indices = np.indices((3, 3, 3)).astype(float) - 1
    points = np.column_stack([axis.flatten(order="F") for axis in indices])
    surface = pv.StructuredGrid()
    surface.points = points
    surface.dimensions = (3, 3, 3)
    surface["property_values"] = np.linalg.norm(points, axis=1)
    prop = surface.copy()
    prop["property_values"] = points @ np.array([1., 2., 3.])
    return surface, prop


@pytest.fixture
def viewer(module, qapp):
    parent = QWidget()
    plotter = MagicMock()
    plotter.add_mesh.return_value = object()
    context = SimpleNamespace(get_main_window=lambda: parent, plotter=plotter, current_molecule=None)
    surface, prop = grids()
    widget = module.MappedWidget(context, None, surface, prop)
    yield widget, context
    widget.deleteLater()
    parent.deleteLater()


def test_samples_property_values_instead_of_density(viewer):
    widget, context = viewer
    widget.iso_spin.setValue(0.75)
    mapped = context.plotter.add_mesh.call_args.args[0]
    np.testing.assert_allclose(mapped["property_values"], mapped.points @ [1., 2., 3.], atol=1e-7)
    assert np.all(mapped["vtkValidPointMask"] == 1)
    assert widget.warning_label.text() == ""


def test_empty_contour_removes_previous_surface(viewer):
    widget, context = viewer
    old_actor = widget.actor
    context.plotter.reset_mock()
    widget.iso_spin.setValue(999)
    context.plotter.remove_actor.assert_called_once_with(old_actor)
    context.plotter.add_mesh.assert_not_called()
    assert widget.actor is None
    assert "No surface" in widget.warning_label.text()


def test_uncovered_property_points_are_not_colored_as_zero(viewer):
    widget, context = viewer
    widget.grid_prop = widget.grid_prop.translate([10, 0, 0])
    context.plotter.reset_mock()
    widget.update_mesh(auto_fit=True)
    context.plotter.add_mesh.assert_not_called()
    assert widget.actor is None
    assert "does not cover" in widget.warning_label.text()


def test_invalid_color_range_removes_surface_and_reports_error(viewer):
    widget, context = viewer
    widget.min_spin.setValue(10)
    assert widget.actor is None
    assert "minimum" in widget.warning_label.text()


def test_mapped_view_detaches_when_molecule_changes(viewer):
    widget, context = viewer
    mol = object()
    context.current_molecule = mol
    widget.bind_structure(mol)
    context.current_molecule = object()
    widget._check_structure_still_bound()
    assert widget.actor is None
    assert not widget._structure_watch_timer.isActive()


def test_closing_widget_removes_surface(viewer):
    widget, context = viewer
    old_actor = widget.actor
    context.plotter.reset_mock()
    widget.close()
    context.plotter.remove_actor.assert_called_once_with(old_actor)
    assert widget.actor is None


def test_export_colorbar_closes_plotter_when_save_fails(module, viewer, monkeypatch):
    widget, _ = viewer
    plotter = MagicMock()
    plotter.screenshot.side_effect = OSError("disk full")
    monkeypatch.setattr(module.pv, "Plotter", lambda **kwargs: plotter)
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *args, **kwargs: ("out.png", ""))
    critical = MagicMock()
    monkeypatch.setattr(QMessageBox, "critical", critical)
    widget.export_colorbar()
    critical.assert_called_once()
    plotter.close.assert_called_once()


def test_export_view_reports_filesystem_error(viewer, monkeypatch):
    widget, context = viewer
    context.plotter.screenshot.side_effect = OSError("disk full")
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *args, **kwargs: ("out.png", ""))
    critical = MagicMock()
    monkeypatch.setattr(QMessageBox, "critical", critical)
    widget.export_view()
    critical.assert_called_once()


@pytest.mark.parametrize("directory,filename", (("Cube_File_Viewer", "cube_viewer.py"), ("Cube_File_Viewer_Advanced", "cube_viewer_advanced.py"), ("Mapped_Cube_Viewer", "mapped_cube_viewer.py")))
def test_grid_values_and_skewed_coordinates_stay_aligned(directory, filename):
    path = ROOT / "plugins" / directory / filename
    spec = importlib.util.spec_from_file_location("cube_grid_real_data", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    dims = (2, 3, 4)
    vectors = np.array([[1., .1, 0], [.2, 2, 0], [0, .3, 3]])
    origin = np.array([.5, -.5, 1])
    data = np.arange(24)
    meta = dict(dims=dims, origin=origin, x_vec=vectors[0], y_vec=vectors[1], z_vec=vectors[2], atoms=[], data_flat=data, is_angstrom_header=True)
    _, grid = mod.build_grid_from_meta(meta)
    key = "property_values" if directory == "Mapped_Cube_Viewer" else "values"
    for z in range(4):
        for y in range(3):
            for x in range(2):
                row = x + 2 * y + 6 * z
                np.testing.assert_allclose(grid.points[row], origin + np.array([x, y, z]) @ vectors)
                assert grid[key][row] == data[x * 12 + y * 4 + z]


@pytest.mark.parametrize("directory,filename", (("Cube_File_Viewer", "cube_viewer.py"), ("Cube_File_Viewer_Advanced", "cube_viewer_advanced.py"), ("Mapped_Cube_Viewer", "mapped_cube_viewer.py")))
def test_title_bar_close_runs_plugin_cleanup(directory, filename, qapp):
    path = ROOT / "plugins" / directory / filename
    spec = importlib.util.spec_from_file_location("cube_dock_real_qt", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    dock = mod.CubeViewerDock("Cube")
    child = QWidget()
    child.close_plugin = MagicMock()
    dock.setWidget(child)
    dock.show()
    assert dock.close()
    child.close_plugin.assert_called_once_with()
    dock.deleteLater()


def _water_cube_text():
    atoms = [(8, (0.0, 0.0, 0.0)), (1, (0.0, 0.0, 1.8)), (1, (1.7, 0.0, -0.5))]
    lines = ["Title 1", "Title 2", f"   {len(atoms)}   0.0   0.0   0.0"]
    lines += ["   3   0.4   0.0   0.0", "   3   0.0   0.4   0.0", "   3   0.0   0.0   0.4"]
    lines += [f"   {z}   0.0   {x}   {y}   {w}" for z, (x, y, w) in atoms]
    lines += [" ".join(str(float(i % 5) - 2.0) for i in range(r, min(r + 6, 27))) for r in range(0, 27, 6)]
    return "\n".join(lines) + "\n"


class _HostContext:
    """Per-plugin context on a shared main window, like the real PluginContext:
    windows are registered per plugin, the molecule lives on the main window."""

    def __init__(self, mw):
        self._mw = mw
        self.plotter = mw.plotter
        self.windows = {}

    def get_main_window(self):
        return self._mw

    def get_window(self, key):
        return self.windows.get(key)

    def register_window(self, key, win):
        self.windows[key] = win

    @property
    def current_molecule(self):
        return self._mw.current_mol

    @current_molecule.setter
    def current_molecule(self, mol):
        self._mw.current_mol = mol

    def show_status_message(self, msg):
        self._mw.statusBar().showMessage(msg)

    def get_current_file(self):
        return self._mw.init_manager.current_file_path

    def set_current_file(self, path):
        self._mw.init_manager.current_file_path = path

    def mark_project_modified(self):
        self._mw.state_manager.has_unsaved_changes = True

    def enter_3d_viewer_mode(self):
        self._mw.ui_manager.enter_3d_viewer_ui_mode()

    def reset_3d_camera(self):
        self.plotter.reset_camera()


@pytest.fixture
def advanced_host(qapp, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QMainWindow

    path = ROOT / "plugins/Cube_File_Viewer_Advanced/cube_viewer_advanced.py"
    spec = importlib.util.spec_from_file_location("cube_adv_rebind_real", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    settings = str(tmp_path / "cube_viewer_advanced.json")
    monkeypatch.setattr(mod.CubeViewerWidget, "get_settings_path", lambda self: settings)
    # The deferred update_iso is not under test and must not outlive the widgets.
    monkeypatch.setattr(mod.QTimer, "singleShot", staticmethod(lambda *a, **k: None))
    mw = QMainWindow()
    mw.plotter = MagicMock()
    mw.init_manager = SimpleNamespace(current_file_path=None)
    mw.ui_manager = SimpleNamespace(enter_3d_viewer_ui_mode=MagicMock(), restore_ui_for_editing=MagicMock())
    mw.current_mol = None
    cube = tmp_path / "homo.cube"
    cube.write_text(_water_cube_text())
    yield mod, mw, str(cube)
    for dock in mw.findChildren(mod.CubeViewerDock):
        widget = dock.widget()
        if widget is not None:
            widget._structure_watch_timer.stop()
    mw.deleteLater()


def _viewers(mod, mw):
    return [d.widget() for d in mw.findChildren(mod.CubeViewerDock)
            if d.widget() is not None and d.widget()._closing is not True]


def test_opened_cube_stays_bound_to_the_main_window_molecule(advanced_host):
    mod, mw, cube = advanced_host
    mod.open_cube_viewer(_HostContext(mw), cube)
    (viewer,) = _viewers(mod, mw)
    assert viewer._bound_mol is mw.current_mol
    viewer._check_structure_still_bound()
    assert viewer._structure_watch_timer.isActive()
    assert viewer.dock is not None


def test_cube_opened_from_another_plugin_closes_the_previous_viewer(advanced_host):
    # File > Import opens through the viewer's own context; a script (the MCP
    # server's run_python, another plugin) opens through a different one.
    mod, mw, cube = advanced_host
    mod.open_cube_viewer(_HostContext(mw), cube)
    (first,) = _viewers(mod, mw)
    mod.open_cube_viewer(_HostContext(mw), cube)
    assert first._closing is True
    assert not first._structure_watch_timer.isActive()
    (second,) = _viewers(mod, mw)
    assert second is not first
    mw.plotter.remove_actor.reset_mock()
    second._check_structure_still_bound()
    assert second._structure_watch_timer.isActive()
    assert "structure changed" not in mw.statusBar().currentMessage()
    removed = [c.args[0] for c in mw.plotter.remove_actor.call_args_list if c.args]
    assert "cube_iso_p" not in removed and "cube_iso_n" not in removed


def test_replacing_the_structure_still_closes_the_viewer(advanced_host):
    mod, mw, cube = advanced_host
    mod.open_cube_viewer(_HostContext(mw), cube)
    (viewer,) = _viewers(mod, mw)
    mw.current_mol = object()  # File > Open of an unrelated .xyz
    viewer._check_structure_still_bound()
    assert viewer._closing is True
    assert viewer.dock is None
    assert "structure changed" in mw.statusBar().currentMessage()


# ---------------------------------------------------------------------------
# What the viewers replace and give back, data sets, isovalues
# ---------------------------------------------------------------------------


def _load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _molecule(shift=0.0):
    from rdkit import Chem
    from rdkit.Geometry import Point3D

    mol = Chem.RWMol()
    mol.AddAtom(Chem.Atom(6))
    conf = Chem.Conformer(1)
    conf.SetAtomPosition(0, Point3D(shift, 0.0, 0.0))
    mol.AddConformer(conf, assignId=True)
    return mol


def _document(mw):
    """A main window with an open project, like the real managers behave."""
    ui = SimpleNamespace(is_2d_editable=True, enable_3d_features=MagicMock())
    ui.enter_3d_viewer_ui_mode = lambda: setattr(ui, "is_2d_editable", False)
    ui.restore_ui_for_editing = lambda: setattr(ui, "is_2d_editable", True)
    mw.plotter = MagicMock()
    mw.ui_manager = ui
    mw.init_manager = SimpleNamespace(current_file_path="work.pmeprj")
    mw.state_manager = SimpleNamespace(
        has_unsaved_changes=True, check_unsaved_changes=MagicMock(return_value=True)
    )
    mw.current_mol = _molecule()
    return mw.current_mol


@pytest.fixture(params=("Cube_File_Viewer/cube_viewer.py", "Cube_File_Viewer_Advanced/cube_viewer_advanced.py"))
def host(request, qapp, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QMainWindow

    mod = _load(ROOT / "plugins" / request.param, "cube_viewer_document_real")
    settings = tmp_path / "settings.json"
    monkeypatch.setattr(mod.CubeViewerWidget, "get_settings_path", lambda self: str(settings))
    monkeypatch.setattr(mod.QTimer, "singleShot", staticmethod(lambda *a, **k: None))
    monkeypatch.setattr(mod.QMessageBox, "critical", MagicMock())
    mw = QMainWindow()
    mol = _document(mw)
    cube = tmp_path / "homo.cube"
    cube.write_text(_water_cube_text())
    yield SimpleNamespace(mod=mod, mw=mw, mol=mol, cube=str(cube), ctx=_HostContext(mw), tmp=tmp_path, settings=settings)
    for viewer in _viewers(mod, mw):
        viewer._structure_watch_timer.stop()
        viewer._initial_update_timer.stop()
    mw.deleteLater()


def test_closing_gives_the_previous_structure_back(host):
    assert host.mod.open_cube_viewer(host.ctx, host.cube) is True
    host.mw.state_manager.check_unsaved_changes.assert_called_once()
    assert host.mw.current_mol is not host.mol
    # A Save As made while the cube was shown covered the cube, not the work.
    host.mw.state_manager.has_unsaved_changes = False
    (viewer,) = _viewers(host.mod, host.mw)
    viewer.close_plugin()
    assert host.mw.current_mol is host.mol
    assert host.mw.init_manager.current_file_path == "work.pmeprj"
    assert host.mw.state_manager.has_unsaved_changes is True
    assert host.mw.ui_manager.is_2d_editable is True
    host.mw.ui_manager.enable_3d_features.assert_called_with(True)


def test_a_viewer_mode_that_was_on_before_stays_on(host):
    host.mw.ui_manager.is_2d_editable = False
    host.mod.open_cube_viewer(host.ctx, host.cube)
    _viewers(host.mod, host.mw)[0].close_plugin()
    assert host.mw.ui_manager.is_2d_editable is False


def test_cancel_at_the_unsaved_question_opens_nothing(host):
    host.mw.state_manager.check_unsaved_changes.return_value = False
    assert host.mod.open_cube_viewer(host.ctx, host.cube) is False
    assert host.mw.current_mol is host.mol
    assert _viewers(host.mod, host.mw) == []


def test_a_second_cube_asks_nothing_and_still_returns_to_the_work(host):
    host.mod.open_cube_viewer(host.ctx, host.cube)
    host.mod.open_cube_viewer(host.ctx, host.cube)
    host.mw.state_manager.check_unsaved_changes.assert_called_once()
    (viewer,) = _viewers(host.mod, host.mw)
    viewer.close_plugin()
    assert host.mw.current_mol is host.mol
    assert host.mw.init_manager.current_file_path == "work.pmeprj"


def test_a_cube_opens_again_after_the_viewer_was_closed(host):
    from PySide6.QtCore import QCoreApplication, QEvent

    host.mod.open_cube_viewer(host.ctx, host.cube)
    _viewers(host.mod, host.mw)[0].close_plugin()
    QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)
    assert host.mod.open_cube_viewer(host.ctx, host.cube) is True
    assert host.mw.state_manager.check_unsaved_changes.call_count == 2


def test_file_opener_reports_what_it_did(host):
    context = MagicMock(wraps=host.ctx)
    context.plotter = host.mw.plotter
    context.current_molecule = host.mol
    context.register_file_opener = MagicMock()
    context.register_drop_handler = MagicMock()
    host.mod.initialize(context)
    opener = context.register_file_opener.call_args_list[0].args[1]
    bad = host.tmp / "bad.cube"
    bad.write_text("not a cube")
    assert opener(str(bad)) is False
    assert host.mw.init_manager.current_file_path == "work.pmeprj"


def test_moved_atoms_detach_the_surface(host):
    from rdkit.Geometry import Point3D

    host.mod.open_cube_viewer(host.ctx, host.cube)
    (viewer,) = _viewers(host.mod, host.mw)
    viewer._check_structure_still_bound()
    assert viewer._closing is False
    shown = host.mw.current_mol
    shown.GetConformer().SetAtomPosition(0, Point3D(0.0, 0.0, 0.5))
    viewer._check_structure_still_bound()
    assert viewer._closing is True
    assert host.mw.current_mol is shown
    assert "structure changed" in host.mw.statusBar().currentMessage()


def test_detaching_leaves_surfaces_of_the_other_viewer(host):
    host.mod.open_cube_viewer(host.ctx, host.cube)
    (viewer,) = _viewers(host.mod, host.mw)
    host.mw.current_mol = _molecule(3.0)
    host.mw.plotter.remove_actor.reset_mock()
    viewer._check_structure_still_bound()
    removed = [call.args[0] for call in host.mw.plotter.remove_actor.call_args_list]
    assert "cube_iso_p" not in removed and "cube_iso_n" not in removed


@pytest.mark.parametrize("stored, peak, shown", ((0.05, 0.01, False), (0.011, 0.01, False), (0.004, 0.01, True)))
def test_a_stored_isovalue_must_cut_the_data(host, stored, peak, shown):
    import json

    host.settings.write_text(json.dumps({"isovalue": stored}))
    points = np.stack(np.meshgrid(*[np.arange(3.0)] * 3, indexing="ij"), axis=-1).reshape(-1, 3, order="F")
    grid = pv.StructuredGrid()
    grid.points = points
    grid.dimensions = (3, 3, 3)
    grid["values"] = peak * (points[:, 0] - 1)
    first = host.ctx if "context" in host.mod.CubeViewerWidget.__init__.__code__.co_varnames else host.mw
    viewer = host.mod.CubeViewerWidget(first, None, grid, data_max=peak)
    viewer._structure_watch_timer.stop()
    viewer._initial_update_timer.stop()
    assert 0 < viewer.spin.value() < peak
    assert (viewer.spin.value() == pytest.approx(stored)) is shown
    host.mw.plotter.add_mesh.reset_mock()
    viewer.update_iso()
    assert host.mw.plotter.add_mesh.call_count == 2
    assert viewer.iso_note.text() == ""
    viewer.spin.setValue(peak * 1.1)
    assert "No surface" in viewer.iso_note.text()
    viewer._closing = True
    viewer.deleteLater()


def _two_orbital_cube(path):
    lines = _water_cube_text().splitlines()
    lines[2] = "  -3   0.0   0.0   0.0"
    first = np.arange(27) / 100.0 - 0.13
    second = (np.arange(27)[::-1] - 13.0) / 1000.0
    values = [f"{v:.6f}" for pair in zip(first, second) for v in pair]
    path.write_text("\n".join(lines[:9] + ["2 21 22"] + values) + "\n")
    return first, second


def test_the_other_orbital_can_be_chosen(host):
    path = host.tmp / "two.cube"
    first, second = _two_orbital_cube(path)
    assert host.mod.open_cube_viewer(host.ctx, str(path)) is True
    assert "data set 1 of 2 (MO 21)" in host.mw.statusBar().currentMessage()
    (viewer,) = _viewers(host.mod, host.mw)
    assert not viewer.dataset_row.isHidden()
    np.testing.assert_allclose(viewer.grid["values"], first.reshape(3, 3, 3).flatten(order="F"))
    viewer.combo_dataset.setCurrentIndex(1)
    np.testing.assert_allclose(viewer.grid["values"], second.reshape(3, 3, 3).flatten(order="F"))
    # The contour level has to follow the ten times smaller values.
    assert viewer.data_max == pytest.approx(0.013)
    assert 0 < viewer.spin.value() < 0.013
    meshes = [call.args[0] for call in host.mw.plotter.add_mesh.call_args_list[-2:]]
    level = viewer.spin.value()
    np.testing.assert_allclose(meshes[0]["values"], level, rtol=1e-6)
    np.testing.assert_allclose(meshes[1]["values"], -level, rtol=1e-6)


# -- Mapped Cube Viewer ------------------------------------------------------


@pytest.fixture
def mapped_host(module, qapp, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QDialog, QMainWindow

    mw = QMainWindow()
    mol = _document(mw)
    files = {"surface": tmp_path / "density.cube", "property": tmp_path / "esp.cube"}
    for path in files.values():
        path.write_text(_water_cube_text())

    class Dialog:
        surface_file = str(files["surface"])
        property_file = str(files["property"])

        def __init__(self, parent=None):
            pass

        def exec(self):
            return QDialog.DialogCode.Accepted

    warning = MagicMock()
    monkeypatch.setattr(module, "MappedCubeSetupDialog", Dialog)
    monkeypatch.setattr(module.QMessageBox, "warning", warning)
    yield SimpleNamespace(mod=module, mw=mw, mol=mol, ctx=_HostContext(mw), files=files, warning=warning)
    for viewer in _viewers(module, mw):
        viewer._structure_watch_timer.stop()
    mw.deleteLater()


def test_mapped_view_does_not_own_the_open_project(mapped_host):
    host = mapped_host
    host.mod.run_plugin(host.ctx)
    host.mw.state_manager.check_unsaved_changes.assert_called_once()
    assert host.mw.init_manager.current_file_path is None  # Ctrl+S must ask
    host.mw.plotter.reset_camera.assert_called()
    host.warning.assert_not_called()
    (viewer,) = _viewers(host.mod, host.mw)
    assert viewer.mismatch_label.isHidden()
    viewer.close_plugin()
    assert host.mw.current_mol is host.mol
    assert host.mw.init_manager.current_file_path == "work.pmeprj"
    assert host.mw.ui_manager.is_2d_editable is True


def test_mapped_view_cancelled_at_the_unsaved_question(mapped_host):
    host = mapped_host
    host.mw.state_manager.check_unsaved_changes.return_value = False
    host.mod.run_plugin(host.ctx)
    assert _viewers(host.mod, host.mw) == []
    assert host.mw.current_mol is host.mol
    assert host.mw.init_manager.current_file_path == "work.pmeprj"


def test_cubes_of_two_geometries_are_reported(mapped_host):
    host = mapped_host
    host.files["property"].write_text(_water_cube_text().replace("1.7", "1.6"))
    host.mod.run_plugin(host.ctx)
    host.warning.assert_called_once()
    (viewer,) = _viewers(host.mod, host.mw)
    viewer.update_mesh()
    assert "different atoms or positions" in viewer.mismatch_label.text()
    assert not viewer.mismatch_label.isHidden()


def test_mapped_view_offers_the_orbitals_of_a_file(mapped_host):
    host = mapped_host
    first, second = _two_orbital_cube(host.files["property"])
    host.mod.run_plugin(host.ctx)
    assert "property: data set 1 of 2 (MO 21)" in host.mw.statusBar().currentMessage()
    (viewer,) = _viewers(host.mod, host.mw)
    assert viewer.dataset_rows["surface"][0].isHidden()
    row, combo, _grid = viewer.dataset_rows["property"]
    assert not row.isHidden()
    combo.setCurrentIndex(1)
    np.testing.assert_allclose(
        viewer.grid_prop["property_values"], second.reshape(3, 3, 3).flatten(order="F")
    )
    assert viewer.max_spin.value() <= second.max() + 1e-6


def test_same_atoms_compares_elements_and_places(module):
    water = [(8, np.array([0.0, 0.0, 0.0])), (1, np.array([0.0, 0.0, 0.96]))]
    moved = [(8, np.array([0.0, 0.0, 0.0])), (1, np.array([0.0, 0.0, 1.00]))]
    rounded = [(1, np.array([0.0, 0.0, 0.961])), (8, np.array([0.0, 0.0, 0.0]))]
    other = [(7, np.array([0.0, 0.0, 0.0])), (1, np.array([0.0, 0.0, 0.96]))]
    assert module.same_atoms(water, rounded)
    assert not module.same_atoms(water, moved)
    assert not module.same_atoms(water, other)
    assert not module.same_atoms(water, water[:1])
    assert module.same_atoms(water, [])
