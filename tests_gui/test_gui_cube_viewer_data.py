"""Real VTK interpolation and Qt lifecycle checks for the Cube viewers."""

import importlib.util
import os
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
# The document around a viewer, data sets, isovalues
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
    """A main window with an open, unsaved project, like the real managers behave.

    ``mw.asked`` stands for the unsaved question; its return value is the answer.
    """
    ui = SimpleNamespace(is_2d_editable=True)
    ui.enter_3d_viewer_ui_mode = lambda: setattr(ui, "is_2d_editable", False)
    state = SimpleNamespace(has_unsaved_changes=True, undo=["empty", "drawing"])

    def check_unsaved_changes():
        if not state.has_unsaved_changes or mw.current_mol is None:
            return True
        return mw.asked()

    def reset_undo_stack():
        state.undo = [mw.current_mol]
        state.has_unsaved_changes = True

    def clear_all(skip_check=False):
        assert skip_check
        mw.current_mol = None
        mw.is_xyz_derived = False
        mw.plotter.clear()
        ui.is_2d_editable = True
        reset_undo_stack()
        state.has_unsaved_changes = False
        mw.init_manager.current_file_path = None

    state.check_unsaved_changes = check_unsaved_changes
    state.reset_undo_stack = reset_undo_stack
    state.update_window_title = lambda: mw.setWindowTitle(
        ("*" if state.has_unsaved_changes else "")
        + os.path.basename(mw.init_manager.current_file_path or "Untitled")
    )
    mw.asked = MagicMock(return_value=True)
    mw.plotter = MagicMock()
    mw.ui_manager = ui
    mw.init_manager = SimpleNamespace(current_file_path="work.pmeprj")
    mw.state_manager = state
    mw.edit_actions_manager = SimpleNamespace(clear_all=clear_all)
    mw.set_has_unsaved_changes = lambda on: setattr(state, "has_unsaved_changes", on)
    mw.is_xyz_derived = False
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


VIEWERS = (
    "Cube_File_Viewer/cube_viewer.py",
    "Cube_File_Viewer_Advanced/cube_viewer_advanced.py",
    "Mapped_Cube_Viewer/mapped_cube_viewer.py",
)


@pytest.fixture(params=VIEWERS, ids=lambda param: param.split("/")[0])
def document(request, qapp, tmp_path, monkeypatch):
    """An open, unsaved project and one of the three viewers; ``show(path)`` opens."""
    from PySide6.QtWidgets import QDialog, QMainWindow

    mod = _load(ROOT / "plugins" / request.param, "cube_viewer_new_document_real")
    monkeypatch.setattr(mod.QMessageBox, "critical", MagicMock())
    mw = QMainWindow()
    mol = _document(mw)
    ctx = _HostContext(mw)
    cube = tmp_path / "homo.cube"
    cube.write_text(_water_cube_text())
    mapped = request.param.startswith("Mapped")

    def show(path=cube):
        if not mapped:
            return mod.open_cube_viewer(ctx, str(path))
        dialog = SimpleNamespace(
            surface_file=str(path),
            property_file=str(path),
            exec=lambda: QDialog.DialogCode.Accepted,
        )
        monkeypatch.setattr(mod, "MappedCubeSetupDialog", lambda _parent: dialog)
        return mod.run_plugin(ctx)

    if not mapped:
        settings = str(tmp_path / "settings.json")
        monkeypatch.setattr(mod.CubeViewerWidget, "get_settings_path", lambda self: settings)
        monkeypatch.setattr(mod.QTimer, "singleShot", staticmethod(lambda *a, **k: None))
    yield SimpleNamespace(
        mod=mod, mw=mw, mol=mol, show=show, tmp=tmp_path, mapped=mapped,
        viewers=lambda: _viewers(mod, mw),
    )
    for viewer in _viewers(mod, mw):
        viewer._structure_watch_timer.stop()
        if not mapped:
            viewer._initial_update_timer.stop()
    mw.deleteLater()


def _is_untouched(document):
    mw = document.mw
    return (
        mw.current_mol is document.mol
        and mw.init_manager.current_file_path == "work.pmeprj"
        and mw.state_manager.has_unsaved_changes
        and mw.state_manager.undo == ["empty", "drawing"]
        and mw.ui_manager.is_2d_editable
        and document.viewers() == []
    )


def _is_empty(document):
    mw = document.mw
    return (
        mw.current_mol is None
        and mw.init_manager.current_file_path is None
        and not mw.state_manager.has_unsaved_changes
        and mw.ui_manager.is_2d_editable
        and document.viewers() == []
    )


def _close_button(viewer):
    from PySide6.QtWidgets import QPushButton

    (button,) = [b for b in viewer.findChildren(QPushButton) if b.text().startswith("Close")]
    return button


def test_cancel_at_the_unsaved_question_opens_nothing(document):
    document.mw.asked.return_value = False
    assert not document.show()
    document.mw.asked.assert_called_once()
    assert _is_untouched(document)


def test_an_unreadable_cube_leaves_the_document_alone(document):
    bad = document.tmp / "bad.cube"
    bad.write_text("not a cube")
    document.show(bad)
    document.mw.asked.assert_not_called()
    assert _is_untouched(document)


def test_the_cube_is_a_new_saved_document(document):
    mw = document.mw
    document.show()
    mw.asked.assert_called_once()
    assert len(document.viewers()) == 1
    assert mw.current_mol is not document.mol
    assert mw.state_manager.undo == [mw.current_mol]  # nothing to undo to
    assert mw.windowTitle() == ("Untitled" if document.mapped else "homo.cube")
    assert mw.ui_manager.is_2d_editable is False
    assert mw.is_xyz_derived is document.mapped  # set after the reset


@pytest.mark.parametrize("way", ("button", "title bar"))
def test_closing_leaves_an_empty_document(document, way):
    document.show()
    document.mw.asked.reset_mock()
    (viewer,) = document.viewers()
    _close_button(viewer).click() if way == "button" else viewer.dock.close()
    document.mw.asked.assert_not_called()
    assert _is_empty(document)


@pytest.mark.parametrize("way", ("button", "title bar"))
def test_closing_asks_about_changes_made_since(document, way):
    document.show()
    mw = document.mw
    mw.asked.reset_mock()
    (viewer,) = document.viewers()
    dock, shown = viewer.dock, mw.current_mol
    dock.show()
    mw.state_manager.has_unsaved_changes = True

    def close():
        _close_button(viewer).click() if way == "button" else dock.close()

    mw.asked.return_value = False
    close()
    mw.asked.assert_called_once()
    assert document.viewers() == [viewer]
    assert not dock.isHidden()
    assert viewer._structure_watch_timer.isActive()
    assert mw.current_mol is shown
    mw.asked.return_value = True
    close()
    assert _is_empty(document)


@pytest.mark.parametrize("way", ("button", "title bar"))
def test_closing_leaves_a_structure_opened_since_alone(document, way):
    document.show()
    mw = document.mw
    mw.asked.reset_mock()
    (viewer,) = document.viewers()
    other = mw.current_mol = _molecule(3.0)
    mw.init_manager.current_file_path = "other.xyz"
    mw.state_manager.has_unsaved_changes = True
    _close_button(viewer).click() if way == "button" else viewer.dock.close()
    mw.asked.assert_not_called()
    assert document.viewers() == []
    assert mw.current_mol is other
    assert mw.init_manager.current_file_path == "other.xyz"
    assert mw.state_manager.has_unsaved_changes is True


def test_file_new_closes_the_viewer(document):
    document.show()
    document.mw.asked.reset_mock()
    (viewer,) = document.viewers()
    document.mw.edit_actions_manager.clear_all(skip_check=True)
    viewer._check_structure_still_bound()
    document.mw.asked.assert_not_called()
    assert _is_empty(document)


def test_a_second_cube_replaces_the_first_without_a_question(document):
    document.show()
    (first,) = document.viewers()
    document.mw.asked.reset_mock()
    document.show()
    document.mw.asked.assert_not_called()
    (second,) = document.viewers()
    assert second is not first
    second._check_structure_still_bound()  # its own reset must not close it
    assert document.viewers() == [second]
    assert second._bound_mol is document.mw.current_mol


def test_a_second_cube_asks_when_the_first_was_changed(document):
    document.show()
    (first,) = document.viewers()
    mw, shown = document.mw, document.mw.current_mol
    mw.asked.reset_mock()
    mw.asked.return_value = False
    mw.state_manager.has_unsaved_changes = True
    document.show()
    mw.asked.assert_called_once()
    assert document.viewers() == [first]
    assert mw.current_mol is shown


def test_a_cube_opens_again_after_the_viewer_was_closed(document):
    from PySide6.QtCore import QCoreApplication, QEvent

    document.show()
    document.viewers()[0].close_plugin()
    QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)
    document.show()
    assert len(document.viewers()) == 1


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
    assert host.mw.init_manager.current_file_path is None  # Ctrl+S must ask
    host.mw.plotter.reset_camera.assert_called()
    host.warning.assert_not_called()
    (viewer,) = _viewers(host.mod, host.mw)
    assert viewer.mismatch_label.isHidden()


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
