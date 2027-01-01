from itertools import islice
import os
import re
import json
import numpy as np
import pyvista as pv
from PySide6.QtWidgets import (
    QFileDialog,
    QDockWidget,
    QWidget,
    QVBoxLayout,
    QSlider,
    QLabel,
    QHBoxLayout,
    QPushButton,
    QMessageBox,
    QDoubleSpinBox,
    QColorDialog,
    QInputDialog,
    QDialog,
    QFormLayout,
    QSpinBox,
    QCheckBox,
    QComboBox,
    QLineEdit,
)
from PySide6.QtGui import QColor, QPixmap
from PySide6.QtCore import Qt, QTimer, QCoreApplication
import logging

# RDKit imports for molecule construction
try:
    from rdkit import Chem
    from rdkit import Geometry

    try:
        from rdkit.Chem import rdDetermineBonds
    except ImportError:
        rdDetermineBonds = None
except ImportError:
    Chem = None
    Geometry = None
    rdDetermineBonds = None

__author__ = "HiroYokoyama"
PLUGIN_AUTHOR = __author__
PLUGIN_NAME = "Cube File Viewer Advanced"
PLUGIN_VERSION = "2027.01.01"
PLUGIN_SUPPORTED_MOLEDITPY_VERSION = ">=5.0.0, <6.0.0"
PLUGIN_DESCRIPTION = "Advanced 3D visualization for Gaussian Cube files with PBR, SSAO, and other effects."
PLUGIN_CONTEXT = None


# 215 points per side; the file size limit bounds the memory for several data sets.
MAX_GRID_POINTS = 10_000_000


def parse_cube_data(filename):
    """Parse Cube records using the PySCF Calculator's strict parser logic.

    Kept self-contained because each viewer is installed independently.
    """
    def number(token):
        token = token.replace("D", "E").replace("d", "e")
        try:
            return float(token)
        except ValueError:
            # Fortran drops the E when the exponent has three digits.
            short = re.fullmatch(r"([+-]?\d*\.\d*)([+-]\d{3})", token)
            if short is None:
                raise
            return float(f"{short.group(1)}E{short.group(2)}")
    if not filename or not os.path.exists(filename):
        raise FileNotFoundError(f"File not found: {filename}")
    if os.path.getsize(filename) > 256 * 1024 * 1024:
        raise ValueError("Cube file exceeds the 256 MiB loading limit.")

    # Only the two free-text title lines may hold undecodable bytes; a damaged
    # number still fails to parse below.
    with open(filename, "r", encoding="utf-8", errors="replace") as f:
        lines = f.readlines()

    if len(lines) < 6:
        raise ValueError("File too short to be a Cube file.")

    # --- Header Parsing ---
    try:
        # Line 3: Natoms, Origin
        tokens = lines[2].split()
        if len(tokens) < 4:
            raise ValueError("Invalid Origin line")
        n_atoms_raw = int(tokens[0])
        n_atoms = abs(n_atoms_raw)
        origin_raw = np.array([number(tokens[1]), number(tokens[2]), number(tokens[3])])

        def parse_vec(line):
            t = line.split()
            if len(t) < 4:
                raise ValueError("Invalid Axis line")
            return int(t[0]), np.array([number(t[1]), number(t[2]), number(t[3])])

        nx, x_vec_raw = parse_vec(lines[3])
        ny, y_vec_raw = parse_vec(lines[4])
        nz, z_vec_raw = parse_vec(lines[5])

        is_angstrom_header = nx < 0 or ny < 0 or nz < 0
        nx, ny, nz = abs(nx), abs(ny), abs(nz)
        if not all(np.all(np.isfinite(v)) for v in (origin_raw, x_vec_raw, y_vec_raw, z_vec_raw)):
            raise ValueError("Cube header contains nonfinite coordinates.")
        if np.linalg.matrix_rank(np.array([x_vec_raw, y_vec_raw, z_vec_raw])) != 3:
            raise ValueError("Cube axis vectors must span three dimensions.")
        if min(nx, ny, nz) == 0 or nx * ny * nz > MAX_GRID_POINTS:
            raise ValueError(f"Cube grid must contain 1 to {MAX_GRID_POINTS:,} points.")

    except (ValueError, IndexError) as e:
        raise ValueError(f"Header parsing failed: {e}") from e

    # --- Atoms Parsing ---
    atoms = []
    current_line = 6

    for _ in range(n_atoms):
        if current_line >= len(lines):
            raise ValueError("Incomplete cube atom block")
        line = lines[current_line].split()
        current_line += 1

        try:
            if len(line) < 5:
                # Potentially empty line or malformed
                raise ValueError("Malformed cube atom line")
            atomic_num = int(line[0])
            if not 0 <= atomic_num <= 118:
                raise ValueError("Invalid cube atomic number")
            x, y, z = number(line[2]), number(line[3]), number(line[4])
            if not np.all(np.isfinite([number(line[1]), x, y, z])):
                raise ValueError("Nonfinite cube atom coordinates")
            atoms.append((atomic_num, np.array([x, y, z])))
        except (ValueError, IndexError) as exc:
            raise ValueError("Malformed cube atom line") from exc

    # A negative atom count means the cube holds several data sets. The
    # DSET_IDS block (count + that many ids, possibly wrapped) sits *after*
    # the atom lines -- skipping a line before them consumed the first atom.
    n_datasets = int(tokens[4]) if len(tokens) > 4 else 1
    identifiers = []
    if n_atoms_raw < 0:
        if n_datasets != 1:
            raise ValueError("Negative NATOMS requires NVAL absent or equal to one.")
        try:
            parts = lines[current_line].split()
            n_datasets = int(parts[0])
            if n_datasets < 1:
                raise ValueError("Cube dataset count must be positive")
            identifiers = [int(value) for value in parts[1:]]
            current_line += 1
            while len(identifiers) < n_datasets and current_line < len(lines):
                identifiers.extend(int(value) for value in lines[current_line].split())
                current_line += 1
            if len(identifiers) != n_datasets:
                raise ValueError("Incomplete cube dataset identifiers")
        except (ValueError, IndexError) as exc:
            raise ValueError("Malformed cube dataset identifiers") from exc
    if n_datasets < 1:
        raise ValueError("Cube dataset count must be positive")

    # --- Volumetric Data Parsing ---
    # Find start of data
    while current_line < len(lines):
        line_content = lines[current_line].strip()
        parts = line_content.split()
        if not parts:
            current_line += 1
            continue

        break

    if current_line >= len(lines):
        raise ValueError("Cube contains no volumetric data")
    else:
        # Validate every token; whitespace wrapping is independent of grid shape.
        n_points = nx * ny * nz
        expected_size = n_points * n_datasets
        tokens = (token for line in lines[current_line:] for token in line.split())
        try:
            data_values = np.fromiter((number(token) for token in islice(tokens, expected_size + 1)), dtype=float)
        except ValueError as exc:
            raise ValueError("Malformed cube volumetric data") from exc

    actual_size = len(data_values)

    if actual_size != expected_size:
        raise ValueError(f"Cube data size mismatch: expected {expected_size}, found {actual_size}" + (" or more" if actual_size > expected_size else ""))
    if not np.all(np.isfinite(data_values)):
        raise ValueError("Cube contains nonfinite volumetric values")

    # Values are interleaved point by point; the first n_points of the mixed
    # stream belong to no single orbital.
    datasets = data_values.reshape(n_points, n_datasets)

    return {
        "atoms": atoms,
        "origin": origin_raw,
        "x_vec": x_vec_raw,
        "y_vec": y_vec_raw,
        "z_vec": z_vec_raw,
        "dims": (nx, ny, nz),
        "data_flat": datasets[:, 0],
        "datasets": datasets,
        "dataset_ids": identifiers,
        "is_angstrom_header": is_angstrom_header,
    }


def dataset_label(meta, index):
    """Name of one data set, e.g. "data set 1 of 4 (MO 21)"."""
    text = f"data set {index + 1} of {meta['datasets'].shape[1]}"
    identifiers = meta["dataset_ids"]
    return f"{text} (MO {identifiers[index]})" if identifiers else text


def dataset_values(meta, index):
    """One data set in the point order of the grid (X fastest)."""
    volume = meta["datasets"][:, index].reshape(meta["dims"], order="C")
    return volume.flatten(order="F")


def build_grid_from_meta(meta):
    """
    Reconstructs the PyVista grid.
    Correctly handles standard Cube (Z-fast) mapping.
    """
    nx, ny, nz = meta["dims"]
    origin = meta["origin"].copy()
    x_vec = meta["x_vec"].copy()
    y_vec = meta["y_vec"].copy()
    z_vec = meta["z_vec"].copy()
    atoms = []

    # Units Handling (replicated logic)
    BOHR_TO_ANGSTROM = 0.529177210903
    convert_to_ang = True
    if meta["is_angstrom_header"]:
        convert_to_ang = False

    if convert_to_ang:
        origin *= BOHR_TO_ANGSTROM
        x_vec *= BOHR_TO_ANGSTROM
        y_vec *= BOHR_TO_ANGSTROM
        z_vec *= BOHR_TO_ANGSTROM

    for anum, pos in meta["atoms"]:
        p = pos.copy()
        if convert_to_ang:
            p *= BOHR_TO_ANGSTROM
        atoms.append((anum, p))

    # Grid Points Generation (Matches test.py logic for F-order consistency)
    x_range = np.arange(nx)
    y_range = np.arange(ny)
    z_range = np.arange(nz)

    gx, gy, gz = np.meshgrid(x_range, y_range, z_range, indexing="ij")

    # Flatten using Fortran order (X-fast) for VTK Structure
    gx_f = gx.flatten(order="F")
    gy_f = gy.flatten(order="F")
    gz_f = gz.flatten(order="F")

    points = (
        origin + np.outer(gx_f, x_vec) + np.outer(gy_f, y_vec) + np.outer(gz_f, z_vec)
    )

    grid = pv.StructuredGrid()
    grid.points = points
    grid.dimensions = [nx, ny, nz]

    # Data Mapping
    raw_data = meta["data_flat"]

    # Standard Cube: Z-Fast (C-order reshape)
    # Then flatten F-order to match the X-fast points we just generated
    # This logic matches test.py's implementation which user preferred
    vol_3d = raw_data.reshape((nx, ny, nz), order="C")
    grid.point_data["values"] = vol_3d.flatten(order="F")

    return dict(meta, atoms=atoms), grid


def read_cube(filename):
    meta = parse_cube_data(filename)
    return build_grid_from_meta(meta)


def confirm_new_document(mw):
    """Let MoleditPy offer to save unsaved work; False if the user cancels."""
    check = getattr(getattr(mw, "state_manager", None), "check_unsaved_changes", None)
    return not callable(check) or bool(check())


def clear_document(mw):
    """Empty the document as File > New does, after confirm_new_document()."""
    clear = getattr(getattr(mw, "edit_actions_manager", None), "clear_all", None)
    if callable(clear):
        clear(skip_check=True)


def start_history(mw):
    """Make the structure just drawn the first undo state of a saved document.

    clear_document() leaves an empty document there, which the first undo would restore.
    """
    state = getattr(mw, "state_manager", None)
    reset = getattr(state, "reset_undo_stack", None)
    if not callable(reset):
        return
    reset()
    mw.set_has_unsaved_changes(False)  # the reset marks the document as changed
    state.update_window_title()


def structure_positions(mol):
    """Copy of the atom coordinates, or None without a conformer."""
    try:
        return np.array(mol.GetConformer().GetPositions(), dtype=float)
    except (AttributeError, RuntimeError, TypeError, ValueError):
        return None


class CubeViewerDock(QDockWidget):
    """The title-bar Close button must run the same cleanup as plugin Close."""

    def closeEvent(self, event):
        widget = self.widget()
        if widget is not None and widget.close_plugin() is False:
            event.ignore()
            return
        super().closeEvent(event)


class FlexibleDoubleSpinBox(QDoubleSpinBox):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setDecimals(
            10
        )  # Set extremely high to allow typing, but we format display manually

    def textFromValue(self, value):
        # Return simplest string representation (stripping 0s)
        # Using string formatting to avoid scientific notation if possible
        text = f"{value:.10f}".rstrip("0").rstrip(".")
        if text == "":
            text = "0"
        return text


#: Mostly ambient light: the surface keeps its color where it turns away from the light.
SOFT = {"ambient": 0.65, "diffuse": 0.25, "specular": 0.0}


class SoftShadingCheck(QCheckBox):
    """Changes the material of the actors called *names* in the 3D view while checked.

    The actors get their own values back when it is unchecked. Nothing else in the 3D
    view is changed, and the option is not stored anywhere. *row* is the line with
    the boxes of the values, to be placed below the check box.
    """

    def __init__(self, context, names):
        super().__init__("Soft shading")
        self._context, self._names = context, names
        self._before = {}  # name: (changed actor, its own values)
        self.setToolTip(
            "Draw the isosurface with weaker shadows, so that it looks brighter.\n"
            "Not saved: off again when the window is closed."
        )
        self.spins = {}
        self.row = QHBoxLayout()
        for key, tip in (
            ("ambient", "Light that reaches every part of the surface equally"),
            ("diffuse", "Light that depends on the direction of the surface"),
            ("specular", "Bright highlights"),
        ):
            spin = self.spins[key] = QDoubleSpinBox()
            spin.setDecimals(2)
            spin.setRange(0.0, 1.0)
            spin.setSingleStep(0.05)
            spin.setValue(SOFT[key])
            spin.setToolTip(tip)
            spin.valueChanged.connect(self._on_changed)
            for widget in (QLabel(f"{key.capitalize()}:"), spin):
                self.row.addWidget(widget)
                widget.setEnabled(False)
                self.toggled.connect(widget.setEnabled)
        self.row.addStretch(1)
        self.toggled.connect(self._on_changed)

    def apply(self):
        """Set the material of the surfaces; call this after drawing them."""
        plotter = self._context.plotter
        if plotter is None:
            return
        for name in self._names:
            changed, own = self._before.pop(name, (None, None))
            actor = plotter.actors.get(name)
            if actor is None:
                continue
            if self.isChecked():
                if changed is not actor:
                    own = {key: getattr(actor.prop, key) for key in SOFT}
                self._before[name] = actor, own
                values = {key: spin.value() for key, spin in self.spins.items()}
            elif changed is actor:
                values = own
            else:
                continue
            for key, value in values.items():
                setattr(actor.prop, key, value)

    def _on_changed(self):
        try:
            self.apply()
            if self._context.plotter is not None:
                self._context.plotter.render()
        except RuntimeError:  # the 3D view is already gone
            self._before.clear()

    def reset(self):
        """Switch the option off; call this before the window is closed."""
        self.setChecked(False)
        for key, spin in self.spins.items():
            spin.setValue(SOFT[key])


class CubeViewerWidget(QWidget):
    def __init__(self, context, dock_widget, grid, data_max=1.0):
        super().__init__(context.get_main_window())
        self.context = context
        # [DIRECT ACCESS] to main window for legacy plotter/view access
        self.mw = context.get_main_window()
        self.dock = dock_widget
        self.grid = grid
        self._closing = False
        # Ensure we have a reasonable positive max value
        self.data_max = max(abs(float(data_max)), 1e-6)

        self.iso_actor_p = None
        self.iso_actor_n = None
        self.iso_actor_p_sil = None
        self.iso_actor_n_sil = None

        self.plotter = self.context.plotter

        # The molecule this cube's grid was generated for. Used to detect
        # when the main window's structure is later replaced by an unrelated
        # one (e.g. opening/dropping a different .xyz), so the now-mismatched
        # orbital surface doesn't linger over the wrong geometry.
        self._bound_mol = None
        self._bound_positions = None
        self._meta = None
        self._structure_watch_timer = QTimer(self)
        self._structure_watch_timer.timeout.connect(self._check_structure_still_bound)
        self._structure_watch_timer.start(1500)

        # Initial Colors
        self.color_p = (0, 0, 255)  # Default blue
        self.color_n = (255, 0, 0)  # Default orange
        # Alternative: Blue/Red scheme: (0, 100, 255) / (255, 100, 0)

        # Advanced Rendering State
        self.use_pbr = False
        self.metallic = 0.5
        self.roughness = 0.5
        self.use_ssao = False
        self.use_depth_peeling = False
        self.use_silhouette = False
        self.env_texture_path = ""

        # New Graphics Options
        self.use_aa = False
        self.use_edl = False
        self.use_shadows = False
        self.light_intensity = 1.0

        # Atom PBR specific - REMOVED (Handled by different plugin)

        # Presets {name: settings_dict}
        self.presets = {}
        self.default_preset_names = (
            set()
        )  # Track which presets are defaults (read-only)
        self._init_default_presets()

        self.init_ui()

        # Populate preset dropdown with defaults
        self.update_preset_combo()

        # DELAY INITIAL UPDATE:
        # When opening from command line, the window might not be fully ready.
        # A small delay ensures the plotter is ready for actors.
        self._initial_update_timer = QTimer(self)
        self._initial_update_timer.setSingleShot(True)
        self._initial_update_timer.timeout.connect(self.initial_update)
        self._initial_update_timer.start(100)

        # Ensure settings are saved when application quits (Main Window X button)
        QCoreApplication.instance().aboutToQuit.connect(self.save_settings)

    def initial_update(self):
        if getattr(self, "_closing", False) is True:
            return
        self.update_iso()
        self.plotter.reset_camera()
        self.plotter.render()

    def init_ui(self):
        layout = QVBoxLayout()

        # --- Isovalue Controls ---
        ctrl_layout = QHBoxLayout()

        preset_layout = QHBoxLayout()
        preset_layout.addWidget(QLabel("Preset:"))

        self.combo_presets = QComboBox()
        self.combo_presets.setEditable(
            False
        )  # Not editable - use Save dialog to name presets
        self.combo_presets.setPlaceholderText("Select preset...")
        self.combo_presets.setMinimumWidth(150)
        self.combo_presets.currentTextChanged.connect(self.on_preset_text_changed)
        self.combo_presets.activated.connect(self.on_preset_activated)
        preset_layout.addWidget(self.combo_presets)

        btn_save_preset = QPushButton("Save")
        btn_save_preset.setToolTip("Save current settings")
        btn_save_preset.clicked.connect(self.save_preset)
        preset_layout.addWidget(btn_save_preset)

        btn_del_preset = QPushButton("Del")
        btn_del_preset.setToolTip("Delete preset")
        btn_del_preset.clicked.connect(self.delete_preset)
        preset_layout.addWidget(btn_del_preset)

        layout.addLayout(preset_layout)

        ctrl_layout.addWidget(QLabel("Isovalue:"))

        # Spinbox: Fixed max 1.0 as requested
        # Spinbox: Dynamic max based on data
        # We allow going a bit higher than the max found in data, e.g. 1.2x, just in case
        self.max_val = self.data_max * 1.2

        self.spin = FlexibleDoubleSpinBox()
        self.spin.setRange(0.00001, self.max_val)
        self.spin.setSingleStep(0.01)  # User requested 0.01 step
        # self.spin.setDecimals(10) # already set in class __init__

        # Default value strategy:
        # User requested hardcoded 0.05
        default_val = 0.05

        # At or above the data maximum no surface exists.
        default_val = self._visible_isovalue(default_val)

        self.spin.setValue(default_val)

        self.spin.valueChanged.connect(self.on_spin_changed)
        ctrl_layout.addWidget(self.spin)

        # Slider
        self.slider_max_int = 1000

        self.slider = QSlider(Qt.Orientation.Horizontal)
        self.slider.setRange(0, self.slider_max_int)

        # Default 0.05
        # Default set from spinbox value
        self.slider.setValue(int((default_val / self.max_val) * self.slider_max_int))

        self.slider.valueChanged.connect(self.on_slider_changed)
        ctrl_layout.addWidget(self.slider)

        # Shown only for a file with several orbitals.
        self.dataset_row = QWidget()
        dataset_layout = QHBoxLayout(self.dataset_row)
        dataset_layout.setContentsMargins(0, 0, 0, 0)
        dataset_layout.addWidget(QLabel("Data set:"))
        self.combo_dataset = QComboBox()
        self.combo_dataset.currentIndexChanged.connect(self.on_dataset_changed)
        dataset_layout.addWidget(self.combo_dataset, 1)
        self.dataset_row.setVisible(False)
        layout.addWidget(self.dataset_row)

        layout.addLayout(ctrl_layout)

        self.iso_note = QLabel("")
        layout.addWidget(self.iso_note)

        # --- Color Controls ---
        # Fixed size for color buttons to align them nicely
        btn_size = (50, 24)

        # Positive
        pos_color_layout = QHBoxLayout()
        pos_color_layout.addWidget(QLabel("Pos Color:"))
        self.btn_color_p = QPushButton()
        self.btn_color_p.setFixedSize(*btn_size)
        self.btn_color_p.setStyleSheet(
            f"background-color: {self.color_p}; border: 1px solid gray;"
        )
        self.btn_color_p.clicked.connect(self.choose_color_p)
        pos_color_layout.addWidget(self.btn_color_p)
        pos_color_layout.addStretch()  # Align left
        layout.addLayout(pos_color_layout)

        # Negative
        neg_color_layout = QHBoxLayout()
        neg_color_layout.addWidget(QLabel("Neg Color:"))
        self.btn_color_n = QPushButton()
        self.btn_color_n.setFixedSize(*btn_size)
        self.btn_color_n.setStyleSheet(
            f"background-color: {self.color_n}; border: 1px solid gray;"
        )
        self.btn_color_n.clicked.connect(self.choose_color_n)
        neg_color_layout.addWidget(self.btn_color_n)
        neg_color_layout.addStretch()  # Align left
        layout.addLayout(neg_color_layout)

        # Complementary Checkbox (Next line)
        comp_layout = QHBoxLayout()
        self.check_comp_color = QCheckBox("Use complementary color for neg")
        self.check_comp_color.toggled.connect(self.on_comp_color_toggled)
        comp_layout.addWidget(self.check_comp_color)
        comp_layout.addStretch()
        layout.addLayout(comp_layout)

        # --- Opacity Controls ---
        opacity_layout = QHBoxLayout()
        # Static label (no numeric value displayed)
        self.opacity_label = QLabel("Opacity:")
        opacity_layout.addWidget(self.opacity_label)

        # Numeric opacity input: place before the slider to match isovalue controls
        self.opacity_spin = QDoubleSpinBox()
        self.opacity_spin.setRange(0.0, 1.0)
        self.opacity_spin.setSingleStep(0.01)
        self.opacity_spin.setDecimals(2)
        self.opacity_spin.setValue(0.4)
        self.opacity_spin.valueChanged.connect(self.on_opacity_spin_changed)
        opacity_layout.addWidget(self.opacity_spin)

        self.opacity_slider = QSlider(Qt.Orientation.Horizontal)
        self.opacity_slider.setRange(0, 100)
        self.opacity_slider.setValue(40)  # Match spinbox
        self.opacity_slider.valueChanged.connect(self.on_opacity_changed)
        opacity_layout.addWidget(self.opacity_slider)

        layout.addLayout(opacity_layout)

        self.soft_check = SoftShadingCheck(self, ("cube_iso_p", "cube_iso_n"))
        self.soft_check.setToolTip(
            "Draw the isosurface with weaker shadows, so that it looks brighter.\n"
            "Stored in presets only: off again when the viewer is closed.\n"
            "Not available with PBR, which has its own material."
        )
        layout.addWidget(self.soft_check)
        layout.addLayout(self.soft_check.row)

        # --- Style Controls ---
        style_layout = QHBoxLayout()
        style_layout.addWidget(QLabel("Style:"))
        self.combo_style = QComboBox()
        self.combo_style.addItems(
            ["Surface", "Smoothed Surface", "Wireframe", "Points"]
        )
        self.combo_style.currentIndexChanged.connect(self.update_iso)
        style_layout.addWidget(self.combo_style)

        self.check_smooth = QCheckBox("Smooth Shading")
        self.check_smooth.setChecked(True)
        self.check_smooth.toggled.connect(self.update_iso)
        style_layout.addWidget(self.check_smooth)

        layout.addLayout(style_layout)

        # --- Advanced Rendering ---
        self.init_advanced_ui(layout)

        # --- Reset Button (Outside Groups) ---
        btn_reset = QPushButton("Reset All Settings")
        btn_reset.setToolTip("Reset all viewer settings to defaults")
        btn_reset.clicked.connect(self.on_reset_all)
        layout.addWidget(btn_reset)

        layout.addStretch()

        close_btn = QPushButton("Close Plugin")
        close_btn.clicked.connect(self.close_plugin)
        layout.addWidget(close_btn)
        self.setLayout(layout)

        # Load settings after UI init
        self.load_settings()

    def init_advanced_ui(self, layout):
        from PySide6.QtWidgets import QGroupBox, QGridLayout, QTabWidget

        group = QGroupBox("Advanced Rendering")
        # Main Layout of Group is just a VBox holding the TabWidget
        group_layout = QVBoxLayout()

        tabs = QTabWidget()

        # --- TAB 1: SCENE (Global Effects) ---
        tab_scene = QWidget()
        scene_layout = QGridLayout()

        # Texture
        scene_layout.addWidget(QLabel("Env Texture:"), 0, 0)
        tex_layout = QHBoxLayout()
        self.line_env_path = QLineEdit()
        self.line_env_path.setPlaceholderText("Path to .png/.jpg texture...")
        self.line_env_path.returnPressed.connect(self.on_texture_path_entered)
        tex_layout.addWidget(self.line_env_path)
        btn_browse_tex = QPushButton("...")
        btn_browse_tex.setFixedWidth(30)
        btn_browse_tex.clicked.connect(self.on_load_env_texture)
        tex_layout.addWidget(btn_browse_tex)
        btn_clear_tex = QPushButton("X")
        btn_clear_tex.setFixedWidth(30)
        btn_clear_tex.clicked.connect(self.on_remove_env_texture)
        tex_layout.addWidget(btn_clear_tex)
        scene_layout.addLayout(tex_layout, 0, 1)

        # Loaded-texture preview (thumbnail / filename)
        self.label_tex = QLabel("(no texture)")
        self.label_tex.setFixedHeight(56)
        self.label_tex.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.label_tex.setStyleSheet("border: 1px solid palette(mid);")
        scene_layout.addWidget(self.label_tex, 5, 0, 1, 2)

        # Shadows
        self.check_shadows = QCheckBox("Shadows")
        self.check_shadows.setToolTip("Enable Shadows (requires compatible lighting)")
        self.check_shadows.toggled.connect(self.on_shadows_toggled)
        scene_layout.addWidget(self.check_shadows, 1, 0)

        # Light Intensity
        scene_layout.addWidget(QLabel("Light Int:"), 2, 0)
        self.slider_light = QSlider(Qt.Orientation.Horizontal)
        self.slider_light.setRange(0, 500)
        self.slider_light.setValue(int(self.light_intensity * 100))
        self.slider_light.valueChanged.connect(self.on_light_intensity_changed)
        scene_layout.addWidget(self.slider_light, 2, 1)

        # SSAO
        self.check_ssao = QCheckBox("SSAO")
        if not hasattr(self.plotter, "enable_ssao"):
            self.check_ssao.setEnabled(False)
        self.check_ssao.toggled.connect(self.on_ssao_toggled)
        scene_layout.addWidget(self.check_ssao, 3, 0)

        # AA
        self.check_aa = QCheckBox("Anti-Aliasing")
        self.check_aa.toggled.connect(self.on_aa_toggled)
        scene_layout.addWidget(self.check_aa, 3, 1)

        # EDL (enable/disable only — vtkEDLShading has no strength API)
        self.check_edl = QCheckBox("EDL (Depth)")
        self.check_edl.toggled.connect(self.on_edl_toggled)
        scene_layout.addWidget(self.check_edl, 4, 0)

        tab_scene.setLayout(scene_layout)
        tabs.addTab(tab_scene, "Scene")

        # --- TAB 2: ORBITAL (Isosurface) ---
        tab_orb = QWidget()
        orb_layout = QGridLayout()

        # PBR Toggle
        self.check_pbr = QCheckBox("Enable PBR")
        self.check_pbr.toggled.connect(self.on_pbr_toggled)
        orb_layout.addWidget(self.check_pbr, 0, 0, 1, 2)

        # Metallic
        orb_layout.addWidget(QLabel("Metallic:"), 1, 0)
        self.slider_metallic = QSlider(Qt.Orientation.Horizontal)
        self.slider_metallic.setRange(0, 100)
        self.slider_metallic.setValue(int(self.metallic * 100))
        self.slider_metallic.valueChanged.connect(self.on_metallic_changed)
        self.slider_metallic.setEnabled(False)
        orb_layout.addWidget(self.slider_metallic, 1, 1)

        # Roughness
        orb_layout.addWidget(QLabel("Roughness:"), 2, 0)
        self.slider_roughness = QSlider(Qt.Orientation.Horizontal)
        self.slider_roughness.setRange(0, 100)
        self.slider_roughness.setValue(int(self.roughness * 100))
        self.slider_roughness.valueChanged.connect(self.on_roughness_changed)
        self.slider_roughness.setEnabled(False)
        orb_layout.addWidget(self.slider_roughness, 2, 1)

        # Silhouette
        self.check_silhouette = QCheckBox("Silhouette")
        self.check_silhouette.toggled.connect(self.on_silhouette_toggled)
        orb_layout.addWidget(self.check_silhouette, 3, 0)

        # Depth Peeling
        self.check_depth = QCheckBox("Depth Peeling")
        if not hasattr(self.plotter, "enable_depth_peeling"):
            self.check_depth.setEnabled(False)
        self.check_depth.toggled.connect(self.on_depth_peeling_toggled)
        orb_layout.addWidget(self.check_depth, 3, 1)

        tab_orb.setLayout(orb_layout)
        tabs.addTab(tab_orb, "Orbital")

        group_layout.addWidget(tabs)
        group.setLayout(group_layout)
        layout.addWidget(group)

    def _init_default_presets(self):
        """Initialize built-in default presets that cannot be overwritten or deleted."""
        # Default preset - standard settings
        self.presets["Default"] = {
            "isovalue": 0.02,
            "color_p": [0, 0, 255],
            "color_n": [255, 0, 0],
            "opacity": 0.4,
            "metallic": 0.5,
            "roughness": 0.5,
            "use_pbr": False,
            "env_texture_path": "",
            "use_ssao": False,
            "use_depth_peeling": False,
            "use_silhouette": False,
            "use_aa": False,
            "use_edl": False,
            "use_shadows": False,
            "light_intensity": 1.0,
            "smooth_shading": True,
            "style": "Surface",
        }

        # Mark these as default (read-only)
        self.default_preset_names = {"Default"}

    def get_settings_path(self):
        """Returns the path to the JSON settings file in the same directory."""
        return os.path.join(
            os.path.dirname(os.path.abspath(__file__)), "cube_viewer_advanced.json"
        )

    def load_settings(self):
        """Loads settings from JSON file."""
        try:
            settings_path = self.get_settings_path()
            if os.path.exists(settings_path):
                with open(settings_path, "r", encoding="utf-8") as f:
                    settings = json.load(f)

                # Apply settings
                # Merge user presets with defaults (don't overwrite defaults)
                if "presets" in settings:
                    user_presets = settings["presets"]
                    # Add user presets that aren't defaults
                    for name, preset_data in user_presets.items():
                        if name not in self.default_preset_names:
                            self.presets[name] = preset_data
                    self.update_preset_combo()

                if "isovalue" in settings:
                    isovalue = float(settings["isovalue"])
                    if 0 < isovalue < self.data_max:
                        self.spin.setValue(isovalue)

                if "color_p" in settings:
                    col = settings["color_p"]
                    # JSON deserializes tuples as lists, convert back
                    if isinstance(col, list):
                        col = tuple(col)
                    self.color_p = col
                    self.btn_color_p.setStyleSheet(
                        f"background-color: rgb{self.color_p}; border: 1px solid gray;"
                    )

                if "color_n" in settings:
                    col = settings["color_n"]
                    # JSON deserializes tuples as lists, convert back
                    if isinstance(col, list):
                        col = tuple(col)
                    self.color_n = col
                    self.btn_color_n.setStyleSheet(
                        f"background-color: rgb{self.color_n}; border: 1px solid gray;"
                    )

                if "use_complementary" in settings:
                    self.check_comp_color.setChecked(
                        bool(settings["use_complementary"])
                    )
                    # Force update of neg color button enabled state
                    self.btn_color_n.setEnabled(not self.check_comp_color.isChecked())

                if "opacity" in settings:
                    val = float(settings["opacity"])
                    self.opacity_spin.setValue(val)

                if "style" in settings:
                    # Robust find
                    text = settings["style"]
                    idx = self.combo_style.findText(text)
                    if idx < 0:
                        # try case insensitive
                        for i in range(self.combo_style.count()):
                            if self.combo_style.itemText(i).lower() == text.lower():
                                idx = i
                                break
                    if idx >= 0:
                        self.combo_style.setCurrentIndex(idx)

                if "smooth_shading" in settings:
                    self.check_smooth.setChecked(bool(settings["smooth_shading"]))

                # Advanced Settings
                if "env_texture_path" in settings:
                    path = settings["env_texture_path"]

                    # 1. Always populate the text field if we have a path (user sees what was attempted)
                    if path:
                        self.line_env_path.setText(path)
                        self.env_texture_path = path

                    # 2. Check for spaces first (VTK can't handle them)
                    if path and " " in path:
                        logging.debug("Skipping texture with spaces in path: %s", path)
                        # Keep text field for user to fix, but don't try to load
                    elif path and os.path.exists(path):
                        try:
                            self.load_env_texture(path)
                        except Exception as e:
                            logging.warning(
                                "Failed to restore texture from settings: %s", e
                            )
                            # Do NOT clear the path; let user retry or see the error
                    elif not path:
                        # 3. SYNC: If no specific path is saved for this instance, check if the renderer
                        # already has a texture (e.g. from another plugin or previous session state in main window)
                        # or if there is a shared path in the main window.

                        shared_path = getattr(self.mw, "current_env_texture_path", "")
                        # Try to find specific instance
                        adv_viewer = getattr(self.mw, "_adv_rendering_viewer", None)
                        if (
                            adv_viewer
                            and hasattr(adv_viewer, "env_texture_path")
                            and adv_viewer.env_texture_path
                        ):
                            shared_path = adv_viewer.env_texture_path
                            if os.path.exists(shared_path) and " " not in shared_path:
                                logging.debug(
                                    "Syncing texture from Advanced Renderer: %s",
                                    shared_path,
                                )
                                self.line_env_path.setText(shared_path)
                                self.env_texture_path = shared_path
                                try:
                                    self.load_env_texture(shared_path)
                                except Exception as _e:
                                    logging.warning(
                                        "[cube_viewer_advanced.py:697] silenced: %s", _e
                                    )
                        else:
                            # Check shared global variable fallback
                            shared_path = getattr(
                                self.mw, "current_env_texture_path", ""
                            )
                            if shared_path and os.path.exists(shared_path):
                                self.line_env_path.setText(shared_path)
                                self.env_texture_path = shared_path
                                try:
                                    self.load_env_texture(shared_path)
                                except Exception as _e:
                                    logging.warning(
                                        "[cube_viewer_advanced.py:706] silenced: %s", _e
                                    )

                if "metallic" in settings:
                    self.metallic = float(settings["metallic"])
                    self.slider_metallic.setValue(int(self.metallic * 100))
                if "roughness" in settings:
                    self.roughness = float(settings["roughness"])
                    self.slider_roughness.setValue(int(self.roughness * 100))

                # Load PBR toggle last so it checks against loaded metallic/texture state
                if "use_pbr" in settings:
                    self.check_pbr.setChecked(bool(settings["use_pbr"]))

                if "use_ssao" in settings:
                    self.check_ssao.setChecked(bool(settings["use_ssao"]))
                if "use_depth_peeling" in settings:
                    self.check_depth.setChecked(bool(settings["use_depth_peeling"]))
                if "use_silhouette" in settings:
                    self.check_silhouette.setChecked(bool(settings["use_silhouette"]))

                # New Graphics Settings
                if "use_aa" in settings:
                    self.check_aa.setChecked(bool(settings["use_aa"]))

                if "use_edl" in settings:
                    self.check_edl.setChecked(bool(settings["use_edl"]))

                if "use_shadows" in settings:
                    self.check_shadows.setChecked(bool(settings["use_shadows"]))
                if "light_intensity" in settings:
                    self.light_intensity = float(settings["light_intensity"])
                    self.slider_light.setValue(int(self.light_intensity * 100))

                # Redraw orbital with loaded settings
                self.update_iso()
                self.plotter.render()

        except Exception as e:
            logging.warning("Error loading settings: %s", e)

    def save_settings(self):
        """Saves current settings to JSON file."""
        try:
            settings = {
                "isovalue": self.spin.value(),
                "color_p": self.color_p,
                "color_n": self.color_n,
                "use_complementary": self.check_comp_color.isChecked(),
                "opacity": self.opacity_spin.value(),
                "style": self.combo_style.currentText(),
                "smooth_shading": self.check_smooth.isChecked(),
                "use_pbr": self.check_pbr.isChecked(),
                "metallic": self.metallic,
                "roughness": self.roughness,
                "use_ssao": self.check_ssao.isChecked(),
                "use_depth_peeling": self.check_depth.isChecked(),
                "use_silhouette": self.check_silhouette.isChecked(),
                "env_texture_path": self.env_texture_path,
                "use_aa": self.use_aa,
                "use_edl": self.use_edl,
                "use_shadows": self.use_shadows,
                "light_intensity": self.light_intensity,
                "presets": self.presets,
            }

            # Helper to sanitize data for JSON
            def sanitize(obj):
                if isinstance(obj, np.generic):
                    return obj.item()
                if isinstance(obj, np.ndarray):
                    return obj.tolist()
                if isinstance(obj, (QColor,)):  # Add other PyQt types if needed
                    return [obj.red(), obj.green(), obj.blue()]
                if isinstance(obj, dict):
                    return {k: sanitize(v) for k, v in obj.items()}
                if isinstance(obj, list):
                    return [sanitize(v) for v in obj]
                if isinstance(obj, tuple):
                    return [sanitize(v) for v in obj]  # JSON doesn't support tuples
                return obj

            clean_settings = sanitize(settings)

            with open(self.get_settings_path(), "w", encoding="utf-8") as f:
                json.dump(clean_settings, f, indent=4)

        except Exception as e:
            logging.warning("Error saving settings: %s", e)

    def on_comp_color_toggled(self, checked):
        self.btn_color_n.setEnabled(not checked)
        if checked:
            self.update_complementary_color()

    def update_complementary_color(self):
        # Ensure color is a tuple (might be string from old settings)
        if isinstance(self.color_p, str):
            col_temp = QColor(self.color_p)
            self.color_p = (col_temp.red(), col_temp.green(), col_temp.blue())

        # Unpack RGB tuple for QColor
        col_p = QColor(*self.color_p)
        if not col_p.isValid():
            return

        h = col_p.hue()
        s = col_p.saturation()
        v = col_p.value()

        # Complementary = hue + 180 degrees
        if h != -1:  # -1 means grayscale/achromatic
            new_h = (h + 180) % 360
        else:
            new_h = h  # Keep achromatic

        col_n = QColor.fromHsv(new_h, s, v)
        self.color_n = (col_n.red(), col_n.green(), col_n.blue())
        self.btn_color_n.setStyleSheet(
            f"background-color: rgb{self.color_n}; border: 1px solid gray;"
        )
        self.update_iso()

    def choose_color_p(self):
        # Ensure color is a tuple (might be string from old settings)
        if isinstance(self.color_p, str):
            col_temp = QColor(self.color_p)
            self.color_p = (col_temp.red(), col_temp.green(), col_temp.blue())

        # Unpack RGB tuple for QColor
        c = QColorDialog.getColor(
            initial=QColor(*self.color_p), title="Select Positive Lobe Color"
        )
        if c.isValid():
            self.color_p = (c.red(), c.green(), c.blue())
            self.btn_color_p.setStyleSheet(
                f"background-color: rgb{self.color_p}; border: 1px solid gray;"
            )

            if self.check_comp_color.isChecked():
                self.update_complementary_color()
            else:
                self.update_iso()

    def choose_color_n(self):
        # Ensure color is a tuple (might be string from old settings)
        if isinstance(self.color_n, str):
            col_temp = QColor(self.color_n)
            self.color_n = (col_temp.red(), col_temp.green(), col_temp.blue())

        # Unpack RGB tuple for QColor
        c = QColorDialog.getColor(
            initial=QColor(*self.color_n), title="Select Negative Lobe Color"
        )
        if c.isValid():
            self.color_n = (c.red(), c.green(), c.blue())
            self.btn_color_n.setStyleSheet(
                f"background-color: rgb{self.color_n}; border: 1px solid gray;"
            )
            self.update_iso()

    def update_iso(self):
        if getattr(self, "_closing", False) is True:
            return
        val = self.spin.value()
        # Prefer numeric spinbox value (kept in sync with slider)
        opacity_val = (
            self.opacity_spin.value()
            if getattr(self, "opacity_spin", None) is not None
            else self.opacity_slider.value() / 100.0
        )

        # Style settings
        style = self.combo_style.currentText()  # Keep original case for check
        smooth = self.check_smooth.isChecked()

        render_style = style.lower()
        do_geometric_smooth = False
        is_density_mode = False

        if style == "Smoothed Surface":
            render_style = "surface"
            do_geometric_smooth = True
        elif render_style in ["wireframe", "points"]:
            is_density_mode = True

        # Update Label to reflect usage
        if is_density_mode:
            self.opacity_label.setText("Density:")
        else:
            self.opacity_label.setText("Opacity:")

        # Safely cleanup previous actors BEFORE the main try block.
        # After plotter.clear() (called by draw_molecule_3d), actor references become
        # stale and remove_actor() may throw. Isolate each removal so a failure
        # never prevents the orbital from being (re-)drawn.
        for actor in [
            self.iso_actor_p,
            self.iso_actor_n,
            self.iso_actor_p_sil,
            self.iso_actor_n_sil,
        ]:
            if actor:
                try:
                    self.plotter.remove_actor(actor)
                except (RuntimeError, AttributeError, KeyError, ValueError) as _e:
                    logging.warning("[cube_viewer_advanced.py:890] silenced: %s", _e)
        self.iso_actor_p = None
        self.iso_actor_n = None
        self.iso_actor_p_sil = None
        self.iso_actor_n_sil = None
        for _name in ["cube_iso_p", "cube_iso_n"]:
            try:
                self.plotter.remove_actor(_name)
            except (RuntimeError, AttributeError, KeyError, ValueError) as _e:
                logging.warning("[cube_viewer_advanced.py:899] silenced: %s", _e)

        try:
            # Using full grid
            using_grid = self.grid

            # Decimation / Opacity Logic
            render_opacity = opacity_val
            target_reduction = 0.0

            if is_density_mode:
                # In density mode, opacity slider controls density (1.0 = full, 0.0 = empty)
                # target_reduction is fraction to REMOVE.
                # If opacity_val is 1.0 (Density), reduction is 0.0
                # If opacity_val is 0.1 (Density), reduction is 0.9
                target_reduction = 1.0 - opacity_val
                # Clamp to avoid total destruction or errors
                target_reduction = max(0.0, min(0.99, target_reduction))

                # Force full opacity for the lines/points themselves so they are visible
                render_opacity = 1.0

            def process_mesh(iso_mesh):
                m = iso_mesh

                # 1. Geometric Smoothing (Before decimation usually better for shape,
                # but if decimating heavily, smoothing after might be cleaner?
                # Let's stick to user request order: Smoothing is a style feature, usually implies high qual.
                # Decimation is for sparse view.)
                if do_geometric_smooth:
                    m = m.smooth(n_iter=100)

                # 2. Decimation (Density)
                if is_density_mode and target_reduction > 0.0:
                    m = m.decimate(target_reduction)

                return m

            # Positive lobe
            iso_p = using_grid.contour(isosurfaces=[val])
            if iso_p.n_points > 0:
                iso_p = process_mesh(iso_p)
                self.iso_actor_p = self.plotter.add_mesh(
                    iso_p,
                    color=self.color_p,
                    opacity=render_opacity,
                    name="cube_iso_p",
                    reset_camera=False,
                    style=render_style,
                    smooth_shading=smooth,
                    pbr=self.use_pbr,
                    metallic=self.metallic,
                    roughness=self.roughness,
                    # silhouette=self.use_silhouette # Doing manual handle
                )
                if self.use_silhouette and hasattr(self.plotter, "add_silhouette"):
                    self.iso_actor_p_sil = self.plotter.add_silhouette(
                        iso_p, color="black", line_width=2.0
                    )

            # Negative lobe
            iso_n = using_grid.contour(isosurfaces=[-val])
            if iso_n.n_points > 0:
                iso_n = process_mesh(iso_n)
                self.iso_actor_n = self.plotter.add_mesh(
                    iso_n,
                    color=self.color_n,
                    opacity=render_opacity,
                    name="cube_iso_n",
                    reset_camera=False,
                    style=render_style,
                    smooth_shading=smooth,
                    pbr=self.use_pbr,
                    metallic=self.metallic,
                    roughness=self.roughness,
                    # silhouette=self.use_silhouette # Doing manual handle
                )
                if self.use_silhouette and hasattr(self.plotter, "add_silhouette"):
                    self.iso_actor_n_sil = self.plotter.add_silhouette(
                        iso_n, color="black", line_width=2.0
                    )

            self.soft_check.apply()
            self.iso_note.setText(
                ""
                if iso_p.n_points > 0 or iso_n.n_points > 0
                else "No surface at this isovalue."
            )
            self.plotter.render()

        except Exception as e:
            logging.warning("Iso update error: %s", e, exc_info=True)

    def _visible_isovalue(self, value):
        """*value*, or a safe start value where *value* would show nothing."""
        return value if 0 < value < self.data_max else self.max_val * 0.1

    def bind_datasets(self, meta):
        """Offer the data sets of a file that holds more than one."""
        self._meta = meta
        count = meta["datasets"].shape[1]
        self.combo_dataset.blockSignals(True)
        self.combo_dataset.clear()
        self.combo_dataset.addItems([dataset_label(meta, i) for i in range(count)])
        self.combo_dataset.blockSignals(False)
        self.dataset_row.setVisible(count > 1)

    def on_dataset_changed(self, index):
        """Contour another data set of the same file."""
        if self._meta is None or index < 0:
            return
        values = dataset_values(self._meta, index)
        self.grid.point_data["values"] = values
        self.data_max = max(float(np.max(np.abs(values))), 1e-6)
        self.max_val = self.data_max * 1.2
        isovalue = self._visible_isovalue(self.spin.value())
        self.spin.blockSignals(True)
        self.spin.setRange(0.00001, self.max_val)
        self.spin.setValue(isovalue)
        self.spin.blockSignals(False)
        self.on_spin_changed(isovalue)

    def on_opacity_changed(self, val):
        opacity = val / 100.0
        # Sync numeric spinbox without re-triggering signals
        if getattr(self, "opacity_spin", None) is not None:
            self.opacity_spin.blockSignals(True)
            self.opacity_spin.setValue(opacity)
            self.opacity_spin.blockSignals(False)
        self.update_iso()

    def on_opacity_spin_changed(self, val):
        # val is between 0.0 and 1.0
        # Sync slider (0-100)
        if getattr(self, "opacity_slider", None) is not None:
            int_val = int(round(val * 100))
            self.opacity_slider.blockSignals(True)
            self.opacity_slider.setValue(int_val)
            self.opacity_slider.blockSignals(False)
        self.update_iso()

    def on_slider_changed(self, val):
        float_val = (val / self.slider_max_int) * self.max_val
        self.spin.blockSignals(True)
        self.spin.setValue(float_val)
        self.spin.blockSignals(False)
        self.update_iso()

    def on_spin_changed(self, val):
        if self.max_val > 0:
            int_val = int((val / self.max_val) * self.slider_max_int)
            self.slider.blockSignals(True)
            self.slider.setValue(int_val)
            self.slider.blockSignals(False)
        self.update_iso()

    # --- Advanced Rendering Slots ---

    def on_pbr_toggled(self, checked):
        self.use_pbr = checked
        self.slider_metallic.setEnabled(checked)
        self.slider_roughness.setEnabled(checked)
        if checked:
            self.soft_check.setChecked(False)
        self.soft_check.setEnabled(not checked)

        # Removed MessageBox as requested by user
        if checked and not self.env_texture_path:
            # Just print to console or set status tip if needed, but avoid popup
            logging.info(
                "PBR enabled without environment texture. Surfaces may appear dark."
            )

        self.update_iso()

    def on_metallic_changed(self, val):
        self.metallic = val / 100.0
        self.update_iso()

    def on_roughness_changed(self, val):
        self.roughness = val / 100.0
        self.update_iso()

    def on_ssao_toggled(self, checked):
        self.use_ssao = checked
        self._disable_conflicting_effects(exclude="ssao" if checked else "")

        try:
            self._clean_render_pipeline()
            if checked:
                if hasattr(self.plotter, "enable_ssao"):
                    self.plotter.enable_ssao()
            else:
                if hasattr(self.plotter, "disable_ssao"):
                    self.plotter.disable_ssao()
            self.plotter.render()
        except (RuntimeError, AttributeError, KeyError, ValueError) as e:
            logging.warning("SSAO error: %s", e)

    def _clean_render_pipeline(self):
        """
        重要: パス切り替え時に発生するVTKエラーを防ぐため、
        一度レンダリングパイプラインを完全にリセットする。
        """
        if not self.plotter or not hasattr(self.plotter, "renderer"):
            return

        try:
            # 既存のパスを強制解除 (これがReleaseGraphicsResourcesエラーを防ぐ鍵)
            if hasattr(self.plotter.renderer, "SetPasses"):
                self.plotter.renderer.SetPasses(None)

            # Note: Do NOT call render() here. Rendering with None passes can cause
            # VTK to complain about missing resources or invalid state.
            # self.plotter.render()
        except (RuntimeError, AttributeError, KeyError, ValueError) as e:
            logging.warning("Pipeline clean error: %s", e)

    def on_depth_peeling_toggled(self, checked):
        self.use_depth_peeling = checked
        self._disable_conflicting_effects(exclude="depth" if checked else "")

        try:
            self._clean_render_pipeline()  # Clean before switching transparency mode
            if checked:
                if hasattr(self.plotter, "enable_depth_peeling"):
                    self.plotter.enable_depth_peeling()
            else:
                if hasattr(self.plotter, "disable_depth_peeling"):
                    self.plotter.disable_depth_peeling()
            self.plotter.render()
        except (RuntimeError, AttributeError, KeyError, ValueError) as e:
            logging.warning("Depth Peeling error: %s", e)

    def on_silhouette_toggled(self, checked):
        self.use_silhouette = checked
        self.update_iso()

    def _reset_stale_shadow_pass(self):
        """Work around a PyVista bug: disable_shadow_pass() removes the pass
        from the collection but leaves _shadow_map_pass set, so the guard in
        enable_shadow_pass() makes every subsequent enable a silent no-op —
        shadows never come back after the first disable (and are lost on every
        isovalue redraw, which disables then re-enables them). Clearing the
        stale reference lets a re-enable actually re-add the pass.
        """
        try:
            rp = getattr(self.plotter.renderer, "_render_passes", None)
            if rp is not None and getattr(rp, "_shadow_map_pass", None) is not None:
                rp._shadow_map_pass = None
        except (RuntimeError, AttributeError, KeyError, ValueError) as e:
            logging.warning("Shadow pass reset error: %s", e)

    def _enable_shadows(self):
        """Enable shadows, clearing PyVista's stale shadow-pass ref first."""
        self._reset_stale_shadow_pass()
        self.plotter.enable_shadows()

    def on_shadows_toggled(self, checked):
        self.use_shadows = checked
        self._disable_conflicting_effects(exclude="shadows" if checked else "")

        try:
            self._clean_render_pipeline()
            if checked:
                self._enable_shadows()
            else:
                self.plotter.disable_shadows()
            self.plotter.render()
        except (RuntimeError, AttributeError, KeyError, ValueError) as _e:
            logging.warning("[cube_viewer_advanced.py:1110] silenced: %s", _e)

    def on_light_intensity_changed(self, val):
        self.light_intensity = val / 100.0
        try:
            # Update all lights
            if hasattr(self.plotter, "renderer"):
                lights = self.plotter.renderer.GetLights()
                for light in lights:
                    light.SetIntensity(self.light_intensity)
            self.plotter.render()
        except (RuntimeError, AttributeError, KeyError, ValueError):
            pass  # Silently fail for compatibility

    def on_aa_toggled(self, checked):
        self.use_aa = checked
        try:
            if checked:
                self.plotter.enable_anti_aliasing()
            else:
                self.plotter.disable_anti_aliasing()
            self.plotter.render()
        except (RuntimeError, AttributeError, KeyError, ValueError) as e:
            logging.warning("AA Error: %s", e)

    def on_edl_toggled(self, checked):
        self.use_edl = checked
        self._disable_conflicting_effects(exclude="edl" if checked else "")

        self._clean_render_pipeline()
        self.apply_edl()

    def apply_edl(self):
        try:
            if self.use_edl:
                # vtkEDLShading exposes no strength API — enable/disable only.
                self.plotter.enable_eye_dome_lighting()
            else:
                if hasattr(self.plotter, "disable_eye_dome_lighting"):
                    self.plotter.disable_eye_dome_lighting()
            self.plotter.render()
        except (RuntimeError, AttributeError, KeyError, ValueError) as e:
            # Plotter might be closed or invalid
            logging.warning("[cube_viewer_advanced.py:1168] silenced: %s", e)

    def _disable_conflicting_effects(self, exclude=""):
        """
        排他制御ヘルパー:
        - Depth Peeling (透明モード)
        - EDL / Shadows / SSAO (不透明エフェクト)
        これらは共存できないため、一方をONにしたら他方を無効化(Disable & Uncheck)する。
        """
        # Auto-unchecking a conflicting effect fires that checkbox's own slot,
        # which lands back here; only the outermost call redraws the scene.
        nested = getattr(self, "_resolving_conflicts", False)
        self._resolving_conflicts = True
        try:
            self._resolve_conflicting_effects(exclude)
        finally:
            self._resolving_conflicts = nested

        if not nested:
            # The effects switched off above dropped their actors; redraw and
            # restore whatever stays on so the scene matches the checkboxes.
            self._enforce_scene_state()

    def _resolve_conflicting_effects(self, exclude=""):
        # 無限ループ防止
        self.blockSignals(True)

        # 1. Depth PeelingがONの場合 -> 他のエフェクトをOFFにしてDisable
        if exclude == "depth" and self.use_depth_peeling:
            # EDL check OFF
            if self.use_edl:
                self.check_edl.setChecked(False)
                self.use_edl = False
                try:
                    if hasattr(self.plotter, "disable_eye_dome_lighting"):
                        self.plotter.disable_eye_dome_lighting()
                except (RuntimeError, AttributeError, KeyError, ValueError) as _e:
                    logging.warning("[cube_viewer_advanced.py:1191] silenced: %s", _e)

            # Shadows check OFF
            if self.use_shadows:
                self.check_shadows.setChecked(False)
                self.use_shadows = False
                try:
                    self.plotter.disable_shadows()
                except (RuntimeError, AttributeError, KeyError, ValueError) as _e:
                    logging.warning("[cube_viewer_advanced.py:1198] silenced: %s", _e)

            # SSAO check OFF
            if self.use_ssao:
                self.check_ssao.setChecked(False)
                self.use_ssao = False
                try:
                    if hasattr(self.plotter, "disable_ssao"):
                        self.plotter.disable_ssao()
                except (RuntimeError, AttributeError, KeyError, ValueError) as _e:
                    logging.warning("[cube_viewer_advanced.py:1206] silenced: %s", _e)

        # 2. エフェクト(EDL/Shadows/SSAO)がONの場合 -> Depth PeelingをOFFにしてDisable
        elif exclude in ["edl", "shadows", "ssao"] and (
            self.use_edl or self.use_shadows or self.use_ssao
        ):
            if self.use_depth_peeling:
                self.check_depth.setChecked(False)
                self.use_depth_peeling = False
                try:
                    if hasattr(self.plotter, "disable_depth_peeling"):
                        self.plotter.disable_depth_peeling()
                except (RuntimeError, AttributeError, KeyError, ValueError) as _e:
                    logging.warning("[cube_viewer_advanced.py:1216] silenced: %s", _e)

        # 3. 最後に有効/無効状態を更新 (グレーアウト処理) -> REMOVED
        # User requested to allow direct switching (auto-uncheck instead of disable).
        # We only keep the static checks (e.g. if VTK doesn't support it) which are done at init.

        self.blockSignals(False)

    def _enforce_scene_state(self):
        """Redraw molecule + orbital and restore all advanced rendering effects.

        Call this after any operation that calls plotter.clear() (e.g. isovalue
        change on top of an existing scene), so that shadows / EDL survive the
        full redraw cycle.
        """
        # Auto-unchecking a conflicting effect re-enters this method through
        # that checkbox's own toggled slot; one redraw per user action is enough.
        if getattr(self, "_enforcing_scene_state", False):
            return
        self._enforcing_scene_state = True
        try:
            self._enforce_scene_state_impl()
        finally:
            self._enforcing_scene_state = False

    def _enforce_scene_state_impl(self):
        # Save state of advanced rendering effects that get lost during plotter.clear()
        edl_was_enabled = self.use_edl
        shadows_were_enabled = self.use_shadows

        # Temporarily disable these effects to prevent FrameBufferObject cleanup errors
        if edl_was_enabled:
            try:
                self.plotter.disable_eye_dome_lighting()
            except (RuntimeError, AttributeError, KeyError, ValueError) as _e:
                logging.warning(
                    "[cube_viewer_advanced.py:_enforce_scene_state] silenced: %s", _e
                )

        if shadows_were_enabled:
            try:
                self.plotter.disable_shadows()
            except (RuntimeError, AttributeError, KeyError, ValueError) as _e:
                logging.warning(
                    "[cube_viewer_advanced.py:_enforce_scene_state] silenced: %s", _e
                )

        # Redraw molecule 3D and orbital
        mol = self.context.current_molecule
        if mol:
            try:
                self.context.draw_molecule_3d(mol)
            except Exception as e:
                logging.warning("Error redrawing molecule: %s", e)

        # Redraw orbital
        try:
            self.update_iso()
        except Exception as e:
            logging.warning("Error updating orbital: %s", e)

        # Restore advanced rendering effects
        if shadows_were_enabled:
            try:
                self._enable_shadows()
            except Exception as e:
                logging.warning("Error restoring shadows: %s", e)

        if edl_was_enabled:
            try:
                self.plotter.enable_eye_dome_lighting()
            except (RuntimeError, AttributeError, KeyError, ValueError) as e:
                logging.warning("Error restoring EDL: %s", e)

        # Final render to apply all effects
        try:
            self.plotter.render()
        except (RuntimeError, AttributeError, KeyError, ValueError) as _e:
            logging.warning(
                "[cube_viewer_advanced.py:_enforce_scene_state] silenced: %s", _e
            )

    def on_texture_path_entered(self):
        path = self.line_env_path.text().strip()
        if path:
            # TRIGGER LOAD
            try:
                if os.path.exists(path):
                    self.load_env_texture(path)
                else:
                    logging.warning("Texture path not found: %s", path)
            except Exception as e:
                logging.warning("Error loading entered texture: %s", e)

    # --- PRESET HANDLERS ---
    def update_preset_combo(self):
        current = self.combo_presets.currentText()
        self.combo_presets.blockSignals(True)
        self.combo_presets.clear()
        self.combo_presets.addItems(sorted(self.presets.keys()))
        self.combo_presets.setEditText(current)
        self.combo_presets.blockSignals(False)

    def on_preset_text_changed(self, text):
        pass  # Just typing

    def on_preset_activated(self, index):
        name = self.combo_presets.currentText()
        if name in self.presets:
            # Redraw molecule and orbital before loading preset
            self._enforce_scene_state()
            self.load_preset_settings(self.presets[name])
            logging.info("Loaded preset: %s", name)

    def save_preset(self):
        # Show dialog to ask for preset name
        name, ok = QInputDialog.getText(
            self,
            "Save Preset",
            "Enter preset name:",
            text=self.combo_presets.currentText(),
        )

        if not ok or not name.strip():
            return

        name = name.strip()

        # Prevent overwriting default presets
        if name in self.default_preset_names:
            QMessageBox.warning(
                self,
                "Cannot Overwrite Default",
                f"'{name}' is a built-in preset and cannot be overwritten.\nPlease use a different name.",
            )
            return

        # Gather current settings
        current_data = {
            "isovalue": self.spin.value(),
            "color_p": list(self.color_p),
            "color_n": list(self.color_n),
            "opacity": self.opacity_spin.value(),
            "metallic": self.metallic,
            "roughness": self.roughness,
            "use_pbr": self.use_pbr,
            "env_texture_path": self.env_texture_path,
            "use_ssao": self.use_ssao,
            "use_depth_peeling": self.use_depth_peeling,
            "use_silhouette": self.use_silhouette,
            "use_aa": self.use_aa,
            "use_edl": self.use_edl,
            "use_shadows": self.use_shadows,
            "light_intensity": self.light_intensity,
            "smooth_shading": self.check_smooth.isChecked(),
            "style": self.combo_style.currentText(),
            "soft_shading": (
                {key: spin.value() for key, spin in self.soft_check.spins.items()}
                if self.soft_check.isChecked()
                else None
            ),
        }

        self.presets[name] = current_data
        self.update_preset_combo()
        self.combo_presets.setCurrentText(name)
        self.save_settings()
        logging.info("Saved preset: %s", name)

    def delete_preset(self):
        name = self.combo_presets.currentText().strip()

        # Prevent deleting default presets
        if name in self.default_preset_names:
            QMessageBox.warning(
                self,
                "Cannot Delete Default",
                f"'{name}' is a built-in preset and cannot be deleted.",
            )
            return

        if name in self.presets:
            del self.presets[name]
            self.update_preset_combo()
            self.save_settings()  # Update disk
            logging.info("Deleted preset: %s", name)

    def load_preset_settings(self, settings):
        # Apply settings dict to UI
        if "isovalue" in settings:
            self.spin.setValue(float(settings["isovalue"]))

        if "color_p" in settings:
            col = settings["color_p"]
            if isinstance(col, list):
                col = tuple(col)
            self.color_p = col
            self.btn_color_p.setStyleSheet(
                f"background-color: rgb{self.color_p}; border: 1px solid gray;"
            )

        if "color_n" in settings:
            col = settings["color_n"]
            if isinstance(col, list):
                col = tuple(col)
            self.color_n = col
            self.btn_color_n.setStyleSheet(
                f"background-color: rgb{self.color_n}; border: 1px solid gray;"
            )

        if "opacity" in settings:
            val = float(settings["opacity"])
            self.opacity_spin.setValue(val)
            self.opacity_slider.setValue(int(val * 100))

        if "metallic" in settings:
            self.metallic = float(settings["metallic"])
            self.slider_metallic.setValue(int(self.metallic * 100))

        if "roughness" in settings:
            self.roughness = float(settings["roughness"])
            self.slider_roughness.setValue(int(self.roughness * 100))

        if "use_pbr" in settings:
            self.use_pbr = bool(settings["use_pbr"])
            self.check_pbr.setChecked(
                self.use_pbr
            )  # This triggers toggle signal -> Enable/Disable sliders

        # Presets without the entry were saved with the normal material.
        self.soft_check.reset()
        soft = settings.get("soft_shading")
        if isinstance(soft, dict) and not self.use_pbr:
            for key, spin in self.soft_check.spins.items():
                if isinstance(soft.get(key), (int, float)):
                    spin.setValue(soft[key])
            self.soft_check.setChecked(True)

        if "env_texture_path" in settings:
            self.env_texture_path = settings["env_texture_path"]
            if self.env_texture_path:
                self.line_env_path.setText(self.env_texture_path)
                if os.path.exists(self.env_texture_path):
                    self.load_env_texture(self.env_texture_path)
            else:
                self.on_remove_env_texture()

        if "use_ssao" in settings:
            self.check_ssao.setChecked(bool(settings["use_ssao"]))
        if "use_depth_peeling" in settings:
            self.check_depth.setChecked(bool(settings["use_depth_peeling"]))
        if "use_silhouette" in settings:
            self.check_silhouette.setChecked(bool(settings["use_silhouette"]))
        if "use_aa" in settings:
            self.check_aa.setChecked(bool(settings["use_aa"]))

        if "use_edl" in settings:
            self.check_edl.setChecked(bool(settings["use_edl"]))
        if "use_shadows" in settings:
            self.check_shadows.setChecked(bool(settings["use_shadows"]))
        if "light_intensity" in settings:
            self.light_intensity = float(settings["light_intensity"])
            self.slider_light.setValue(int(self.light_intensity * 100))

        if "smooth_shading" in settings:
            self.check_smooth.setChecked(bool(settings["smooth_shading"]))

        if "style" in settings:
            # Robust find
            text = settings["style"]
            idx = self.combo_style.findText(text)
            if idx < 0:
                # try case insensitive
                for i in range(self.combo_style.count()):
                    if self.combo_style.itemText(i).lower() == text.lower():
                        idx = i
                        break
            if idx >= 0:
                self.combo_style.setCurrentIndex(idx)

        # Redraw orbital with loaded preset settings
        self.update_iso()

    def on_load_env_texture(self):
        fname, _ = QFileDialog.getOpenFileName(
            self,
            "Load Environment Texture",
            "",
            "Images (*.png *.jpg *.jpeg);;All Files (*.*)",
        )
        if fname:
            # Check for spaces BEFORE attempting to load
            if " " in fname:
                QMessageBox.critical(
                    self,
                    "Invalid File Path",
                    "Texture file path contains spaces.\n\n"
                    "VTK cannot load files with spaces in the path.\n"
                    "Please move the file to a path without spaces and try again.",
                )
                return
            try:
                self.load_env_texture(fname)
            except (
                AttributeError,
                KeyError,
                OSError,
                RuntimeError,
                TypeError,
                ValueError,
            ):
                # The loader already reports the failure to the user.
                return

    def load_env_texture(self, path):
        """Load environment texture - PNG/JPG only."""
        progress = None
        if getattr(self, "_closing", False) is True:
            return
        try:
            # Validate file exists
            if not os.path.exists(path):
                raise FileNotFoundError(f"Texture file not found: {path}")

            # Check for spaces in path (VTK doesn't handle them well)
            if " " in path:
                raise ValueError(
                    "Texture file path contains spaces.\nVTK cannot load files with spaces in the path.\nPlease move the file to a path without spaces."
                )

            # Validate file extension
            ext = os.path.splitext(path)[1].lower()
            if ext not in [".png", ".jpg", ".jpeg"]:
                raise ValueError(
                    f"Unsupported texture format: {ext}. Only PNG/JPG supported."
                )

            # Check file size to prevent freezing (limit to 10MB)
            file_size_mb = os.path.getsize(path) / (1024 * 1024)
            if file_size_mb > 10:
                reply = QMessageBox.question(
                    self,
                    "Large Texture File",
                    f"Texture file is {file_size_mb:.1f}MB.\n"
                    f"Large textures may cause VTK to freeze.\n\n"
                    f"Continue loading?",
                    QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                )
                if reply == QMessageBox.StandardButton.No:
                    return

            # Show progress dialog with cancel button
            from PySide6.QtWidgets import QProgressDialog

            progress = QProgressDialog("Loading texture...", "Stop", 0, 0, self)
            progress.setWindowTitle("Loading Texture")
            progress.setWindowModality(Qt.WindowModality.WindowModal)
            progress.setMinimumDuration(0)
            progress.show()
            QCoreApplication.processEvents()

            # Check for cancellation
            if getattr(self, "_closing", False) is True or progress.wasCanceled():
                logging.info("Texture loading cancelled by user")
                return

            # Load and apply texture with improved error handling
            try:
                texture = pv.read_texture(path)
            except (RuntimeError, AttributeError, KeyError, ValueError) as tex_err:
                raise ValueError(f"Failed to read texture file: {tex_err}")

            # Check for cancellation
            if getattr(self, "_closing", False) is True or progress.wasCanceled():
                logging.info("Texture loading cancelled by user")
                return

            progress.setLabelText("Applying texture to renderer...")
            QCoreApplication.processEvents()
            if getattr(self, "_closing", False) is True or progress.wasCanceled():
                return

            try:
                self.plotter.set_environment_texture(texture)
            except (RuntimeError, AttributeError, KeyError, ValueError) as vtk_err:
                raise ValueError(
                    f"VTK failed to apply texture (possibly incompatible format): {vtk_err}"
                )

            self.env_texture_path = path
            self.line_env_path.setText(path)

            # SYNC: Share state with Advanced Renderer & Global
            if hasattr(self.mw, "current_env_texture_path"):
                self.mw.current_env_texture_path = path
            else:
                self.mw.current_env_texture_path = path

            # Also update Advanced Renderer instance if it exists
            adv_viewer = getattr(self.mw, "_adv_rendering_viewer", None)
            if adv_viewer:
                adv_viewer.env_texture_path = path
                # Ideally we shouldn't trigger double-load, but setting path is safe

            # SHARE PATH GLOBALLY
            if hasattr(self.mw, "current_env_texture_path"):
                self.mw.current_env_texture_path = path
            else:
                # Create it if it doesn't exist (simples way to share state)
                self.mw.current_env_texture_path = path

            # Check for cancellation
            if getattr(self, "_closing", False) is True or progress.wasCanceled():
                logging.info("Texture loading cancelled by user")
                return

            progress.setLabelText("Rendering...")
            QCoreApplication.processEvents()
            if getattr(self, "_closing", False) is True or progress.wasCanceled():
                return

            self.plotter.render()
            self._update_tex_label(path)
            logging.info("Loaded texture: %s", os.path.basename(path))

        except Exception as e:
            logging.warning("Failed to load texture: %s", e)
            QMessageBox.critical(
                self,
                "Texture Loading Failed",
                f"Could not load texture:\n{os.path.basename(path)}\n\nError: {str(e)}",
            )
            self.env_texture_path = ""
            # Re-raise exception so caller can handle it appropriately
            raise
        finally:
            # Always close progress dialog
            if progress:
                try:
                    progress.close()
                except RuntimeError:
                    pass  # Its parent may have been deleted during processEvents().

    def on_remove_env_texture(self):
        try:
            if hasattr(self.plotter, "remove_environment_texture"):
                self.plotter.remove_environment_texture()
            elif hasattr(self.plotter, "set_environment_texture"):
                # Fallback if remove_ doesn't exist but set_ does (unlikely given dir() output)
                try:
                    self.plotter.set_environment_texture(None)
                except (RuntimeError, AttributeError, KeyError, ValueError):
                    logging.warning(
                        "Could not clear environment texture (set_environment_texture(None) failed)."
                    )

            self.env_texture_path = ""
            self.line_env_path.clear()
            self._update_tex_label("")
            self.plotter.render()
        except Exception as e:
            logging.warning("Error removing texture: %s", e)

    def _update_tex_label(self, path: str) -> None:
        """Update the texture thumbnail/label widget.

        Shows a 56×40 px QPixmap preview when *path* is a valid image file,
        falls back to a plain filename when QPixmap loading fails, and shows
        "(no texture)" when *path* is empty.
        """
        label = getattr(self, "label_tex", None)
        if label is None:
            return
        if not path:
            label.setPixmap(QPixmap())  # clear any existing pixmap
            label.setText("(no texture)")
            return
        px = QPixmap(path)
        if not px.isNull():
            label.setPixmap(
                px.scaled(
                    56,
                    40,
                    Qt.AspectRatioMode.KeepAspectRatio,
                    Qt.TransformationMode.SmoothTransformation,
                )
            )
            label.setToolTip(path)
        else:
            label.setPixmap(QPixmap())  # clear stale pixmap
            label.setText(os.path.basename(path))
            label.setToolTip(path)

    def on_reset_all(self):
        """Resets ALL settings to defaults (not just advanced)."""
        # Block signals to prevent redundant expensive updates
        self.blockSignals(True)

        try:
            # 1. Reset Isovalue
            self.spin.setValue(0.02)

            # 2. Reset Colors
            self.color_p = (0, 0, 255)
            self.color_n = (255, 0, 0)
            self.btn_color_p.setStyleSheet(f"background-color: rgb{self.color_p};")
            self.btn_color_n.setStyleSheet(f"background-color: rgb{self.color_n};")

            # 3. Reset Opacity
            self.opacity_spin.setValue(0.4)
            self.opacity_slider.setValue(40)

            self.soft_check.reset()

            # 4. Reset Style
            self.combo_style.setCurrentIndex(0)  # Surface
            self.check_smooth.setChecked(True)

            # 5. Reset Advanced Settings
            self.check_pbr.setChecked(False)
            self.metallic = 0.5
            self.roughness = 0.5
            self.slider_metallic.setValue(50)
            self.slider_roughness.setValue(50)

            # 6. Reset Effects
            # --- FIX START: シグナルブロック中は手動で無効化が必要 ---

            # SSAO
            self.check_ssao.setChecked(False)
            if self.use_ssao:
                try:
                    if hasattr(self.plotter, "disable_ssao"):
                        self.plotter.disable_ssao()
                except (RuntimeError, AttributeError, KeyError, ValueError) as _e:
                    logging.warning("[cube_viewer_advanced.py:1646] silenced: %s", _e)
                self.use_ssao = False

            # Depth Peeling
            self.check_depth.setChecked(False)
            if self.use_depth_peeling:
                try:
                    if hasattr(self.plotter, "disable_depth_peeling"):
                        self.plotter.disable_depth_peeling()
                except (RuntimeError, AttributeError, KeyError, ValueError) as _e:
                    logging.warning("[cube_viewer_advanced.py:1654] silenced: %s", _e)
                self.use_depth_peeling = False

            # Silhouette
            self.check_silhouette.setChecked(False)
            self.use_silhouette = False

            # EDL (Eye Dome Lighting)
            self.check_edl.setChecked(False)
            if self.use_edl:
                try:
                    self.plotter.disable_eye_dome_lighting()
                except (RuntimeError, AttributeError, KeyError, ValueError) as _e:
                    logging.warning("[cube_viewer_advanced.py:1667] silenced: %s", _e)
                self.use_edl = False

            # Anti-Aliasing
            self.check_aa.setChecked(False)
            if self.use_aa:
                try:
                    self.plotter.disable_anti_aliasing()
                except (RuntimeError, AttributeError, KeyError, ValueError) as _e:
                    logging.warning("[cube_viewer_advanced.py:1675] silenced: %s", _e)
                self.use_aa = False

            # Shadows
            self.check_shadows.setChecked(False)
            self.slider_light.setValue(100)  # 1.0
            if self.use_shadows:
                try:
                    self.plotter.disable_shadows()
                except (RuntimeError, AttributeError, KeyError, ValueError) as _e:
                    logging.warning("[cube_viewer_advanced.py:1684] silenced: %s", _e)
                self.use_shadows = False

            # --- FIX END ---

            # 7. Clear Environment Texture
            self.on_remove_env_texture()

            # 8. Trigger Update
            self.blockSignals(False)

            # 確実に描画更新
            self.update_iso()
            self.plotter.render()

            logging.info("All settings have been reset to defaults.")

        except Exception as e:
            self.blockSignals(False)
            logging.warning("Error resetting settings: %s", e)

    def bind_structure(self, mol):
        """Record the molecule this cube belongs to, to detect later mismatch."""
        self._bound_mol = mol
        self._bound_positions = structure_positions(mol)

    def _shows_bound_structure(self):
        """True while the main window shows the cube's atoms where they were."""
        if getattr(self.mw, "current_mol", None) is not self._bound_mol:
            return False
        # Align and Mirror move the atoms of the same molecule object.
        positions = structure_positions(self._bound_mol)
        if positions is None or self._bound_positions is None:
            return True
        return positions.shape == self._bound_positions.shape and np.allclose(
            positions, self._bound_positions, rtol=0.0, atol=1e-4
        )

    def _check_structure_still_bound(self):
        """Auto-detach if the main window now shows a different molecule.

        File>Open / drag-drop of an unrelated .xyz (or .mol/.sdf) replaces
        the current molecule without going through this plugin at all, so we
        can't intercept it directly. Polling is the only way to notice --
        without it the stale orbital surface stays rendered over a structure
        it was never computed for.
        """
        if self._bound_mol is None:
            return
        if not self._shows_bound_structure():
            self._detach_stale_view()

    def close_view(self):
        """Remove this cube's surfaces and dock, and leave the document alone."""
        self._closing = True
        if getattr(self, "_initial_update_timer", None) is not None:
            self._initial_update_timer.stop()
        if getattr(self, "_structure_watch_timer", None) is not None:
            self._structure_watch_timer.stop()
        self.save_settings()
        self.soft_check.reset()
        # Off before anything clears the plotter, or VTK warns about an unbound FBO.
        try:
            if self.use_edl:
                self.plotter.disable_eye_dome_lighting()
        except (RuntimeError, AttributeError, KeyError, ValueError) as e:
            logging.warning("[cube_viewer_advanced.py] silenced: %s", e)
        try:
            if self.use_shadows:
                self.plotter.disable_shadows()
        except (RuntimeError, AttributeError, KeyError, ValueError) as e:
            logging.warning("[cube_viewer_advanced.py] silenced: %s", e)
        try:
            if self.use_ssao and hasattr(self.plotter, "disable_ssao"):
                self.plotter.disable_ssao()
        except (RuntimeError, AttributeError, KeyError, ValueError) as e:
            logging.warning("[cube_viewer_advanced.py] silenced: %s", e)

        try:
            for actor in [
                self.iso_actor_p,
                self.iso_actor_n,
                self.iso_actor_p_sil,
                self.iso_actor_n_sil,
            ]:
                if actor:
                    self.plotter.remove_actor(actor)
            # Not by the shared "cube_iso_p"/"cube_iso_n" names: those may
            # already belong to a newer viewer's surfaces in the same plotter.
            self.plotter.render()
        except (RuntimeError, AttributeError, KeyError, IndexError, ValueError) as e:
            logging.warning("[cube_viewer_advanced.py] silenced: %s", e)

        if self.dock:
            self.mw.removeDockWidget(self.dock)
            self.dock.deleteLater()
            self.dock = None

        self.deleteLater()

    def _detach_stale_view(self):
        """Close the view and say that another structure is shown now."""
        self.close_view()
        try:
            sb = self.mw.statusBar() if hasattr(self.mw, "statusBar") else None
            if sb:
                sb.showMessage(
                    "Cube Viewer closed: the loaded structure changed.", 6000
                )
        except Exception as e:
            logging.warning("[cube_viewer_advanced.py] silenced: %s", e)

    def closeEvent(self, event):
        self._closing = True
        if getattr(self, "_initial_update_timer", None) is not None:
            self._initial_update_timer.stop()
        if getattr(self, "_structure_watch_timer", None) is not None:
            self._structure_watch_timer.stop()
        self.save_settings()
        self.soft_check.reset()
        super().closeEvent(event)

    def close_plugin(self):
        """Close the viewer and its document; False if the user cancels.

        A structure that has replaced the cube's, or whose atoms were moved, is the
        user's own work: only the viewer goes then.
        """
        if self._bound_mol is not None and not self._shows_bound_structure():
            self._detach_stale_view()
            return True
        if not confirm_new_document(self.mw):
            return False
        self.close_view()
        clear_document(self.mw)
        return True


class ChargeDialog(QDialog):
    def __init__(self, parent=None, current_charge=0):
        super().__init__(parent)
        self.setWindowTitle("Bond Connectivity Error")
        self.result_action = "cancel"  # retry, skip, cancel
        self.charge = current_charge

        self.init_ui()

    def init_ui(self):
        layout = QVBoxLayout()
        layout.addWidget(
            QLabel("Could not determine connectivity with charge: " + str(self.charge))
        )
        layout.addWidget(
            QLabel("Please specify correct charge or skip chemistry check.")
        )

        form = QFormLayout()
        self.spin = QSpinBox()
        self.spin.setRange(-20, 20)
        self.spin.setValue(self.charge)
        form.addRow("Charge:", self.spin)
        layout.addLayout(form)

        btns = QHBoxLayout()
        retry_btn = QPushButton("Retry")
        retry_btn.clicked.connect(self.on_retry)

        skip_btn = QPushButton("Skip Chemistry")
        skip_btn.clicked.connect(self.on_skip)

        cancel_btn = QPushButton("Cancel")
        cancel_btn.clicked.connect(self.reject)

        btns.addWidget(retry_btn)
        btns.addWidget(skip_btn)
        btns.addWidget(cancel_btn)
        layout.addLayout(btns)

        self.setLayout(layout)

    def on_retry(self):
        self.charge = self.spin.value()
        self.result_action = "retry"
        self.accept()

    def on_skip(self):
        self.result_action = "skip"
        self.accept()


def mol_from_cube_atoms(atoms):
    """Build an unbonded RDKit molecule from parsed (atomic number, position) pairs.

    The coordinates go straight into a conformer. Round-tripping them through
    Chem.MolFromXYZBlock drops their fractional part under a numeric locale
    with a comma decimal separator, which corrupts bond perception
    (HiroYokoyama/python_molecular_editor#185).
    """
    mol = Chem.RWMol()
    conf = Chem.Conformer(len(atoms))
    for atomic_num, pos in atoms:
        idx = mol.AddAtom(Chem.Atom(int(atomic_num)))
        conf.SetAtomPosition(
            idx, Geometry.Point3D(float(pos[0]), float(pos[1]), float(pos[2]))
        )
    mol.AddConformer(conf, assignId=True)
    return mol


def _open_viewer_docks(context, main_window):
    """Cube viewer docks currently open in *main_window*.

    ``context.get_window`` only knows windows registered through that same
    context, so a cube opened by another plugin (e.g. a script run through the
    MCP server) would miss the viewer opened from File > Import. That stale
    viewer then saw the new molecule, closed itself as "structure changed" and
    took the new viewer's surfaces with it. Look the docks up on the main
    window as well.
    """
    docks = []
    registered = context.get_window("main_panel")
    if registered:
        docks.append(registered)
    try:
        found = list(main_window.findChildren(CubeViewerDock))
    except (RuntimeError, AttributeError, TypeError) as _e:
        logging.warning("[cube_viewer_advanced.py] silenced: %s", _e)
        found = []
    for dock in found:
        if not any(dock is d for d in docks):
            docks.append(dock)
    # A viewer already shutting down has removed its dock and is only
    # waiting for deleteLater(); closing it again would clear the plotter.
    # One that is gone completely can still be registered in the context.
    live = []
    for dock in docks:
        try:
            closing = getattr(dock.widget(), "_closing", False) is True
        except RuntimeError:
            continue
        if not closing:
            live.append(dock)
    return live


def open_cube_viewer(context, file_path):
    """Open *file_path* in a viewer dock; False when it was not opened."""
    main_window = context.get_main_window()

    try:
        # Load and parse
        meta, grid = read_cube(file_path)

        open_docks = _open_viewer_docks(context, main_window)
        if not confirm_new_document(main_window):
            return False

        # Create Molecule straight from the parsed coordinates
        atoms = meta["atoms"]
        mol = mol_from_cube_atoms(atoms)

        # Use rdDetermineBonds if available and no bonds found
        current_charge = 0
        if mol is not None and mol.GetNumBonds() == 0 and rdDetermineBonds is not None:
            while True:
                # Re-create fresh molecule for this attempt to avoid dirty state on retry
                mol = mol_from_cube_atoms(atoms)

                try:
                    rdDetermineBonds.DetermineConnectivity(mol, charge=current_charge)
                    rdDetermineBonds.DetermineBondOrders(mol, charge=current_charge)
                    break  # Success
                except Exception:
                    # Show Dialog
                    dlg = ChargeDialog(main_window, current_charge)
                    if dlg.exec() == QDialog.DialogCode.Accepted:
                        if dlg.result_action == "retry":
                            current_charge = dlg.charge
                            continue  # Loop again with new charge
                        elif dlg.result_action == "skip":
                            # Ensure we have a clean unbonded mol
                            mol = mol_from_cube_atoms(atoms)
                            rdDetermineBonds.DetermineConnectivity(mol, charge=0)
                            mol.SetIntProp("_xyz_skip_checks", 1)
                            break  # Break loop, accept no bonds/bad connectivity
                    else:
                        return False  # User Cancelled plugin load

        # Close every viewer that is already open, whichever context opened it
        for old_dock in open_docks:
            try:
                widget = old_dock.widget()
                if hasattr(widget, "close_view"):
                    widget.close_view()
                else:
                    old_dock.close()
            except (RuntimeError, AttributeError) as _e:
                logging.warning("[cube_viewer_advanced.py:1821] silenced: %s", _e)

        clear_document(main_window)

        # Create Dock
        dock = CubeViewerDock(f"Cube Viewer: {os.path.basename(file_path)}", main_window)
        dock.setAllowedAreas(
            Qt.DockWidgetArea.RightDockWidgetArea | Qt.DockWidgetArea.LeftDockWidgetArea
        )

        try:
            # Data is stored in grid.point_data["values"]
            # "make sure that the data is only in the plot data"
            flat_data = grid.point_data["values"]
            if len(flat_data) > 0:
                data_max = float(np.max(np.abs(flat_data)))
            else:
                data_max = 1.0
        except (KeyError, IndexError, TypeError, ValueError):
            data_max = 1.0

        viewer = CubeViewerWidget(context, dock, grid, data_max=data_max)
        dock.setWidget(viewer)

        # [DIRECT ACCESS] to main window for dock injection
        main_window.addDockWidget(Qt.DockWidgetArea.RightDockWidgetArea, dock)

        # Register the primary window for management
        context.register_window("main_panel", dock)

        # Set current molecular data using V3 context
        # This properly updates the state, enabling PNG export, XYZ tables, etc.
        # Without bond orders the host offers no 3D optimization, as for an XYZ file
        main_window.is_xyz_derived = bool(mol is not None and mol.HasProp("_xyz_skip_checks"))
        context.current_molecule = mol
        viewer.bind_structure(mol)
        viewer.bind_datasets(meta)
        main_window.init_manager.current_file_path = file_path

        # Enter full 3D viewer UI mode: minimizes 2D panel and disables editing tools
        if hasattr(context, "enter_3d_viewer_mode"):
            try:
                context.enter_3d_viewer_mode()
            except Exception as _e:
                logging.warning("[cube_viewer_advanced.py] silenced: %s", _e)
        elif hasattr(main_window, "ui_manager") and hasattr(
            main_window.ui_manager, "enter_3d_viewer_ui_mode"
        ):
            try:
                main_window.ui_manager.enter_3d_viewer_ui_mode()
            except Exception as _e:
                logging.warning("[cube_viewer_advanced.py:1888] silenced: %s", _e)

        start_history(main_window)

        # Re-draw orbital AFTER draw_molecule_3d (which calls plotter.clear()).
        # Use a short timer so Qt finishes the molecule render pass first.
        QTimer.singleShot(150, viewer.update_iso)

        # Report bonds
        nb = mol.GetNumBonds() if mol else 0
        message = f"Loaded Cube. Atoms: {len(atoms)}, Bonds: {nb}"
        if meta["datasets"].shape[1] > 1:
            message += f"; showing {dataset_label(meta, 0)}"
        context.show_status_message(message)
        return True

    except Exception as e:
        logging.exception("Cube Viewer Error: %s", e)
        context.show_status_message(f"Cube Viewer Error: {e}")
        return False


def run_plugin(context):
    """Entry point for manual launch via menu."""
    mw = context.get_main_window()
    if Chem is None:
        QMessageBox.critical(mw, "Error", "RDKit is required for this plugin.")
        return

    fname, _ = QFileDialog.getOpenFileName(
        mw, "Open Gaussian Cube File", "", "Cube Files (*.cube *.cub);;All Files (*)"
    )
    if fname:
        open_cube_viewer(context, fname)


def initialize(context):
    """
    New Plugin System Entry Point
    """
    global PLUGIN_CONTEXT
    PLUGIN_CONTEXT = context
    # 1. Register Menu Action
    # context.add_menu_action("File/Import Advanced Cube Viewer...", lambda: run_plugin(context))

    # 2. Register File Opener (Handle File > Import)
    def open_cube_wrapper(fname):
        return open_cube_viewer(context, fname)

    context.register_file_opener(".cube", open_cube_wrapper)
    context.register_file_opener(".cub", open_cube_wrapper)

    # 3. Register Drop Handler (for robustness)
    def drop_handler(file_path):
        if file_path.lower().endswith((".cube", ".cub")):
            QTimer.singleShot(0, context.get_main_window(), lambda: open_cube_viewer(context, file_path))
            return True
        return False

    context.register_drop_handler(drop_handler, priority=10)


def run(mw):
    if not hasattr(mw, "plugin_manager"):
        return

    context = PLUGIN_CONTEXT
    if not context:
        return

    run_plugin(context)
