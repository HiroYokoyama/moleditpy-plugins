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
    QDialog,
    QFormLayout,
    QSpinBox,
    QCheckBox,
    QComboBox,
)
from PySide6.QtGui import QColor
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

PLUGIN_VERSION = "2026.12.29"
PLUGIN_SUPPORTED_MOLEDITPY_VERSION = ">=5.0.0, <6.0.0"
PLUGIN_AUTHOR = "HiroYokoyama"
PLUGIN_DESCRIPTION = "Visualizes Gaussian Cube files (.cube) containing volumetric data (e.g., orbitals, densities)."
PLUGIN_NAME = "Cube File Viewer"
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


def confirm_replacement(context, own_dock):
    """Ask about unsaved changes, unless a viewer of ours already did."""
    try:
        widget = own_dock.widget() if own_dock is not None else None
        if (
            getattr(widget, "_closing", True) is False
            and widget._previous_document is not None
            and widget._bound_mol is context.current_molecule
        ):
            return True
    except RuntimeError:
        logging.debug("The registered viewer is already deleted.")
    state = getattr(context.get_main_window(), "state_manager", None)
    return state is None or state.check_unsaved_changes() is not False


def remember_document(context):
    """The structure, file and edit state that the cube replaces."""
    mw = context.get_main_window()
    state = getattr(mw, "state_manager", None)
    ui = getattr(mw, "ui_manager", None)
    return {
        "mol": context.current_molecule,
        "file": context.get_current_file(),
        "unsaved": getattr(state, "has_unsaved_changes", False) is True,
        "editable": getattr(ui, "is_2d_editable", True) is not False,
        "xyz_derived": getattr(mw, "is_xyz_derived", False) is True,
    }


def restore_document(context, document):
    """Put back what remember_document() recorded."""
    mol = document["mol"]
    context.get_main_window().is_xyz_derived = document.get("xyz_derived", False)
    context.current_molecule = mol
    context.set_current_file(document["file"])
    if document["unsaved"]:
        context.mark_project_modified()
    ui = context.get_main_window().ui_manager
    if document["editable"]:
        ui.restore_ui_for_editing()
        if mol is not None:
            ui.enable_3d_features(True)
    if mol is not None:
        context.reset_3d_camera()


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
        if widget is not None:
            widget.close_plugin()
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


class CubeViewerWidget(QWidget):
    def __init__(self, parent_window, dock_widget, grid, data_max=1.0):
        super().__init__(parent_window)
        self.mw = parent_window
        self.dock = dock_widget
        self.grid = grid
        self._closing = False
        # Ensure we have a reasonable positive max value
        self.data_max = max(abs(float(data_max)), 1e-6)

        self.iso_actor_p = None
        self.iso_actor_n = None

        self.plotter = self.mw.plotter

        # The molecule this cube's grid was generated for. Used to detect
        # when the main window's structure is later replaced by an unrelated
        # one (e.g. opening/dropping a different .xyz), so the now-mismatched
        # orbital surface doesn't linger over the wrong geometry.
        self._bound_mol = None
        self._bound_positions = None
        # What the cube replaced, given back when the viewer is closed.
        self._previous_document = None
        self._context = None
        self._meta = None
        self._structure_watch_timer = QTimer(self)
        self._structure_watch_timer.timeout.connect(self._check_structure_still_bound)
        self._structure_watch_timer.start(1500)

        # Initial Colors
        self.color_p = "#0000FF"  # Blue
        self.color_n = "#FF0000"  # Red

        self.init_ui()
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

        close_btn = QPushButton("Close Plugin")
        close_btn.clicked.connect(self.close_plugin)
        layout.addWidget(close_btn)

        layout.addStretch()
        self.setLayout(layout)

        # Load settings after UI init
        self.load_settings()

    def get_settings_path(self):
        """Returns the path to the JSON settings file in the same directory."""
        return os.path.join(
            os.path.dirname(os.path.abspath(__file__)), "cube_viewer.json"
        )

    def load_settings(self):
        """Loads settings from JSON file."""
        try:
            settings_path = self.get_settings_path()
            if os.path.exists(settings_path):
                with open(settings_path, "r", encoding="utf-8") as f:
                    settings = json.load(f)

                # Apply settings
                if "isovalue" in settings:
                    isovalue = float(settings["isovalue"])
                    if 0 < isovalue < self.data_max:
                        self.spin.setValue(isovalue)

                if "color_p" in settings:
                    col = settings["color_p"]
                    if QColor(col).isValid():
                        self.color_p = col
                        self.btn_color_p.setStyleSheet(
                            f"background-color: {self.color_p}; border: 1px solid gray;"
                        )

                if "color_n" in settings:
                    col = settings["color_n"]
                    if QColor(col).isValid():
                        self.color_n = col
                        self.btn_color_n.setStyleSheet(
                            f"background-color: {self.color_n}; border: 1px solid gray;"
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
            }

            with open(self.get_settings_path(), "w", encoding="utf-8") as f:
                json.dump(settings, f, indent=4)

        except (OSError, RuntimeError, AttributeError, ValueError) as e:
            logging.warning("Error saving settings: %s", e)

    def on_comp_color_toggled(self, checked):
        self.btn_color_n.setEnabled(not checked)
        if checked:
            self.update_complementary_color()

    def update_complementary_color(self):
        # Convert hex/name to QColor
        col_p = QColor(self.color_p)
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
        self.color_n = col_n.name()
        self.btn_color_n.setStyleSheet(
            f"background-color: {self.color_n}; border: 1px solid gray;"
        )
        self.update_iso()

    def choose_color_p(self):
        c = QColorDialog.getColor(
            initial=QColor(self.color_p), title="Select Positive Lobe Color"
        )
        if c.isValid():
            self.color_p = c.name()
            self.btn_color_p.setStyleSheet(
                f"background-color: {self.color_p}; border: 1px solid gray;"
            )

            if self.check_comp_color.isChecked():
                self.update_complementary_color()
            else:
                self.update_iso()

    def choose_color_n(self):
        c = QColorDialog.getColor(
            initial=QColor(self.color_n), title="Select Negative Lobe Color"
        )
        if c.isValid():
            self.color_n = c.name()
            self.btn_color_n.setStyleSheet(
                f"background-color: {self.color_n}; border: 1px solid gray;"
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

        try:
            # Cleanup previous
            if self.iso_actor_p:
                self.plotter.remove_actor(self.iso_actor_p)
            if self.iso_actor_n:
                self.plotter.remove_actor(self.iso_actor_n)

            # Additional safety cleanup by name
            self.plotter.remove_actor("cube_iso_p")
            self.plotter.remove_actor("cube_iso_n")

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
                )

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
        ``mw.current_mol`` without going through this plugin at all, so we
        can't intercept it directly. Polling is the only way to notice —
        without it the stale orbital surface stays rendered over a structure
        it was never computed for.
        """
        if self._bound_mol is None:
            return
        if not self._shows_bound_structure():
            self._structure_watch_timer.stop()
            self._detach_stale_view()

    def _detach_stale_view(self):
        """Remove this cube's surfaces/dock without touching the (unrelated)
        structure that has since replaced it in the main 3D view."""
        self._closing = True
        if getattr(self, "_initial_update_timer", None) is not None:
            self._initial_update_timer.stop()
        self.save_settings()
        try:
            if self.iso_actor_p:
                self.plotter.remove_actor(self.iso_actor_p)
            if self.iso_actor_n:
                self.plotter.remove_actor(self.iso_actor_n)
            # Not by the "cube_iso_p"/"cube_iso_n" names: the Advanced viewer
            # uses the same ones in the same plotter.
            self.plotter.render()
        except Exception as e:  # noqa: BLE001 - teardown must never raise
            logging.warning("[cube_viewer.py] silenced: %s", e)

        try:
            sb = self.mw.statusBar() if hasattr(self.mw, "statusBar") else None
            if sb:
                sb.showMessage(
                    "Cube Viewer closed: the loaded structure changed.", 6000
                )
        except Exception as e:
            logging.warning("[cube_viewer.py] silenced: %s", e)

        if self.dock:
            self.mw.removeDockWidget(self.dock)
            self.dock.deleteLater()
            self.dock = None

        self.deleteLater()

    def closeEvent(self, event):
        self._closing = True
        if getattr(self, "_initial_update_timer", None) is not None:
            self._initial_update_timer.stop()
        if getattr(self, "_structure_watch_timer", None) is not None:
            self._structure_watch_timer.stop()
        self.save_settings()
        super().closeEvent(event)

    def close_plugin(self):
        self._closing = True
        if getattr(self, "_initial_update_timer", None) is not None:
            self._initial_update_timer.stop()
        if self._bound_mol is not None and not self._shows_bound_structure():
            self._detach_stale_view()
            return
        if getattr(self, "_structure_watch_timer", None) is not None:
            self._structure_watch_timer.stop()
        self.save_settings()
        try:
            # Full cleanup
            self.mw.plotter.clear()
            if self._previous_document is not None:
                restore_document(self._context, self._previous_document)
            else:
                self.mw.current_mol = None
                self.mw.init_manager.current_file_path = None
            self.mw.plotter.render()

            # Restore UI state (restore_ui_for_editing lives on ui_manager, not mw)
            if self._previous_document is None and hasattr(self.mw, "ui_manager") and hasattr(
                self.mw.ui_manager, "restore_ui_for_editing"
            ):
                self.mw.ui_manager.restore_ui_for_editing()
        except (RuntimeError, AttributeError, KeyError, ValueError) as _e:
            logging.warning("[cube_viewer.py:636] silenced: %s", _e)

        if self.dock:
            self.mw.removeDockWidget(self.dock)
            self.dock.deleteLater()
            self.dock = None

        self.deleteLater()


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
            QLabel("Please specificy correct charge or skip chemistry check.")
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


def open_cube_viewer(context, fname):
    """Open *fname* in the viewer; False when it was not opened."""
    main_window = context.get_main_window()
    if Chem is None:
        QMessageBox.critical(main_window, "Error", "RDKit is required for this plugin.")
        return False

    try:
        if not fname:  # Should not happen if called correctly
            return False

        try:
            meta, grid = read_cube(fname)
        except Exception as e:
            logging.exception("Failed to parse Cube file: %s", e)
            QMessageBox.critical(
                main_window, "Error", f"Failed to parse Cube file:\n{e}"
            )
            return False

        old_dock = context.get_window("main_panel")
        if not confirm_replacement(context, old_dock):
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

        # Close existing dock via context
        if old_dock:
            try:
                widget = old_dock.widget()
                if hasattr(widget, "close_plugin"):
                    widget.close_plugin()
                else:
                    old_dock.close()
            except (RuntimeError, AttributeError) as _e:
                logging.warning("[cube_viewer.py:716] silenced: %s", _e)

        previous = remember_document(context)

        # Set current molecular data using V3 context
        # This properly updates the state, enabling PNG export, XYZ tables, etc.
        # Without bond orders the host offers no 3D optimization, as for an XYZ file
        main_window.is_xyz_derived = bool(mol is not None and mol.HasProp("_xyz_skip_checks"))
        context.current_molecule = mol
        main_window.init_manager.current_file_path = fname

        # Enter full 3D viewer UI mode: minimizes 2D panel and disables editing tools (enables Export 3D)
        if hasattr(context, "enter_3d_viewer_mode"):
            try:
                context.enter_3d_viewer_mode()
            except Exception as _e:
                logging.warning("[cube_viewer.py] silenced: %s", _e)
        elif hasattr(main_window, "ui_manager") and hasattr(
            main_window.ui_manager, "enter_3d_viewer_ui_mode"
        ):
            try:
                main_window.ui_manager.enter_3d_viewer_ui_mode()
            except Exception as _e:
                logging.warning("[cube_viewer.py] silenced: %s", _e)

        # Report bonds
        nb = mol.GetNumBonds() if mol else 0
        message = f"Loaded Cube. Atoms: {len(atoms)}, Bonds: {nb}"
        if meta["datasets"].shape[1] > 1:
            message += f"; showing {dataset_label(meta, 0)}"
        context.show_status_message(message)

        dock = CubeViewerDock("Cube Viewer", main_window)
        dock.setAllowedAreas(
            Qt.DockWidgetArea.LeftDockWidgetArea | Qt.DockWidgetArea.RightDockWidgetArea
        )

        # Calculate max absolute value in data for dynamic scaling
        try:
            # Data is stored in grid.point_data["values"]
            flat_data = grid.point_data["values"]
            if len(flat_data) > 0:
                data_max = float(np.max(np.abs(flat_data)))
            else:
                data_max = 1.0
        except (KeyError, IndexError, TypeError, ValueError):
            data_max = 1.0

        viewer = CubeViewerWidget(main_window, dock, grid, data_max=data_max)
        viewer.bind_structure(mol)
        viewer.bind_datasets(meta)
        viewer._context = context
        viewer._previous_document = previous
        dock.setWidget(viewer)

        main_window.addDockWidget(Qt.DockWidgetArea.RightDockWidgetArea, dock)
        context.register_window("main_panel", dock)

        # main_window.plotter.reset_camera() # Handled in initial_update of widget
        return True

    except Exception as e:
        logging.exception("Plugin Error: %s", e)
        return False


def run(mw):
    if Chem is None:
        QMessageBox.critical(mw, "Error", "RDKit is required for this plugin.")
        return

    context = PLUGIN_CONTEXT
    if not context:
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

    def open_cube_wrapper(fname):
        return open_cube_viewer(context, fname)

    # 1. Register File Opener (Handle File > Import)
    context.register_file_opener(".cube", open_cube_wrapper)
    context.register_file_opener(".cub", open_cube_wrapper)

    # 2. Register Drop Handler (for robustness)
    # The system iterates drop handlers. Return True if we handled it.
    def drop_handler(file_path):
        if file_path.lower().endswith((".cube", ".cub")):
            QTimer.singleShot(0, context.get_main_window(), lambda: open_cube_viewer(context, file_path))
            return True
        return False

    if hasattr(context, "register_drop_handler"):
        context.register_drop_handler(drop_handler, priority=10)
