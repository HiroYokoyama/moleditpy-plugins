# -*- coding: utf-8 -*-
"""
Animated XYZ Player Plugin for MoleditPy

Allows loading and playing multi-frame XYZ files (e.g., MD trajectories).
"""

import os
import math
from PySide6.QtWidgets import (
    QDialog,
    QVBoxLayout,
    QHBoxLayout,
    QPushButton,
    QSlider,
    QLabel,
    QSpinBox,
    QFileDialog,
    QMessageBox,
    QCheckBox,
    QFormLayout,
    QDialogButtonBox,
)

try:
    from PIL import Image

    HAS_PIL = True
except ImportError:
    HAS_PIL = False
from PySide6.QtCore import Qt, QTimer
from rdkit import Chem
from rdkit.Chem import rdGeometry
import logging

try:
    from rdkit.Chem import rdDetermineBonds
except ImportError:
    rdDetermineBonds = None

PLUGIN_VERSION = "2026.12.29"
PLUGIN_SUPPORTED_MOLEDITPY_VERSION = ">=5.0.0, <6.0.0"
PLUGIN_AUTHOR = "HiroYokoyama"
PLUGIN_NAME = "Animated XYZ Giffer"
PLUGIN_DESCRIPTION = "A player for viewing multi-frame XYZ files and recording GIF animations using PIL."

# Element symbols in order of atomic number; "*" (0) is RDKit's dummy atom.
ELEMENT_SYMBOLS = (
    "* H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni "
    "Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe "
    "Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg "
    "Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg "
    "Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og"
).split()

# RDKit tries valence combinations until one fits the charge, without a limit
# by default. HMX needs more than 10000; 100000 take about a second or two for
# a structure of 100 to 150 atoms.
MAX_BOND_ORDER_ITERATIONS = 100000

# Protein atom names that are also element symbols in upper case
PDB_NAME_SYMBOLS = {"CA", "CD", "CE", "HE", "HG", "NE"}


def element_symbol(label):
    """Element symbol for an XYZ atom label, or "*" when it names no element.

    Upper-case symbols follow the host's XYZ reader ("CL" is Cl). Atomic
    numbers and numbered labels ("C1", "Fe2") are read as well. "HG1" or "CD2"
    stay unknown: they can be PDB names of an H or a C as well as Hg or Cd.
    """
    text = label.strip()
    if text.isdecimal():
        number = int(text)
        return ELEMENT_SYMBOLS[number] if number < len(ELEMENT_SYMBOLS) else "*"
    if text.capitalize() in ELEMENT_SYMBOLS:
        return text.capitalize()
    letters = text.rstrip("0123456789")
    if len(letters) == 1:
        letters = letters.upper()
    return letters if letters in ELEMENT_SYMBOLS else "*"


def decode_text(raw):
    """Text of an XYZ file, trying the encodings the host tries for one."""
    for encoding in ("utf-8-sig", "euc_jp", "cp932", "cp1252"):
        try:
            return raw.decode(encoding)
        except UnicodeDecodeError:
            continue
    return raw.decode("utf-8", errors="replace")


def gif_frame_duration(fps):
    """Frame time in ms for *fps*; GIF stores it in steps of 10 ms."""
    return max(2, round(100 / fps)) * 10


class AnimatedXYZPlayer(QDialog):
    def __init__(self, context):
        super().__init__(context.get_main_window())
        self.context = context
        self._torn_down = False
        # [DIRECT ACCESS] to main window for legacy UI parenting
        self.mw = context.get_main_window()
        self.setWindowTitle("Animated XYZ Player")
        self.setWindowFlags(
            Qt.WindowType.Window
        )  # Make it a separate window acting like a tool
        self.resize(400, 150)

        # Data
        self.frames = []  # List of list of (symbol, x, y, z)
        self.current_frame_idx = 0
        self.target_frame_idx = 0
        self.base_mol = None  # RDKit Mol with topology
        self.original_topology = None  # Copy of base_mol with initial bonds
        self.is_playing = False
        self.fps = 10

        # Update / Threading flags
        self.is_updating_view = False
        self.pending_update = False

        # UI Layout
        layout = QVBoxLayout(self)

        # File controls
        file_layout = QHBoxLayout()
        self.btn_load = QPushButton("Load XYZ")
        self.btn_load.clicked.connect(self.load_file)
        self.lbl_file = QLabel("No file loaded")
        file_layout.addWidget(self.btn_load)
        file_layout.addWidget(self.lbl_file)
        file_layout.addStretch()

        layout.addLayout(file_layout)

        # Status
        self.lbl_status = QLabel("Frame: 0 / 0")
        layout.addWidget(self.lbl_status)

        # Frame title (XYZ comment line)
        self.lbl_comment = QLabel("")
        self.lbl_comment.setWordWrap(True)
        self.lbl_comment.setTextInteractionFlags(
            Qt.TextInteractionFlag.TextSelectableByMouse
        )
        layout.addWidget(self.lbl_comment)

        # What the shown frame could not take from the file
        # (no word wrap: the window grows with the short lines)
        self.lbl_notice = QLabel("")
        layout.addWidget(self.lbl_notice)

        # Slider
        self.slider = QSlider(Qt.Orientation.Horizontal)
        self.slider.setEnabled(False)
        self.slider.valueChanged.connect(self.on_slider_changed)
        layout.addWidget(self.slider)

        # Playback controls
        ctrl_layout = QHBoxLayout()

        self.btn_prev = QPushButton("<<")
        self.btn_prev.clicked.connect(self.prev_frame)
        self.btn_prev.setEnabled(False)

        self.btn_play = QPushButton("Play")
        self.btn_play.clicked.connect(self.toggle_play)
        self.btn_play.setEnabled(False)

        self.btn_next = QPushButton(">>")
        self.btn_next.clicked.connect(self.next_frame)
        self.btn_next.setEnabled(False)

        ctrl_layout.addWidget(self.btn_prev)
        ctrl_layout.addWidget(self.btn_play)
        ctrl_layout.addWidget(self.btn_next)
        layout.addLayout(ctrl_layout)

        # FPS control
        fps_layout = QHBoxLayout()
        fps_layout.addWidget(QLabel("FPS:"))
        self.spin_fps = QSpinBox()
        self.spin_fps.setRange(1, 60)
        self.spin_fps.setValue(self.fps)
        self.spin_fps.valueChanged.connect(self.set_fps)
        fps_layout.addWidget(self.spin_fps)

        # Total charge, needed to find double and aromatic bonds of ions
        fps_layout.addWidget(QLabel("Charge:"))
        self.spin_charge = QSpinBox()
        self.spin_charge.setRange(-99, 99)
        self.spin_charge.setToolTip(
            "Total charge of the structure, used to find double and aromatic bonds"
        )
        self.spin_charge.valueChanged.connect(self.schedule_update)
        fps_layout.addWidget(self.spin_charge)
        # (charge, symbols, bonds) of the last bond order search that failed
        self._failed_bond_orders = None
        # Charge the fixed bonds (Dynamic Bonds off) were found for
        self._fixed_bonds_charge = None

        # Dynamic Bonds & Loop
        self.chk_dynamic_bonds = QCheckBox("Dynamic Bonds")
        self.chk_dynamic_bonds.setToolTip(
            "Recalculate bonds at every frame (useful for reactions)"
        )
        self.chk_dynamic_bonds.setChecked(True)
        self.chk_dynamic_bonds.toggled.connect(self.schedule_update)

        self.chk_loop = QCheckBox("Loop Animation")
        self.chk_loop.setChecked(True)

        fps_layout.addStretch()
        fps_layout.addWidget(self.chk_dynamic_bonds)
        fps_layout.addWidget(self.chk_loop)

        layout.addLayout(fps_layout)

        # Timer
        self.timer = QTimer(self)
        self.timer.timeout.connect(self.on_timer)

        # Reload poll: the host sets the new file path only after the
        # document reset handlers ran, so re-import must be deferred.
        self._reload_timer = QTimer(self)
        self._reload_timer.timeout.connect(self._on_reload_poll)
        self._reload_attempts = 0

        # Bottom layout for actions
        bottom_layout = QHBoxLayout()
        bottom_layout.addStretch()

        self.btn_save_gif = QPushButton("Save GIF")
        self.btn_save_gif.clicked.connect(self.save_as_gif)
        self.btn_save_gif.setEnabled(False)
        bottom_layout.addWidget(self.btn_save_gif)

        layout.addLayout(bottom_layout)

        # Try to import existing molecule from main window
        self.try_import_from_mainwindow()

    def try_import_from_mainwindow(self):
        """
        Check if the main window has an opened molecule (especially XYZ) and use it.
        Uses the file path from the main window and reloads it to ensure all frames are captured.
        """
        if (
            hasattr(self.mw.init_manager, "current_file_path")
            and self.mw.init_manager.current_file_path
        ):
            fp = self.mw.init_manager.current_file_path
            # Basic check if it's an XYZ file or similar that we can handle
            if fp.lower().endswith(".xyz") or fp.lower().endswith(".extxyz"):
                self.load_from_path(fp)

    def _confirm_replacing(self, file_path):
        """Ask before frames take the place of a structure the user may still need.

        The frames become the 3D structure of the open document. Saving that
        document afterwards stores a frame in it.
        """
        current = self.context.current_molecule
        if current is not None and current is getattr(self, "last_display_mol", None):
            return True  # already a frame of this player
        document = getattr(
            getattr(self.mw, "init_manager", None), "current_file_path", None
        )
        unsaved = getattr(
            getattr(self.mw, "state_manager", None), "has_unsaved_changes", False
        )
        if (
            isinstance(document, str)
            and document
            and os.path.abspath(document) != os.path.abspath(file_path)
        ):
            reason = (
                f"{os.path.basename(document)} is open in the main window. Saving it "
                "while a frame is shown stores the frame as its 3D structure."
            )
        elif unsaved is True:
            reason = "The main window has unsaved changes."
        else:
            return True
        answer = QMessageBox.question(
            self,
            PLUGIN_NAME,
            f"{reason}\n\nThe player replaces the 3D structure of the main window "
            "with the frames of the XYZ file. Continue?",
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
            QMessageBox.StandardButton.No,
        )
        return answer == QMessageBox.StandardButton.Yes

    def load_from_path(self, file_path):
        """
        Loads the animated XYZ from the given file path.
        """
        self._reload_timer.stop()
        try:
            frames = self.parse_multi_frame_xyz(file_path)
            if not frames:
                QMessageBox.warning(self, "Error", "No valid frames found in XYZ file.")
                return
            if not self._confirm_replacing(file_path):
                return

            self.frames = frames
            self.current_frame_idx = 0
            self.target_frame_idx = 0
            self.lbl_file.setText(os.path.basename(file_path))
            self.setWindowTitle(
                f"Animated XYZ Player - {os.path.basename(file_path)}"
            )
            self.slider.setRange(0, len(frames) - 1)
            self.slider.setValue(0)
            self.slider.setEnabled(True)
            self.btn_prev.setEnabled(True)
            self.btn_play.setEnabled(True)

            self.btn_next.setEnabled(True)
            self.btn_save_gif.setEnabled(HAS_PIL)

            # Reads the main-window molecule, so before it is replaced
            self.set_default_charge()
            self.create_base_molecule()
            self.update_view()
            self.update_status()

        except Exception as e:
            QMessageBox.critical(self, "Error", f"Failed to load file:\n{e}")

    def load_file(self):
        file_path, _ = QFileDialog.getOpenFileName(
            self, "Open Animated XYZ", "", "XYZ Files (*.xyz);;All Files (*)"
        )
        if file_path:
            self.load_from_path(file_path)

    def parse_multi_frame_xyz(self, file_path):
        """
        Parses a concatenated XYZ file.
        Returns a list of frames, where each frame is tuple of (atoms, coords).
        Wait, we just need coordinates if topology is constant.
        Let's store: [ {'symbols': [str], 'coords': [(x,y,z)]}, ... ]
        """
        frames = []
        limit = 256 * 1024 * 1024
        with open(file_path, "rb") as f:
            raw = f.read(limit + 1)
        if len(raw) > limit:
            raise ValueError("XYZ trajectory exceeds the 256 MiB loading limit")
        lines = decode_text(raw).splitlines()

        i = 0
        n_lines = len(lines)
        while i < n_lines:
            line = lines[i].strip()
            if not line:
                i += 1
                continue

            try:
                num_atoms = int(line)
            except ValueError:
                # Might be a blank line or garbage
                i += 1
                continue

            # Start of a frame
            if num_atoms <= 0:
                raise ValueError("XYZ atom count must be positive")
            # i = atom count
            # i+1 = comment
            # i+2 ... i+2+num_atoms = atoms

            if i + 2 + num_atoms > n_lines:
                break  # Incomplete frame

            comment = lines[i + 1].strip()
            frame_atoms = []
            frame_coords = []

            start_data = i + 2
            for j in range(num_atoms):
                parts = lines[start_data + j].split()
                if len(parts) >= 4:
                    sym = parts[0]
                    try:
                        x = float(parts[1])
                        y = float(parts[2])
                        z = float(parts[3])
                        if not all(math.isfinite(value) for value in (x, y, z)):
                            raise ValueError("XYZ coordinates must be finite")
                        frame_atoms.append(sym)
                        frame_coords.append((x, y, z))
                    except ValueError as _e:
                        raise ValueError(f"Invalid XYZ coordinates in frame {len(frames) + 1}") from _e
                else:
                    raise ValueError(f"Incomplete XYZ atom row in frame {len(frames) + 1}")

            frames.append(
                {"symbols": frame_atoms, "coords": frame_coords, "comment": comment}
            )

            i = start_data + num_atoms

        return frames

    def set_default_charge(self):
        """Take the charge of the main-window molecule if it is this structure."""
        charge = 0
        try:
            mol = self.context.current_molecule
            symbols = [element_symbol(sym) for sym in self.frames[0]["symbols"]]
            if mol is not None and [a.GetSymbol() for a in mol.GetAtoms()] == symbols:
                if mol.HasProp("_xyz_charge"):
                    charge = mol.GetIntProp("_xyz_charge")
                else:
                    charge = Chem.GetFormalCharge(mol)
        except Exception as e:  # noqa: BLE001 - only a default value
            logging.warning("Could not read the charge of the molecule: %s", e)
        # The view is updated once the new molecule exists
        self.spin_charge.blockSignals(True)
        self.spin_charge.setValue(charge)
        self.spin_charge.blockSignals(False)

    def create_base_molecule(self):
        """
        Creates the RDKit Mol object from the first frame and establishes topology.
        """
        if not self.frames:
            return

        self._frame_mol_cache = {}
        self._fixed_bonds_charge = None
        self.base_mol = self._build_frame_mol(self.frames[0])
        self.original_topology = Chem.Mol(self.base_mol)  # Store a copy

        # Ensure 3D capabilities are on
        self.context.enter_3d_mode()
        self._share(self.base_mol)

        # Reset camera on first load
        self.context.reset_3d_camera()

    def _frame_atoms_mol(self, frame):
        """Unbonded RDKit Mol (atoms and conformer) for one frame.

        Coordinates go straight into the conformer: an XYZ text round-trip
        through Chem.MolFromXYZBlock drops their fractional part under a
        numeric locale with a comma decimal separator (HiroYokoyama/python_molecular_editor#185).
        """
        mol = Chem.RWMol()

        # Add atoms
        for sym in frame["symbols"]:
            try:
                atom = Chem.Atom(sym)
            except (RuntimeError, AttributeError, TypeError, ValueError):
                # "CL", "C1", "6"; a label that names no element is a dummy atom
                atom = Chem.Atom(element_symbol(sym))
            mol.AddAtom(atom)

        # Add conformer
        conf = Chem.Conformer(mol.GetNumAtoms())
        for idx, (x, y, z) in enumerate(frame["coords"]):
            conf.SetAtomPosition(idx, rdGeometry.Point3D(x, y, z))
        mol.AddConformer(conf)
        return mol

    def _with_bond_orders(self, mol):
        """Copy of a connected Mol with bond orders for the charge, or None.

        RDKit writes bond orders and formal charges into the Mol before it
        finds that they do not add up to the charge, so it only gets a copy.
        """
        charge = self.spin_charge.value()
        try:
            # The host keeps the charge of an XYZ structure in this property
            mol.SetIntProp("_xyz_charge", charge)
            key = (
                charge,
                tuple(a.GetAtomicNum() for a in mol.GetAtoms()),
                tuple(
                    (b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()
                ),
            )
            # The same connectivity fails again: do not search in every frame
            if key == self._failed_bond_orders:
                return None
            self._failed_bond_orders = key
            ordered = Chem.Mol(mol)
            try:
                rdDetermineBonds.DetermineBondOrders(
                    ordered, charge=charge, maxIterations=MAX_BOND_ORDER_ITERATIONS
                )
            except TypeError:
                # RDKit before 2025.09 has no maxIterations
                rdDetermineBonds.DetermineBondOrders(ordered, charge=charge)
            self._failed_bond_orders = None
            return ordered
        except Exception as e:  # noqa: BLE001 - connectivity alone is drawn then
            logging.warning("Bond orders not assigned for charge %s: %s", charge, e)
            return None

    def _update_notice(self, frame, bond_orders_failed):
        """Say in the player what is not shown as in the file."""
        notes = []
        dummies = {sym for sym in frame["symbols"] if element_symbol(sym) == "*"}
        unknown = sorted(dummies - {"*"})
        if unknown:
            more = ", ..." if len(unknown) > 8 else ""
            notes.append(
                "Unknown labels shown as dummy atoms (*): "
                + ", ".join(unknown[:8])
                + more
            )
            # A file with PDB atom names: "CA" is read as calcium, as in the host
            names = sorted(PDB_NAME_SYMBOLS.intersection(frame["symbols"]))
            if names:
                notes.append(
                    "PDB atom names? Read as elements: "
                    + ", ".join(f"{name} = {name.capitalize()}" for name in names)
                )
        if bond_orders_failed and dummies:
            notes.append("All bonds are single: no bond orders with dummy atoms.")
        elif bond_orders_failed:
            notes.append(
                "All bonds are single: no bond orders found for charge "
                f"{self.spin_charge.value()}\n"
                "within the search limit. Check the charge. "
                "Radicals and many metals are not supported."
            )
        self.lbl_notice.setText("\n".join(notes))

    def _build_frame_mol(self, frame):
        """Build a standalone RDKit Mol (atoms, conformer, estimated bonds) for one frame."""
        mol = self._frame_atoms_mol(frame)

        # Estimate bonds (topology)
        # We try to use the main window's helper function if available,
        # otherwise we manually do simple distance check or leave it unconnected
        if hasattr(self.mw.io_manager, "estimate_bonds_from_distances"):
            self.mw.io_manager.estimate_bonds_from_distances(mol)

        mol.SetIntProp("_xyz_skip_checks", 1)  # no bond orders
        return mol.GetMol()

    def _share(self, mol):
        """Make *mol* the host's molecule and tell it whether bond orders are known.

        Without them it offers no 3D optimization, as for an XYZ file it reads itself.
        """
        unknown = bool(mol is not None and mol.HasProp("_xyz_skip_checks"))
        changed = getattr(self.mw, "is_xyz_derived", False) != unknown
        self.mw.is_xyz_derived = unknown
        self.context.current_molecule = mol
        if changed:  # the host's buttons do not follow by themselves
            self.context.set_3d_features_enabled(True)

    def _build_fixed_mol(self, idx):
        """Mol of frame *idx* with bond orders, or with distance bonds only."""
        frame = self.frames[idx]
        if rdDetermineBonds:
            try:
                mol = self._frame_atoms_mol(frame)
                rdDetermineBonds.DetermineConnectivity(mol)
                ordered = self._with_bond_orders(mol)
                if ordered is not None:
                    self._fixed_bonds_failed.discard(idx)
                    return ordered
            except Exception as e:  # noqa: BLE001 - distance bonds are drawn then
                logging.warning("Fixed bond calculation failed: %s", e)
            self._fixed_bonds_failed.add(idx)
        mol = self._build_frame_mol(frame)
        mol.SetIntProp("_xyz_charge", self.spin_charge.value())
        return mol

    def _update_fixed_bonds(self):
        """Find the bonds of frame 0 again if the charge has changed."""
        charge = self.spin_charge.value()
        if charge == self._fixed_bonds_charge:
            return
        self._fixed_bonds_charge = charge
        self._fixed_bonds_failed = set()
        self._frame_mol_cache = {}
        self.base_mol = self._build_fixed_mol(0)
        self.original_topology = Chem.Mol(self.base_mol)

    def _frame_matches_base(self, frame):
        """True when the frame has the same atoms, in the same order, as frame 0.

        A file of unrelated structures (multiple images rather than one
        trajectory) can change atom count or elements between frames; the
        frame-0 conformer cannot hold those coordinates.
        """
        return bool(self.frames) and frame["symbols"] == self.frames[0]["symbols"]

    def _get_frame_mol(self, idx):
        """Per-frame Mol for frames whose atoms differ from frame 0 (cached)."""
        cache = getattr(self, "_frame_mol_cache", None)
        if cache is None:
            cache = self._frame_mol_cache = {}
        if idx not in cache:
            cache[idx] = self._build_fixed_mol(idx)
        return cache[idx]

    def update_view(self):
        """
        Legacy entry point, now forwards to schedule_update
        """
        self.schedule_update()

    def schedule_update(self):
        """
        Schedules a view update.
        Prevents recursion/stacking if draw_molecule_3d calls processEvents.
        """
        if self.is_updating_view:
            self.pending_update = True
            return

        # Start update process
        self.is_updating_view = True
        self.pending_update = False
        self.do_effective_update()

    def do_effective_update(self):
        """
        Performs the actual update and handles queued updates.
        """
        try:
            while True:
                # Update logic
                if not self.frames or self.base_mol is None:
                    break

                if not self.chk_dynamic_bonds.isChecked():
                    self._update_fixed_bonds()

                # Check for Dynamic Bonds restoration
                if not self.chk_dynamic_bonds.isChecked() and self.original_topology:
                    # If currently showing dynamic bonds, but checkbox is now OFF,
                    # we should restore the original connectivity if it differs.
                    # Simple way: If we don't calculate dynamic bonds, we just use whatever is there.
                    # But to be "correct", if the user UNCHECKS it, they expect the original bonds.
                    # Let's check if the bond count differs as a proxy, or just always restore if OFF.
                    if (
                        self.base_mol.GetNumBonds()
                        != self.original_topology.GetNumBonds()
                    ):
                        # Clear and copy bonds from original_topology
                        for i in reversed(range(self.base_mol.GetNumBonds())):
                            b = self.base_mol.GetBondWithIdx(i)
                            self.base_mol.RemoveBond(
                                b.GetBeginAtomIdx(), b.GetEndAtomIdx()
                            )

                        for b in self.original_topology.GetBonds():
                            self.base_mol.AddBond(
                                b.GetBeginAtomIdx(), b.GetEndAtomIdx(), b.GetBondType()
                            )

                # Use target frame
                self.current_frame_idx = self.target_frame_idx

                if self.current_frame_idx >= len(self.frames):
                    self.current_frame_idx = 0

                frame = self.frames[self.current_frame_idx]

                # Update conformer positions
                # Assuming topology (atom count/order) hasn't changed
                conf = self.base_mol.GetConformer()
                coords = frame["coords"]
                bond_orders_failed = False

                # Dynamic Bonds: Reconstruct Mol from scratch to ensure topology refresh
                if self.chk_dynamic_bonds.isChecked() and rdDetermineBonds:
                    try:
                        # Create fresh unbonded mol from the frame coordinates
                        new_mol = self._frame_atoms_mol(frame)
                        if new_mol:
                            # Re-add bonds using rdDetermineBonds
                            rdDetermineBonds.DetermineConnectivity(new_mol)
                            ordered = self._with_bond_orders(new_mol)
                            bond_orders_failed = ordered is None

                            # Use this new mol for display
                            display_mol = new_mol if ordered is None else ordered
                            if ordered is None:
                                new_mol.SetIntProp("_xyz_skip_checks", 1)
                        else:
                            # Fallback to coordinate update if XYZ block fails
                            display_mol = self._static_frame_mol(frame, conf)
                    except Exception as e:
                        logging.warning("Dynamic bond calculation failed: %s", e)
                        display_mol = self._static_frame_mol(frame, conf)
                elif not self._frame_matches_base(frame):
                    # Different structure (multi-image file): its own Mol
                    display_mol = self._get_frame_mol(self.current_frame_idx)
                    bond_orders_failed = (
                        self.current_frame_idx in self._fixed_bonds_failed
                    )
                else:
                    # Static / Pre-calculated topology restoration
                    if self.original_topology:
                        # Ensure base_mol has original bonds if dynamic was previously on
                        if (
                            self.base_mol.GetNumBonds()
                            != self.original_topology.GetNumBonds()
                        ):
                            # Clear and copy bonds from original_topology
                            for i in reversed(range(self.base_mol.GetNumBonds())):
                                b = self.base_mol.GetBondWithIdx(i)
                                self.base_mol.RemoveBond(
                                    b.GetBeginAtomIdx(), b.GetEndAtomIdx()
                                )

                            for b in self.original_topology.GetBonds():
                                self.base_mol.AddBond(
                                    b.GetBeginAtomIdx(),
                                    b.GetEndAtomIdx(),
                                    b.GetBondType(),
                                )

                    # Update coordinates
                    if len(coords) == self.base_mol.GetNumAtoms():
                        for idx, (x, y, z) in enumerate(coords):
                            conf.SetAtomPosition(idx, rdGeometry.Point3D(x, y, z))
                    display_mol = self.base_mol
                    bond_orders_failed = 0 in self._fixed_bonds_failed

                self.last_display_mol = display_mol

                # Push to current molecule and redraw
                self._share(display_mol)
                # Update frame comment/title if possible
                self.lbl_comment.setText(frame.get("comment", ""))
                self._update_notice(frame, bond_orders_failed)
                if "comment" in frame:
                    self.context.show_status_message(
                        f"Frame {self.current_frame_idx + 1}/{len(self.frames)}: {frame['comment']}"
                    )

                # Update Status label (without feedback loop)
                self.update_status_silent()

                # Check if pending
                if not self.pending_update:
                    break

                # If pending is True, it means schedule_update was called AGAIN
                # (likely via processEvents inside draw_molecule_3d)
                # so we loop again to draw the LATEST target_frame_idx.
                self.pending_update = False

        finally:
            self.is_updating_view = False

    def _static_frame_mol(self, frame, conf):
        """Frame shown with precomputed topology.

        Never writes a frame of a different structure into the frame-0
        conformer: SetAtomPosition grows the conformer past the atom count,
        and drawing it then fails RDKit's Conformer pre-condition.
        """
        if self._frame_matches_base(frame):
            for idx, (x, y, z) in enumerate(frame["coords"]):
                conf.SetAtomPosition(idx, rdGeometry.Point3D(x, y, z))
            return self.base_mol
        return self._get_frame_mol(self.current_frame_idx)

    def update_status_silent(self):
        self.lbl_status.setText(
            f"Frame: {self.current_frame_idx + 1} / {len(self.frames)}"
        )
        self.slider.blockSignals(True)
        self.slider.setValue(self.current_frame_idx)
        self.slider.blockSignals(False)

    def update_status(self):
        # Calls the silent one
        self.update_status_silent()

    def on_slider_changed(self, value):
        self.target_frame_idx = value
        self.schedule_update()

    def toggle_play(self):
        self.is_playing = not self.is_playing
        if self.is_playing:
            # If at the very end, jump to start immediately
            if self.current_frame_idx >= len(self.frames) - 1:
                self.target_frame_idx = 0
                self.schedule_update()

            self.btn_play.setText("Pause")
            self.timer.start(int(1000 / self.fps))
        else:
            self.btn_play.setText("Play")
            self.timer.stop()
            # Ensure the main window knows this is the generic current molecule
            # so the user can use File->Save As... to export the current frame.
            mol = (
                self.last_display_mol
                if getattr(self, "last_display_mol", None) is not None
                else self.base_mol
            )
            self._share(mol)

    def next_frame(self):
        next_idx = self.current_frame_idx + 1
        if next_idx >= len(self.frames):
            if self.chk_loop.isChecked():
                next_idx = 0
            else:
                # Stop play if we reached the end and loop is off
                if self.is_playing:
                    self.toggle_play()
                return

        self.target_frame_idx = next_idx
        self.schedule_update()

    def prev_frame(self):
        prev_idx = self.current_frame_idx - 1
        if prev_idx < 0:
            if self.chk_loop.isChecked():
                prev_idx = len(self.frames) - 1
            else:
                return

        self.target_frame_idx = prev_idx
        self.schedule_update()

    def on_timer(self):
        self.next_frame()

    def set_fps(self, value):
        self.fps = value
        if self.is_playing:
            self.timer.start(int(1000 / self.fps))

    def save_as_gif(self):
        if not self.frames:
            return

        # Pause if playing
        was_playing = self.is_playing
        if self.is_playing:
            self.toggle_play()

        # Dialog for settings
        dialog = QDialog(self)
        dialog.setWindowTitle("Export GIF Settings")
        form = QFormLayout(dialog)

        spin_fps = QSpinBox()
        spin_fps.setRange(1, 50)
        lbl_speed = QLabel()
        spin_fps.valueChanged.connect(
            lambda fps: lbl_speed.setText(f"{1000 / gif_frame_duration(fps):.1f} FPS")
        )
        spin_fps.setValue(self.fps)

        chk_transparent = QCheckBox()
        chk_transparent.setChecked(True)

        form.addRow("FPS:", spin_fps)
        form.addRow("Speed in the GIF:", lbl_speed)
        form.addRow("Transparent Background:", chk_transparent)

        chk_loop = QCheckBox()
        chk_loop.setChecked(True)
        form.addRow("Loop Animation:", chk_loop)

        btns = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel
        )
        btns.accepted.connect(dialog.accept)
        btns.rejected.connect(dialog.reject)
        form.addRow(btns)

        if dialog.exec() != QDialog.DialogCode.Accepted:
            if was_playing:
                self.toggle_play()
            return

        target_fps = spin_fps.value()
        use_transparent = chk_transparent.isChecked()
        use_loop = chk_loop.isChecked()

        # File Dialog
        file_path, _ = QFileDialog.getSaveFileName(
            self, "Save GIF", "", "GIF Files (*.gif)"
        )
        if not file_path:
            if was_playing:
                self.toggle_play()
            return

        if not file_path.lower().endswith(".gif"):
            file_path += ".gif"
            # The file dialog only asked about the name without the extension
            if os.path.exists(file_path) and (
                QMessageBox.question(
                    self, "Save GIF", f"{file_path}\nalready exists. Replace it?"
                )
                != QMessageBox.StandardButton.Yes
            ):
                if was_playing:
                    self.toggle_play()
                return

        # Progress Dialog? Or just blocking cursor
        self.setCursor(Qt.CursorShape.WaitCursor)

        try:
            original_frame_idx = self.current_frame_idx
            images = []

            for i in range(len(self.frames)):
                self.target_frame_idx = i
                self.do_effective_update()

                # Force repaint of the main window view to ensure updated frame is rendered
                # We need to access the plotter widget
                # This might update the view
                self.context.plotter.update()

                # Check if we can get image
                # screenshot(transparent_background=..., return_img=True)
                img_array = self.context.plotter.screenshot(
                    transparent_background=use_transparent, return_img=True
                )

                if img_array is not None:
                    img = Image.fromarray(img_array)
                    images.append(img)

            # Save
            if images:
                # Prepare images for GIF
                gif_frames = []
                duration_ms = gif_frame_duration(target_fps)

                for img in images:
                    if use_transparent:
                        # Advanced transparency handling for GIF
                        # 1. Ensure RGBA
                        img = img.convert("RGBA")

                        # 2. Extract Alpha
                        alpha = img.split()[3]

                        # 3. Create a white background for quantization (optional, prevents halos)
                        # or just convert RGB to P directly.
                        # We'll stick to standard quantize.
                        # map alpha to binary mask
                        mask = Image.eval(alpha, lambda a: 255 if a <= 128 else 0)

                        # 4. Quantize to 255 colors (leaving 1 for true transparency)
                        img_p = img.convert("RGB").quantize(colors=255)

                        # 5. Paste the transparent color index (255) into transparent regions
                        img_p.paste(255, mask)

                        gif_frames.append(img_p)
                    else:
                        gif_frames.append(img)

                # Save
                save_params = {
                    "save_all": True,
                    "append_images": gif_frames[1:],
                    "duration": duration_ms,
                    "disposal": 2,
                }

                if use_transparent:
                    save_params["transparency"] = 255

                if use_loop:
                    # Pillow: 0 means infinite. If omitted, no Netscape loop block (plays once).
                    save_params["loop"] = 0

                gif_frames[0].save(file_path, **save_params)
                QMessageBox.information(self, "Success", f"Saved GIF to:\n{file_path}")
            else:
                QMessageBox.warning(self, "Error", "Failed to capture frames.")

            # Restore
            self.target_frame_idx = original_frame_idx
            self.do_effective_update()

        except Exception as e:
            QMessageBox.critical(self, "Error", f"Failed to save GIF:\n{e}")
        finally:
            self.setCursor(Qt.CursorShape.ArrowCursor)
            if was_playing:
                self.toggle_play()

    def on_document_reset(self):
        """
        Called when the host resets the document (File->New).
        Clears the loaded trajectory and refreshes in place instead of
        requiring the window to be closed and reopened.
        """
        # Stop playback without toggle_play(): that would push the stale
        # molecule back into the freshly cleared document.
        self.timer.stop()
        self.is_playing = False
        self.btn_play.setText("Play")

        self.frames = []
        self.current_frame_idx = 0
        self.target_frame_idx = 0
        self.base_mol = None
        self.original_topology = None
        self.last_display_mol = None

        self.lbl_file.setText("No file loaded")
        self.lbl_comment.setText("")
        self.lbl_notice.setText("")
        self.lbl_status.setText("Frame: 0 / 0")
        self.setWindowTitle("Animated XYZ Player")

        self.slider.blockSignals(True)
        self.slider.setValue(0)
        self.slider.blockSignals(False)
        self.slider.setEnabled(False)
        self.btn_prev.setEnabled(False)
        self.btn_play.setEnabled(False)
        self.btn_next.setEnabled(False)
        self.btn_save_gif.setEnabled(False)

        # The host sets the new file path only after the reset handlers
        # ran, so poll briefly for it instead of reading it now.
        self._reload_attempts = 0
        self._reload_timer.start(200)

    def _on_reload_poll(self):
        """Poll for the file the host opens right after a document reset."""
        if not self.isVisible():
            self._reload_timer.stop()
            return
        self._reload_attempts += 1
        fp = getattr(self.mw.init_manager, "current_file_path", None)
        if fp and fp.lower().endswith((".xyz", ".extxyz")):
            self._reload_timer.stop()
            self.load_from_path(fp)
        elif self._reload_attempts >= 15:
            self._reload_timer.stop()

    def _teardown(self):
        """Stop the animation and keep the frame on screen. Once, however closed.

        Reached from done() as well as closeEvent: Esc and the Close button
        leave a QDialog through reject() -> done(), which raises no
        QCloseEvent. Closing with Esc therefore left both timers running --
        still stepping the animation and reloading the file behind a window
        that had gone -- and never handed the displayed frame back, so the
        molecule the user was looking at was silently not the one they kept.
        """
        if self._torn_down:
            return
        self._torn_down = True
        self.timer.stop()
        self._reload_timer.stop()

        # The main window keeps the shown frame. If it holds something else by
        # now (an optimized structure, another file), that stays untouched.
        try:
            shown = getattr(self, "last_display_mol", None) or getattr(
                self, "base_mol", None
            )
            if shown is not None and self.context.current_molecule is shown:
                self.context.push_undo_checkpoint()
        except Exception as _e:  # noqa: BLE001 - closing must never raise
            logging.warning("[animated_xyz_giffer.py:653] silenced: %s", _e)

        """
        
        # Clear the main window view
        try:
            self.context.plotter.clear()
        except Exception as _e:
            logging.warning("[animated_xyz_giffer.py:662] silenced: %s", _e)

        try:
            self.context.current_molecule = None
        except Exception as _e:
            logging.warning("[animated_xyz_giffer.py:667] silenced: %s", _e)
            
        # Exit 3D mode and restore 2D editor UI
        # We try calling it directly.
        try:
            self.mw.ui_manager.restore_ui_for_editing()
        except Exception as e:
            logging.warning("Error restoring UI: %s", e)

        # Force a re-render/clear of the generic 3D draw function
        try:
            self.context.draw_molecule_3d(None)
        except Exception as _e:
            logging.warning("[animated_xyz_giffer.py:680] silenced: %s", _e)

             
        # Remove reference from main window so next run starts fresh check
        if hasattr(self.mw, '_plugin_animated_xyz_player'):
            del self.mw._plugin_animated_xyz_player
        """

    def done(self, result: int):
        """Where accept(), reject() and Esc all arrive."""
        self._teardown()
        super().done(result)

    def closeEvent(self, event):
        # QDialog's own closeEvent calls reject() only while the dialog is
        # visible, so done() does not cover a window closed before it is shown.
        self._teardown()
        super().closeEvent(event)


def initialize(context):
    """
    V4 init: registers File menu action and document reset handler.
    """
    context.add_menu_action("File/Animated XYZ Giffer...", lambda: run_plugin(context))

    def on_document_reset():
        win = context.get_window("main_panel")
        if win is not None and win.isVisible():
            win.on_document_reset()

    context.register_document_reset_handler(on_document_reset)


def run_plugin(context):
    """Run the Animated XYZ Player (singleton)."""
    # Use context to manage the window as a singleton
    player = context.get_window("main_panel")
    if player is not None and player.isVisible():
        player.raise_()
        player.activateWindow()
        return
    player = AnimatedXYZPlayer(context)
    context.register_window("main_panel", player)
    player.show()
    player.raise_()
    player.activateWindow()


def run(mw):
    if not hasattr(mw, "plugin_manager"):
        return

    from moleditpy.plugins.plugin_interface import PluginContext

    context = PluginContext(mw.plugin_manager, PLUGIN_NAME)
    if not context:
        context = PluginContext(mw.plugin_manager, PLUGIN_NAME)

    run_plugin(context)
