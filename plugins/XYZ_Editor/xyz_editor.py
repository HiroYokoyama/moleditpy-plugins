import numpy as np
from PySide6.QtWidgets import (
    QWidget,
    QVBoxLayout,
    QTableWidget,
    QTableWidgetItem,
    QPushButton,
    QHBoxLayout,
    QMessageBox,
    QHeaderView,
    QFileDialog,
    QCheckBox,
    QDoubleSpinBox,
    QLabel,
    QApplication,
)
from PySide6.QtCore import (
    Qt,
    QTimer,
    QObject,
    QEvent,
    QItemSelection,
    QItemSelectionModel,
)
from PySide6.QtGui import QShortcut, QKeySequence
from rdkit import Chem
from rdkit.Geometry import Point3D
import pyvista as pv
import logging
import math


PLUGIN_NAME = "XYZ Editor"
PLUGIN_VERSION = "2026.12.24"
PLUGIN_SUPPORTED_MOLEDITPY_VERSION = ">=5.0.0, <6.0.0"
PLUGIN_AUTHOR = "HiroYokoyama"
PLUGIN_DESCRIPTION = "A table-based editor for atom coordinates and symbols, supporting ghost atoms, adding and deleting atoms."
PLUGIN_CONTEXT = None


def _copy_properties(source, target):
    for name, value in source.GetPropsAsDict(includePrivate=True, includeComputed=False).items():
        if isinstance(value, bool):
            target.SetBoolProp(name, value)
        elif isinstance(value, int):
            target.SetIntProp(name, value)
        elif isinstance(value, float):
            target.SetDoubleProp(name, value)
        else:
            target.SetProp(name, str(value))


# A detached hydrogen closer than this to a heavy atom is the one a bond
# deletion just cut off; a new hydrogen would be placed on top of it.
_DETACHED_H_DISTANCE = 1.3


def detached_hydrogen_indices(mol, scope):
    """Lone neutral H atoms still sitting at bonding distance of a heavy atom in `scope`."""
    if not mol.GetNumConformers():
        return []
    pos = np.asarray(mol.GetConformer().GetPositions(), dtype=float)
    heavy = [i for i in scope if mol.GetAtomWithIdx(i).GetAtomicNum() > 1]
    if not heavy:
        return []
    found = []
    for atom in mol.GetAtoms():
        if (
            atom.GetAtomicNum() == 1
            and atom.GetDegree() == 0
            and atom.GetFormalCharge() == 0
        ):
            dist = np.linalg.norm(pos[heavy] - pos[atom.GetIdx()], axis=1)
            if float(dist.min()) < _DETACHED_H_DISTANCE:
                found.append(atom.GetIdx())
    return found


def reopen_hydrogen_valence(rw, scope):
    """Let heavy atoms in `scope` take implicit hydrogens again.

    A molecule read with all hydrogens explicit (XYZ, most 3D files) marks
    every atom NoImplicit, so deleting a C-H bond leaves a radical carbon and
    AddHs adds nothing. Clearing the flag and the radical lets RDKit count the
    missing hydrogens. Returns the number of atoms changed.
    """
    changed = 0
    for idx in scope:
        atom = rw.GetAtomWithIdx(idx)
        if atom.GetAtomicNum() <= 1:
            continue
        if atom.GetNoImplicit() or atom.GetNumRadicalElectrons():
            atom.SetNoImplicit(False)
            atom.SetNumRadicalElectrons(0)
            changed += 1
    return changed


def kekulized_copy(mol):
    """A copy of `mol` with alternating single/double bonds, or `mol` if RDKit cannot.

    Edits start from this form. In the aromatic form, breaking one ring makes
    RDKit refuse the molecule, and the only way out is to drop the aromatic
    bonds of every ring; valences are wrong there too (an aromatic N-H counts
    as 1.5 + 1.5 + 1 = 4). Sanitizing marks the intact rings aromatic again.
    """
    rw = Chem.RWMol(mol)
    try:
        Chem.Kekulize(rw, clearAromaticFlags=True)
    except (RuntimeError, AttributeError, ValueError) as _e:
        logging.warning("[%s] kekulize failed: %s", PLUGIN_NAME, _e)
        return mol
    return rw


def sanitize_or_clear_aromaticity(rw):
    """Sanitize, retrying once with aromatic flags dropped if the first pass fails.

    An edit that breaks a ring leaves atoms still flagged aromatic that are no
    longer in one. UpdatePropertyCache does not clear those flags, so the
    molecule commits looking valid and only blows up later, in MolToMolBlock or
    MMFF atom typing, far from the edit that caused it.

    Returns False if the first pass failed, so the caller can tell the user.
    """
    try:
        Chem.SanitizeMol(rw)
        return True
    except (RuntimeError, AttributeError, ValueError) as _e:
        logging.warning(
            "[%s] sanitize failed, clearing aromaticity: %s", PLUGIN_NAME, _e
        )
    for atom in rw.GetAtoms():
        atom.SetIsAromatic(False)
    for bond in rw.GetBonds():
        if bond.GetBondType() == Chem.BondType.AROMATIC:
            bond.SetBondType(Chem.BondType.SINGLE)
        bond.SetIsAromatic(False)
    try:
        Chem.SanitizeMol(rw)
    except (RuntimeError, AttributeError, ValueError) as _e:
        logging.warning("[%s] sanitize still failing: %s", PLUGIN_NAME, _e)
        try:
            rw.UpdatePropertyCache(strict=False)
            Chem.GetSSSR(rw)
        except (RuntimeError, AttributeError, ValueError) as _e2:
            logging.warning("[%s] property cache fallback: %s", PLUGIN_NAME, _e2)
    return False


def renumber_constraints(context, old_to_new):
    """Give the host's 3D constraints the new atom numbers.

    The host stores them by atom number and does not follow an edit made here.
    Constraints on a deleted atom are dropped; returns how many.
    """
    manager = getattr(context.get_main_window(), "edit_3d_manager", None)
    constraints = getattr(manager, "constraints_3d", None)
    if not isinstance(constraints, list) or not constraints:
        return 0
    kept = [
        [kind, [old_to_new[i] for i in atoms], *rest]
        for kind, atoms, *rest in constraints
        if all(i in old_to_new for i in atoms)
    ]
    manager.constraints_3d = kept
    return len(constraints) - len(kept)


def constraints_note(dropped):
    """Text for the status message about dropped constraints."""
    return f" {dropped} 3D constraint(s) on deleted atoms removed." if dropped else ""


def numbers_after_removal(num_atoms, removed):
    """{old index: new index} of the atoms left when *removed* are deleted."""
    gone = set(removed)
    left = [i for i in range(num_atoms) if i not in gone]
    return {old: new for new, old in enumerate(left)}


# Atomic numbers of the non-metals and metalloids
_NON_METALS = frozenset(
    (1, 2, *range(5, 11), *range(14, 19), *range(32, 37), *range(51, 55), 85, 86)
)


def valence_without_metals(atom):
    """Sum of bond orders, without the bonds to metals.

    The O of coordinated water has a metal-oxygen bond besides its two O-H
    bonds; counted as valence, it made one H look like one too many.
    """
    total = sum(
        bond.GetBondTypeAsDouble()
        for bond in atom.GetBonds()
        if bond.GetOtherAtom(atom).GetAtomicNum() in _NON_METALS
        or atom.GetAtomicNum() not in _NON_METALS
    )
    return round(total)


def displayed_symbol(atom):
    """Label of an atom in the table: its stored label, or the element symbol."""
    for name in ("custom_symbol", "dummyLabel"):
        if atom.HasProp(name):
            return atom.GetProp(name)
    # The host keeps the label of a ghost row ("Bq", "H:") in this property.
    if atom.GetSymbol() == "*" and atom.HasProp("xyz_original_symbol"):
        return atom.GetProp("xyz_original_symbol")
    return atom.GetSymbol()


def update_stored_charge(new_mol, old_mol):
    """Change the total charge of a loaded XYZ by the charge that came or went.

    The formal charges alone can miss it: they are all 0 if the file was loaded
    without bond orders.
    """
    if new_mol.HasProp("_xyz_charge"):
        change = Chem.GetFormalCharge(new_mol) - Chem.GetFormalCharge(old_mol)
        new_mol.SetIntProp("_xyz_charge", new_mol.GetIntProp("_xyz_charge") + change)


# Added to the status message when sanitize_or_clear_aromaticity had to fall back.
_CHECK_BONDING = " RDKit does not accept the bonding: check bonds and hydrogens."


class _ClickFilter(QObject):
    """Qt event filter: detects non-drag left clicks on the 3D plotter widget."""

    def __init__(self, callback, parent=None):
        super().__init__(parent)
        self._callback = callback
        self._press_pos = None

    def eventFilter(self, obj, event):
        t = event.type()
        if t == QEvent.Type.MouseButtonPress:
            if event.button() == Qt.MouseButton.LeftButton:
                self._press_pos = event.position().toPoint()
        elif t == QEvent.Type.MouseButtonRelease:
            if (
                event.button() == Qt.MouseButton.LeftButton
                and self._press_pos is not None
            ):
                rel = event.position().toPoint()
                dx = rel.x() - self._press_pos.x()
                dy = rel.y() - self._press_pos.y()
                if dx * dx + dy * dy <= 25:  # ≤5 px → click, not drag
                    self._callback(rel.x(), rel.y(), obj, event.modifiers())
                self._press_pos = None
        return False  # never consume — camera interaction still works


class XYZEditorWindow(QWidget):
    """
    Namespaced window for editing XYZ coordinates and symbols.
    Refactored for MoleditPy V3.0 API.
    """

    def __init__(self, context):
        super().__init__(parent=context.get_main_window())
        self.setWindowFlags(Qt.WindowType.Window)
        self.context = context
        self.setWindowTitle("XYZ Editor")
        self.resize(600, 400)
        self._click_filter = None
        self._original_style = None
        self.init_ui()

        # Register window for V3 lifecycle management
        self.context.register_window("main_panel", self)
        self.last_seen_signature = None
        self.load_molecule()

        # Auto-update mechanism
        self.update_timer = QTimer(self)
        self.update_timer.timeout.connect(self.check_molecule_update)
        self.update_timer.start(500)  # Check every 500ms

        # Install click-detection filter on 3D plotter
        self._enable_plotter_picking()

    def init_ui(self):
        layout = QVBoxLayout(self)

        # Table
        self.table = QTableWidget()
        self.table.setColumnCount(5)
        self.table.setHorizontalHeaderLabels(["Index", "Symbol", "X", "Y", "Z"])
        self.table.horizontalHeader().setSectionResizeMode(
            QHeaderView.ResizeMode.Stretch
        )
        self.table.itemChanged.connect(self.on_item_changed)
        self.table.itemSelectionChanged.connect(self.highlight_selected_atoms)

        # UI Styling to prevent overlap issues
        self.table.setStyleSheet("""
            QTableWidget {
                background-color: white;
                color: black;
                gridline-color: #d0d0d0;
            }
            QHeaderView::section {
                background-color: #f0f0f0;
                padding: 4px;
                border: 1px solid #d0d0d0;
            }
            QLineEdit {
                background-color: white;
                color: black;
                selection-background-color: #0078d7;
            }
        """)
        layout.addWidget(self.table)

        # Buttons
        btn_layout = QHBoxLayout()

        self.apply_btn = QPushButton("Apply to View")
        self.apply_btn.clicked.connect(self.apply_changes)
        btn_layout.addWidget(self.apply_btn)

        self.save_btn = QPushButton("Save as XYZ...")
        self.save_btn.clicked.connect(self.save_as_xyz)
        btn_layout.addWidget(self.save_btn)

        layout.addLayout(btn_layout)

        # Table-only actions (staged; committed by Apply)
        edit_layout = QHBoxLayout()
        edit_layout.addWidget(QLabel("Table:"))

        self.add_btn = QPushButton("Add Atom")
        self.add_btn.clicked.connect(self.add_atom_row)
        edit_layout.addWidget(self.add_btn)

        self.remove_btn = QPushButton("Remove Selected")
        self.remove_btn.setToolTip(
            "Remove rows from the table only (press Apply to commit)"
        )
        self.remove_btn.clicked.connect(self.remove_selected_rows)
        edit_layout.addWidget(self.remove_btn)

        self.copy_btn = QPushButton("Copy to Clipboard")
        self.copy_btn.clicked.connect(self.copy_to_clipboard)
        edit_layout.addWidget(self.copy_btn)

        self.unselect_btn = QPushButton("Unselect")
        self.unselect_btn.clicked.connect(self.unselect_all)
        edit_layout.addWidget(self.unselect_btn)

        edit_layout.addStretch()
        layout.addLayout(edit_layout)

        # Immediate molecule actions (no Apply needed)
        mol_layout = QHBoxLayout()
        mol_layout.addWidget(QLabel("Molecule:"))

        self.add_h_btn = QPushButton("Adjust H")
        self.add_h_btn.setToolTip(
            "Add missing and remove excess hydrogens (with 3D coordinates) "
            "on the selected atoms, or the whole molecule if nothing is selected"
        )
        self.add_h_btn.clicked.connect(self.adjust_hydrogens)
        mol_layout.addWidget(self.add_h_btn)

        self.delete_btn = QPushButton("Delete Atoms")
        self.delete_btn.setToolTip(
            "Delete selected atoms from the molecule immediately"
        )
        self.delete_btn.clicked.connect(self.delete_selected_atoms)
        mol_layout.addWidget(self.delete_btn)

        mol_layout.addStretch()
        layout.addLayout(mol_layout)

        select_layout = QHBoxLayout()
        self.whole_mol_cb = QCheckBox("Select whole molecule on 3D click")
        self.whole_mol_cb.setToolTip(
            "Clicking an atom in the 3D view selects its entire connected fragment. "
            "Hold Ctrl to add/remove fragments or atoms from the selection."
        )
        select_layout.addWidget(self.whole_mol_cb)

        self.box_select_btn = QPushButton("Box Selection: OFF")
        self.box_select_btn.setCheckable(True)
        self.box_select_btn.setToolTip(
            "Drag a rectangle in the 3D view to select every atom inside it. "
            "The selection is replaced unless Ctrl is held, which adds to it. "
            "Camera rotation is disabled while this mode is on."
        )
        self.box_select_btn.toggled.connect(self.toggle_box_selection)
        select_layout.addWidget(self.box_select_btn)

        select_layout.addStretch()
        layout.addLayout(select_layout)

        dup_layout = QHBoxLayout()
        self.duplicate_btn = QPushButton("Duplicate")
        self.duplicate_btn.setToolTip(
            "Duplicate the selected atoms (whole molecule if nothing is selected), "
            "offset by the values on the right"
        )
        self.duplicate_btn.clicked.connect(self.duplicate_atoms)
        dup_layout.addWidget(self.duplicate_btn)
        dup_layout.addWidget(QLabel("Offset:"))
        self.dup_offset = []
        for axis in ("X", "Y", "Z"):
            spin = QDoubleSpinBox()
            spin.setRange(-1000.0, 1000.0)
            spin.setDecimals(3)
            spin.setSingleStep(0.5)
            spin.setValue(1.0)
            spin.setPrefix(f"{axis}: ")
            dup_layout.addWidget(spin)
            self.dup_offset.append(spin)
        dup_layout.addStretch()
        layout.addLayout(dup_layout)

        self._del_shortcut = QShortcut(QKeySequence(Qt.Key.Key_Delete), self.table)
        self._del_shortcut.setContext(Qt.ShortcutContext.WidgetShortcut)
        self._del_shortcut.activated.connect(self.remove_selected_rows)

    def _enable_plotter_picking(self):
        """Install Qt event filter on the 3D plotter interactor widget for atom click detection."""
        try:
            plotter = self.context.plotter
            if plotter is None:
                return
            interactor = getattr(plotter, "interactor", None)
            if interactor is None:
                return
            self._click_filter = _ClickFilter(self._on_plotter_click, parent=self)
            interactor.installEventFilter(self._click_filter)
        except (RuntimeError, AttributeError, KeyError, ValueError) as _e:
            logging.warning("[xyz_editor.py:_enable_plotter_picking] silenced: %s", _e)

    def _disable_plotter_picking(self):
        """Remove the event filter from the 3D plotter interactor widget."""
        try:
            plotter = self.context.plotter
            interactor = getattr(plotter, "interactor", None) if plotter else None
            if interactor and self._click_filter:
                interactor.removeEventFilter(self._click_filter)
        except (RuntimeError, AttributeError, KeyError, ValueError) as _e:
            logging.warning("[xyz_editor.py:_disable_plotter_picking] silenced: %s", _e)
        self._click_filter = None

    def _on_plotter_click(self, x, y, widget, modifiers):
        """Called when a non-drag left click is detected on the 3D plotter interactor widget."""
        try:
            import vtk

            mw = self.context.get_main_window()
            v3d = getattr(mw, "view_3d_manager", None) if mw else None
            plotter = self.context.plotter
            if not v3d or not plotter:
                return

            # Convert Qt (top-left, logical pixels) → VTK (bottom-left, physical
            # pixels). Qt reports clicks in logical pixels while VTK's picker works
            # in physical device pixels; on HiDPI/Retina displays (notably macOS,
            # where devicePixelRatio == 2) they differ, so scale by the ratio.
            # Without this the pick lands at half the coordinates (toward the
            # bottom-left) and you have to click up and to the right of the atom to
            # hit it. On Windows/Linux the ratio is 1.0, so this is a no-op there.
            ratio = widget.devicePixelRatioF()
            px = x * ratio
            vtk_y = (widget.height() - y) * ratio

            picker = vtk.vtkCellPicker()
            picker.SetTolerance(0.005)
            picker.Pick(px, vtk_y, 0, plotter.renderer)
            picked_actor = picker.GetActor()

            atom_actor = getattr(v3d, "atom_actor", None)
            if picked_actor is None or picked_actor is not atom_actor:
                return

            # Find closest atom to pick position
            pick_pos = picker.GetPickPosition()
            mol = self.context.current_mol
            if not mol or not mol.GetNumConformers():
                return

            conf = mol.GetConformer()
            best_idx = -1
            best_dist = float("inf")
            for atom in mol.GetAtoms():
                idx = atom.GetIdx()
                pos = conf.GetAtomPosition(idx)
                dx = pos.x - pick_pos[0]
                dy = pos.y - pick_pos[1]
                dz = pos.z - pick_pos[2]
                dist = dx * dx + dy * dy + dz * dz
                if dist < best_dist:
                    best_dist = dist
                    best_idx = idx

            if best_idx < 0:
                return

            atom_indices = {best_idx}
            if self.whole_mol_cb.isChecked():
                atom_indices = self._fragment_atom_indices(mol, best_idx)

            row_map = self._atom_index_to_row_map()
            rows = {row_map[i] for i in atom_indices if i in row_map}
            if not rows:
                return
            target_row = row_map.get(best_idx, min(rows))

            ctrl_held = bool(modifiers & Qt.KeyboardModifier.ControlModifier)
            self._select_rows(rows, ctrl_held, target_row)
            self.table.scrollTo(self.table.model().index(target_row, 0))
            self.highlight_selected_atoms()
        except Exception as _e:
            logging.warning("[xyz_editor.py:223] silenced: %s", _e)

    def _fragment_atom_indices(self, mol, atom_idx):
        """Return the set of atom indices in the connected fragment containing atom_idx."""
        try:
            frags = Chem.GetMolFrags(mol, asMols=False, sanitizeFrags=False)
            for frag in frags:
                if atom_idx in frag:
                    return set(frag)
        except (RuntimeError, AttributeError, ValueError) as _e:
            logging.warning("[xyz_editor.py:_fragment_atom_indices] silenced: %s", _e)
        return {atom_idx}

    def _atom_index_to_row_map(self):
        """Map molecule atom indices (column 0) to table row numbers."""
        row_map = {}
        for row in range(self.table.rowCount()):
            item = self.table.item(row, 0)
            if item and item.text() not in ("", "+"):
                try:
                    row_map[int(item.text())] = row
                except ValueError as _e:
                    logging.warning(
                        "[xyz_editor.py:_atom_index_to_row_map] silenced: %s", _e
                    )
        return row_map

    def _select_rows(self, rows, ctrl_held, anchor_row):
        """Select the given table rows. Without Ctrl the selection is replaced;
        with Ctrl the rows are added, or removed if the anchor row was already selected."""
        model = self.table.model()
        sm = self.table.selectionModel()
        last_col = self.table.columnCount() - 1
        selection = QItemSelection()
        for r in sorted(rows):
            selection.select(model.index(r, 0), model.index(r, last_col))

        if ctrl_held:
            anchor_selected = anchor_row in {
                i.row() for i in self.table.selectedIndexes()
            }
            flag = (
                QItemSelectionModel.SelectionFlag.Deselect
                if anchor_selected
                else QItemSelectionModel.SelectionFlag.Select
            )
        else:
            flag = QItemSelectionModel.SelectionFlag.ClearAndSelect

        self.table.blockSignals(True)
        sm.select(selection, flag)
        self.table.blockSignals(False)

    def toggle_box_selection(self, checked):
        """Turn PyVista's rectangle picker on/off on the host 3D view."""
        plotter = self.context.plotter
        if plotter is None or getattr(plotter, "interactor", None) is None:
            if checked:
                self.box_select_btn.setChecked(False)
            return

        if checked:
            self.box_select_btn.setText("Box Selection: ON")
            if self._original_style is None:
                self._original_style = plotter.interactor.GetInteractorStyle()
            plotter.enable_rectangle_picking(
                callback=self._on_rectangle_picked,
                show_message=False,
                start=True,
                color="red",
            )
        else:
            self.box_select_btn.setText("Box Selection: OFF")
            try:
                plotter.disable_picking()
            except (RuntimeError, AttributeError, TypeError) as _e:
                logging.warning("[xyz_editor.py:toggle_box_selection] silenced: %s", _e)
            if self._original_style is not None:
                # Restore through pyvista's own bookkeeping so its later
                # update_style() re-asserts this style instead of RubberBandPick.
                try:
                    plotter.iren.style = self._original_style
                except (RuntimeError, AttributeError, TypeError):
                    plotter.interactor.SetInteractorStyle(self._original_style)
                self._original_style = None

    def _on_rectangle_picked(self, selection):
        """Select every atom whose projected position falls inside the dragged box."""
        try:
            viewport = getattr(selection, "viewport", None)
            if viewport is None:
                return
            x0, y0, x1, y1 = viewport
            x_min, x_max = min(x0, x1), max(x0, x1)
            y_min, y_max = min(y0, y1), max(y0, y1)

            # A near-zero drag is a click, not a box — clear instead of selecting all.
            if abs(x_max - x_min) < 15 and abs(y_max - y_min) < 15:
                self.unselect_all()
                self.highlight_selected_atoms()
                return

            plotter = self.context.plotter
            mol = self.context.current_mol
            if plotter is None or not mol or not mol.GetNumConformers():
                return
            renderer = plotter.renderer
            conf = mol.GetConformer()

            hits = set()
            for atom in mol.GetAtoms():
                idx = atom.GetIdx()
                pos = conf.GetAtomPosition(idx)
                renderer.SetWorldPoint(float(pos.x), float(pos.y), float(pos.z), 1.0)
                renderer.WorldToDisplay()
                dx, dy = renderer.GetDisplayPoint()[:2]
                if x_min <= dx <= x_max and y_min <= dy <= y_max:
                    hits.add(idx)

            if not hits:
                return
            if self.whole_mol_cb.isChecked():
                expanded = set()
                for idx in hits:
                    expanded |= self._fragment_atom_indices(mol, idx)
                hits = expanded

            row_map = self._atom_index_to_row_map()
            rows = {row_map[i] for i in hits if i in row_map}
            if not rows:
                return

            ctrl_held = bool(
                QApplication.keyboardModifiers() & Qt.KeyboardModifier.ControlModifier
            )
            model = self.table.model()
            sm = self.table.selectionModel()
            last_col = self.table.columnCount() - 1
            sel = QItemSelection()
            for r in sorted(rows):
                sel.select(model.index(r, 0), model.index(r, last_col))
            # _select_rows() would *deselect* on Ctrl when the anchor is already
            # selected; a box drag should only ever add.
            flag = (
                QItemSelectionModel.SelectionFlag.Select
                if ctrl_held
                else QItemSelectionModel.SelectionFlag.ClearAndSelect
            )
            self.table.blockSignals(True)
            sm.select(sel, flag)
            self.table.blockSignals(False)

            self.table.scrollTo(model.index(min(rows), 0))
            self.highlight_selected_atoms()
        except Exception as _e:
            logging.warning("[xyz_editor.py:_on_rectangle_picked] silenced: %s", _e)

    def closeEvent(self, event):
        try:
            if self.update_timer.isActive():
                self.update_timer.stop()
        except Exception as _e:
            logging.warning("[xyz_editor.py:closeEvent] stop timer silenced: %s", _e)
        # Leaving box mode on would strand the host view in RubberBandPick,
        # with camera rotation dead after the editor is gone.
        if self.box_select_btn.isChecked():
            self.box_select_btn.setChecked(False)
        self._disable_plotter_picking()
        plotter = self.context.plotter
        if plotter:
            plotter.remove_actor("xyz_selection")
            plotter.render()
        super().closeEvent(event)
        # Unregister so the next open builds a fresh window that reinstalls the
        # plotter click filter; reusing the closed one left 3D atoms unclickable.
        self.context.register_window("main_panel", None)

    def get_mol_signature(self, mol):
        if not mol:
            return None
        try:
            # Create a lightweight signature to detect changes
            # 1. Object Identity (primary check for new files)
            # 2. Number of Atoms/Bonds (check for structure changes)
            # 3. First atom position (check for movement/conformer updates)

            sig = [id(mol), mol.GetNumAtoms(), mol.GetNumBonds()]

            if mol.GetNumAtoms() > 0:
                conf = mol.GetConformer()
                # Use a robust signature: hash of all coordinates (rounded to 4 decimals)
                # to detect any change in any atom without cancellation issues.
                pos_array = conf.GetPositions()
                coord_hash = hash(np.round(pos_array, 4).tobytes())
                sig.append(coord_hash)

            return tuple(sig)
        except (RuntimeError, AttributeError, IndexError, TypeError, ValueError):
            return None

    def check_molecule_update(self):
        try:
            current_mol = self.context.current_molecule
            current_sig = self.get_mol_signature(current_mol)

            if current_sig != self.last_seen_signature:
                self.load_molecule()
        except Exception as _e:
            logging.warning("[xyz_editor.py:264] silenced: %s", _e)

    def load_molecule(self):
        self.table.blockSignals(True)
        self.table.setRowCount(0)

        mol = self.context.current_molecule
        self.last_seen_signature = self.get_mol_signature(mol)

        if not mol:
            self.table.blockSignals(False)
            return

        conf = mol.GetConformer()
        for atom in mol.GetAtoms():
            idx = atom.GetIdx()
            pos = conf.GetAtomPosition(idx)

            # Atomic Symbol handling
            symbol = displayed_symbol(atom)

            # Note: We no longer map '*' to 'X' here to allow asterisks as requested.
            # RDKit dummy atoms default to '*' symbol.

            self._add_row(idx, symbol, pos.x, pos.y, pos.z)

        self.table.blockSignals(False)

    def _add_row(self, idx, symbol, x, y, z):
        row = self.table.rowCount()
        self.table.insertRow(row)

        # Index (Read-only for existing, Placeholder for new)
        idx_str = str(idx) if idx is not None else "+"
        item_idx = QTableWidgetItem(idx_str)
        item_idx.setFlags(item_idx.flags() & ~Qt.ItemFlag.ItemIsEditable)
        self.table.setItem(row, 0, item_idx)

        # Symbol
        self.table.setItem(row, 1, QTableWidgetItem(symbol))

        # Coordinates
        self.table.setItem(row, 2, QTableWidgetItem(f"{x:.5f}"))
        self.table.setItem(row, 3, QTableWidgetItem(f"{y:.5f}"))
        self.table.setItem(row, 4, QTableWidgetItem(f"{z:.5f}"))

    def add_atom_row(self):
        # Add a new row with default values
        self._add_row(None, "C", 0.0, 0.0, 0.0)
        self.table.scrollToBottom()

    def remove_selected_rows(self):
        rows = sorted(
            set(index.row() for index in self.table.selectedIndexes()), reverse=True
        )
        if not rows:
            return
        # Batch removal: per-row removeRow() fires itemSelectionChanged each
        # time (glyph rebuild + 3D render per row) and repaints per row —
        # O(n) renders made deleting many atoms crawl.
        self.table.blockSignals(True)
        self.table.setUpdatesEnabled(False)
        try:
            model = self.table.model()
            end = start = rows[0]
            for r in rows[1:]:
                if r == start - 1:
                    start = r
                else:
                    model.removeRows(start, end - start + 1)
                    end = start = r
            model.removeRows(start, end - start + 1)
        finally:
            self.table.setUpdatesEnabled(True)
            self.table.blockSignals(False)
        self.highlight_selected_atoms()

    def delete_selected_atoms(self):
        """Remove the selected rows and immediately apply the result to the molecule."""
        rows = set(index.row() for index in self.table.selectedIndexes())
        if not rows:
            self.context.show_status_message("No atoms selected to delete.")
            return
        self.remove_selected_rows()
        self.apply_changes()

    def _selected_atom_indices(self):
        """Atom indices (column 0) of the selected rows; unapplied '+' rows are skipped."""
        indices = set()
        for row in set(index.row() for index in self.table.selectedIndexes()):
            item = self.table.item(row, 0)
            if item and item.text() not in ("", "+"):
                try:
                    indices.add(int(item.text()))
                except ValueError as _e:
                    logging.warning(
                        "[xyz_editor.py:_selected_atom_indices] silenced: %s", _e
                    )
        return indices

    def duplicate_atoms(self):
        """Duplicate the selected atoms (or the whole molecule if nothing is
        selected) with the configured coordinate offset, preserving bonds
        between duplicated atoms. The new copy is left selected."""
        mol = self.context.current_molecule
        if not mol or not mol.GetNumAtoms() or not mol.GetNumConformers():
            self.context.show_status_message("No molecule to duplicate.")
            return

        had_selection = bool(self.table.selectedIndexes())
        sel = self._selected_atom_indices()
        if had_selection and not sel:
            self.context.show_status_message(
                "Selected rows are not applied yet — press Apply first."
            )
            return
        if not sel:
            sel = set(range(mol.GetNumAtoms()))
        dx, dy, dz = (spin.value() for spin in self.dup_offset)

        try:
            mol = kekulized_copy(mol)
            rw = Chem.RWMol(mol)
            src_conf = mol.GetConformer()
            mapping = {}
            for idx in sorted(sel):
                src = mol.GetAtomWithIdx(idx)
                atom = Chem.Atom(src.GetAtomicNum())
                atom.SetFormalCharge(src.GetFormalCharge())
                atom.SetNoImplicit(src.GetNoImplicit())
                atom.SetIsAromatic(src.GetIsAromatic())
                atom.SetNumRadicalElectrons(src.GetNumRadicalElectrons())
                for name in ("custom_symbol", "dummyLabel", "xyz_original_symbol"):
                    if src.HasProp(name):
                        atom.SetProp(name, src.GetProp(name))
                mapping[idx] = rw.AddAtom(atom)

            conf = rw.GetConformer()
            for idx, new_idx in mapping.items():
                pos = src_conf.GetAtomPosition(idx)
                conf.SetAtomPosition(
                    new_idx, Point3D(pos.x + dx, pos.y + dy, pos.z + dz)
                )

            for bond in mol.GetBonds():
                b = bond.GetBeginAtomIdx()
                e = bond.GetEndAtomIdx()
                if b in mapping and e in mapping:
                    rw.AddBond(mapping[b], mapping[e], bond.GetBondType())

            clean = sanitize_or_clear_aromaticity(rw)
            update_stored_charge(rw, mol)

            self.context.current_molecule = rw.GetMol()
            self.context.push_undo_checkpoint()
            self.last_seen_signature = self.get_mol_signature(
                self.context.current_molecule
            )
            refresh = getattr(self.context, "refresh_3d_view", None)
            if callable(refresh):
                refresh()
            else:
                self.context.reset_3d_camera()
            self.load_molecule()

            row_map = self._atom_index_to_row_map()
            new_rows = {row_map[i] for i in mapping.values() if i in row_map}
            if new_rows:
                self._select_rows(new_rows, False, min(new_rows))
                self.highlight_selected_atoms()

            self.context.show_status_message(
                f"Duplicated {len(mapping)} atom(s)." + ("" if clean else _CHECK_BONDING)
            )
        except Exception as e:
            QMessageBox.critical(self, "Error", f"Failed to duplicate: {str(e)}")

    def _excess_hydrogen_indices(self, mol, scope):
        """Indices of terminal H atoms whose removal brings over-valent heavy
        atoms in scope back to their allowed valence (default valence,
        charge-adjusted for N/P/O/S)."""
        pt = Chem.GetPeriodicTable()
        to_remove = set()
        for atom in mol.GetAtoms():
            num = atom.GetAtomicNum()
            if num <= 1 or atom.GetIdx() not in scope:
                continue
            try:
                allowed = pt.GetDefaultValence(num)
            except Exception:
                continue
            if allowed <= 0:
                continue
            if num in (7, 8, 15, 16):
                allowed += atom.GetFormalCharge()
            valence = valence_without_metals(atom)
            excess = valence - allowed
            if excess <= 0:
                continue
            h_neighbors = [
                n.GetIdx()
                for n in atom.GetNeighbors()
                if n.GetAtomicNum() == 1 and n.GetDegree() == 1
            ]
            to_remove.update(h_neighbors[len(h_neighbors) - excess :])
        return sorted(to_remove)

    def adjust_hydrogens(self):
        """Make hydrogen counts consistent on the selected atoms (or the whole
        molecule): remove excess Hs from over-valent atoms, then add missing
        Hs with 3D coordinates."""
        mol = self.context.current_molecule
        if not mol or not mol.GetNumAtoms() or not mol.GetNumConformers():
            self.context.show_status_message("No molecule to adjust hydrogens on.")
            return

        had_selection = bool(self.table.selectedIndexes())
        sel = self._selected_atom_indices()
        if had_selection and not sel:
            self.context.show_status_message(
                "Selected rows are not applied yet — press Apply first."
            )
            return
        scope = sel if sel else set(range(mol.GetNumAtoms()))

        try:
            rw = Chem.RWMol(kekulized_copy(mol))
            rw.UpdatePropertyCache(strict=False)

            removed = sorted(
                set(self._excess_hydrogen_indices(rw, scope))
                | set(detached_hydrogen_indices(rw, scope))
            )
            for idx in sorted(removed, reverse=True):
                rw.RemoveAtom(idx)
            if removed:
                # surviving atoms shift down past each removed index
                scope = {
                    i - sum(1 for r in removed if r < i)
                    for i in scope
                    if i not in removed
                }

            reopen_hydrogen_valence(rw, scope)
            clean = sanitize_or_clear_aromaticity(rw)

            kwargs = {"addCoords": True}
            if sel:
                kwargs["onlyOnAtoms"] = sorted(scope)
            new_mol = Chem.AddHs(rw, **kwargs)

            added = new_mol.GetNumAtoms() - (mol.GetNumAtoms() - len(removed))
            if added <= 0 and not removed:
                self.context.show_status_message("Hydrogens are already consistent.")
                return

            dropped = renumber_constraints(
                self.context, numbers_after_removal(mol.GetNumAtoms(), removed)
            )
            self.context.current_molecule = new_mol
            self.context.push_undo_checkpoint()
            self.last_seen_signature = self.get_mol_signature(
                self.context.current_molecule
            )
            refresh = getattr(self.context, "refresh_3d_view", None)
            if callable(refresh):
                refresh()
            else:
                self.context.reset_3d_camera()
            self.load_molecule()
            self.context.show_status_message(
                f"Hydrogens adjusted: +{max(added, 0)}, -{len(removed)}."
                + constraints_note(dropped)
                + ("" if clean else _CHECK_BONDING)
            )
        except Exception as e:
            QMessageBox.critical(self, "Error", f"Failed to adjust hydrogens: {str(e)}")

    def unselect_all(self):
        self.table.clearSelection()

    def copy_to_clipboard(self):
        lines = self._generate_xyz_content()
        clipboard_text = "\n".join(lines)
        from PySide6.QtGui import QGuiApplication

        clipboard = QGuiApplication.clipboard()
        clipboard.setText(clipboard_text)
        self.context.show_status_message("XYZ data copied to clipboard.")

    def save_as_xyz(self):
        file_path, _ = QFileDialog.getSaveFileName(
            self, "Save XYZ File", "", "XYZ Files (*.xyz);;All Files (*)"
        )
        if not file_path:
            return

        if not file_path.lower().endswith(".xyz"):
            file_path += ".xyz"

        try:
            lines = self._generate_xyz_content()
            with open(file_path, "w", encoding="utf-8") as f:
                f.write("\n".join(lines))
            self.context.show_status_message(f"XYZ saved to {file_path}")
        except (OSError, ValueError) as e:
            QMessageBox.critical(self, "Error", f"Failed to save XYZ: {str(e)}")

    def _generate_xyz_content(self):
        lines = []
        atom_count = self.table.rowCount()
        lines.append(str(atom_count))
        lines.append("Generated by MoleditPy XYZ Editor")

        for row in range(atom_count):
            symbol = self.table.item(row, 1).text().strip()
            x = self.table.item(row, 2).text()
            y = self.table.item(row, 3).text()
            z = self.table.item(row, 4).text()
            lines.append(f"{symbol:<4} {x:>12} {y:>12} {z:>12}")
        return lines

    def highlight_selected_atoms(self):
        # Identify selected rows
        rows = set(index.row() for index in self.table.selectedIndexes())

        if not rows:
            plotter = self.context.plotter
            if plotter:
                try:
                    cam = plotter.camera_position
                except (AttributeError, RuntimeError, TypeError):
                    cam = None
                plotter.remove_actor("xyz_selection")
                if cam is not None:
                    try:
                        plotter.camera_position = cam
                    except (AttributeError, RuntimeError, TypeError):
                        pass
                plotter.render()
            return

        points = []
        radii = []
        pt = Chem.GetPeriodicTable()

        for row in rows:
            # Try to get coordinates from table (handles new/edited atoms)
            try:
                symbol = self.table.item(row, 1).text().strip()
                x = float(self.table.item(row, 2).text())
                y = float(self.table.item(row, 3).text())
                z = float(self.table.item(row, 4).text())
                points.append([x, y, z])

                # Determine radius based on element
                try:
                    atomic_num = pt.GetAtomicNumber(symbol.capitalize())
                    # Scaling factor 1.2 * 0.3 as requested (Highlight Halo)
                    radius = pt.GetRvdw(atomic_num) * 1.2 * 0.3
                except RuntimeError:
                    # Ghost/Unknown -> Default size
                    radius = 1.5 * 0.3

                radii.append(radius)

            except ValueError:
                continue

        if not points:
            plotter = self.context.plotter
            if plotter:
                try:
                    cam = plotter.camera_position
                except (AttributeError, RuntimeError, TypeError):
                    cam = None
                plotter.remove_actor("xyz_selection")
                if cam is not None:
                    try:
                        plotter.camera_position = cam
                    except (AttributeError, RuntimeError, TypeError):
                        pass
                plotter.render()
            return

        # Create polydata for points
        poly = pv.PolyData(points)
        poly["radii"] = radii  # Add scalar array

        # Add spheres at these points, scaled by radius
        # orient=False added to suppress PyVista UserWarning (No vector-like data to use for orient)
        spheres = poly.glyph(geom=pv.Sphere(radius=1.0), scale="radii", orient=False)

        plotter = self.context.plotter
        if plotter:
            try:
                cam = plotter.camera_position
            except (AttributeError, RuntimeError, TypeError):
                cam = None
            plotter.add_mesh(
                spheres,
                name="xyz_selection",
                color="yellow",
                opacity=0.5,
                pickable=False,
                reset_camera=False,
            )
            if cam is not None:
                try:
                    plotter.camera_position = cam
                except (AttributeError, RuntimeError, TypeError):
                    pass
            plotter.render()

    def on_item_changed(self, item):
        # Update highlight if the row is selected to show live movement
        if item.row() in set(index.row() for index in self.table.selectedIndexes()):
            self.highlight_selected_atoms()

    def apply_changes(self):
        # self.context.push_undo_checkpoint() # MOVED TO END
        mol = self.context.current_molecule

        # We need to rebuild the molecule based on the table content
        # Because rows might have been deleted or added/reordered

        new_rw_mol = Chem.RWMol()
        if mol:
            _copy_properties(mol, new_rw_mol)
            mol = kekulized_copy(mol)
        # Store coords to set AFTER adding all atoms (requires sizing conformer)
        atom_coords = []

        # Map old_idx -> new_idx to reconstruct bonds if possible
        old_to_new_map = {}

        table_rows = self.table.rowCount()

        try:
            for row in range(table_rows):
                # Parse inputs
                symbol = self.table.item(row, 1).text().strip()
                try:
                    x = float(self.table.item(row, 2).text())
                    y = float(self.table.item(row, 3).text())
                    z = float(self.table.item(row, 4).text())
                except ValueError:
                    # Don't show error while typing, just abort update
                    return

                if not all(math.isfinite(v) for v in (x, y, z)):
                    self.context.show_status_message("Coordinates must be finite.")
                    return

                # Create Atom
                try:
                    pt = Chem.GetPeriodicTable()
                    # 1. Selection logic: Strict Case matching for Element Identification
                    # We only treat it as a real element if the casing is perfect (C, Ag, He).
                    at_num = -1
                    try:
                        potential_num = pt.GetAtomicNumber(symbol)
                        if pt.GetElementSymbol(potential_num) == symbol:
                            at_num = potential_num
                    except (RuntimeError, AttributeError, ValueError) as _e:
                        logging.warning("[xyz_editor.py:484] silenced: %s", _e)

                    if at_num > 0:
                        atom = Chem.Atom(at_num)
                        # No custom_symbol needed if it matches canonical perfectly
                    else:
                        # 2. Try Prefix Match (Strict Case) for things like "Ag*"
                        found_atomic_num = 0
                        for i in range(len(symbol), 0, -1):
                            prefix = symbol[:i]
                            try:
                                p_num = pt.GetAtomicNumber(prefix)
                                if pt.GetElementSymbol(p_num) == prefix:
                                    # NEW LOGIC: If we found a prefix match, ensure the next character
                                    # is NOT an alphabet (which would imply it's part of a longer
                                    # unidentified symbol like 'Bq' or 'Calpha')
                                    if i < len(symbol) and symbol[i].isalpha():
                                        continue

                                    found_atomic_num = p_num
                                    break
                            except (
                                RuntimeError,
                                AttributeError,
                                IndexError,
                                ValueError,
                            ):
                                continue

                        # Create atom (defaults to dummy 0 if no prefix found)
                        atom = Chem.Atom(found_atomic_num)
                        # Store the EXACT string (c, ag, Ag*, etc.)
                        atom.SetProp("custom_symbol", symbol)
                except Exception as e:
                    logging.warning("Error creating atom for row %s: %s", row, e)
                    # Fallback to Carbon if something goes wrong
                    atom = Chem.Atom(6)

                idx_text = self.table.item(row, 0).text()
                if mol and idx_text != '+':
                    old_idx = int(idx_text)
                    if old_idx < 0 or old_idx >= mol.GetNumAtoms():
                        raise ValueError('Atom indices changed; reload the molecule.')
                    original = Chem.Atom(mol.GetAtomWithIdx(old_idx))
                    if symbol == displayed_symbol(original):
                        # Label not edited: "H:" of a ghost row stays a ghost
                        if symbol != original.GetSymbol():
                            original.SetProp('custom_symbol', symbol)
                    else:
                        original.SetAtomicNum(atom.GetAtomicNum())
                        for name in ('custom_symbol', 'dummyLabel', 'xyz_original_symbol'):
                            if original.HasProp(name):
                                original.ClearProp(name)
                        if atom.HasProp('custom_symbol'):
                            original.SetProp('custom_symbol', symbol)
                    atom = original
                new_idx = new_rw_mol.AddAtom(atom)
                atom_coords.append(Point3D(x, y, z))

                # Track Index Mapping
                idx_text = self.table.item(row, 0).text()
                if idx_text != "+":
                    old_idx = int(idx_text)
                    old_to_new_map[old_idx] = new_idx

            # Now create conformer with correct size
            conf = Chem.Conformer(new_rw_mol.GetNumAtoms())
            for idx, pt in enumerate(atom_coords):
                conf.SetAtomPosition(idx, pt)

            # Re-add bonds if they exist between surviving atoms
            if mol:
                stereo_bonds = []
                for bond in mol.GetBonds():
                    b = bond.GetBeginAtomIdx()
                    e = bond.GetEndAtomIdx()
                    if b in old_to_new_map and e in old_to_new_map:
                        new_rw_mol.AddBond(
                            old_to_new_map[b], old_to_new_map[e], bond.GetBondType()
                        )
                        restored = new_rw_mol.GetBondBetweenAtoms(old_to_new_map[b], old_to_new_map[e])
                        _copy_properties(bond, restored)
                        restored.SetIsAromatic(bond.GetIsAromatic())
                        restored.SetIsConjugated(bond.GetIsConjugated())
                        restored.SetBondDir(bond.GetBondDir())
                        stereo_atoms = list(bond.GetStereoAtoms())
                        if len(stereo_atoms) == 2 and all(i in old_to_new_map for i in stereo_atoms):
                            stereo_bonds.append((restored.GetIdx(), stereo_atoms, bond.GetStereo()))
                # Only now: RDKit wants the bonds to both stereo atoms to exist
                for bond_idx, stereo_atoms, stereo in stereo_bonds:
                    restored = new_rw_mol.GetBondWithIdx(bond_idx)
                    restored.SetStereoAtoms(*(old_to_new_map[i] for i in stereo_atoms))
                    restored.SetStereo(stereo)

            # Add Conformer
            new_rw_mol.AddConformer(conf)

            # Commit changes
            # self.mw.edit_actions_manager.push_undo_state()  # MOVED TO START
            clean = sanitize_or_clear_aromaticity(new_rw_mol)
            dropped = 0
            if mol and (len(old_to_new_map), table_rows) != (mol.GetNumAtoms(),) * 2:
                update_stored_charge(new_rw_mol, mol)
                dropped = renumber_constraints(self.context, old_to_new_map)
            self.context.current_molecule = new_rw_mol.GetMol()
            self.context.push_undo_checkpoint()
            self.last_seen_signature = self.get_mol_signature(
                self.context.current_molecule
            )

            # Refresh visualization without moving the camera
            refresh = getattr(self.context, "refresh_3d_view", None)
            if callable(refresh):
                refresh()
            else:
                self.context.reset_3d_camera()

            # Reload table to get clean indices and ensure properties stuck
            self.load_molecule()

            self.context.show_status_message(
                "XYZ changes applied."
                + constraints_note(dropped)
                + ("" if clean else _CHECK_BONDING)
            )

        except Exception as e:
            QMessageBox.critical(self, "Error", f"Failed to apply changes: {str(e)}")


def initialize(context):
    """MoleditPy Plugin Entry Point (V3.0)"""
    global PLUGIN_CONTEXT
    PLUGIN_CONTEXT = context

    def show_editor():
        win = context.get_window("main_panel")
        if win:
            win.show()
            win.raise_()
            win.activateWindow()
            win.load_molecule()
            return

        win = XYZEditorWindow(context)
        win.show()

    context.add_menu_action("3D Edit/XYZ Editor...", show_editor)

    # Persistence Handling
    def save_plugin_state():
        mol = context.current_molecule
        if not mol:
            return {}
        labels = {
            a.GetIdx(): a.GetProp("custom_symbol")
            for a in mol.GetAtoms()
            if a.HasProp("custom_symbol")
        }
        return {"custom_labels": labels}

    def _apply_custom_labels(labels):
        """Set the stored custom_symbol props on the current molecule and
        refresh any open editor window. Custom atom props do not survive the
        host's molecule pickle, which is why they are persisted separately."""
        mol = context.current_molecule
        if not mol:
            return
        applied = False
        for idx, lbl in labels.items():
            try:
                mol.GetAtomWithIdx(int(idx)).SetProp("custom_symbol", lbl)
                applied = True
            except Exception as _e:  # noqa: BLE001 - one bad label must not stop the rest
                logging.warning("[xyz_editor.py:_apply_custom_labels] silenced: %s", _e)
        if not applied:
            return
        context.current_molecule = mol
        win = context.get_window("main_panel")
        if win:
            win.load_molecule()

    def load_plugin_state(data):
        labels = data.get("custom_labels", {})
        if not isinstance(labels, dict):
            labels = {}
        if not labels:
            return
        # The host runs plugin load handlers BEFORE it restores the 3D molecule,
        # so context.current_molecule here is the pre-load molecule that is about
        # to be replaced — labels set now would be discarded, leaving plain
        # element symbols after a fresh launch. Apply once immediately (keeps the
        # synchronous unit tests working; QTimer is mocked there) and again on the
        # next event-loop turn, after the real molecule has been loaded.
        _apply_custom_labels(labels)
        try:
            QTimer.singleShot(0, lambda: _apply_custom_labels(labels))
        except Exception as _e:
            logging.warning("[xyz_editor.py:load_plugin_state] defer silenced: %s", _e)

    def on_document_reset():
        win = context.get_window("main_panel")
        if win:
            win.load_molecule()

    context.register_save_handler(save_plugin_state)
    context.register_load_handler(load_plugin_state)
    context.register_document_reset_handler(on_document_reset)


def run(mw):
    if hasattr(mw, "host"):
        mw = mw.host
    context = PLUGIN_CONTEXT
    if not context:
        return

    win = context.get_window("main_panel")
    if win is None:
        win = XYZEditorWindow(context)
    win.show()
    win.raise_()
    win.activateWindow()
