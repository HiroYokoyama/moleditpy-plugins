import os
import json
import logging
from PySide6.QtWidgets import (
    QDialog,
    QVBoxLayout,
    QCheckBox,
    QDialogButtonBox,
    QApplication,
)
from PySide6.QtCore import QTimer
from rdkit import Chem
from rdkit.Chem import AllChem

PLUGIN_NAME = "Structural Updater"
PLUGIN_VERSION = "2026.12.24.1"
PLUGIN_SUPPORTED_MOLEDITPY_VERSION = ">=5.0.0, <6.0.0"
PLUGIN_AUTHOR = "HiroYokoyama"
PLUGIN_DESCRIPTION = "Applies 2D structural changes to 3D conformation without full re-embedding."

# Global reference to hold the original methods to prevent GC and allow restoration
_ORIGINAL_METHODS = {}
_PLUGIN_INSTANCE = None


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


def stereo_differs(mol):
    """True if the 3D coordinates show another isomer than the 2D drawing.

    Compares R/S and E/Z where the drawing defines them.
    """
    drawn = Chem.Mol(mol)
    built = Chem.Mol(mol)
    Chem.AssignStereochemistry(drawn, cleanIt=True, force=True)
    Chem.AssignStereochemistryFrom3D(built)
    for atom in drawn.GetAtoms():
        if atom.HasProp("_CIPCode"):
            other = built.GetAtomWithIdx(atom.GetIdx())
            if (
                not other.HasProp("_CIPCode")
                or other.GetProp("_CIPCode") != atom.GetProp("_CIPCode")
            ):
                return True
    defined = (
        Chem.BondStereo.STEREOE,
        Chem.BondStereo.STEREOZ,
        Chem.BondStereo.STEREOCIS,
        Chem.BondStereo.STEREOTRANS,
    )
    return any(
        bond.GetStereo() in defined
        and built.GetBondWithIdx(bond.GetIdx()).GetStereo() != bond.GetStereo()
        for bond in drawn.GetBonds()
    )


def place_atoms(mol, coord_map):
    """Give *mol* one conformer with exactly the positions of *coord_map*."""
    conformer = Chem.Conformer(mol.GetNumAtoms())
    conformer.Set3D(True)
    for idx, position in coord_map.items():
        conformer.SetAtomPosition(idx, position)
    mol.RemoveAllConformers()
    mol.AddConformer(conformer, assignId=True)


def at_bond_distance(mol, begin, end, tolerance):
    """True if two atoms are within *tolerance* times the sum of their radii."""
    table = Chem.GetPeriodicTable()
    positions = mol.GetConformer()
    radii = sum(
        table.GetRcovalent(mol.GetAtomWithIdx(i).GetAtomicNum()) for i in (begin, end)
    )
    distance = positions.GetAtomPosition(begin).Distance(positions.GetAtomPosition(end))
    return distance <= tolerance * radii


def has_open_bond(mol, bonds, tolerance=1.3):
    """True if one of the *bonds* (atom pairs) is far longer than a bond."""
    return any(not at_bond_distance(mol, *pair, tolerance) for pair in bonds)


class SettingsDialog(QDialog):
    def __init__(self, parent=None, current_enabled=True):
        super().__init__(parent)
        self.setWindowTitle("Structural Updater Settings")
        self.enabled = current_enabled
        self.init_ui()

    def init_ui(self):
        layout = QVBoxLayout()

        self.chk_enable = QCheckBox("Enable Plugin")
        self.chk_enable.setChecked(self.enabled)
        layout.addWidget(self.chk_enable)

        btns = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel
        )
        btns.accepted.connect(self.accept)
        btns.rejected.connect(self.reject)
        layout.addWidget(btns)

        self.setLayout(layout)

    def accept(self):
        self.enabled = self.chk_enable.isChecked()
        super().accept()


class StructuralUpdaterPlugin:
    def __init__(self, context):
        self.context = context
        self.mw = context.get_main_window()
        # Single script: settings file is named after the script (e.g. script.json)
        # self.plugin_dir is not really needed if we just use __file__
        base_path = os.path.splitext(os.path.abspath(__file__))[0]
        self.settings_file = base_path + ".json"

        self.enabled = True

        # State to track if we are in "Apply Mode" vs "Convert Mode"
        self.apply_mode_active = False

        # Load settings
        self.load_settings()

        # Monkey patch MainWindow
        self.patch_mainwindow()

        # Add Menu Actions
        self.context.add_menu_action(
            "Settings/Structural Updater...", self.open_settings
        )

        # Auto-detection timer
        self.timer = QTimer(self.mw)
        self.timer.timeout.connect(self.check_state)
        self.timer.start(1000)  # Check every 1 second

    def check_state(self):
        if not self.enabled:
            return

        # Do not interfere if calculation is running (Halt button active)
        # # [DIRECT ACCESS] to button text
        if self.mw.init_manager.convert_button.text() == "Halt conversion":
            return

        # Check if 3D molecule exists and has original_atom_id props
        # # [DIRECT ACCESS] to current_mol proxy
        has_3d = False
        _mol_3d = self.context.current_molecule
        if _mol_3d and _mol_3d.GetNumAtoms() > 0:
            # Check for at least one original_atom_id
            for atom in _mol_3d.GetAtoms():
                if atom.HasProp("_original_atom_id"):
                    has_3d = True
                    break

        # Update mode logic
        if has_3d:
            if not self.apply_mode_active:
                self.apply_mode_active = True
                self.mw.init_manager.convert_button.setText("Apply 2D Changes to 3D")
        else:
            if self.apply_mode_active:
                self.apply_mode_active = False
                self.mw.init_manager.convert_button.setText("Convert 2D to 3D")

    def load_settings(self):
        try:
            if os.path.exists(self.settings_file):
                with open(self.settings_file, "r") as f:
                    data = json.load(f)
                    self.enabled = data.get("enabled", True)
            else:
                # Create default settings if file doesn't exist
                self.save_settings()
        except (OSError, TypeError, ValueError) as e:
            logging.warning("[%s] Error loading settings: %s", PLUGIN_NAME, e)

    def save_settings(self):
        try:
            data = {"enabled": self.enabled}
            with open(self.settings_file, "w") as f:
                json.dump(data, f)
        except (OSError, TypeError, ValueError) as e:
            logging.warning("[%s] Error saving settings: %s", PLUGIN_NAME, e)

    def open_settings(self):
        dlg = SettingsDialog(self.mw, self.enabled)
        if dlg.exec():
            self.enabled = dlg.enabled
            self.save_settings()

            # If disabled, restore original button text immediately
            if not self.enabled:
                self.mw.init_manager.convert_button.setText("Convert 2D to 3D")

            status = "Enabled" if self.enabled else "Disabled"
            # # [DIRECT ACCESS] via proxy
            self.context.show_status_message(f"Structural Updater: {status}")
            print(f"[{PLUGIN_NAME}] Enabled: {self.enabled}")

    def patch_mainwindow(self):
        # Store original methods
        if "trigger_conversion" not in _ORIGINAL_METHODS:
            _ORIGINAL_METHODS["trigger_conversion"] = (
                self.mw.compute_manager.trigger_conversion
            )
        if "on_calculation_finished" not in _ORIGINAL_METHODS:
            _ORIGINAL_METHODS["on_calculation_finished"] = (
                self.mw.compute_manager.on_calculation_finished
            )
        # Do not override show_convert_menu as per user request

        # Replace methods
        self.mw.compute_manager.trigger_conversion = self.new_trigger_conversion
        self.mw.compute_manager.on_calculation_finished = (
            self.new_on_calculation_finished
        )

        # MoleditPy 5's button callback resolves compute_manager.trigger_conversion
        # at click time. Patching the method is enough; leave the host's callback
        # and other listeners intact, including its temporary Halt connection.

    def new_trigger_conversion(self):
        """Replacement for MainWindow.trigger_conversion"""
        # Check if a temporary conversion mode is set (via right-click menu)
        # If so, we must respect it and bypass our "Apply" logic.
        temp_mode = getattr(self.mw, "_temp_conv_mode", None) or vars(
            self.mw.compute_manager
        ).get("_pending_conversion_mode")

        # 1. Check if we should use our logic
        # Only use our logic if Plugin is Enabled AND Apply Mode is active AND No temp mode override
        if self.enabled and self.apply_mode_active and not temp_mode:
            # Run our custom "Apply 2D to 3D" logic
            self.apply_changes_to_3d()
        else:
            # Run original conversion logic
            _ORIGINAL_METHODS["trigger_conversion"]()

    def new_on_calculation_finished(self, result):
        """Replacement for MainWindow.on_calculation_finished"""
        # 1. Run original (handles UI reset, loading mol into mw.current_mol, etc.)
        _ORIGINAL_METHODS["on_calculation_finished"](result)

        # 2. If plugin is enabled and conversion was successful, switch to "Apply Mode"
        if self.enabled:
            # Check if we have a valid molecule now
            if self.context.current_molecule and self.context.current_molecule.GetNumAtoms() > 0:
                self.apply_mode_active = True
                self.mw.init_manager.convert_button.setText("Apply 2D Changes to 3D")
            else:
                self.apply_mode_active = False
                self.mw.init_manager.convert_button.setText("Convert 2D to 3D")

    def force_full_conversion(self):
        """Forces a standard conversion, resetting the Apply Mode."""
        self.apply_mode_active = False
        # Button text will be updated by on_calculation_finished later,
        # but good to reset it visually now or let the conversion process handle it.
        # Original trigger_conversion clears plotter etc.
        _ORIGINAL_METHODS["trigger_conversion"]()

    def apply_changes_to_3d(self):
        """
        The core logic:
        1. Get current 2D structure (New)
        2. Get current 3D structure (Old)
        3. Match atoms via _original_atom_id
        4. "Direct" Construction: Manually build conformer from old coords + random new atoms
        5. Constrained Optimization
        """
        self.context.show_status_message("Applying 2D changes to 3D structure...")
        QApplication.processEvents()  # Ensure message is shown

        # 1. Get New 2D Mol (Fixed Access Path)
        # # [DIRECT ACCESS] to state_manager.data
        new_mol = None
        if hasattr(self.mw, "state_manager") and hasattr(self.mw.state_manager, "data"):
            new_mol = self.mw.state_manager.data.to_rdkit_mol()
        elif hasattr(self.mw, "data"):  # Legacy fallback
            new_mol = self.mw.data.to_rdkit_mol()

        if not new_mol:
            # # [DIRECT ACCESS] via proxy
            self.context.show_status_message("Error: Invalid 2D structure.")
            return

        # 2. Get Old 3D Mol
        old_mol = self.context.current_molecule
        if not old_mol:
            # If no 3D mol exists, fall back to full conversion
            self.force_full_conversion()
            return

        # 3. Create Coordinate Map
        # coordMap is {atomIdx: Point3D} for the NEW molecule.
        coord_map = {}

        # We need to map New Mol Atom Idx -> Original ID -> Old Mol Atom Idx -> Coordinates

        # Helper to safely get original atom ID
        def get_original_id(at):
            try:
                if at.HasProp("_original_atom_id"):
                    return at.GetIntProp("_original_atom_id")
            except Exception as _e:
                logging.warning("[structural_updater.py:246] silenced: %s", _e)
            return None

        # Build map of Old Mol: Original ID -> Atom Idx
        old_id_to_idx = {}
        for atom in old_mol.GetAtoms():
            oid = get_original_id(atom)
            if oid is not None:
                old_id_to_idx[oid] = atom.GetIdx()

        # Get Conformer from Old Mol
        try:
            old_conf = old_mol.GetConformer()
        except (RuntimeError, AttributeError, TypeError, ValueError):
            self.force_full_conversion()
            return

        # Prepare New Mol
        new_mol = Chem.AddHs(new_mol)  # Important: Add Hydrogens for 3D embedding

        # Helper to get heavy neighbors info: list of (neighbor_id, bond_type, atomic_num)
        def get_env_signature(at):
            sig = []
            for bond in at.GetBonds():
                nbr = bond.GetOtherAtom(at)
                if nbr.GetAtomicNum() == 1:
                    continue  # Skip H

                nid = -1
                if nbr.HasProp("_original_atom_id"):
                    nid = nbr.GetIntProp("_original_atom_id")

                sig.append((nid, bond.GetBondType(), nbr.GetAtomicNum()))
            sig.sort()
            return sig

        def only_joined_in_place(old_at, old_env, new_env):
            """True if the only change is a bond to an atom at bond distance."""
            added = [entry for entry in new_env if entry not in old_env]
            return len(new_env) == len(old_env) + len(added) and all(
                nid in old_id_to_idx
                and at_bond_distance(old_mol, old_at.GetIdx(), old_id_to_idx[nid], 1.1)
                for nid, _type, _number in added
            )

        # Build Coord Map for New Mol
        matches_count = 0
        old_to_new = {}
        for atom in new_mol.GetAtoms():
            oid = get_original_id(atom)
            if oid is not None and oid in old_id_to_idx:
                old_idx = old_id_to_idx[oid]
                old_atom = old_mol.GetAtomWithIdx(old_idx)

                # Check if central atom identity changed (e.g. C -> N)
                atom_conserved = atom.GetAtomicNum() == old_atom.GetAtomicNum()

                if atom_conserved:
                    # Heavy Atom: Always try to fix it if it's the same element.
                    # "Minimum matching using atom id" - we prioritize keeping the scaffold matching.
                    pos = old_conf.GetAtomPosition(old_idx)
                    coord_map[atom.GetIdx()] = pos
                    old_to_new[old_idx] = atom.GetIdx()
                    matches_count += 1

                    # Restore Hydrogen Fixation (User Request)
                    # Only fix Hydrogens if the local environment (connectivity/bonds) is conserved.

                    new_env = get_env_signature(atom)
                    old_env = get_env_signature(old_atom)

                    if new_env == old_env or only_joined_in_place(
                        old_atom, old_env, new_env
                    ):
                        # Environment conserved: Fix Hydrogens as well
                        new_neighbors = [
                            nbr
                            for nbr in atom.GetNeighbors()
                            if nbr.GetAtomicNum() == 1
                        ]
                        old_neighbors = [
                            nbr
                            for nbr in old_atom.GetNeighbors()
                            if nbr.GetAtomicNum() == 1
                        ]

                        count_h = min(len(new_neighbors), len(old_neighbors))
                        # Naive mapping: new[i] -> old[i].
                        # Since Hs are indistinguishable, this preserves the geometric "slots".
                        for i in range(count_h):
                            h_new = new_neighbors[i]
                            h_old = old_neighbors[i]
                            h_pos = old_conf.GetAtomPosition(h_old.GetIdx())
                            coord_map[h_new.GetIdx()] = h_pos
                            old_to_new[h_old.GetIdx()] = h_new.GetIdx()

        # If no matching data or too few matches to define orientation, generate from scratch
        # We generally need at least 3 points to define 3D orientation.
        min_matches = 3
        if new_mol.GetNumAtoms() < 3:
            min_matches = 1  # Very small molecule

        if matches_count < min_matches:
            self.context.show_status_message(
                f"Notice: Too few matching atoms ({matches_count}). Performing full conversion."
            )
            self.force_full_conversion()
            return

        # Bonds that are new or of another order between two atoms kept in place
        new_to_old = {new: old for old, new in old_to_new.items()}
        changed_bonds = []
        order_changed = False
        for bond in new_mol.GetBonds():
            pair = (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())
            if all(i in new_to_old for i in pair):
                old_bond = old_mol.GetBondBetweenAtoms(*(new_to_old[i] for i in pair))
                if old_bond is None or old_bond.GetBondType() != bond.GetBondType():
                    changed_bonds.append(pair)
                    order_changed = order_changed or old_bond is not None

        def make_force_field():
            if AllChem.MMFFHasAllMoleculeParams(new_mol):
                return AllChem.MMFFGetMoleculeForceField(
                    new_mol, AllChem.MMFFGetMoleculeProperties(new_mol)
                )
            return AllChem.UFFGetMoleculeForceField(new_mol)

        # Nothing to build if every atom has its position and the new bonds, such
        # as those to a metal, join atoms that are at bond distance already.
        if len(coord_map) == new_mol.GetNumAtoms() and not order_changed:
            place_atoms(new_mol, coord_map)
            if not has_open_bond(new_mol, changed_bonds, 1.1) and not stereo_differs(
                new_mol
            ):
                self._show_applied(new_mol, old_to_new, get_original_id)
                return

        try:
            # 4. Constrained Embedding with RDKit
            # We use EmbedMolecule with coordMap to guide the embedding.
            # useRandomCoords=True is critical to avoid O(N^3) freezing on large rings.

            # Primary attempt: Strict constraints, good box size, limit attempts to prevent freeze
            res = AllChem.EmbedMolecule(
                new_mol,
                coordMap=coord_map,
                useRandomCoords=True,
                randomSeed=0xF00D,
                boxSizeMult=2.0,
                maxAttempts=5,
            )

            if res != 0:
                # Fallback 1: Less strict (relaxed box size, clear confs)
                res = AllChem.EmbedMolecule(
                    new_mol,
                    coordMap=coord_map,
                    useRandomCoords=True,
                    randomSeed=0xF00D,
                    clearConfs=True,
                    useBasicKnowledge=False,
                    boxSizeMult=4.0,
                    maxAttempts=5,
                )

            if res != 0:
                # Fallback 2: Free embedding (NO coordMap), then Snap
                # Guarantees some structure is generated
                res = AllChem.EmbedMolecule(
                    new_mol,
                    useRandomCoords=True,
                    randomSeed=0xF00D,
                    boxSizeMult=2.0,
                    maxAttempts=5,
                )

                if res == 0:
                    # Free embedding succeeded. We rely on the Snap step below to fix positions.
                    pass
                else:
                    raise ValueError("Failed to generate any 3D conformer.")

            # C. Snap Matches to Exact Old Positions (Hard Constraint Enforcement)
            # Embedding with coordMap is a "guide" (soft constraint).
            # We now Enforce hard constraints (overwrite positions).
            if new_mol.GetNumConformers() > 0:
                pass_conf = new_mol.GetConformer()
                for new_idx, pos in coord_map.items():
                    pass_conf.SetAtomPosition(new_idx, pos)

            # D. Optimization (Constrained)
            # Now we run the same constrained optimization as before to clean up the new connections.
            # (Logic continues below...)
            # Optimization (constrained) via UFF
            try:
                # Use UFF ForceField to optimize new atoms while keeping old atoms fixed
                ff = make_force_field()

                if ff:
                    # Add fixed point constraints for all matched atoms
                    for atom_idx in coord_map.keys():
                        ff.AddFixedPoint(atom_idx)

                    # Minimize with iteration limit to prevent hanging on complex/strained systems
                    ff.Minimize(maxIts=200)

                if ff and changed_bonds:
                    # Two fixed atoms cannot close a bond drawn between them
                    ff = make_force_field()
                    ff.Minimize(maxIts=500)
            except (RuntimeError, AttributeError, KeyError, TypeError, ValueError):
                # If optimization explodes (e.g. Invariant Violation), fallback is safer
                # print(f"[{PLUGIN_NAME}] Optimization failed: {e}") # Suppress scary error
                self.context.show_status_message(
                    "Notice: Structure optimization unstable. Re-generating full 3D structure...",
                    5000,
                )
                self.force_full_conversion()
                return

            if has_open_bond(new_mol, changed_bonds) or stereo_differs(new_mol):
                self.context.show_status_message(
                    "Notice: The old 3D positions do not fit the new bonds or "
                    "stereochemistry. Performing full conversion."
                )
                self.force_full_conversion()
                return

        except Exception as e:  # Error during embedding
            logging.warning("[%s] Embedding failed: %s", PLUGIN_NAME, e)
            self.force_full_conversion()
            return

        # 5. Success - Update UI
        self._show_applied(new_mol, old_to_new, get_original_id)

    def _show_applied(self, new_mol, old_to_new, get_original_id):
        """Hand the finished molecule to the host."""
        # A bare molecule carries no worker number, so the host relabels its atoms
        # from original_atom_properties. That still holds the numbers of the last
        # full conversion; after a deletion they are shifted and the next Apply
        # would put atoms at their neighbours' positions.
        self.mw.compute_manager.original_atom_properties = {
            atom.GetIdx(): oid
            for atom in new_mol.GetAtoms()
            if (oid := get_original_id(atom)) is not None
        }
        dropped = renumber_constraints(self.context, old_to_new)
        # # [DIRECT ACCESS] to core handler
        self.mw.compute_manager.on_calculation_finished(new_mol)

        self.context.show_status_message(
            "Applied 2D changes to 3D structure." + constraints_note(dropped)
        )


def initialize(context):
    global _PLUGIN_INSTANCE
    if _PLUGIN_INSTANCE is not None:
        finalize()
    _PLUGIN_INSTANCE = StructuralUpdaterPlugin(context)


def finalize():
    global _PLUGIN_INSTANCE
    # Restore original methods where they were patched (compute_manager,
    # not the MainWindow itself — see patch_mainwindow).
    if _PLUGIN_INSTANCE is None:
        return
    mw = _PLUGIN_INSTANCE.mw
    for name, method in _ORIGINAL_METHODS.items():
        setattr(mw.compute_manager, name, method)

    _PLUGIN_INSTANCE.timer.stop()
    _ORIGINAL_METHODS.clear()
    _PLUGIN_INSTANCE = None
