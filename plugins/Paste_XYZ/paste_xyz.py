import logging
import math
import re

from PySide6.QtWidgets import (
    QDialog,
    QVBoxLayout,
    QHBoxLayout,
    QTextEdit,
    QPushButton,
    QLabel,
    QLineEdit,
    QDialogButtonBox,
    QMessageBox,
)

try:
    from rdkit import Chem
    from rdkit.Chem import AllChem
except ImportError:
    Chem = None

try:
    from rdkit.Chem import rdDetermineBonds
except ImportError:
    rdDetermineBonds = None

PLUGIN_NAME = "Paste XYZ"
PLUGIN_VERSION = "2026.12.29"
PLUGIN_CATEGORY = "File"
PLUGIN_SUPPORTED_MOLEDITPY_VERSION = ">=5.0.0, <6.0.0"
PLUGIN_AUTHOR = "HiroYokoyama"
PLUGIN_DESCRIPTION = "Paste XYZ to view in 3D."


def initialize(context):
    context.add_menu_action("File/Paste XYZ...", lambda: run_plugin(context))


# ---------------------------------------------------------------------------
# Pure helpers (module-level for testability)
# ---------------------------------------------------------------------------

_ELEMENTS = frozenset(
    (
        "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni "
        "Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe "
        "Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg "
        "Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg "
        "Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og"
    ).split()
)
_GHOST_LABELS = frozenset(("*", "X", "BQ", "DA", "DU", "DUM", "DUMMY", "LP", "Q"))
# Minus signs of typeset text: U+2212 and the en dash.
_MINUS_SIGNS = str.maketrans({"\u2212": "-", "\u2013": "-"})
_GLUED_NUMBERS = re.compile(r"[+-]?\d*\.\d+[+-]\d*\.\d")


def _element_symbol(label: str) -> str:
    """Element symbol for an atom label, "*" for a ghost or an unknown label.

    Upper case ("CL") and ghosts ("H:", "Bq") as in File > Open; numbered labels
    ("C1", "Fe2") are read as well.
    """
    if ":" in label or label.upper() in _GHOST_LABELS:
        return "*"
    if label.capitalize() in _ELEMENTS:
        return label.capitalize()
    letters = label.rstrip("0123456789")
    if len(letters) == 1:
        letters = letters.upper()
    return letters if letters in _ELEMENTS else "*"


def _number(token: str):
    """The number in *token* (Fortran D exponents too), or None."""
    try:
        return float(re.sub(r"(?<=[\d.])[dD](?=[+-]?\d)", "E", token))
    except ValueError:
        return None


def _looks_like_atom(parts: list, numbers: list) -> bool:
    """True if an unreadable row is an atom with bad numbers rather than prose."""
    if _element_symbol(parts[0]) == "*" and parts[0].upper() not in _GHOST_LABELS:
        return False
    if any(_GLUED_NUMBERS.match(token) for token in parts[1:]):
        return True
    if len(parts) < 4:
        return False
    readable = [value for value in numbers if value is not None]
    return len(readable) >= 2 or all(re.search(r"\d", t) for t in parts[1:4])


def declared_atom_count(text: str):
    """Atom count in the first line, or None if there is none."""
    try:
        return int(text.splitlines()[0].strip())
    except (IndexError, ValueError):
        return None


def parse_xyz_lines(text: str) -> list:
    """Return [(label, x, y, z), ...] from XYZ text, ignoring headers and prose.

    Raises ValueError for an atom row with numbers that cannot be read, so that
    the atom does not go missing.
    """
    atoms = []
    lines = text.splitlines()
    first_line = 1
    count = declared_atom_count(text)
    if count is not None:
        if count < 0:
            raise ValueError('XYZ atom count cannot be negative.')
        lines = lines[2:]
        first_line = 3
    for line_number, line in enumerate(lines, first_line):
        if count is not None and len(atoms) >= count:
            break
        parts = line.translate(_MINUS_SIGNS).split()
        if len(parts) > 4 and parts[1] == ":":  # ghost row "Xx : x y z"
            parts[:2] = [parts[0] + ":"]
        if not parts or not (parts[0][0].isalpha() or parts[0] == "*"):
            continue
        symbol = parts[0]
        numbers = [_number(token) for token in parts[1:4]]
        if len(numbers) < 3 or None in numbers:
            if _looks_like_atom(parts, numbers):
                raise ValueError(
                    f"Line {line_number} looks like an atom, but its coordinates "
                    f"cannot be read:\n{line.strip()}"
                )
            continue
        x, y, z = numbers
        if not all(math.isfinite(v) for v in (x, y, z)):
            raise ValueError("XYZ coordinates must be finite.")
        atoms.append((symbol, x, y, z))
    return atoms


def _build_rwmol(atoms_data: list) -> "Chem.RWMol":
    mol = Chem.RWMol()
    for i, (label, _, __, ___) in enumerate(atoms_data):
        symbol = _element_symbol(label)
        atom = Chem.Atom(symbol)
        atom.SetIntProp("xyz_unique_id", i)
        if symbol == "*":
            # The host's name for the label of a ghost row
            atom.SetProp("xyz_original_symbol", label)
        mol.AddAtom(atom)
    conf = Chem.Conformer(len(atoms_data))
    for i, (_, x, y, z) in enumerate(atoms_data):
        conf.SetAtomPosition(i, AllChem.rdGeometry.Point3D(x, y, z))
    mol.AddConformer(conf)
    return mol


def _elements_without_valence(mol) -> list:
    """Symbols of the d- and f-block metals RDKit has no valence table for.

    DetermineBonds fails for them at every charge, so asking for one is no use.
    """
    periodic_table = Chem.GetPeriodicTable()
    return sorted(
        {
            atom.GetSymbol()
            for atom in mol.GetAtoms()
            if list(periodic_table.GetValenceList(atom.GetAtomicNum())) == [-1]
        }
    )


def _apply_bonds(rwmol: "Chem.RWMol", charge: int) -> "Chem.Mol":
    """Assign bonds with rdDetermineBonds; raises when *charge* does not fit.

    The error must reach the caller: it is what opens the charge prompt. Falling
    back to distance-based single bonds here loaded ions as neutral molecules.
    """
    candidate = Chem.RWMol(rwmol)
    rdDetermineBonds.DetermineBonds(candidate, charge=charge)
    result = candidate.GetMol()
    result.SetIntProp("_xyz_charge", int(charge))
    return result


# ---------------------------------------------------------------------------
# Charge prompt dialog
# ---------------------------------------------------------------------------

def _prompt_charge(mw) -> tuple:
    """Return (charge: int, ok: bool, skip: bool)."""
    dialog = QDialog(mw)
    dialog.setWindowTitle("Import XYZ — Charge")
    layout = QVBoxLayout(dialog)
    layout.addWidget(QLabel("Enter total molecular charge:"))
    line_edit = QLineEdit(dialog)
    line_edit.setText("0")
    layout.addWidget(line_edit)

    error_label = QLabel("")
    error_label.setStyleSheet("color: red;")
    layout.addWidget(error_label)

    btn_box = QDialogButtonBox(
        QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel,
        parent=dialog,
    )
    skip_btn = QPushButton("Skip chemistry", dialog)
    hl = QHBoxLayout()
    hl.addWidget(btn_box)
    hl.addWidget(skip_btn)
    layout.addLayout(hl)

    result = {"accepted": False, "skip": False, "charge": 0}

    def _on_ok():
        # Validate inline: a non-integer must not silently become charge 0.
        try:
            result["charge"] = int(line_edit.text().strip())
        except ValueError:
            error_label.setText("Enter an integer charge (e.g. 0, -1, 2).")
            line_edit.selectAll()
            line_edit.setFocus()
            return
        result["accepted"] = True
        dialog.accept()

    def _on_skip():
        result["skip"] = True
        dialog.accept()

    btn_box.accepted.connect(_on_ok)
    btn_box.rejected.connect(dialog.reject)
    skip_btn.clicked.connect(_on_skip)

    if dialog.exec() != QDialog.DialogCode.Accepted:
        return 0, False, False
    if result["skip"]:
        return 0, True, True
    return result["charge"], True, False


# ---------------------------------------------------------------------------
# Main dialog
# ---------------------------------------------------------------------------

class PasteXYZDialog(QDialog):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Paste XYZ")
        self.resize(600, 400)
        layout = QVBoxLayout(self)

        layout.addWidget(QLabel("Paste XYZ coordinates below (atom count / comment lines are ignored)."))

        self.text_edit = QTextEdit()
        self.text_edit.setPlaceholderText(
            "Paste XYZ data here...\nExample:\nC  0.000  0.000  0.000\nH  1.089  0.000  0.000\n..."
        )
        layout.addWidget(self.text_edit)

        btn_layout = QHBoxLayout()
        self.load_btn = QPushButton("Load")
        self.cancel_btn = QPushButton("Cancel")
        btn_layout.addStretch()
        btn_layout.addWidget(self.load_btn)
        btn_layout.addWidget(self.cancel_btn)
        layout.addLayout(btn_layout)

        self.load_btn.clicked.connect(self.accept)
        self.cancel_btn.clicked.connect(self.reject)

    def get_data(self) -> str:
        return self.text_edit.toPlainText()


# ---------------------------------------------------------------------------
# Plugin action
# ---------------------------------------------------------------------------

def _host_setting(context, mw, key):
    """Read one of the app's own XYZ settings (Settings > Other).

    context.get_setting() only sees "plugin.Paste XYZ.<key>", which the app
    never writes, so it is just the fallback.
    """
    settings = getattr(getattr(mw, "init_manager", None), "settings", None)
    if isinstance(settings, dict) and key in settings:
        return bool(settings[key])
    return context.get_setting(key, False)


def _resolve_mol_with_charge(rwmol, context, mw) -> "Chem.Mol | None":
    """Run bond determination, prompting for charge when needed."""
    always_ask = _host_setting(context, mw, "always_ask_charge")

    if not always_ask:
        try:
            return _apply_bonds(rwmol, 0)
        except Exception:
            pass

    while True:
        charge, ok, skip = _prompt_charge(mw)
        if not ok:
            return None
        if skip:
            if hasattr(mw, "io_manager") and hasattr(mw.io_manager, "estimate_bonds_from_distances"):
                try:
                    mw.io_manager.estimate_bonds_from_distances(rwmol)
                except Exception as exc:
                    logging.warning("[paste_xyz] estimate_bonds_from_distances: %s", exc)
            result = rwmol.GetMol()
            result.SetIntProp("_xyz_skip_checks", 1)
            return result
        try:
            return _apply_bonds(rwmol, charge)
        except Exception:
            context.show_status_message("Bond determination failed for that charge — try again.", 3000)


def _detach_file(mw, state) -> None:
    """Forget the open file, so that Ctrl+S does not write the pasted molecule over it."""
    if hasattr(mw, "set_current_file_path"):
        mw.set_current_file_path(None)
    if state is not None:
        state.update_window_title()


def run_plugin(context) -> None:
    mw = context.get_main_window()
    if Chem is None:
        QMessageBox.critical(mw, "Error", "RDKit is not available.")
        return

    dialog = PasteXYZDialog(mw)
    if dialog.exec() != QDialog.DialogCode.Accepted:
        return

    xyz_text = dialog.get_data()
    if not xyz_text.strip():
        return

    try:
        atoms_data = parse_xyz_lines(xyz_text)
        if not atoms_data:
            QMessageBox.warning(
                mw,
                "Paste XYZ",
                "No valid coordinate lines found.\nExpected format: Symbol X Y Z",
            )
            return

        declared = declared_atom_count(xyz_text)
        if declared is not None and len(atoms_data) < declared:
            answer = QMessageBox.warning(
                mw,
                "Paste XYZ",
                f"The first line says {declared} atoms, but only {len(atoms_data)} "
                "atom rows were found.\n\nLoad them anyway?",
                QMessageBox.StandardButton.Ok | QMessageBox.StandardButton.Cancel,
                QMessageBox.StandardButton.Cancel,
            )
            if answer != QMessageBox.StandardButton.Ok:
                return

        rwmol = _build_rwmol(atoms_data)

        skip_checks = _host_setting(context, mw, "skip_chemistry_checks")
        note = ""
        ghosts = sorted(
            {label for label, *_ in atoms_data if _element_symbol(label) == "*"}
        )
        if ghosts:
            skip_checks = True
            note = (
                f" Ghost atoms: {', '.join(ghosts)}."
                " Bonds estimated from distances, without bond orders."
            )
        if not skip_checks and rdDetermineBonds is None:
            skip_checks = True
            note = " Bonds estimated from distances: RDKit bond determination is unavailable."
        if not skip_checks:
            metals = ", ".join(_elements_without_valence(rwmol))
            if metals:
                # Same notice as File > Open.
                answer = QMessageBox.information(
                    mw,
                    "Paste XYZ",
                    f"RDKit cannot assign bond orders to {metals}, so bonds will be "
                    "estimated from interatomic distances.",
                    QMessageBox.StandardButton.Ok | QMessageBox.StandardButton.Cancel,
                    QMessageBox.StandardButton.Ok,
                )
                if answer != QMessageBox.StandardButton.Ok:
                    return
                skip_checks = True
                note = f" Bonds estimated from distances: RDKit has no bond orders for {metals}."
        if skip_checks:
            if hasattr(mw, "io_manager") and hasattr(mw.io_manager, "estimate_bonds_from_distances"):
                try:
                    mw.io_manager.estimate_bonds_from_distances(rwmol)
                except Exception as exc:
                    logging.warning("[paste_xyz] estimate_bonds_from_distances: %s", exc)
            final_mol = rwmol.GetMol()
            final_mol.SetIntProp("_xyz_skip_checks", 1)
        else:
            final_mol = _resolve_mol_with_charge(rwmol, context, mw)

        if final_mol is None:
            return

        # Ask as File > Open does; asked last, so that a cancelled paste or
        # charge prompt never saves anything.
        state = getattr(mw, "state_manager", None)
        if state is not None and state.check_unsaved_changes() is False:
            return

        # Clear only once a molecule is resolved: cancelling the charge
        # prompt must not wipe the user's current document.
        context.clear_canvas(push_to_undo=False)
        # clear_canvas leaves the constraints of the previous molecule in place.
        manager = getattr(mw, "edit_3d_manager", None)
        if manager is not None:
            manager.constraints_3d = []
        # As File > Open does: no 3D optimization without bond orders
        mw.is_xyz_derived = bool(final_mol.HasProp("_xyz_skip_checks")) or not final_mol.GetNumBonds()
        context.current_molecule = final_mol
        _detach_file(mw, state)
        context.push_undo_checkpoint()
        context.check_chemistry_problems()
        context.refresh_ui()
        context.enter_3d_mode()
        context.reset_3d_camera()
        context.show_status_message(f"Pasted {len(atoms_data)} atoms from clipboard.{note}")

    except Exception as exc:
        logging.exception("Paste XYZ: failed to parse or load: %s", exc)
        QMessageBox.critical(mw, "Error", f"Failed to parse or load data:\n{exc}")
