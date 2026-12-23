import os
import math
import csv
from PySide6.QtWidgets import (
    QWidget,
    QVBoxLayout,
    QHBoxLayout,
    QPushButton,
    QListWidget,
    QLabel,
    QComboBox,
    QGroupBox,
    QMessageBox,
    QColorDialog,
    QFormLayout,
    QTableWidget,
    QTableWidgetItem,
    QHeaderView,
    QFileDialog,
    QCheckBox,
    QToolButton,
    QMenu,
    QProgressDialog,
    QApplication,
    QDialog,
    QDialogButtonBox,
)
from PySide6.QtCore import Qt, QTimer, QThread, Signal, Slot
from PySide6.QtGui import QColor, QAction
from rdkit import Chem
from rdkit.Chem import AllChem, rdFMCS

try:
    from rdkit.Chem import rdDetermineBonds
except ImportError:
    rdDetermineBonds = None
try:
    from rdkit.Geometry import Point3D
except ImportError:
    Point3D = None
import copy
import itertools
import logging

PLUGIN_NAME = "Molecule Comparator"
PLUGIN_VERSION = "2026.12.23"
PLUGIN_SUPPORTED_MOLEDITPY_VERSION = ">=5.0.0, <6.0.0"
PLUGIN_AUTHOR = "HiroYokoyama"
PLUGIN_DESCRIPTION = "Compare multiple molecules in 3D, calculate RMSD, and align them."
PLUGIN_CONTEXT = None

# An MCS that covers less than this share of the smaller molecule is not a
# meaningful overlay: a 4-atom match fits to ~0 Å and hides a bad alignment.
MIN_MCS_COVERAGE = 0.5


def find_mcs(ref, probe, timeout=5):
    """Find the MCS used for alignment. Returns (FMCS result, loose_used).

    The strict search (matching valences and bond orders) runs first. Structures
    without hydrogens -- X-ray models before H placement, XYZ imports -- come out
    of bond perception with radicals and different bond orders, and the strict
    search then collapses to a few atoms. If it covers less than
    MIN_MCS_COVERAGE of the smaller molecule, retry matching elements and
    connectivity only, and keep whichever match is larger.
    """
    strict = rdFMCS.FindMCS(
        [ref, probe],
        matchValences=True,
        ringMatchesRingOnly=True,
        completeRingsOnly=True,
        timeout=timeout,
    )
    smaller = min(ref.GetNumAtoms(), probe.GetNumAtoms())
    if smaller and strict.numAtoms >= MIN_MCS_COVERAGE * smaller:
        return strict, False
    loose = rdFMCS.FindMCS(
        [ref, probe],
        atomCompare=rdFMCS.AtomCompare.CompareElements,
        bondCompare=rdFMCS.BondCompare.CompareAny,
        matchValences=False,
        ringMatchesRingOnly=True,
        completeRingsOnly=True,
        timeout=timeout,
    )
    if loose.numAtoms > strict.numAtoms:
        return loose, True
    return strict, False


def mcs_coverage_text(entry):
    """'72/74', '72/74 (loose)', '4/74 ⚠' for the results table; '-' if unknown."""
    matched, total = entry.get("matched"), entry.get("of")
    if not matched or not total:
        return "-"
    text = f"{matched}/{total}"
    if entry.get("loose"):
        text += " (loose)"
    if entry.get("limited"):
        text += " (search limit: RMSD may be too high)"
    if matched < MIN_MCS_COVERAGE * total:
        text += " ⚠"
    return text


# GetSubstructMatches stops at this many matches by default.
MAX_SUBSTRUCT_MATCHES = 1000


def pair_hydrogens(probe_xyz, ref_xyz, count):
    """The *count* probe-reference pairs with the smallest sum of squares.

    Takes the hydrogens of one heavy atom as [(index, (x, y, z)), ...].
    """
    if len(probe_xyz) < count or len(ref_xyz) < count:
        return None
    best = None
    for probes in itertools.combinations(probe_xyz, count):
        for refs in itertools.permutations(ref_xyz, count):
            cost = sum(
                (a - b) ** 2
                for (_p, p_pos), (_r, r_pos) in zip(probes, refs)
                for a, b in zip(p_pos, r_pos)
            )
            if best is None or cost < best[0]:
                best = (cost, [(p, r) for (p, _), (r, _) in zip(probes, refs)])
    return best[1]


class AlignmentWorker(QThread):
    progress = Signal(int, int, str)  # current, total, status_message
    finished_signal = Signal(list)  # list of result dicts
    error_signal = Signal(str)

    def __init__(self, ref_mol, target_entries, method, ignore_hs):
        super().__init__()
        self.ref_mol_raw = ref_mol
        self.ref_work = copy.deepcopy(ref_mol)

        self.targets = []
        for idx, mol in target_entries:
            self.targets.append((idx, copy.deepcopy(mol)))

        self.method = method
        self.ignore_hs = ignore_hs

        # ★追加: 組み合わせ計算の上限回数（これを超えたら打ち切る）
        self.MAX_COMBINATIONS = 100000

    def _fit_heavy_atoms_first(self, patt, ref, probe, ref_match, step, total_steps):
        """Best fit when there are too many hydrogen permutations to try them all.

        Every heavy-atom mapping is fitted on its own; its hydrogens are then
        paired by distance and the fit is repeated until the pairs stay the same.
        Returns (atom_map, rms, limited), or None if this does not apply.
        """
        hydrogens = {
            i
            for i, atom_idx in enumerate(ref_match)
            if ref.GetAtomWithIdx(atom_idx).GetAtomicNum() == 1
        }
        if not hydrogens or len(hydrogens) == len(ref_match):
            return None
        heavy = [i for i in range(len(ref_match)) if i not in hydrogens]
        h_count = dict.fromkeys(heavy, 0)
        for i in hydrogens:
            parents = [n.GetIdx() for n in patt.GetAtomWithIdx(i).GetNeighbors()]
            if len(parents) != 1 or parents[0] not in h_count:
                return None
            h_count[parents[0]] += 1

        heavy_patt = Chem.RWMol(patt)
        for i in sorted(hydrogens, reverse=True):
            heavy_patt.RemoveAtom(i)
        limit = self.MAX_COMBINATIONS
        ref_matches = ref.GetSubstructMatches(
            heavy_patt, uniquify=False, maxMatches=limit
        )
        probe_matches = probe.GetSubstructMatches(
            heavy_patt, uniquify=False, maxMatches=limit
        )
        limited = len(ref_matches) >= limit or len(probe_matches) >= limit

        probe_fit = copy.deepcopy(probe)
        probe_conf = probe_fit.GetConformer()
        ref_xyz = ref.GetConformer().GetPositions()

        def hydrogens_of(mol, xyz, idx):
            return [
                (n.GetIdx(), tuple(xyz[n.GetIdx()]))
                for n in mol.GetAtomWithIdx(idx).GetNeighbors()
                if n.GetAtomicNum() == 1
            ]

        def fit(heavy_map):
            rms = AllChem.AlignMol(probe_fit, ref, atomMap=heavy_map, reflect=False)
            full_map = None
            for _ in range(20):
                xyz = probe_conf.GetPositions()
                new_map = list(heavy_map)
                for (p, r), i in zip(heavy_map, heavy):
                    if not h_count[i]:
                        continue
                    pairs = pair_hydrogens(
                        hydrogens_of(probe_fit, xyz, p),
                        hydrogens_of(ref, ref_xyz, r),
                        h_count[i],
                    )
                    if pairs is None:
                        return None, None
                    new_map.extend(pairs)
                if new_map == full_map:
                    break
                full_map = new_map
                rms = AllChem.AlignMol(probe_fit, ref, atomMap=full_map, reflect=False)
            return full_map, rms

        best_map, best_rms = None, float("inf")
        seen = set()
        for count, (ref_heavy, probe_heavy) in enumerate(
            itertools.product(ref_matches, probe_matches)
        ):
            if self.isInterruptionRequested():
                break
            if count >= 20 * limit or len(seen) >= limit:
                limited = True
                break
            # A symmetric molecule gives the same pairs once per permutation
            key = frozenset(zip(probe_heavy, ref_heavy))
            if key in seen:
                continue
            seen.add(key)
            if len(seen) % 50 == 0:
                self.progress.emit(
                    step, total_steps, f"Aligning molecule: {len(seen)} mappings tried"
                )
            try:
                full_map, rms = fit(list(zip(probe_heavy, ref_heavy)))
            except RuntimeError:
                continue
            if full_map is not None and rms < best_rms:
                best_map, best_rms = full_map, rms
        if best_map is None:
            return None
        return best_map, best_rms, limited

    def run(self):
        results = []
        total_steps = len(self.targets)

        try:
            # Pre-calculation for Reference
            if self.ignore_hs and self.method == "Substructure (MCS)":
                try:
                    ref_calc = Chem.RemoveAllHs(self.ref_work)
                except (RuntimeError, ValueError) as exc:
                    raise ValueError(
                        "RDKit cannot remove the hydrogens of the reference "
                        f"molecule: {exc}"
                    ) from exc
            else:
                ref_calc = self.ref_work

            for i, (orig_idx, probe_mol) in enumerate(self.targets):
                if self.isInterruptionRequested():
                    break

                self.progress.emit(i, total_steps, f"Aligning Mol {orig_idx + 1}...")

                probe_work = copy.deepcopy(probe_mol)

                result_entry = {"index": orig_idx, "mol": probe_work, "rms": -1.0}
                result_entry["method"] = self.method

                # Pre-calc for Probe
                if self.ignore_hs and self.method == "Substructure (MCS)":
                    try:
                        probe_calc = Chem.RemoveAllHs(probe_work)
                    except (RuntimeError, ValueError) as exc:
                        # Only this molecule shows N/A, the others are aligned
                        logging.warning(
                            "Molecule Comparator: hydrogens of molecule %s not removed: %s",
                            orig_idx + 1,
                            exc,
                        )
                        result_entry["error"] = str(exc)
                        results.append(result_entry)
                        continue
                else:
                    probe_calc = probe_work

                best_rms = float("inf")
                best_transform = None

                # --- Method A: Atom IDs ---
                if self.method == "Atom IDs":
                    if self.ignore_hs:
                        probe_heavy = [
                            a.GetIdx()
                            for a in probe_work.GetAtoms()
                            if a.GetAtomicNum() != 1
                        ]
                        ref_heavy = [
                            a.GetIdx()
                            for a in self.ref_work.GetAtoms()
                            if a.GetAtomicNum() != 1
                        ]

                        if [
                            a.GetAtomicNum()
                            for a in probe_work.GetAtoms()
                            if a.GetAtomicNum() != 1
                        ] == [
                            a.GetAtomicNum()
                            for a in self.ref_work.GetAtoms()
                            if a.GetAtomicNum() != 1
                        ]:
                            atom_map = list(zip(probe_heavy, ref_heavy))
                            try:
                                rms = AllChem.AlignMol(
                                    probe_work,
                                    self.ref_work,
                                    atomMap=atom_map,
                                    reflect=False,
                                )
                                best_rms = rms
                                result_entry["mol"] = probe_work
                            except RuntimeError as _e:
                                logging.warning(
                                    "[molecule_comparator.py:87] silenced: %s", _e
                                )
                    else:
                        if [a.GetAtomicNum() for a in probe_work.GetAtoms()] == [
                            a.GetAtomicNum() for a in self.ref_work.GetAtoms()
                        ]:
                            atom_map = [(k, k) for k in range(probe_work.GetNumAtoms())]
                            try:
                                rms = AllChem.AlignMol(
                                    probe_work,
                                    self.ref_work,
                                    atomMap=atom_map,
                                    reflect=False,
                                )
                                best_rms = rms
                                result_entry["mol"] = probe_work
                            except RuntimeError as _e:
                                logging.warning(
                                    "[molecule_comparator.py:96] silenced: %s", _e
                                )

                # --- Method B: MCS (修正箇所) ---
                elif self.method == "Substructure (MCS)":
                    if not ref_calc.GetNumBonds() or not probe_calc.GetNumBonds():
                        # A geometry imported from XYZ may have no bonds at all,
                        # and an MCS over bond-free graphs matches nothing. Fall
                        # back to the positional map rather than reporting N/A.
                        result_entry["fallback"] = "Atom IDs"
                        probe_ids = [a.GetIdx() for a in probe_work.GetAtoms() if not self.ignore_hs or a.GetAtomicNum() != 1]
                        ref_ids = [a.GetIdx() for a in self.ref_work.GetAtoms() if not self.ignore_hs or a.GetAtomicNum() != 1]
                        atom_map = list(zip(probe_ids, ref_ids))
                        if atom_map and len(probe_ids) == len(ref_ids) and all(
                            probe_work.GetAtomWithIdx(p).GetAtomicNum() == self.ref_work.GetAtomWithIdx(r).GetAtomicNum()
                            for p, r in atom_map
                        ):
                            try:
                                best_rms = AllChem.AlignMol(
                                    probe_work,
                                    self.ref_work,
                                    atomMap=atom_map,
                                    reflect=False,
                                )
                                result_entry["mol"] = probe_work
                            except RuntimeError as _e:
                                logging.warning(
                                    "[molecule_comparator.py] fallback align failed: %s",
                                    _e,
                                )
                        if best_rms != float("inf"):
                            result_entry["rms"] = best_rms
                        results.append(result_entry)
                        continue

                    res, loose = find_mcs(ref_calc, probe_calc)
                    result_entry["matched"] = res.numAtoms
                    result_entry["of"] = min(ref_calc.GetNumAtoms(), probe_calc.GetNumAtoms())
                    result_entry["loose"] = loose

                    if res.numAtoms > 0:
                        patt = Chem.MolFromSmarts(res.smartsString)
                        # uniquify=False は対称性を考慮するが、数が爆発する原因
                        ref_matches = ref_calc.GetSubstructMatches(patt, uniquify=False)
                        probe_matches = probe_calc.GetSubstructMatches(
                            patt, uniquify=False
                        )

                        if ref_matches and probe_matches:
                            total_combos = len(ref_matches) * len(probe_matches)

                            if (
                                max(len(ref_matches), len(probe_matches))
                                >= MAX_SUBSTRUCT_MATCHES
                                or total_combos > self.MAX_COMBINATIONS
                            ):
                                result_entry["limited"] = True
                                fitted = (
                                    None
                                    if self.ignore_hs
                                    else self._fit_heavy_atoms_first(
                                        patt,
                                        ref_calc,
                                        probe_calc,
                                        ref_matches[0],
                                        i,
                                        total_steps,
                                    )
                                )
                                if fitted is not None:
                                    atom_map, rms, result_entry["limited"] = fitted
                                    AllChem.AlignMol(
                                        probe_work,
                                        ref_calc,
                                        atomMap=atom_map,
                                        reflect=False,
                                    )
                                    result_entry["rms"] = rms
                                    results.append(result_entry)
                                    continue

                            # ★ユーザーへの警告: 組み合わせが多すぎる場合
                            if total_combos > self.MAX_COMBINATIONS:
                                print(
                                    f"[WARNING] Mol {orig_idx}: Too many MCS matches ({total_combos} combinations)."
                                )
                                print(
                                    f"          Search will be limited to {self.MAX_COMBINATIONS} iterations."
                                )
                                print(
                                    f"          Consider using 'Atom IDs' fitting method for better performance."
                                )

                            combo_count = 0
                            abort_search = False  # 打ち切りフラグ

                            for ref_match in ref_matches:
                                if abort_search:
                                    break

                                for probe_match in probe_matches:
                                    if self.isInterruptionRequested():
                                        abort_search = True
                                        break

                                    combo_count += 1

                                    # ★追加: 計算回数上限チェック
                                    if combo_count > self.MAX_COMBINATIONS:
                                        # print(f"Align stop: Exceeded max combinations ({self.MAX_COMBINATIONS}) for Mol {orig_idx}")
                                        abort_search = True
                                        break

                                    # 進捗更新（頻度を落として負荷軽減）
                                    if combo_count % 50 == 0:
                                        # Calculate percentage: if total < 2000, use total; otherwise cap at 2000
                                        max_value = min(
                                            total_combos, self.MAX_COMBINATIONS
                                        )
                                        progress_pct = int(
                                            combo_count / max_value * 100
                                        )
                                        self.progress.emit(
                                            i,
                                            total_steps,
                                            f"Aligning Mol {orig_idx + 1}: {progress_pct}% ({combo_count}/{max_value})",
                                        )

                                    atom_map = list(zip(probe_match, ref_match))
                                    probe_temp = copy.deepcopy(probe_calc)
                                    try:
                                        rms = AllChem.AlignMol(
                                            probe_temp,
                                            ref_calc,
                                            atomMap=atom_map,
                                            reflect=False,
                                        )
                                    except RuntimeError:
                                        continue

                                    if rms < best_rms:
                                        best_rms = rms

                                        # ベストアラインメントが見つかった場合の変換適用ロジック
                                        if self.ignore_hs:
                                            p_heavy = [
                                                a.GetIdx()
                                                for a in probe_work.GetAtoms()
                                                if a.GetAtomicNum() != 1
                                            ]
                                            r_heavy = [
                                                a.GetIdx()
                                                for a in self.ref_work.GetAtoms()
                                                if a.GetAtomicNum() != 1
                                            ]
                                            full_map = [
                                                (p_heavy[p], r_heavy[r])
                                                for p, r in atom_map
                                            ]

                                            probe_final = copy.deepcopy(probe_work)
                                            try:
                                                AllChem.AlignMol(
                                                    probe_final,
                                                    self.ref_work,
                                                    atomMap=full_map,
                                                    reflect=False,
                                                )
                                                best_transform = probe_final
                                            except (RuntimeError, AttributeError, ValueError) as _e:
                                                logging.warning(
                                                    "[molecule_comparator.py:169] silenced: %s",
                                                    _e,
                                                )
                                        else:
                                            best_transform = probe_temp

                            if best_transform is not None:
                                result_entry["mol"] = best_transform
                                result_entry["rms"] = best_rms

                # Store valid result
                if best_rms != float("inf"):
                    result_entry["rms"] = best_rms

                results.append(result_entry)

            self.finished_signal.emit(results)

        except Exception as e:
            logging.exception("Worker error: %s", e)
            self.error_signal.emit(str(e))


# Editors on Japanese (and other non-UTF-8) locales write XYZ comment lines in
# the system codepage, so a strict utf-8 read refuses the whole file.
_TEXT_ENCODINGS = ("utf-8-sig", "utf-8", "cp932", "latin-1")


def read_text_flexible(file_path):
    """Read a text file, tolerating the encodings editors actually produce."""
    with open(file_path, "rb") as handle:
        raw = handle.read()
    for encoding in _TEXT_ENCODINGS:
        try:
            return raw.decode(encoding)
        except (UnicodeDecodeError, LookupError):
            continue
    return raw.decode("utf-8", errors="replace")


def _xyz_atom(symbol):
    """Build an RDKit atom from an XYZ symbol token, or a dummy if unreadable."""
    token = symbol.strip()
    try:
        return Chem.Atom(token.capitalize() if token.isalpha() else token)
    except (RuntimeError, ValueError):
        pass
    try:
        return Chem.Atom(int(token))
    except (RuntimeError, ValueError, TypeError):
        return Chem.Atom(0)


def parse_xyz_rows(text):
    """Parse XYZ text into [(symbol, x, y, z), ...], ignoring everything else.

    Deliberately forgiving: comment lines, a missing or wrong atom count, blank
    lines and trailing frames of a trajectory are all survivable, because the
    alternative here is refusing a file the user can see is a structure.
    """
    lines = [line.strip() for line in text.splitlines()]
    limit = None
    body = lines
    if lines:
        head = lines[0].split()
        if head:
            try:
                limit = int(head[0])
                # A headed file states its atom count; honour it so only the
                # first frame of a trajectory is read, not every frame at once.
                if limit <= 0:
                    return []
                body = lines[2:]
            except ValueError:
                limit = None

    rows = []
    for line in body:
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) < 4:
            continue
        try:
            x, y, z = (float(value) for value in parts[1:4])
        except ValueError:
            continue
        if not all(math.isfinite(v) for v in (x, y, z)):
            raise ValueError("XYZ coordinates must be finite.")
        rows.append((parts[0], x, y, z))
        if limit is not None and len(rows) >= limit:
            break
    return rows


def mol_from_xyz_lines(text):
    """Build a molecule from XYZ text, parsing the numbers in Python.

    Chem.MolFromXYZBlock is not used: under a numeric locale with a comma
    decimal separator it drops the fractional part of every coordinate
    (HiroYokoyama/python_molecular_editor#185).
    """
    rows = parse_xyz_rows(text)
    if not rows or Point3D is None:
        return None

    mol = Chem.RWMol()
    conformer = Chem.Conformer(len(rows))
    for index, (symbol, x, y, z) in enumerate(rows):
        mol.AddAtom(_xyz_atom(symbol))
        conformer.SetAtomPosition(index, Point3D(x, y, z))
    built = mol.GetMol()
    built.AddConformer(conformer)
    return built


def perceive_bonds(mol):
    """Give a bond-free XYZ molecule something to draw, best effort."""
    if rdDetermineBonds is None or mol is None:
        return mol
    try:
        rdDetermineBonds.DetermineConnectivity(mol)
    except (RuntimeError, ValueError, TypeError, AttributeError) as exc:
        logging.warning("[molecule_comparator.py] XYZ bond perception failed: %s", exc)
        return mol
    try:
        rdDetermineBonds.DetermineBondOrders(mol)
    except (RuntimeError, ValueError, TypeError, AttributeError) as exc:
        # Single bonds are enough for an overlay; orders need the right charge.
        logging.warning("[molecule_comparator.py] XYZ bond orders failed: %s", exc)
    return mol


def mol_from_xyz_text(text, host=None):
    """Build a molecule from XYZ text, in order of decreasing fidelity.

    The host's own importer goes first: it reads the headerless, commented,
    mis-counted and dummy-atom files that RDKit's MolFromXYZBlock simply
    returns None for — which is why Load File used to fail on XYZ that the
    main window opens without complaint.
    """
    loader = getattr(getattr(host, "io_manager", None), "load_xyz_block", None)
    if callable(loader):
        try:
            mol = loader(text)
        except (RuntimeError, ValueError, TypeError, AttributeError, KeyError) as exc:
            logging.warning("[molecule_comparator.py] host XYZ import failed: %s", exc)
            mol = None
        if mol is not None and mol.GetNumAtoms():
            return mol if mol.GetNumBonds() else perceive_bonds(mol)

    mol = mol_from_xyz_lines(text)
    if mol is None:
        return None
    return mol if mol.GetNumBonds() else perceive_bonds(mol)


def has_3d_coords(mol):
    """True when the molecule carries a 3D conformer to overlay, not a flat drawing."""
    try:
        return mol.GetNumConformers() > 0 and bool(mol.GetConformer().Is3D())
    except (AttributeError, RuntimeError, TypeError):
        return False


# Default Palette
DEFAULT_COLORS = [
    "#FF0000",  # Red
    "#00FF00",  # Green
    "#0000FF",  # Blue
    "#FFFF00",  # Yellow
    "#00FFFF",  # Cyan
    "#FF00FF",  # Magenta
    "#FFA500",  # Orange
    "#800080",  # Purple
]


def _accept_drop_as_copy(event):
    """Accept a file drag as a copy. False, and refused, if the source cannot copy.

    Never acceptProposedAction(): Shift during a drag from Explorer proposes a
    move, and accepting one tells Explorer the file now lives here, so it removes
    the original. A dropped file is only ever read.
    """
    if not event.possibleActions() & Qt.DropAction.CopyAction:
        event.ignore()
        return False
    event.setDropAction(Qt.DropAction.CopyAction)
    event.accept()
    return True


class MoleculeComparator(QWidget):
    def __init__(self, context):
        mw = context.get_main_window()
        super().__init__(mw)  # Parent to mw to ensure close on exit
        self.context = context
        self.mw = mw
        self.setWindowTitle("Molecule Comparator")
        self._closing = False
        self._close_pending = False
        self.molecules = []  # List of dicts: {'name': str, 'mol': Mol, 'color': str, 'scope': str, 'rms': float}

        self.setWindowFlags(Qt.WindowType.Window)
        self.setAcceptDrops(True)
        self.init_ui()

    def init_ui(self):
        layout = QVBoxLayout(self)

        # Molecule List
        header_layout = QHBoxLayout()
        header_layout.addWidget(QLabel("Loaded Molecules:"))
        self.btn_set_ref = QPushButton("Set as Ref")
        self.btn_set_ref.clicked.connect(self.set_as_reference)
        # self.btn_set_ref.setEnabled(False) # Enable/Disable based on selection?
        header_layout.addWidget(self.btn_set_ref)
        layout.addLayout(header_layout)

        self.mol_list = QListWidget()
        layout.addWidget(self.mol_list)

        # Controls
        btn_layout = QHBoxLayout()
        self.btn_add_current = QPushButton("Add Current")
        self.btn_add_current.clicked.connect(self.add_current_molecule)
        self.btn_load_file = QPushButton("Load File...")
        self.btn_load_file.clicked.connect(self.load_from_file)
        self.btn_remove = QPushButton("Remove")
        self.btn_remove.clicked.connect(self.remove_molecule)

        self.btn_redraw = QPushButton("Redraw")
        self.btn_redraw.clicked.connect(self.redraw_visualization)

        btn_layout.addWidget(self.btn_add_current)
        btn_layout.addWidget(self.btn_load_file)
        btn_layout.addWidget(self.btn_remove)
        btn_layout.addWidget(self.btn_redraw)
        layout.addLayout(btn_layout)

        # Global Visualization Settings
        style_layout = QHBoxLayout()
        style_layout.addWidget(QLabel("Global Style:"))
        self.combo_style = QComboBox()
        self.combo_style.addItems(["CPK", "Ball and Stick", "Sticks", "Wireframe"])
        self.combo_style.currentTextChanged.connect(self.change_style)
        self.combo_style.setCurrentIndex(2)  # Default to Sticks
        style_layout.addWidget(self.combo_style)
        layout.addLayout(style_layout)

        # Wireframe Lighting Option
        self.check_wireframe_lighting = QCheckBox("Enable Lighting in Wireframe")
        self.check_wireframe_lighting.setChecked(False)
        self.check_wireframe_lighting.setToolTip(
            "Enable or disable lighting when Wireframe style is selected"
        )
        self.check_wireframe_lighting.stateChanged.connect(
            self.update_wireframe_lighting
        )
        layout.addWidget(self.check_wireframe_lighting)

        # Color Settings (Per Molecule)
        color_group = QGroupBox("Color Settings")
        color_layout = QFormLayout(color_group)

        self.btn_color = QPushButton("Pick Color...")
        self.btn_color.clicked.connect(self.change_color)
        self.combo_scope = QComboBox()
        self.combo_scope.addItems(["Carbon Only", "All Atoms"])
        self.combo_scope.currentIndexChanged.connect(self.change_scope)

        color_layout.addRow("Color:", self.btn_color)
        color_layout.addRow("Scope:", self.combo_scope)
        layout.addWidget(color_group)

        # Alignment Settings
        align_group = QGroupBox("Alignment & RMSD")
        align_layout = QFormLayout(align_group)

        self.combo_align_method = QComboBox()
        self.combo_align_method.addItems(["Substructure (MCS)", "Atom IDs"])
        self.combo_align_method.setCurrentIndex(0)  # Default to MCS

        self.check_ignore_hs = QCheckBox("Ignore Hydrogens")
        self.check_ignore_hs.setChecked(False)
        self.check_ignore_hs.setToolTip("Exclude hydrogen atoms from RMSD calculation")

        self.btn_align = QPushButton("Align & Calculate RMSD")
        self.btn_align.clicked.connect(self.run_alignment)

        align_layout.addRow("Method:", self.combo_align_method)
        align_layout.addRow("", self.check_ignore_hs)
        align_layout.addRow(self.btn_align)
        layout.addWidget(align_group)

        # Results
        self.table_results = QTableWidget()
        self.table_results.setColumnCount(3)
        self.table_results.setHorizontalHeaderLabels(["Molecule", "RMSD (Å)", "Matched atoms"])
        self.table_results.horizontalHeader().setSectionResizeMode(
            QHeaderView.ResizeMode.Stretch
        )
        self.table_results.setEditTriggers(
            QTableWidget.EditTrigger.NoEditTriggers
        )  # Make non-editable
        self.table_results.setSelectionBehavior(
            QTableWidget.SelectionBehavior.SelectRows
        )  # Select full row
        self.table_results.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.table_results.customContextMenuRequested.connect(
            self.show_results_context_menu
        )
        layout.addWidget(QLabel("Results:"))
        layout.addWidget(self.table_results)

        # Result action buttons
        result_btn_layout = QHBoxLayout()
        self.btn_copy_results = QPushButton("Copy Results")
        self.btn_copy_results.clicked.connect(self.copy_results_to_clipboard)
        self.btn_save_results = QPushButton("Save Results...")
        self.btn_save_results.clicked.connect(self.save_results_to_file)
        self.btn_export_png = QPushButton("Export as PNG...")
        self.btn_export_png.clicked.connect(self.export_as_png)
        result_btn_layout.addWidget(self.btn_copy_results)
        result_btn_layout.addWidget(self.btn_save_results)
        result_btn_layout.addWidget(self.btn_export_png)
        result_btn_layout.addStretch()
        layout.addLayout(result_btn_layout)

        # Close Button
        self.btn_close = QPushButton("Close Plugin")
        self.btn_close.clicked.connect(self.close_plugin)
        layout.addWidget(self.btn_close)

        # Events
        self.mol_list.currentRowChanged.connect(self.on_selection_changed)

    def show_results_context_menu(self, pos):
        item = self.table_results.itemAt(pos)
        if not item:
            return

        row = item.row()
        if row < 0 or row >= len(self.molecules):
            return

        menu = QMenu(self)

        action_mol = QAction("Export Coordinates as MOL...", self)
        action_mol.triggered.connect(lambda: self.export_molecule_coords(row, "mol"))
        menu.addAction(action_mol)

        action_xyz = QAction("Export Coordinates as XYZ...", self)
        action_xyz.triggered.connect(lambda: self.export_molecule_coords(row, "xyz"))
        menu.addAction(action_xyz)

        menu.exec(self.table_results.mapToGlobal(pos))

    def export_molecule_coords(self, row, format_type):
        if row < 0 or row >= len(self.molecules):
            return

        entry = self.molecules[row]
        mol = entry["mol"]
        name = entry["name"]

        default_ext = f".{format_type}"
        file_filter = f"{format_type.upper()} File (*{default_ext});;All Files (*)"

        default_name = f"{name}_aligned{default_ext}"

        file_path, _ = QFileDialog.getSaveFileName(
            self.mw,
            f"Export {name} as {format_type.upper()}",
            default_name,
            file_filter,
        )

        if not file_path:
            return

        try:
            # Written through a `with`, and as UTF-8. The file handed to
            # print(file=...) was never closed, so the export was left to
            # whenever the garbage collector got round to it -- and on a
            # non-UTF-8 Windows locale the default encoding could not write a
            # molecule whose name carries an accent at all.
            block = (
                Chem.MolToMolBlock(mol)
                if format_type == "mol"
                else Chem.MolToXYZBlock(mol)
                if format_type == "xyz"
                else None
            )
            if block is not None:
                with open(file_path, "w", encoding="utf-8") as handle:
                    print(block, file=handle)

            QMessageBox.information(self.mw, "Exported", f"Saved to:\n{file_path}")
        except (OSError, RuntimeError, AttributeError, TypeError, ValueError) as e:
            QMessageBox.critical(self.mw, "Error", f"Failed to export:\n{str(e)}")

    def closeEvent(self, event):
        worker = getattr(self, 'worker', None)
        if worker is not None and worker.isRunning():
            self._closing = True
            self._close_pending = True
            worker.requestInterruption()
            event.ignore()
            return
        self._close_pending = False
        self.cleanup_and_close()
        super().closeEvent(event)

    def close_plugin(self):
        self.close()

    def cleanup_and_close(self):
        self._closing = True
        if self.mw is None:
            return
        # Restore original state
        if hasattr(self.mw.view_3d_manager, "_plugin_color_overrides"):
            self.mw.view_3d_manager._plugin_color_overrides = {}

        mol = self.context.current_molecule
        if mol:
            self.context.draw_molecule_3d(mol)
        else:
            self.context.plotter.clear()

        self.exit_3d_only_mode()

    def add_current_molecule(self):
        worker = getattr(self, 'worker', None)
        if worker is not None and worker.isRunning():
            return
        mol = self.context.current_molecule
        if not mol:
            QMessageBox.warning(self.mw, "Error", "No molecule loaded in Main Window.")
            return

        if not has_3d_coords(mol):
            QMessageBox.warning(
                self.mw,
                "No 3D coordinates",
                "The current molecule has no 3D structure yet.\n"
                "Convert it to 3D first, then add it here.",
            )
            return

        # Create a copy to preserve state
        mol_copy = Chem.Mol(mol)

        # Determine name
        name = ""
        if mol.HasProp("_Name"):
            name = mol.GetProp("_Name")

        if not name:
            name = f"Mol {len(self.molecules) + 1}"

        # Determine Color (cycle)
        color = DEFAULT_COLORS[len(self.molecules) % len(DEFAULT_COLORS)]

        entry = {
            "name": name,
            "mol": mol_copy,
            "color": color,
            "scope": "Carbon Only",  # Default per user pref seems to be customization, start with Carbon
            "rms": None,
        }

        self.molecules.append(entry)
        self.update_list()
        self.update_visualization()
        self.update_wireframe_lighting()
        self.reset_view()

    def load_from_file(self):
        file_paths, _ = QFileDialog.getOpenFileNames(
            self.mw,
            "Open Molecule Files",
            "",
            "Molecule Files (*.mol *.sdf *.pdb *.xyz *.mol2);;All Files (*)",
        )

        if not file_paths:
            return

        self.add_molecules_from_paths(file_paths)

    def _read_molecules(self, file_path):
        """Return [(name, mol), ...] read from one file; empty if none loaded.

        An SDF record that RDKit cannot read is returned with None as molecule.
        """
        ext = os.path.splitext(file_path)[1].lower()
        base = os.path.basename(file_path)

        if ext == ".sdf":
            # An SDF routinely holds a whole set of conformers or candidates,
            # and loading only its first record threw the rest away silently.
            records = []
            for index, mol in enumerate(Chem.SDMolSupplier(file_path, removeHs=False)):
                if mol is None:
                    records.append((f"{base} #{index + 1}", None))
                    continue
                name = mol.GetProp("_Name") if mol.HasProp("_Name") else ""
                records.append((name.strip() or f"{base} #{index + 1}", mol))
            if len(records) == 1:
                records[0] = (base, records[0][1])
            return records

        if ext == ".mol":
            mol = Chem.MolFromMolFile(file_path, removeHs=False)
        elif ext == ".pdb":
            mol = Chem.MolFromPDBFile(file_path, removeHs=False)
        elif ext == ".mol2":
            mol = Chem.MolFromMol2File(file_path, removeHs=False)
        else:
            # Unknown extensions get one attempt as XYZ, which is the format
            # people most often save under some other name.
            mol = mol_from_xyz_text(read_text_flexible(file_path), self.mw)

        return [(base, mol)] if mol else []

    def add_molecule_from_path(self, file_path):
        """Load one file and append every molecule it holds."""
        self.add_molecules_from_paths([file_path])

    def add_molecules_from_paths(self, file_paths):
        worker = getattr(self, 'worker', None)
        if worker is not None and worker.isRunning():
            return
        added = 0
        problems = []

        for file_path in file_paths:
            try:
                records = self._read_molecules(file_path)
            except (
                OSError,
                RuntimeError,
                ValueError,
                TypeError,
                AttributeError,
                KeyError,
            ) as exc:
                problems.append(f"{os.path.basename(file_path)}: {exc}")
                continue

            unreadable = [name for name, mol in records if mol is None]
            if unreadable and len(unreadable) < len(records):
                shown = ", ".join(unreadable[:5])
                problems.append(
                    f"{os.path.basename(file_path)}: {len(unreadable)} of "
                    f"{len(records)} records could not be read ({shown}"
                    + (", ...)" if len(unreadable) > 5 else ")")
                )
            records = [(name, mol) for name, mol in records if mol is not None]

            if not records:
                problems.append(
                    f"{os.path.basename(file_path)}: no molecule could be read"
                )
                continue

            for name, mol in records:
                try:
                    Chem.SanitizeMol(mol)
                except (RuntimeError, AttributeError, ValueError) as _e:
                    logging.warning("[molecule_comparator.py] sanitize failed: %s", _e)

                if not has_3d_coords(mol):
                    # Everything here works on coordinates, so a molecule with
                    # no conformer would silently pile up on the origin.
                    problems.append(
                        f"{name}: no 3D coordinates to overlay (flat 2D structure?)"
                    )
                    continue

                self.molecules.append(
                    {
                        "name": name,
                        "mol": mol,
                        "color": DEFAULT_COLORS[
                            len(self.molecules) % len(DEFAULT_COLORS)
                        ],
                        "scope": "Carbon Only",
                        "rms": None,
                    }
                )
                added += 1

        if added:
            self.update_list()
            self.update_visualization()
            self.update_wireframe_lighting()
            self.reset_view()

        if problems:
            QMessageBox.warning(
                self.mw,
                "Some files were skipped" if added else "Could not load",
                "\n".join(problems),
            )

    def set_as_reference(self):
        worker = getattr(self, 'worker', None)
        if worker is not None and worker.isRunning():
            return
        row = self.mol_list.currentRow()
        if row <= 0:
            return

        # Move selected to top
        item = self.molecules.pop(row)
        self.molecules.insert(0, item)
        self._clear_results()
        self.update_list()
        self.update_visualization()
        self.update_wireframe_lighting()
        self.reset_view()

    @staticmethod
    def _dropped_files(mime_data):
        """Local files from a drag; directories and non-file URLs are dropped."""
        paths = []
        for url in mime_data.urls():
            file_path = url.toLocalFile()
            if file_path and os.path.isfile(file_path):
                paths.append(file_path)
        return paths

    def dragEnterEvent(self, event):
        if event.mimeData().hasUrls():
            _accept_drop_as_copy(event)

    def dragMoveEvent(self, event):
        if event.mimeData().hasUrls():
            _accept_drop_as_copy(event)

    def dropEvent(self, event):
        paths = self._dropped_files(event.mimeData())
        if not paths:
            event.ignore()
            return
        if _accept_drop_as_copy(event):
            QTimer.singleShot(0, self, lambda: self._load_dropped_paths(paths))

    def _load_dropped_paths(self, paths):
        if not self._closing:
            self.add_molecules_from_paths(paths)

    def remove_molecule(self):
        worker = getattr(self, 'worker', None)
        if worker is not None and worker.isRunning():
            return
        row = self.mol_list.currentRow()
        if row >= 0:
            self.molecules.pop(row)
            if row == 0:
                self._clear_results()
            if not self.molecules and hasattr(
                getattr(self.mw, "view_3d_manager", None), "_plugin_color_overrides"
            ):
                # The main window's molecule is shown again, in its own colors.
                self.mw.view_3d_manager._plugin_color_overrides = {}
            self.update_list()
            self.update_visualization()
            self.update_wireframe_lighting()
            self.reset_view()

    def _clear_results(self):
        """Forget every RMSD: they were relative to another reference."""
        for entry in self.molecules:
            entry["rms"] = None
            for key in ("matched", "of", "loose", "limited"):
                entry[key] = None

    def update_list(self):
        self.update_results_table()
        self.mol_list.clear()
        for i, entry in enumerate(self.molecules):
            ref_mark = " (Ref)" if i == 0 else ""
            self.mol_list.addItem(f"{entry['name']}{ref_mark}")

        # Select last if added
        if self.molecules:
            self.mol_list.setCurrentRow(len(self.molecules) - 1)

    def on_selection_changed(self, row):
        if row < 0 or row >= len(self.molecules):
            self.btn_color.setEnabled(False)
            self.combo_scope.setEnabled(False)
            return

        self.btn_color.setEnabled(True)
        self.combo_scope.setEnabled(True)

        entry = self.molecules[row]
        # Update UI to reflect entry state
        # Set button style with automatic text color based on background brightness
        text_color = self._get_text_color_for_background(entry["color"])
        self.btn_color.setStyleSheet(
            f"background-color: {entry['color']}; color: {text_color};"
        )

        scope_idx = self.combo_scope.findText(entry["scope"])
        if scope_idx >= 0:
            self.combo_scope.blockSignals(True)
            self.combo_scope.setCurrentIndex(scope_idx)
            self.combo_scope.blockSignals(False)

    def change_color(self):
        row = self.mol_list.currentRow()
        if row < 0:
            return

        entry = self.molecules[row]
        curr_color = QColor(entry["color"])
        new_color = QColorDialog.getColor(curr_color, self.mw, "Select Molecule Color")

        if new_color.isValid():
            entry["color"] = new_color.name()
            text_color = self._get_text_color_for_background(entry["color"])
            self.btn_color.setStyleSheet(
                f"background-color: {entry['color']}; color: {text_color};"
            )
            self.update_visualization()
            self.update_wireframe_lighting()

    def _get_text_color_for_background(self, color_hex):
        """Calculate the best text color (black or white) for a given background color.

        Uses relative luminance formula to determine readability.
        """
        try:
            # Remove '#' if present
            hex_color = color_hex.lstrip("#")

            # Convert to RGB
            r = int(hex_color[0:2], 16) / 255.0
            g = int(hex_color[2:4], 16) / 255.0
            b = int(hex_color[4:6], 16) / 255.0

            # Calculate relative luminance (ITU-R BT.709)
            luminance = 0.2126 * r + 0.7152 * g + 0.0722 * b

            # Return white text for dark backgrounds, black for light backgrounds
            return "white" if luminance < 0.5 else "black"
        except (IndexError, TypeError, ValueError):
            # Fallback to black if parsing fails
            return "black"

    def redraw_visualization(self):
        """Redraw visualization and apply lighting settings."""
        self.update_visualization()
        self.update_wireframe_lighting()

    def change_scope(self):
        row = self.mol_list.currentRow()
        if row < 0:
            return

        entry = self.molecules[row]
        entry["scope"] = self.combo_scope.currentText()
        self.update_visualization()
        self.update_wireframe_lighting()

    def run_alignment(self):
        worker = getattr(self, 'worker', None)
        if worker is not None and worker.isRunning():
            return
        self._closing = False
        if len(self.molecules) < 2:
            return

        ref_entry = self.molecules[0]
        # Reset reference RMSD
        ref_entry["rms"] = 0.0

        # Prepare Data for Worker
        target_entries = []  # List of (index, mol)
        for i in range(1, len(self.molecules)):
            target_entries.append((i, self.molecules[i]["mol"]))

        if not target_entries:
            return

        method = self.combo_align_method.currentText()
        ignore_hs = self.check_ignore_hs.isChecked()

        # Setup Progress Dialog
        self.progress_dialog = QProgressDialog(
            "Initializing alignment...", "Stop", 0, len(target_entries), self.mw
        )
        self.progress_dialog.setWindowTitle("Alignment Progress")
        self.progress_dialog.setWindowModality(Qt.WindowModality.WindowModal)
        self.progress_dialog.setMinimumDuration(0)  # Show immediately
        self.progress_dialog.setValue(0)

        # Setup Worker
        self.worker = AlignmentWorker(
            ref_entry["mol"], target_entries, method, ignore_hs
        )

        # Connect Signals
        self.worker.progress.connect(self.update_progress)
        self.worker.finished_signal.connect(self.on_alignment_finished)
        self.worker.error_signal.connect(self.on_alignment_error)
        self.progress_dialog.canceled.connect(self.worker.requestInterruption)

        self._alignment_entries = tuple(self.molecules)
        self.worker.finished.connect(self._alignment_stopped)
        for button in (self.btn_align, self.btn_add_current, self.btn_load_file, self.btn_remove, self.btn_set_ref):
            button.setEnabled(False)
        # Start
        self.worker.start()

    @Slot()
    def _alignment_stopped(self):
        for button in (self.btn_align, self.btn_add_current, self.btn_load_file, self.btn_remove, self.btn_set_ref):
            button.setEnabled(True)
        if self._close_pending:
            QTimer.singleShot(0, self, self.close)

    def showEvent(self, event):
        self._closing = False
        super().showEvent(event)

    @Slot(int, int, str)
    def update_progress(self, current, total, message):
        if self.progress_dialog.wasCanceled():
            return
        self.progress_dialog.setMaximum(total)
        self.progress_dialog.setValue(current)
        self.progress_dialog.setLabelText(message)

    @Slot(list)
    def on_alignment_finished(self, results):
        if self._closing:
            self.progress_dialog.close()
            return
        snapshot = getattr(self, '_alignment_entries', None)
        if self.progress_dialog.wasCanceled() or (snapshot is not None and
                (len(snapshot) != len(self.molecules) or any(a is not b for a, b in zip(snapshot, self.molecules)))):
            self.progress_dialog.close()
            return
        # Update Data
        for res in results:
            idx = res["index"]
            if idx < len(self.molecules):
                self.molecules[idx]["mol"] = res["mol"]
                self.molecules[idx]["rms"] = res["rms"]
                for key in ("matched", "of", "loose", "limited"):
                    self.molecules[idx][key] = res.get(key)

        # self.progress_dialog.display() # Ensure events processed
        self.progress_dialog.close()

        self.update_results_table()
        self.update_visualization()
        self.update_wireframe_lighting()

        # Say what happened: an unmatched pair used to leave nothing but an
        # "N/A" cell, with no hint that the method was the problem.
        success_count = sum(1 for r in results if r["rms"] != -1.0)
        fallbacks = sum(1 for r in results if r.get("fallback"))
        message = f"Aligned {success_count} of {len(results)} molecule(s)"
        if fallbacks:
            message += f" ({fallbacks} matched by atom order: no bonds to compare)"
        if success_count < len(results):
            if any(r.get("method") == "Atom IDs" for r in results):
                message += (
                    " — N/A: other atoms or another atom order than the reference; "
                    "try the Substructure (MCS) method"
                )
            else:
                message += " — unmatched molecules show N/A; try the Atom IDs method"
        failed = sum(1 for r in results if r.get("error"))
        if failed:
            message += f"; RDKit could not process {failed}"
        limited = sum(1 for r in results if r.get("limited"))
        if limited:
            message += f"; search limit reached for {limited}, RMSD may be too high"
        loose = sum(1 for r in results if r.get("loose"))
        if loose:
            message += f"; {loose} matched ignoring valence/bond order"
        poor = [
            self.molecules[r["index"]]["name"]
            for r in results
            if r.get("matched") and r.get("of")
            and r["matched"] < MIN_MCS_COVERAGE * r["of"]
            and r["index"] < len(self.molecules)
        ]
        self.context.show_status_message(message, 5000)
        if poor:
            # A tiny common substructure always fits to ~0 Å, so the RMSD
            # alone looks excellent while the overlay is wrong. Say so.
            QMessageBox.warning(
                self,
                "Low MCS coverage",
                "The common substructure covers less than "
                f"{int(MIN_MCS_COVERAGE * 100)}% of the atoms for:\n\n"
                + "\n".join(poor)
                + "\n\nTheir RMSD is computed on that small fragment only and "
                "does not describe the whole molecule.",
            )

    @Slot(str)
    def on_alignment_error(self, message):
        self.progress_dialog.close()
        if self._closing:
            return
        QMessageBox.critical(
            self.mw,
            "Alignment Error",
            f"An error occurred during alignment:\n{message}",
        )

    def update_results_table(self):
        self.table_results.setRowCount(len(self.molecules))
        for i, entry in enumerate(self.molecules):
            self.table_results.setItem(i, 0, QTableWidgetItem(entry["name"]))
            rms_val = entry["rms"]
            rms_str = (
                f"{rms_val:.4f}"
                if rms_val is not None and rms_val >= 0
                else ("N/A" if rms_val == -1.0 else "-")
            )
            self.table_results.setItem(i, 1, QTableWidgetItem(rms_str))
            self.table_results.setItem(i, 2, QTableWidgetItem(mcs_coverage_text(entry)))

    def copy_results_to_clipboard(self):
        """Copy results table to clipboard as tab-separated text."""
        if not self.molecules:
            return

        # Create tab-separated text
        lines = ["Molecule\tRMSD (Å)\tMatched atoms"]
        for entry in self.molecules:
            name = entry["name"]
            rms_val = entry["rms"]
            rms_str = (
                f"{rms_val:.4f}"
                if rms_val is not None and rms_val >= 0
                else ("N/A" if rms_val == -1.0 else "-")
            )
            lines.append(f"{name}\t{rms_str}\t{mcs_coverage_text(entry)}")

        text = "\n".join(lines)

        # Copy to clipboard
        clipboard = QApplication.clipboard()
        clipboard.setText(text)

        # Show confirmation
        self.context.show_status_message("Results copied to clipboard", 3000)

    def save_results_to_file(self):
        """Save results table to a CSV file."""
        if not self.molecules:
            QMessageBox.warning(self.mw, "No Data", "No results to save.")
            return

        # Open file dialog
        file_path, _ = QFileDialog.getSaveFileName(
            self.mw,
            "Save Results",
            "",
            "CSV Files (*.csv);;Text Files (*.txt);;All Files (*)",
        )

        if not file_path:
            return

        try:
            with open(file_path, "w", encoding="utf-8", newline="") as f:
                writer = csv.writer(f)
                writer.writerow(["Molecule", "RMSD (Å)", "Matched atoms"])
                for entry in self.molecules:
                    rms = entry["rms"]
                    value = f"{rms:.4f}" if rms is not None and rms >= 0 else ("N/A" if rms == -1.0 else "-")
                    writer.writerow([entry["name"], value, mcs_coverage_text(entry)])

            # Show confirmation
            QMessageBox.information(self.mw, "Saved", f"Results saved to:\n{file_path}")
        except Exception as e:
            QMessageBox.critical(self.mw, "Error", f"Failed to save file:\n{str(e)}")

    def export_as_png(self):
        """Export the current 3D visualization as a PNG image."""
        if not self.molecules:
            QMessageBox.warning(self.mw, "No Data", "No molecules to export.")
            return

        # Create custom dialog for export options
        dialog = QDialog(self.mw)
        dialog.setWindowTitle("Export Settings")
        layout = QVBoxLayout(dialog)

        # Transparent background option
        check_transparent = QCheckBox("Transparent Background")
        check_transparent.setChecked(True)  # Default to transparent
        layout.addWidget(check_transparent)

        # Dialog buttons
        buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel
        )
        buttons.accepted.connect(dialog.accept)
        buttons.rejected.connect(dialog.reject)
        layout.addWidget(buttons)

        # Show dialog
        if dialog.exec() != QDialog.DialogCode.Accepted:
            return

        transparent = check_transparent.isChecked()

        # Open file dialog with default filename
        file_path, _ = QFileDialog.getSaveFileName(
            self.mw,
            "Export as PNG",
            "molecule_comparison.png",
            "PNG Files (*.png);;All Files (*)",
        )

        if not file_path:
            return

        # Ensure .png extension
        if not file_path.lower().endswith(".png"):
            file_path += ".png"

        try:
            # Save screenshot using PyVista
            # # [DIRECT ACCESS] to plotter
            self.context.plotter.screenshot(file_path, transparent_background=transparent)

            # Show confirmation
            QMessageBox.information(
                self.mw, "Exported", f"Image saved to:\n{file_path}"
            )
        except (RuntimeError, AttributeError, KeyError, ValueError) as e:
            QMessageBox.critical(self.mw, "Error", f"Failed to export image:\n{str(e)}")

    def update_visualization(self):
        # Combine all molecules
        if not self.molecules:
            # Nothing to overlay: show the main window's own molecule. Drawing
            # None would also make the host forget its current molecule, and a
            # structure that exists only in 3D would be lost.
            self.context.draw_molecule_3d(self.context.current_molecule)
            return

        combined_mol = Chem.Mol()

        current_atom_offset = 0

        for entry in self.molecules:
            mol = entry["mol"]

            # Combine
            if combined_mol.GetNumAtoms() == 0:
                combined_mol = Chem.Mol(mol)
            else:
                combined_mol = Chem.CombineMols(combined_mol, mol)

            current_atom_offset += mol.GetNumAtoms()

        # Draw the combined molecule first
        self.context.draw_molecule_3d(combined_mol)

        # Then apply colors using the API
        controller = self.context.get_3d_controller()
        if controller:
            colors = {}
            current_atom_offset = 0
            for entry in self.molecules:
                mol = entry["mol"]
                color_hex = entry["color"]
                scope = entry["scope"]

                for atom in mol.GetAtoms():
                    # Global index in the combined molecule
                    global_idx = current_atom_offset + atom.GetIdx()

                    apply_color = False
                    if scope == "All Atoms":
                        apply_color = True
                    elif scope == "Carbon Only":
                        if atom.GetAtomicNum() == 6:
                            apply_color = True

                    if apply_color:
                        colors[global_idx] = color_hex

                current_atom_offset += mol.GetNumAtoms()

            # In one call: each set_atom_color would redraw the main window's
            # molecule, which is slow atom by atom.
            try:
                controller.set_atom_colors(colors)
            except Exception as e:
                logging.warning("Failed to set atom color: %s", e)

            # Trigger redraw after colors are set
            self.context.draw_molecule_3d(combined_mol)
        else:
            # Fallback to direct access if controller not available (legacy)
            color_overrides = {}
            current_atom_offset = 0
            for entry in self.molecules:
                mol = entry["mol"]
                color_hex = entry["color"]
                scope = entry["scope"]

                for atom in mol.GetAtoms():
                    global_idx = current_atom_offset + atom.GetIdx()

                    apply_color = False
                    if scope == "All Atoms":
                        apply_color = True
                    elif scope == "Carbon Only":
                        if atom.GetAtomicNum() == 6:
                            apply_color = True

                    if apply_color:
                        color_overrides[global_idx] = color_hex

                current_atom_offset += mol.GetNumAtoms()

            self.mw.view_3d_manager._plugin_color_overrides = color_overrides
            self.context.draw_molecule_3d(combined_mol)

    def _find_style_tool_button(self):
        """Helper to find the Main Window's 3D Style QToolButton."""
        try:
            # It's likely in a toolbar
            for btn in self.mw.findChildren(QToolButton):
                if "3D Style" in btn.text():
                    return btn
        except Exception as _e:
            logging.warning("[molecule_comparator.py:907] silenced: %s", _e)
        return None

    def _find_style_actions(self):
        """Helper to find style-related QActions in the Main Window."""
        actions = []
        try:
            # Search all actions in main window
            for action in self.mw.findChildren(QAction):
                # We check the text of the action
                txt = action.text().replace("&", "")

                # Exclude specific settings dialog opener if we want to keep it enabled
                # But here we want to FIND it for potential disabling or checking?
                # User asked to keep "3D View Settings" enabled (toolbar only setting is wrong).
                # But "Style" actions inside the button should be identified.

                if (
                    ("Ball" in txt and "Stick" in txt)
                    or ("CPK" in txt)
                    or ("Wireframe" in txt)
                    or ("Stick" in txt)
                ):
                    # Filter out unrelated actions if strictly necessary, but names are usually specific
                    actions.append(action)
        except Exception as _e:
            logging.warning("[molecule_comparator.py:928] silenced: %s", _e)
        return actions

    def change_style(self, style_name):
        # Update Main Window Style using explicit mapping
        mapping = {
            "CPK": "cpk",
            "Ball and Stick": "ball_and_stick",
            "Sticks": "stick",
            "Wireframe": "wireframe",
        }
        style_id = mapping.get(style_name, "ball_and_stick")

        # Update View 3D component via the manager (Fixed for V3)
        if hasattr(self.mw, "view_3d_manager"):
            self.mw.view_3d_manager.set_3d_style(style_id)

        # Sync with Main Window Actions (Visual Checkmark)
        try:
            for action in self._find_style_actions():
                txt = action.text().replace("&", "")
                match = False
                if style_name == "CPK" and "CPK" in txt:
                    match = True
                elif style_name == "Wireframe" and "Wireframe" in txt:
                    match = True
                elif (
                    (style_name == "Sticks" or style_name == "Stick")
                    and "Stick" in txt
                    and "Ball" not in txt
                ):
                    match = True
                elif (
                    (style_name == "Ball and Stick" or style_name == "Ball & Stick")
                    and "Ball" in txt
                    and "Stick" in txt
                ):
                    match = True

                if match:
                    # Block signals to prevent recursion if the action triggers style change again
                    was_blocked = action.blockSignals(True)
                    action.setChecked(True)
                    action.blockSignals(was_blocked)
        except Exception as _e:
            logging.warning("[molecule_comparator.py:961] silenced: %s", _e)

        self.update_visualization()

        # Apply wireframe lighting setting AFTER visualization update
        # so it's not reset by redraw
        self.update_wireframe_lighting()

    def update_wireframe_lighting(self):
        """Control lighting based on current style and wireframe lighting checkbox."""
        try:
            current_style = self.combo_style.currentText()

            # If Wireframe mode, apply checkbox setting
            if current_style == "Wireframe":
                enable_lighting = self.check_wireframe_lighting.isChecked()
            else:
                # For other styles, always enable lighting
                enable_lighting = True

            # Control lighting by setting actor properties
            # This is the correct way to enable/disable lighting in VTK/PyVista
            actors = self.context.plotter.renderer.GetActors()
            if actors:
                actors.InitTraversal()
                for i in range(actors.GetNumberOfItems()):
                    actor = actors.GetNextItem()
                    if actor and hasattr(actor, "GetProperty"):
                        prop = actor.GetProperty()
                        if prop:
                            # Enable/disable lighting for this actor
                            prop.SetLighting(enable_lighting)

            # Render to apply changes
            self.context.plotter.render()
        except Exception as e:
            # Silently handle if plotter doesn't support lighting control
            logging.warning("[molecule_comparator.py:998] silenced: %s", e)

    def reset_view(self):
        # Use a timer to ensure the view is reset AFTER the visualization update is fully rendered/processed.
        def _do_reset():
            if getattr(self, "_closing", False):
                # The dialog was closed inside the delay; the plotter it would
                # reset belongs to the main window again by now.
                return
            try:
                self.context.reset_3d_camera()
                self.context.plotter.render()
            except (RuntimeError, AttributeError, KeyError, ValueError) as _e:
                logging.warning("[molecule_comparator.py:1010] silenced: %s", _e)

        QTimer.singleShot(100, self, _do_reset)

    def enter_3d_only_mode(self):
        # Save current splitter state if not already collapsed (approximately)
        if hasattr(self.mw, "splitter"):
            current_sizes = self.mw.init_manager.splitter.sizes()
            # Assuming [left, right] or similar. If > 0, left pane is visible.
            if len(current_sizes) >= 2 and current_sizes[0] > 0:
                self.saved_splitter_sizes = current_sizes
                # Collapse left (index 0)
                # We can try setting strict 0.
                self.mw.init_manager.splitter.setSizes([0, 10000])

        # Disable 3D Drag (Edit Mode)
        if hasattr(self.mw.ui_manager, "toggle_3d_edit_mode"):
            self.mw.ui_manager.toggle_3d_edit_mode(False)
        if hasattr(self.mw.init_manager, "edit_3d_action"):
            self.mw.init_manager.edit_3d_action.setEnabled(False)

        # Disable Main Window Style Button (The Toolbar Button)
        btn = self._find_style_tool_button()
        if btn:
            btn.setEnabled(False)

        # Disable specific Style Actions (Just in case they are accessible elsewhere)
        for action in self._find_style_actions():
            action.setEnabled(False)

    def exit_3d_only_mode(self):
        # Restore splitter state if saved
        if (
            getattr(self, "saved_splitter_sizes", None) is not None
            and self.saved_splitter_sizes
        ):
            if hasattr(self.mw, "splitter"):
                self.mw.init_manager.splitter.setSizes(self.saved_splitter_sizes)
            self.saved_splitter_sizes = None

        # Re-enable 3D Drag Action
        if hasattr(self.mw.init_manager, "edit_3d_action"):
            self.mw.init_manager.edit_3d_action.setEnabled(True)

        # Re-enable Main Window Style Button
        btn = self._find_style_tool_button()
        if btn:
            btn.setEnabled(True)

        # Re-enable Style Actions
        for action in self._find_style_actions():
            action.setEnabled(True)


def _window_alive(win):
    """True if the window still has a live C++ object behind it."""
    try:
        win.isVisible()
        return True
    except RuntimeError:
        return False


def initialize(context):
    """V3 entry point. Menu action is added automatically by run()."""
    global PLUGIN_CONTEXT
    PLUGIN_CONTEXT = context

    def on_reset():
        mw = context.get_main_window()
        win = getattr(mw, "molecule_comparator_window", None)
        if win is not None and _window_alive(win):
            win.close()

    context.register_document_reset_handler(on_reset)


def run(mw):
    """Primary entry point (Automatic menu action)."""
    if hasattr(mw, "host"):
        mw = mw.host
    context = PLUGIN_CONTEXT
    if not context:
        return

    win = getattr(mw, "molecule_comparator_window", None)
    if win is None or not _window_alive(win):
        # A window whose C++ side is gone still leaves the attribute behind,
        # and every later call on it raises instead of reopening the dialog.
        win = MoleculeComparator(context)
        mw.molecule_comparator_window = win
    if win.isVisible():
        win.close()
    else:
        win.show()
        win.raise_()
        win.enter_3d_only_mode()
