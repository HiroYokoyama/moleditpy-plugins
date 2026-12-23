from PySide6.QtWidgets import QMessageBox
from rdkit import Chem
from rdkit.Chem import rdMolTransforms

PLUGIN_VERSION = "2026.12.24"
PLUGIN_SUPPORTED_MOLEDITPY_VERSION = ">=5.0.0, <6.0.0"
PLUGIN_AUTHOR = "HiroYokoyama"
PLUGIN_DESCRIPTION = "A geometric tool for straightening alkyl chains."
PLUGIN_NAME = "All-Trans Optimizer"

# Backbone atoms allowed in the chain being straightened.
# C, N, O, F(as terminal only), P, S, Si, Cl/Br/I are common in organic backbones.
# The central (rotated) atoms are restricted to elements that actually form chains;
# terminal reference atoms may be any heavy atom.
_CENTRAL_ELEMENTS = "#6,#7,#8,#15,#16,#14"

# Central atom: a chain-forming element that is NOT part of a double/triple bond
# (excludes carbonyls, imines, nitro, etc. so we only rotate genuine single bonds).
_CENTRAL_ATOM = f"[{_CENTRAL_ELEMENTS};!$([*]=*);!$([*]#*)]"

# terminal - central -!@ central - terminal
# The central bond must be a single, acyclic bond (a rotatable backbone bond).
_ALL_TRANS_SMARTS = f"[!#1]-{_CENTRAL_ATOM}-;!@{_CENTRAL_ATOM}-[!#1]"


def _main_chain_atoms(mol):
    """Atom indices on the longest heavy-atom path (the backbone).

    Uses the topological distance matrix rather than all-pairs shortest
    paths, so this stays O(n^2) on large molecules.
    """
    heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    if len(heavy) < 2:
        return set(heavy)

    dmat = Chem.GetDistanceMatrix(mol)
    best_pair, best_dist = (heavy[0], heavy[1]), -1.0
    for pos, i in enumerate(heavy):
        for j in heavy[pos + 1 :]:
            d = dmat[i][j]
            # Disconnected atoms get a huge sentinel distance, not a real path.
            if d > best_dist and d < mol.GetNumAtoms():
                best_dist, best_pair = d, (i, j)

    return set(Chem.rdmolops.GetShortestPath(mol, best_pair[0], best_pair[1]))


def _select_torsions(matches, backbone=None):
    """Keep exactly one torsion quartet per rotatable central bond.

    A branched backbone atom produces several matches that share the same
    central bond (idx2-idx3). Applying all of them would make each
    SetDihedralDeg undo the previous one for that bond, so we keep only one
    quartet per central bond.

    When ``backbone`` is given, the quartet whose reference atoms both lie on
    it wins. Taking the first match instead straightened a substituent and
    left the main chain bent -- 3-ethylnonane kept a 62 degree backbone
    dihedral. Ties keep the earlier match, so the result stays deterministic.
    """
    best = {}
    order = []
    for match in matches:
        idx1, idx2, idx3, idx4 = match
        bond_key = (idx2, idx3) if idx2 <= idx3 else (idx3, idx2)
        if backbone is None:
            score = 0
        else:
            score = (idx1 in backbone) + (idx4 in backbone)
        if bond_key not in best:
            best[bond_key] = (score, match)
            order.append(bond_key)
        elif score > best[bond_key][0]:
            best[bond_key] = (score, match)
    return [best[key][1] for key in order]


# Closest approach (A) of atoms more than three bonds apart that counts as free
# of clashes. H...H contacts in a relaxed alkane are about 2.5 A.
_CLASH_DISTANCE = 2.0


def _closest_contact(mol, bond=None):
    """Shortest distance between atoms more than three bonds apart.

    With ``bond`` (two atom indices of an acyclic bond) only pairs on opposite
    sides of that bond count.
    """
    topology = Chem.GetDistanceMatrix(mol)
    distances = Chem.Get3DDistanceMatrix(mol, force=True)
    if bond is not None:
        side = topology[bond[1]] < topology[bond[0]]
        topology = topology[side][:, ~side]
        distances = distances[side][:, ~side]
    contacts = distances[topology > 3]
    return float(contacts.min()) if contacts.size else float("inf")


def _straighten(mol, conf, torsions, backbone):
    """Set the main chain to 180 degrees, then each branch bond.

    A branch bond is set to 180 degrees too, unless that folds the branch onto
    the rest of the molecule; then the staggered angle with the most room wins.
    """
    main = [t for t in torsions if backbone.issuperset(t)]
    for torsion in main:
        rdMolTransforms.SetDihedralDeg(conf, *torsion, 180.0)

    for torsion in torsions:
        if torsion in main:
            continue
        contacts = []
        for angle in (180.0, 60.0, -60.0):
            rdMolTransforms.SetDihedralDeg(conf, *torsion, angle)
            contacts.append((_closest_contact(mol, torsion[1:3]), angle))
            if contacts[-1][0] >= _CLASH_DISTANCE:
                break
        else:
            best = max(contacts, key=lambda c: c[0])
            rdMolTransforms.SetDihedralDeg(conf, *torsion, best[1])


def run_plugin(context):
    """Straighten the acyclic chains of the current molecule to all-trans.

    Supports carbon chains as well as chains containing heteroatoms
    (ethers, alcohols, amines, thioethers, phosphates, ...).
    """
    mw = context.get_main_window()
    mol = context.current_mol

    if not mol:
        QMessageBox.warning(mw, PLUGIN_NAME, "No molecule loaded.")
        return

    try:
        # Require existing 3D coordinates; do not fabricate them.
        if mol.GetNumConformers() == 0:
            QMessageBox.warning(mw, PLUGIN_NAME, "Molecule has no 3D coordinates.")
            return

        conf = mol.GetConformer()

        patt = Chem.MolFromSmarts(_ALL_TRANS_SMARTS)
        matches = mol.GetSubstructMatches(patt)
        backbone = _main_chain_atoms(mol)
        torsions = _select_torsions(matches, backbone)

        if not torsions:
            QMessageBox.information(
                mw, PLUGIN_NAME, "No rotatable chain torsions found."
            )
            return

        before = _closest_contact(mol)
        _straighten(mol, conf, torsions, backbone)
        closest = _closest_contact(mol)

        # Push updated molecule back so 3D view redraws with new coordinates
        context.current_mol = mol
        context.refresh_3d_view()

        # Push undo state via V3 API
        context.push_undo_checkpoint()

        message = f"Applied All-Trans to {len(torsions)} torsions."
        context.show_status_message(message)
        if closest < min(before, _CLASH_DISTANCE):
            message += (
                f"\n\nThe closest contact is now {closest:.2f} \u00c5. "
                "Optimize the structure before using it."
            )
        QMessageBox.information(mw, PLUGIN_NAME, message)

    except Exception as e:
        QMessageBox.critical(mw, PLUGIN_NAME, f"Error: {str(e)}")


def initialize(context):
    context.add_menu_action("3D Edit/All-Trans Optimizer", lambda: run_plugin(context))
