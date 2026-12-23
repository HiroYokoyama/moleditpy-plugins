from PySide6.QtWidgets import QApplication, QMessageBox
from PySide6.QtCore import QPointF
from rdkit import Chem
from rdkit.Chem import AllChem
import sys
import logging

# --- Plugin Basic Information ---
PLUGIN_NAME = "Paste from ChemDraw"
PLUGIN_VERSION = "2026.12.24"
PLUGIN_SUPPORTED_MOLEDITPY_VERSION = ">=5.0.0, <6.0.0"
PLUGIN_AUTHOR = "HiroYokoyama"
PLUGIN_DESCRIPTION = "Paste chemical structures from ChemDraw clipboard data. Developed on ChemDraw version 25.5."
PLUGIN_CONTEXT = None


def initialize(context):
    """
    Modern plugin initialization hook.
    Registers the paste action in the Edit menu with Ctrl+Shift+V shortcut.
    """
    global PLUGIN_CONTEXT
    PLUGIN_CONTEXT = context
    context.add_menu_action(
        "Edit/Paste from ChemDraw", lambda: run(context), shortcut="Ctrl+Shift+V"
    )


def run(context):
    """
    Main entry point for ChemDraw paste logic.
    Supports both V3 PluginContext and Legacy MainWindow.
    """
    # 0. Context/Main Window resolution
    if not hasattr(context, "get_main_window"):
        context = PLUGIN_CONTEXT
        if not context:
            return
    mw = context.get_main_window()
    if hasattr(mw, "host"):
        mw = mw.host

    main_window = mw

    # 1. クリップボード準備
    app = QApplication.instance()
    if app is None:
        app = QApplication(sys.argv)

    clipboard = app.clipboard()
    mime_data = clipboard.mimeData()
    if mime_data is None:
        QMessageBox.warning(
            main_window, PLUGIN_NAME, "No valid MDLCT data found in clipboard."
        )
        return

    # Check multiple formats
    # Check multiple formats including raw Windows MIME types
    TARGET_FORMATS = [
        "MDLCT",  # Direct Windows format
        'application/x-qt-windows-mime;value="MDLCT"',
        "MDLSK",
        'application/x-qt-windows-mime;value="MDLSK"',
    ]

    mol = None
    mol_text = None

    # 2. データの取得
    for fmt in TARGET_FORMATS:
        if mime_data.hasFormat(fmt):
            try:
                byte_data = mime_data.data(fmt)
                if byte_data.isEmpty():
                    continue

                mol_text = _text_from_length_prefixed(byte_data.data())
                if mol_text:
                    break

                # Try multiple decodings for Windows clipboard compatibility
                success = False
                for encoding in ["cp932", "utf-8", "latin-1"]:
                    try:
                        text = byte_data.data().decode(encoding).strip("\x00")
                        if text and (
                            "V2000" in text or "M  END" in text or "V3000" in text
                        ):
                            mol_text = text
                            success = True
                            break
                    except Exception:
                        continue
                if success:
                    break
            except Exception as e:
                logging.warning("[%s] Data retrieval error for %s: %s", PLUGIN_NAME, fmt, e)

    # Log debug info
    # try:
    #     with open("chemdraw_paste_debug.txt", "w", encoding="utf-8") as f:
    #         if mol_text:
    #             f.write(f"Format Found: {fmt_found}\n")
    #             f.write(f"Raw Length: {len(mol_text)}\n")
    #             f.write(f"Content Sample (First 500 chars):\n{mol_text[:500]}\n")
    #         else:
    #             f.write("No matching format found.\n")
    # except:
    #    pass

    # Parsing Attempt
    if mol_text:
        try:
            lines = mol_text.splitlines()

            # Case 1: Standard parse
            for i, line in enumerate(lines):
                if "V2000" in line or "V3000" in line:
                    start = max(0, i - 3)
                    mol_text_clean = "\n".join(lines[start:])
                    mol = _mol_from_block(mol_text_clean)
                    break

            # Case 2: Flat text or failed block
            if mol is None:
                mol = reconstruct_from_flat_text(mol_text)

        except Exception as e:  # noqa: BLE001 - any clipboard decode failure is reported
            QMessageBox.critical(main_window, PLUGIN_NAME, f"Paste Error: {e}")
            # print(f"[{PLUGIN_NAME}] Error: {e}")

    # 3. Text fallback
    if mol is None and mime_data.hasText():
        try:
            text = mime_data.text().strip()
            if "V2000" in text or "M  END" in text:
                mol = _mol_from_block(text)
                if mol is None:
                    mol = reconstruct_from_flat_text(text)
        except Exception as _e:  # noqa: BLE001 - clipboard decode is best-effort
            logging.warning("[paste_chemdraw.py:131] silenced: %s", _e)

    # 4. Drawing Logic
    if mol is not None:
        try:
            # Center of the current 2D view
            view_center = QPointF(0, 0)
            # # [DIRECT ACCESS] to init_manager.view_2d for centering logic
            mw = context.get_main_window()
            view_2d = (
                mw.init_manager.view_2d if mw and hasattr(mw, "init_manager") else None
            )

            if view_2d:
                viewport_rect = view_2d.viewport().rect()
                view_center = view_2d.mapToScene(viewport_rect.center())

            # Prepare molecule
            if mol.GetNumConformers() == 0:
                AllChem.Compute2DCoords(mol)

            try:
                Chem.Kekulize(mol, clearAromaticFlags=True)
                AllChem.AssignStereochemistry(mol, force=True)
            except Exception as _e:  # noqa: BLE001 - kekulization is best-effort
                logging.warning("[paste_chemdraw.py:154] silenced: %s", _e)

            SCALE_FACTOR = 50.0  # Normalized to MoleditPy standard bond length
            conf = mol.GetConformer()
            positions = [conf.GetAtomPosition(i) for i in range(mol.GetNumAtoms())]
            cx = sum(p.x for p in positions) / len(positions) if positions else 0
            cy = sum(p.y for p in positions) / len(positions) if positions else 0

            rdkit_idx_to_item = {}

            # Create Atoms
            for i in range(mol.GetNumAtoms()):
                atom = mol.GetAtomWithIdx(i)
                pos = conf.GetAtomPosition(i)
                sx = (pos.x - cx) * SCALE_FACTOR + view_center.x()
                sy = -(pos.y - cy) * SCALE_FACTOR + view_center.y()

                a_id = context.scene.create_atom(
                    atom.GetSymbol(),
                    QPointF(sx, sy),
                    charge=atom.GetFormalCharge(),
                    radical=atom.GetNumRadicalElectrons(),
                )
                rdkit_idx_to_item[i] = context.scene.atom_items[a_id]

            # Create Bonds
            for bond in mol.GetBonds():
                idx1 = bond.GetBeginAtomIdx()
                idx2 = bond.GetEndAtomIdx()

                if idx1 in rdkit_idx_to_item and idx2 in rdkit_idx_to_item:
                    atom1 = rdkit_idx_to_item[idx1]
                    atom2 = rdkit_idx_to_item[idx2]
                    order = int(bond.GetBondTypeAsDouble())

                    context.scene.create_bond(
                        atom1, atom2, bond_order=order, bond_stereo=_bond_stereo(bond)
                    )

            context.refresh_2d_scene()
            context.push_undo_checkpoint()  # V3 modern undo checkpoint
            context.show_status_message(f"Pasted structure from ChemDraw.", 5000)

        except Exception as e:
            QMessageBox.critical(main_window, PLUGIN_NAME, f"Paste Error: {e}")
            # print(f"[{PLUGIN_NAME}] Error: {e}")
    else:
        # Failure Message
        msg = "No valid MDLCT data found in clipboard."
        QMessageBox.warning(main_window, PLUGIN_NAME, msg)


def _text_from_length_prefixed(data):
    """
    Molfile text from data in which each line follows a byte holding its length.

    Returns None unless the lengths fit the whole data and give a V2000 or V3000
    counts line on line 4 and an M  END.
    """
    if not isinstance(data, (bytes, bytearray)):
        return None
    lines = []
    pos = 0
    while pos < len(data):
        end = pos + 1 + data[pos]
        if end > len(data):
            return None
        lines.append(bytes(data[pos + 1 : end]))
        pos = end
        if lines[-1].startswith(b"M  END"):
            break
    else:
        return None
    if data[pos:].strip(b"\x00") or len(lines) < 5:
        return None
    if b"V2000" not in lines[3] and b"V3000" not in lines[3]:
        return None
    return "\n".join(line.decode("latin-1") for line in lines)


def _mol_from_block(block):
    """Parse a MolBlock, keeping explicit H so wedges drawn to H survive."""
    return Chem.MolFromMolBlock(block, removeHs=False)


def _bond_stereo(bond):
    """
    Map a parsed bond to MoleditPy's bond_stereo (0 none, 1 wedge, 2 dash).

    MolFromMolBlock converts wedge/hash flags into atom chirality and resets
    every BondDir to NONE, so the original molfile flag (1 wedge, 6 hash) is
    read from the _MolFileBondStereo property RDKit keeps on the bond.
    """
    if hasattr(bond, "HasProp") and bond.HasProp("_MolFileBondStereo"):
        return {1: 1, 6: 2}.get(bond.GetUnsignedProp("_MolFileBondStereo"), 0)
    dir_ = bond.GetBondDir()
    if dir_ == Chem.BondDir.BEGINWEDGE:
        return 1
    if dir_ == Chem.BondDir.BEGINDASH:
        return 2
    return 0


def _property_line(tokens):
    """
    Rebuild an "M  CHG" / "M  ISO" / "M  RAD" line from its tokens.

    A molfile reads these by column (count 3 wide, each number 4 wide). Joined
    with two spaces, the numbers after the first pair slide into the wrong
    columns and RDKit takes, for example, a nitro O(-1) as O(+1).
    """
    if len(tokens) > 2 and tokens[1] in ("CHG", "ISO", "RAD"):
        try:
            count = int(tokens[2])
            values = [int(token) for token in tokens[3 : 3 + 2 * count]]
        except ValueError:
            values = []
        if values and len(values) == 2 * count:
            return f"M  {tokens[1]}{count:3d}" + "".join(f" {v:3d}" for v in values)
    return "  ".join(tokens)


def reconstruct_from_flat_text(text):
    """
    ChemDraw clipboard text sometimes lacks newlines and has phantom tokens.
    Reconstructs a valid MolBlock from such flat text.
    """
    import re
    # debug_log = []
    # debug_log.append(f"[{PLUGIN_NAME}] Attempting reconstruction...")

    # Sanitize: Remove non-printable characters (control chars like \x01, \x16 etc.)
    # Keep only standard printable ASCII (0x20-0x7E) and whitespace (\r, \n, \t)
    # A length byte in front of a property line can be a printable character
    # ("!" for three charges); glued to the M, it hid the whole line.
    text = re.sub(r"[^\s\d]?(M\s+(?:CHG|RAD|ISO|END)\b)", r" \1", text)
    len(text)
    text = re.sub(r"[^\x20-\x7E\s]", "", text)
    # if len(text) != original_len:
    #      debug_log.append(f"Sanitized input: removed {original_len - len(text)} non-printable characters.")

    try:
        idx_v2000 = text.find("V2000")
        if idx_v2000 == -1:
            # debug_log.append("V2000 not found")
            # _write_debug_log(debug_log)
            return None

        header_part = text[:idx_v2000]
        rest_part = text[idx_v2000 + 5 :]

        header_tokens = header_part.split()
        # debug_log.append(f"Header tokens: {header_tokens}")

        if len(header_tokens) < 10:
            # debug_log.append("Not enough header tokens")
            # _write_debug_log(debug_log)
            return None

        try:
            n_atoms = int(header_tokens[-10])
            n_bonds = int(header_tokens[-9])
            # debug_log.append(f"Atoms: {n_atoms}, Bonds: {n_bonds}")
        except ValueError:
            # debug_log.append(f"Failed to parse counts: {e}")
            # _write_debug_log(debug_log)
            return None

        new_mol = [
            "Header",
            "  ChemDraw",
            "",
            f"{n_atoms:3d}{n_bonds:3d}  0  0  0  0  0  0  0  0999 V2000",
        ]

        raw_tokens = rest_part.split()
        # debug_log.append(f"Raw tokens (first 20): {raw_tokens[:20]}")

        current_idx = 0

        for i in range(n_atoms):
            if current_idx >= len(raw_tokens):
                # debug_log.append(f"Ran out of tokens at atom {i}")
                break

            # Skip 'F' phantom token logic
            if raw_tokens[current_idx] == "F":
                current_idx += 1
            # Try to skip obvious garbage (non-numeric that is not a symbol)?
            # But be careful not to skip symbols like 'C', 'N'.
            # For now, stick to 'F' skip.

            x = raw_tokens[current_idx]
            current_idx += 1
            y = raw_tokens[current_idx]
            current_idx += 1
            z = raw_tokens[current_idx]
            current_idx += 1
            sym = raw_tokens[current_idx]
            current_idx += 1

            # Consume 12 zeros (V2000 standard fields)
            rest = []
            for _ in range(12):
                if current_idx < len(raw_tokens):
                    rest.append(raw_tokens[current_idx])
                    current_idx += 1

            line = (
                f"{float(x):10.4f}{float(y):10.4f}{float(z):10.4f} {sym:<3}"
                + "".join([f"{int(val):3d}" for val in rest])
            )
            new_mol.append(line)

        for i in range(n_bonds):
            if current_idx >= len(raw_tokens):
                break
            a1 = raw_tokens[current_idx]
            current_idx += 1
            a2 = raw_tokens[current_idx]
            current_idx += 1
            type = raw_tokens[current_idx]
            current_idx += 1
            stereo = raw_tokens[current_idx]
            current_idx += 1

            line = f"{int(a1):3d}{int(a2):3d}{int(type):3d}{int(stereo):3d}  0  0  0"
            new_mol.append(line)

            # Consume remaining zeros until next non-zero or M tag
            while current_idx < len(raw_tokens) and raw_tokens[current_idx] == "0":
                current_idx += 1

        # Preserve M lines (M  CHG, M  ISO, M  RAD, etc.) from original text
        # These lines contain formal charges and other properties
        m_lines = []
        while current_idx < len(raw_tokens):
            if raw_tokens[current_idx] == "M":
                # Collect tokens until we hit another M or END
                line_tokens = [raw_tokens[current_idx]]
                current_idx += 1

                # Special handling for M  END
                if current_idx < len(raw_tokens) and raw_tokens[current_idx] == "END":
                    break  # Don't add M END to m_lines, we'll add it separately

                # Collect the rest of this M line
                while current_idx < len(raw_tokens):
                    token = raw_tokens[current_idx]
                    if token == "M":  # Start of next M line
                        break
                    line_tokens.append(token)
                    current_idx += 1

                # Reconstruct this M line
                m_lines.append(_property_line(line_tokens))
            else:
                current_idx += 1

        # Add M lines before M  END
        for m_line in m_lines:
            new_mol.append(m_line)

        new_mol.append("M  END")

        full_block = "\n".join(new_mol)
        # debug_log.append("Reconstruction successful (raw block created).")
        # debug_log.append(f"Block Preview:\n{full_block}")

        # _write_debug_log(debug_log)
        return _mol_from_block(full_block)

    except Exception:
        # debug_log.append(f"Reconstruction Exception: {e}")
        pass
        # debug_log.append(traceback.format_exc())
        # _write_debug_log(debug_log)
        return None


# def _write_debug_log(lines):
#     try:
#         with open("chemdraw_paste_debug.txt", "a", encoding="utf-8") as f:
#             f.write("\n--- Reconstruction Log ---\n")
#             f.write("\n".join(lines))
#             f.write("\n--------------------------\n")
#     except:
#         pass
