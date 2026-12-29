"""
Tests for the Paste XYZ plugin (parse_xyz_lines, initialize smoke).

All tests run headlessly — PySide6 / rdkit / etc. are replaced with MagicMock.
"""

from __future__ import annotations

from pathlib import Path
from unittest.mock import MagicMock

import pytest

from conftest import extract_function, load_plugin, make_context, mock_optional_imports

PLUGINS_DIR = Path(__file__).resolve().parents[1] / "plugins"

with mock_optional_imports():
    PASTE_XYZ_MOD = load_plugin(
        PLUGINS_DIR / "Paste_XYZ" / "paste_xyz.py"
    )

# parse_xyz_lines is a module-level function in the plugin so tests import it directly.
_parse = PASTE_XYZ_MOD.parse_xyz_lines


class TestPasteXYZParser:
    def test_valid_three_atom_block(self):
        xyz = "C  0.0  0.0  0.0\nH  1.0  0.0  0.0\nH -1.0  0.0  0.0"
        atoms = _parse(xyz)
        assert len(atoms) == 3
        assert atoms[0] == ("C", 0.0, 0.0, 0.0)
        assert atoms[1] == ("H", 1.0, 0.0, 0.0)

    def test_header_lines_skipped(self):
        xyz = "3\nComment line\nC 0.0 0.0 0.0\nH 1.0 0.0 0.0\nH -1.0 0.0 0.0"
        atoms = _parse(xyz)
        assert len(atoms) == 3

    def test_short_lines_skipped(self):
        xyz = "C 0.0 0.0\nH 1.0 0.0 0.0"
        atoms = _parse(xyz)
        assert len(atoms) == 1
        assert atoms[0][0] == "H"

    def test_atom_row_with_unreadable_number_is_an_error(self):
        """Regression: such rows were skipped, so atoms went missing."""
        with pytest.raises(ValueError, match="Line 2"):
            _parse("H 1.0 0.0 0.0\nC abc 0.0 0.0")

    @pytest.mark.parametrize(
        "row", ["C 0.000-1.234 2.000 0.100", "C 0.000 1.234-2.000", "Cl1 1.0 l.5 O.0"]
    )
    def test_glued_or_misread_numbers_name_the_file_line(self, row):
        with pytest.raises(ValueError, match="Line 4"):
            _parse("2\ntitle\nH 1.0 0.0 0.0\n" + row)

    @pytest.mark.parametrize("minus", ["\u2212", "\u2013", "-"])
    def test_typeset_minus_signs(self, minus):
        """Regression: every row with a negative number was dropped."""
        assert _parse(f"C {minus}1.5 0.0 {minus}0.25") == [("C", -1.5, 0.0, -0.25)]

    def test_fortran_exponents(self):
        assert _parse("C 1.5D+00 -2.5d-01 0.0D0") == [("C", 1.5, -0.25, 0.0)]

    @pytest.mark.parametrize(
        "row",
        [
            "In 2024 we optimized it",
            "Cartesian coordinates of 1.5 A",
            "I = 3.5 and more",
            "Energy -76.4 hartree 0.0",
        ],
    )
    def test_prose_is_still_skipped(self, row):
        assert _parse(row + "\nH 1.0 0.0 0.0") == [("H", 1.0, 0.0, 0.0)]

    def test_ghost_rows_are_read(self):
        assert [a[0] for a in _parse("Bq 0 0 0\nX 1 0 0\nH: 2 0 0\nXx : 3 0 0\n* 4 0 0")] == [
            "Bq", "X", "H:", "Xx:", "*",
        ]

    @pytest.mark.parametrize(
        "label, symbol",
        [
            ("CL", "Cl"), ("br", "Br"), ("FE", "Fe"), ("C1", "C"), ("Fe2", "Fe"),
            ("h12", "H"), ("Bq", "*"), ("X", "*"), ("H:", "*"), ("CB", "*"),
        ],
    )
    def test_element_of_a_label(self, label, symbol):
        """Regression: "CL" or "Bq" made the whole paste fail."""
        assert PASTE_XYZ_MOD._element_symbol(label) == symbol

    def test_non_alpha_symbol_skipped(self):
        xyz = "1 0.0 0.0 0.0\nH 1.0 0.0 0.0"
        atoms = _parse(xyz)
        assert len(atoms) == 1
        assert atoms[0][0] == "H"

    def test_empty_input_returns_empty(self):
        assert _parse("") == []

    def test_blank_lines_skipped(self):
        xyz = "\n\nC 0.0 0.0 0.0\n\n"
        atoms = _parse(xyz)
        assert len(atoms) == 1

    def test_fractional_coords_parsed(self):
        xyz = "O -0.12345 6.789 -3.141"
        atoms = _parse(xyz)
        assert len(atoms) == 1
        assert atoms[0][0] == "O"
        assert abs(atoms[0][1] - (-0.12345)) < 1e-9

    def test_mixed_case_symbols_accepted(self):
        xyz = "Ca 0.0 0.0 0.0\nFe 1.0 0.0 0.0"
        atoms = _parse(xyz)
        assert len(atoms) == 2
        assert atoms[0][0] == "Ca"
        assert atoms[1][0] == "Fe"


class TestPasteXYZParserMore:
    def test_scientific_notation_coords_parsed(self):
        atoms = _parse("C 1e0 -2.5E-1 0.0")
        assert atoms == [("C", 1.0, -0.25, 0.0)]

    def test_tab_separated_columns_parsed(self):
        atoms = _parse("C\t0.0\t1.0\t2.0")
        assert atoms == [("C", 0.0, 1.0, 2.0)]

    def test_extra_trailing_columns_ignored(self):
        # e.g. XYZ variants with charges/gradients appended
        atoms = _parse("O 0.0 0.0 0.0 -0.834 extra")
        assert atoms == [("O", 0.0, 0.0, 0.0)]

    def test_atom_count_header_not_misread_as_atom(self):
        # "5" alone and a comment full of words must both be skipped
        atoms = _parse("5\nenergy = -76.4 hartree scf done\nH 0 0 0")
        assert [a[0] for a in atoms] == ["H"]


PASTE_XYZ_PATH = PLUGINS_DIR / "Paste_XYZ" / "paste_xyz.py"


class TestApplyBonds:
    """_apply_bonds must let a DetermineBonds failure reach the caller: that is
    what opens the charge prompt (before 2026.12.23 it was swallowed)."""

    def _get_fn(self, determine):
        return extract_function(
            PASTE_XYZ_PATH, None, "_apply_bonds",
            extra_globals={"Chem": MagicMock(), "rdDetermineBonds": determine},
        )

    def test_failure_is_raised(self):
        determine = MagicMock()
        determine.DetermineBonds.side_effect = ValueError("charge does not match")
        with pytest.raises(ValueError):
            self._get_fn(determine)(MagicMock(), 0)

    def test_success_stamps_charge(self):
        determine = MagicMock()
        out = self._get_fn(determine)(MagicMock(), -1)
        assert determine.DetermineBonds.call_args.kwargs == {"charge": -1}
        out.SetIntProp.assert_called_once_with("_xyz_charge", -1)


class TestResolveMolWithCharge:
    """Charge-prompt loop of _resolve_mol_with_charge."""

    def _get_fn(self, apply_bonds, prompt_charge):
        return extract_function(
            PASTE_XYZ_PATH, None, "_resolve_mol_with_charge",
            extra_globals={
                "_apply_bonds": apply_bonds,
                "_prompt_charge": prompt_charge,
                "_host_setting": PASTE_XYZ_MOD._host_setting,
                "logging": __import__("logging"),
            },
        )

    def test_default_path_uses_charge_zero_without_prompting(self):
        sentinel = object()
        apply_bonds = MagicMock(return_value=sentinel)
        prompt = MagicMock()
        fn = self._get_fn(apply_bonds, prompt)

        ctx = MagicMock()
        ctx.get_setting.return_value = False  # always_ask off
        out = fn(MagicMock(), ctx, MagicMock())

        assert out is sentinel
        apply_bonds.assert_called_once()
        assert apply_bonds.call_args[0][1] == 0
        prompt.assert_not_called()

    def test_cancelling_prompt_returns_none(self):
        apply_bonds = MagicMock(side_effect=RuntimeError("fail"))
        prompt = MagicMock(return_value=(0, False, False))  # user cancels
        fn = self._get_fn(apply_bonds, prompt)

        ctx = MagicMock()
        ctx.get_setting.return_value = True  # always ask
        assert fn(MagicMock(), ctx, MagicMock()) is None

    def test_skip_marks_molecule_and_uses_estimator(self):
        prompt = MagicMock(return_value=(0, True, True))  # skip chemistry
        fn = self._get_fn(MagicMock(), prompt)

        ctx = MagicMock()
        ctx.get_setting.return_value = True
        rwmol = MagicMock()
        mw = MagicMock()
        out = fn(rwmol, ctx, mw)

        mw.io_manager.estimate_bonds_from_distances.assert_called_once_with(rwmol)
        out.SetIntProp.assert_called_once_with("_xyz_skip_checks", 1)

    def test_retry_after_failed_charge_then_success(self):
        sentinel = object()
        apply_bonds = MagicMock(side_effect=[RuntimeError("first"), RuntimeError("bad"), sentinel])
        prompt = MagicMock(side_effect=[(1, True, False), (0, True, False)])
        fn = self._get_fn(apply_bonds, prompt)

        ctx = MagicMock()
        ctx.get_setting.return_value = False  # default path fails -> loop
        out = fn(MagicMock(), ctx, MagicMock())

        assert out is sentinel
        assert prompt.call_count == 2
        ctx.show_status_message.assert_called_once()


class _FakeDialogCode:
    Accepted = 1


class _FakeQDialog:
    DialogCode = _FakeDialogCode


class TestRunPluginCancelKeepsCanvas:
    """Regression: cancelling the charge prompt must NOT clear the canvas
    (before 2026.07.11 the canvas was wiped before charge resolution)."""

    def _run(self, resolved_mol):
        dialog = MagicMock()
        dialog.exec.return_value = _FakeDialogCode.Accepted
        dialog.get_data.return_value = "C 0 0 0"

        ctx = MagicMock()
        ctx.get_setting.return_value = False  # skip_chemistry_checks off

        fn = extract_function(
            PASTE_XYZ_PATH, None, "run_plugin",
            extra_globals={
                "Chem": MagicMock(),
                "QDialog": _FakeQDialog,
                "QMessageBox": MagicMock(),
                "PasteXYZDialog": MagicMock(return_value=dialog),
                "parse_xyz_lines": lambda text: [("C", 0.0, 0.0, 0.0)],
                "declared_atom_count": lambda text: None,
                "_element_symbol": lambda label: label,
                "_build_rwmol": MagicMock(),
                "_resolve_mol_with_charge": MagicMock(return_value=resolved_mol),
                "_host_setting": PASTE_XYZ_MOD._host_setting,
                "_detach_file": PASTE_XYZ_MOD._detach_file,
                "_elements_without_valence": lambda mol: [],
                "rdDetermineBonds": MagicMock(),
                "logging": __import__("logging"),
            },
        )
        fn(ctx)
        return ctx

    def test_cancel_leaves_canvas_untouched(self):
        ctx = self._run(resolved_mol=None)
        ctx.clear_canvas.assert_not_called()
        ctx.push_undo_checkpoint.assert_not_called()

    def test_success_clears_canvas_and_loads(self):
        mol = MagicMock()
        ctx = self._run(resolved_mol=mol)
        ctx.clear_canvas.assert_called_once_with(push_to_undo=False)
        assert ctx.current_molecule is mol
        # those of the previous molecule
        assert ctx.get_main_window().edit_3d_manager.constraints_3d == []
        ctx.push_undo_checkpoint.assert_called_once()


class TestPasteXYZSmoke:
    def test_initialize_registers_menu_action(self):
        """initialize(ctx) must register exactly one menu action under File/."""
        with mock_optional_imports():
            ctx = make_context()
            PASTE_XYZ_MOD.initialize(ctx)
        ctx.add_menu_action.assert_called_once()
        path = ctx.add_menu_action.call_args[0][0]
        assert path.startswith("File/")

    def test_initialize_action_callable(self):
        """The callback registered by initialize must be callable without raising."""
        with mock_optional_imports():
            ctx = make_context()
            PASTE_XYZ_MOD.initialize(ctx)
        callback = ctx.add_menu_action.call_args[0][1]
        assert callable(callback)


class _CapturedSignal:
    def __init__(self):
        self.callbacks = []

    def connect(self, cb):
        self.callbacks.append(cb)

    def fire(self):
        for cb in self.callbacks:
            cb()


class _PromptLineEdit:
    def __init__(self, parent=None):
        self._text = "0"
        _PromptHarness.line_edit = self

    def setText(self, t):
        self._text = t

    def text(self):
        return self._text

    def selectAll(self):
        pass

    def setFocus(self):
        pass


class _PromptLabel:
    def __init__(self, text=""):
        self._text = text
        _PromptHarness.labels.append(self)

    def setText(self, t):
        self._text = t

    def setStyleSheet(self, *a):
        pass


class _PromptButtonBox:
    def __init__(self, *a, **k):
        self.accepted = _CapturedSignal()
        self.rejected = _CapturedSignal()
        _PromptHarness.btn_box = self

    class StandardButton:
        Ok = 1
        Cancel = 2


class _PromptButton:
    def __init__(self, *a, **k):
        self.clicked = _CapturedSignal()
        _PromptHarness.skip_btn = self


class _PromptLayout:
    def __init__(self, *a, **k):
        pass

    def addWidget(self, *a):
        pass

    def addLayout(self, *a):
        pass


class _PromptDialog:
    class DialogCode:
        Accepted = 1
        Rejected = 0

    def __init__(self, parent=None):
        self.accepted_flag = False
        _PromptHarness.dialog = self

    def setWindowTitle(self, *a):
        pass

    def accept(self):
        self.accepted_flag = True

    def reject(self):
        self.accepted_flag = False

    def exec(self):
        _PromptHarness.script()
        return self.DialogCode.Accepted if self.accepted_flag else self.DialogCode.Rejected


class _PromptHarness:
    """Holds widget handles created during one _prompt_charge run."""

    dialog = None
    line_edit = None
    btn_box = None
    skip_btn = None
    labels = []
    script = staticmethod(lambda: None)


def _run_prompt(script):
    _PromptHarness.dialog = None
    _PromptHarness.line_edit = None
    _PromptHarness.btn_box = None
    _PromptHarness.skip_btn = None
    _PromptHarness.labels = []
    _PromptHarness.script = staticmethod(script)
    fn = extract_function(
        PASTE_XYZ_PATH, None, "_prompt_charge",
        extra_globals={
            "QDialog": _PromptDialog,
            "QVBoxLayout": _PromptLayout,
            "QHBoxLayout": _PromptLayout,
            "QLabel": _PromptLabel,
            "QLineEdit": _PromptLineEdit,
            "QDialogButtonBox": _PromptButtonBox,
            "QPushButton": _PromptButton,
        },
    )
    return fn(MagicMock())


class TestPromptChargeValidation:
    """v2026.07.11: a non-integer charge must keep the dialog open with an
    inline error instead of silently becoming charge 0."""

    def test_valid_integer_accepted(self):
        def script():
            _PromptHarness.line_edit.setText("-2")
            _PromptHarness.btn_box.accepted.fire()

        assert _run_prompt(script) == (-2, True, False)

    def test_invalid_text_keeps_dialog_open_then_valid_accepted(self):
        def script():
            _PromptHarness.line_edit.setText("abc")
            _PromptHarness.btn_box.accepted.fire()  # rejected inline
            assert not _PromptHarness.dialog.accepted_flag
            error_label = _PromptHarness.labels[-1]
            assert "integer" in error_label._text
            _PromptHarness.line_edit.setText("1")
            _PromptHarness.btn_box.accepted.fire()

        assert _run_prompt(script) == (1, True, False)

    def test_cancel_returns_not_ok(self):
        def script():
            _PromptHarness.btn_box.rejected.fire()

        assert _run_prompt(script) == (0, False, False)

    def test_skip_button_returns_skip(self):
        def script():
            _PromptHarness.skip_btn.clicked.fire()

        assert _run_prompt(script) == (0, True, True)

    def test_whitespace_around_integer_tolerated(self):
        def script():
            _PromptHarness.line_edit.setText("  3 ")
            _PromptHarness.btn_box.accepted.fire()

        assert _run_prompt(script) == (3, True, False)


# ---------------------------------------------------------------------------
# Whole paste with real RDKit: the text goes in, the loaded molecule comes out.
# ---------------------------------------------------------------------------

ACETATE = """7
acetate
C -0.0800  1.3900  0.0000
C -0.0800 -0.1500  0.0000
O  1.0400 -0.7100  0.0000
O -1.2100 -0.6900  0.0000
H -1.1000  1.7800  0.0000
H  0.4400  1.7600  0.8900
H  0.4400  1.7600 -0.8900
"""
WATER = "O 0 0 0.117\nH 0 0.757 -0.471\nH 0 -0.757 -0.471"
METAL = "Fe 0 0 0\nCl 2.2 0 0\nCl -2.2 0 0"


class _RealPaste:
    """run_plugin with real RDKit, a host-like settings dict and scripted dialogs."""

    def __init__(self, monkeypatch, text, prompts=(), settings=None, notice_ok=True):
        chem = pytest.importorskip("rdkit.Chem")
        all_chem = pytest.importorskip("rdkit.Chem.AllChem")
        determine = pytest.importorskip("rdkit.Chem.rdDetermineBonds")
        monkeypatch.setattr(PASTE_XYZ_MOD, "Chem", chem)
        monkeypatch.setattr(PASTE_XYZ_MOD, "AllChem", all_chem)
        monkeypatch.setattr(PASTE_XYZ_MOD, "rdDetermineBonds", determine)
        self.chem = chem

        monkeypatch.setattr(PASTE_XYZ_MOD, "QDialog", _FakeQDialog)
        dialog = MagicMock()
        dialog.exec.return_value = _FakeDialogCode.Accepted
        dialog.get_data.return_value = text
        monkeypatch.setattr(PASTE_XYZ_MOD, "PasteXYZDialog", lambda parent: dialog)
        self.box = MagicMock()
        self.box.information.return_value = (
            self.box.StandardButton.Ok if notice_ok else self.box.StandardButton.Cancel
        )
        monkeypatch.setattr(PASTE_XYZ_MOD, "QMessageBox", self.box)
        self.prompt = MagicMock(side_effect=list(prompts))
        monkeypatch.setattr(PASTE_XYZ_MOD, "_prompt_charge", self.prompt)

        self.mw = MagicMock()
        self.mw.init_manager.settings = {
            "skip_chemistry_checks": False,
            "always_ask_charge": False,
            **(settings or {}),
        }
        self.mw.io_manager.estimate_bonds_from_distances.side_effect = self._estimate
        # Like the host: only the plugin's own namespaced keys are visible here.
        self.ctx = MagicMock(current_molecule=None)
        self.ctx.get_setting.side_effect = lambda key, default=None: default
        self.ctx.get_main_window.return_value = self.mw
        PASTE_XYZ_MOD.run_plugin(self.ctx)
        self.box.critical.assert_not_called()

    def _estimate(self, mol):
        for i in range(1, mol.GetNumAtoms()):
            mol.AddBond(0, i, self.chem.BondType.SINGLE)

    @property
    def mol(self):
        return self.ctx.current_molecule


class TestPasteWithRealRDKit:
    def test_ion_asks_for_the_charge(self, monkeypatch):
        """Regression: acetate was loaded as a neutral molecule with single bonds."""
        paste = _RealPaste(monkeypatch, ACETATE, prompts=[(-1, True, False)])
        paste.prompt.assert_called_once()
        assert paste.mol.GetIntProp("_xyz_charge") == -1
        assert paste.chem.GetFormalCharge(paste.mol) == -1
        assert any(
            b.GetBondType() == paste.chem.BondType.DOUBLE for b in paste.mol.GetBonds()
        )

    def test_wrong_charge_asks_again(self, monkeypatch):
        paste = _RealPaste(
            monkeypatch, ACETATE, prompts=[(1, True, False), (-1, True, False)]
        )
        assert paste.prompt.call_count == 2
        assert paste.mol.GetIntProp("_xyz_charge") == -1

    def test_neutral_molecule_is_not_asked(self, monkeypatch):
        paste = _RealPaste(monkeypatch, WATER)
        paste.prompt.assert_not_called()
        assert paste.mol.GetIntProp("_xyz_charge") == 0
        assert paste.mw.is_xyz_derived is False

    def test_always_ask_setting_of_the_app_is_used(self, monkeypatch):
        paste = _RealPaste(
            monkeypatch, WATER, prompts=[(0, True, False)],
            settings={"always_ask_charge": True},
        )
        paste.prompt.assert_called_once()

    def test_skip_checks_setting_of_the_app_is_used(self, monkeypatch):
        paste = _RealPaste(monkeypatch, ACETATE, settings={"skip_chemistry_checks": True})
        paste.prompt.assert_not_called()
        assert paste.mol.HasProp("_xyz_skip_checks")
        assert paste.mw.is_xyz_derived is True  # no 3D optimization
        paste.mw.io_manager.estimate_bonds_from_distances.assert_called_once()

    def test_metal_gets_a_notice_and_distance_bonds(self, monkeypatch):
        paste = _RealPaste(monkeypatch, METAL)
        paste.prompt.assert_not_called()  # no charge can work for Fe
        assert "Fe" in paste.box.information.call_args.args[2]
        assert paste.mol.GetNumBonds() == 2
        assert "Fe" in paste.ctx.show_status_message.call_args.args[0]

    def test_cancelling_the_metal_notice_keeps_the_canvas(self, monkeypatch):
        paste = _RealPaste(monkeypatch, METAL, notice_ok=False)
        paste.ctx.clear_canvas.assert_not_called()
        assert paste.mol is None
