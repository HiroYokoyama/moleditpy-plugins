"""
Headless GUI tests for the All-Trans Optimizer plugin.

Covers: _select_torsions, run_plugin guards (no dialog class).

Real PySide6 is used (QT_QPA_PLATFORM=offscreen); chemistry libs are MagicMocked.
Run via: python tests_gui/run_gui_tests.py tests_gui/test_gui_plugin_all_trans_optimizer.py
"""

from __future__ import annotations

from pathlib import Path
from unittest.mock import MagicMock

import pytest

from conftest import load_plugin_for_gui, mock_chemistry_imports, patch_mock_attr

PLUGINS_DIR = Path(__file__).resolve().parents[1] / "plugins"

ALL_TRANS_PATH = PLUGINS_DIR / "All-Trans_Optimizer" / "all-trans_optimizer.py"

with mock_chemistry_imports():
    _all_trans = load_plugin_for_gui(ALL_TRANS_PATH)


def _ctx(setting="MMFF_RDKIT") -> MagicMock:
    ctx = MagicMock()
    ctx.get_main_window.return_value = None
    ctx.current_mol = None
    ctx.get_setting.return_value = setting
    return ctx


@pytest.fixture
def no_msgbox(monkeypatch):
    """Replace the module's QMessageBox so warnings/info don't block offscreen."""
    box = MagicMock()
    monkeypatch.setattr(_all_trans, "QMessageBox", box)
    return {_all_trans.__name__: box}


# ===========================================================================
# All-Trans Optimizer  (no dialog — torsion selection + guards)
# ===========================================================================


class TestAllTransSelectTorsions:
    def test_keeps_one_match_per_central_bond(self):
        matches = [(0, 1, 2, 3), (4, 1, 2, 5), (6, 1, 2, 7)]
        assert _all_trans._select_torsions(matches) == [(0, 1, 2, 3)]

    def test_reversed_central_bond_is_same_bond(self):
        matches = [(0, 1, 2, 3), (5, 2, 1, 6)]
        assert _all_trans._select_torsions(matches) == [(0, 1, 2, 3)]

    def test_distinct_bonds_all_kept_in_order(self):
        matches = [(0, 1, 2, 3), (1, 2, 3, 4), (2, 3, 4, 5)]
        assert _all_trans._select_torsions(matches) == matches

    def test_empty_matches(self):
        assert _all_trans._select_torsions([]) == []


class TestAllTransBackbonePreference:
    """A branched centre offers several quartets per bond; the backbone wins.

    Keeping the first match instead straightened a substituent and left the
    main chain bent -- 3-ethylnonane kept a 62 degree backbone dihedral.
    """

    def test_backbone_quartet_beats_an_earlier_branch_quartet(self):
        # (9, 1, 2, 8) is the branch pair; (0, 1, 2, 3) lies on the backbone.
        matches = [(9, 1, 2, 8), (0, 1, 2, 3)]
        backbone = {0, 1, 2, 3}
        assert _all_trans._select_torsions(matches, backbone) == [(0, 1, 2, 3)]

    def test_half_on_backbone_loses_to_fully_on_backbone(self):
        matches = [(0, 1, 2, 9), (0, 1, 2, 3)]
        assert _all_trans._select_torsions(matches, {0, 1, 2, 3}) == [(0, 1, 2, 3)]

    def test_first_match_kept_when_scores_tie(self):
        matches = [(0, 1, 2, 3), (4, 1, 2, 5)]
        assert _all_trans._select_torsions(matches, set()) == [(0, 1, 2, 3)]

    def test_still_one_quartet_per_bond_with_backbone(self):
        matches = [(9, 1, 2, 8), (0, 1, 2, 3), (3, 2, 1, 0)]
        got = _all_trans._select_torsions(matches, {0, 1, 2, 3})
        assert got == [(0, 1, 2, 3)]

    def test_no_backbone_matches_falls_back_to_first(self):
        matches = [(9, 1, 2, 8), (7, 1, 2, 6)]
        assert _all_trans._select_torsions(matches, {40, 41}) == [(9, 1, 2, 8)]


class TestAllTransRunPlugin:
    def test_no_molecule_warns(self, no_msgbox):
        ctx = _ctx()
        _all_trans.run_plugin(ctx)
        no_msgbox[_all_trans.__name__].warning.assert_called_once()

    def test_no_conformer_warns(self, no_msgbox):
        ctx = _ctx()
        mol = MagicMock()
        mol.GetNumConformers.return_value = 0
        ctx.current_mol = mol
        _all_trans.run_plugin(ctx)
        msg = no_msgbox[_all_trans.__name__].warning.call_args[0][2]
        assert "3D" in msg

    def test_no_torsions_informs(self, no_msgbox):
        ctx = _ctx()
        mol = MagicMock()
        mol.GetNumConformers.return_value = 1
        mol.GetSubstructMatches.return_value = ()
        ctx.current_mol = mol
        _all_trans.run_plugin(ctx)
        no_msgbox[_all_trans.__name__].information.assert_called_once()
        ctx.push_undo_checkpoint.assert_not_called()

    def test_applies_one_dihedral_per_bond(self, no_msgbox, monkeypatch):
        set_dihedral = MagicMock()
        patch_mock_attr(monkeypatch, _all_trans, "rdMolTransforms", "SetDihedralDeg", set_dihedral)
        monkeypatch.setattr(_all_trans, "_closest_contact", lambda *args: 3.0)
        ctx = _ctx()
        mol = MagicMock()
        mol.GetNumConformers.return_value = 1
        mol.GetSubstructMatches.return_value = ((0, 1, 2, 3), (4, 1, 2, 5))
        ctx.current_mol = mol
        _all_trans.run_plugin(ctx)
        assert set_dihedral.call_count == 1
        assert set_dihedral.call_args[0][-1] == 180.0
        ctx.refresh_3d_view.assert_called_once()
        ctx.push_undo_checkpoint.assert_called_once()
        assert "1 torsions" in ctx.show_status_message.call_args[0][0]

    def test_initialize_registers_menu_action(self):
        ctx = _ctx()
        _all_trans.initialize(ctx)
        assert ctx.add_menu_action.call_args[0][0] == "3D Edit/All-Trans Optimizer"

    def test_plugin_name(self):
        assert _all_trans.PLUGIN_NAME == "All-Trans Optimizer"


class TestAllTransRealMolecules:
    """The plugin on real RDKit molecules."""

    @staticmethod
    def _run(smiles, seed=7):
        Chem = pytest.importorskip("rdkit.Chem")
        AllChem = pytest.importorskip("rdkit.Chem.AllChem")
        mod = load_plugin_for_gui(ALL_TRANS_PATH)
        mod.QMessageBox = MagicMock()
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
        assert AllChem.EmbedMolecule(mol, randomSeed=seed) == 0
        AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
        ctx = _ctx()
        ctx.current_mol = mol
        mod.run_plugin(ctx)
        mod.QMessageBox.critical.assert_not_called()
        return mod, mol

    @staticmethod
    def _dihedral(mod, mol, atoms):
        return abs(mod.rdMolTransforms.GetDihedralDeg(mol.GetConformer(), *atoms))

    @pytest.mark.parametrize(
        "smiles, floor",
        [("CCC(CC)CCCCCC", 1.5), ("CCCCC(CCCC)CCCC", 1.5), ("CCCC[N+](CCCC)(CCCC)CCCC", 1.5)],
    )
    def test_branches_are_not_folded_onto_the_main_chain(self, smiles, floor):
        for seed in (1, 7, 42):
            mod, mol = self._run(smiles, seed)
            assert mod._closest_contact(mol) > floor

    def test_main_chain_of_a_branched_molecule_is_all_trans(self):
        mod, mol = self._run("CCC(CC)CCCCCC")
        chain = [1, 2, 5, 6, 7, 8, 9, 10]
        for start in range(1, len(chain) - 3):
            assert self._dihedral(mod, mol, chain[start : start + 4]) == pytest.approx(
                180.0, abs=0.01
            )

    def test_unbranched_chain_is_all_trans_without_a_warning(self):
        mod, mol = self._run("CCCCCCCC")
        for start in range(5):
            assert self._dihedral(mod, mol, range(start, start + 4)) == pytest.approx(
                180.0, abs=0.01
            )
        assert "contact" not in mod.QMessageBox.information.call_args[0][2]

    def test_remaining_clash_is_reported(self):
        # Two tert-butyl groups on the same carbon cannot be cleared by rotation.
        mod, mol = self._run("CC(C)(C)C(C(C)(C)C)CC(C(C)(C)C)C(C)(C)C")
        assert mod._closest_contact(mol) < mod._CLASH_DISTANCE
        assert "Optimize" in mod.QMessageBox.information.call_args[0][2]
