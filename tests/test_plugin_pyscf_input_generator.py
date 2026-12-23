"""
Tests for the PySCF Input Generator plugin: generate_content (script
generation, method selection, chkfile save logic), save_file placeholder
replacement.

PyscfSetupDialog inherits QDialog (mocked -> MagicMock), so methods are
extracted standalone via AST and invoked with fake self objects that mimic
only the widgets each method touches.
"""

from __future__ import annotations

import ast
import json
import logging
import os
import re
import textwrap
from pathlib import Path
from unittest.mock import MagicMock

import pytest

from conftest import load_plugin, mock_optional_imports

PLUGINS_DIR = Path(__file__).resolve().parents[1] / "plugins"
PYSCF_PATH = PLUGINS_DIR / "PySCF_Input_Generator" / "pyscf_input_generator.py"


def _extract_method_as_fn(
    path: Path,
    class_name: str,
    method_name: str,
    extra_globals: dict | None = None,
):
    """
    Use AST to extract a class method as a standalone callable.

    Needed because Qt base classes are MagicMock instances whose metaclass call
    returns a MagicMock instead of a real type, so the class definition doesn't
    produce a usable type and object.__new__ fails.
    """
    source = path.read_text(encoding="utf-8")
    tree = ast.parse(source)
    for node in ast.walk(tree):
        if isinstance(node, ast.ClassDef) and node.name == class_name:
            for item in node.body:
                if (
                    isinstance(item, (ast.FunctionDef, ast.AsyncFunctionDef))
                    and item.name == method_name
                ):
                    func_src = ast.get_source_segment(source, item)
                    if func_src:
                        local_ns: dict = {}
                        globs = {"logging": logging, "os": os, "json": json, "re": re}
                        globs.update(extra_globals or {})
                        exec(textwrap.dedent(func_src), globs, local_ns)
                        return local_ns[method_name]
    return None


class FakeSpin:
    def __init__(self, val):
        self._val = val

    def value(self):
        return self._val


class FakeCombo:
    def __init__(self, text, index=0):
        self._text = text
        self._index = index

    def currentText(self):
        return self._text

    def currentIndex(self):
        return self._index


class FakeCheck:
    def __init__(self, checked=False):
        self._checked = checked

    def isChecked(self):
        return self._checked


class FakeLine:
    def __init__(self, text=""):
        self._text = text

    def text(self):
        return self._text


class FakeText:
    def __init__(self, text=""):
        self._text = text

    def toPlainText(self):
        return self._text


class FakePos:
    def __init__(self, x, y, z):
        self.x, self.y, self.z = x, y, z


class FakeAtom:
    def __init__(self, symbol, num=6, props=None):
        self._symbol = symbol
        self._num = num
        self._props = props or {}

    def GetSymbol(self):
        return self._symbol

    def GetAtomicNum(self):
        return self._num

    def GetNumRadicalElectrons(self):
        # Real RDKit atoms always expose this; the fakes did not,
        # so the derivation raised into a silent except.
        return getattr(self, '_radicals', 0)

    def HasProp(self, key):
        return key in self._props

    def GetProp(self, key):
        return self._props[key]


class FakeConf:
    def __init__(self, coords):
        self._coords = coords

    def GetAtomPosition(self, i):
        return FakePos(*self._coords[i])


class FakeMol:
    def __init__(self, atoms, coords):
        assert len(atoms) == len(coords)
        self._atoms = atoms
        self._coords = coords

    def GetAtoms(self):
        return iter(self._atoms)

    def GetNumAtoms(self):
        return len(self._atoms)

    def GetAtomWithIdx(self, i):
        return self._atoms[i]

    def GetConformer(self):
        return FakeConf(self._coords)


def water_mol():
    return FakeMol(
        [FakeAtom("O", 8), FakeAtom("H", 1), FakeAtom("H", 1)],
        [(0.0, 0.0, 0.117), (0.0, 0.757, -0.469), (0.0, -0.757, -0.469)],
    )

with mock_optional_imports():
    _module = load_plugin(PYSCF_PATH)

_pyscf_generate = _extract_method_as_fn(
    PYSCF_PATH, "PyscfSetupDialog", "generate_content",
    {key: getattr(_module, key) for key in ("FUNCTIONALS", "XC_ALIASES", "DISPERSION", "SOLVENTS", "CARTESIAN_BASES")},
)


def _pyscf_self(
    category="Hartree-Fock",
    functional="b3lyp",
    post_hf="MP2",
    post_hf_ref="RHF",
    basis="def2-svp",
    charge=0,
    mult=1,
    symmetry=True,
    mol=None,
    reference=None,
    dispersion="None",
    solvent="None (Vacuum)",
):
    self = MagicMock()
    self.category_combo = FakeCombo(category)
    self.functional_combo = FakeCombo(functional)
    self.post_hf_combo = FakeCombo(post_hf)
    self.post_hf_ref_combo = FakeCombo(post_hf_ref)
    self.basis_combo = FakeCombo(basis)
    self.charge_spin = FakeSpin(charge)
    self.mult_spin = FakeSpin(mult)
    self.symmetry_check = FakeCheck(symmetry)
    self.mol = mol
    self.reference_combo = FakeCombo(reference or ("RKS" if category == "DFT" else "RHF"))
    self.memory_spin = FakeSpin(4000)
    self.threads_spin = FakeSpin(2)
    self.cycles_spin = FakeSpin(100)
    self.grid_spin = FakeSpin(3)
    self.tolerance_spin = FakeSpin(1e-9)
    self.solvent_combo = FakeCombo(solvent)
    self.dispersion_combo = FakeCombo(dispersion)
    return self


class TestPyscfGenerateContent:
    def test_extraction_succeeded(self):
        assert _pyscf_generate is not None

    def test_imports_line_first(self):
        content = _pyscf_generate(_pyscf_self())
        assert content.split("\n")[0] == "from pyscf import gto, scf, dft, mp, cc"

    def test_molecule_block_params(self):
        content = _pyscf_generate(_pyscf_self(charge=-1, mult=3, basis="cc-pvtz"))
        assert "basis='cc-pvtz'," in content
        assert "charge=-1," in content
        assert "spin=2," in content  # 2S = mult - 1
        assert "symmetry=True" in content
        assert "mol.build()" not in content

    def test_symmetry_false(self):
        content = _pyscf_generate(_pyscf_self(symmetry=False))
        assert "symmetry=False" in content

    def test_atom_coordinates_embedded(self):
        content = _pyscf_generate(_pyscf_self(mol=water_mol()))
        assert "O 0.00000000 0.00000000 0.11700000" in content
        assert "H 0.00000000 0.75700000 -0.46900000" in content

    def test_hf_singlet_uses_rhf(self):
        content = _pyscf_generate(_pyscf_self(category="Hartree-Fock", mult=1))
        assert "mf = scf.RHF(mol)" in content

    def test_hf_open_shell_uses_rohf(self):
        content = _pyscf_generate(_pyscf_self(category="Hartree-Fock", mult=2))
        assert "mf = scf.UHF(mol)" in content

    def test_dft_singlet_rks_with_xc(self):
        content = _pyscf_generate(_pyscf_self(category="DFT", functional="m06"))
        assert "mf = dft.RKS(mol)" in content
        assert "mf.xc = 'm06'" in content

    def test_dft_open_shell_roks(self):
        content = _pyscf_generate(_pyscf_self(category="DFT", mult=2))
        assert "mf = dft.UKS(mol)" in content

    @pytest.mark.parametrize(
        "ref,expected",
        [("RHF", "scf.RHF"), ("UHF", "scf.UHF"), ("ROHF", "scf.ROHF")],
    )
    def test_post_hf_reference_selection(self, ref, expected):
        content = _pyscf_generate(
            _pyscf_self(category="Post-HF (MP2, CCSD)", post_hf_ref=ref)
        )
        assert f"mf = {expected}(mol)" in content

    def test_mp2_block(self):
        content = _pyscf_generate(
            _pyscf_self(category="Post-HF (MP2, CCSD)", post_hf="MP2")
        )
        assert "pt = mp.MP2(mf)" in content
        assert "pt.kernel()" in content

    def test_ccsd_t_block(self):
        # v2026.07.11: the script must use mycc.ccsd_t(), which dispatches to
        # the R/U implementation itself. The old ccsd_t.kernel(mycc, ...) call
        # was RHF-only and crashed for UHF/ROHF references.
        content = _pyscf_generate(
            _pyscf_self(category="Post-HF (MP2, CCSD)", post_hf="CCSD(T)")
        )
        assert "e_t = mycc.ccsd_t()" in content
        assert "ccsd_t.kernel" not in content
        assert "from pyscf.cc import ccsd_t" not in content
        assert "mycc.e_tot + e_t" in content

    @pytest.mark.parametrize("ref", ["RHF", "UHF", "ROHF"])
    def test_ccsd_t_block_valid_for_all_references(self, ref):
        # Regression for the RHF-only (T) bug: every reference choice must
        # produce the self-dispatching idiom.
        content = _pyscf_generate(
            _pyscf_self(
                category="Post-HF (MP2, CCSD)", post_hf="CCSD(T)", post_hf_ref=ref
            )
        )
        assert f"mf = scf.{ref}(mol)" in content
        assert "e_t = mycc.ccsd_t()" in content

    @pytest.mark.parametrize("reference", ["RHF", "UHF", "ROHF"])
    def test_explicit_hf_references(self, reference):
        assert f"mf = scf.{reference}(mol)" in _pyscf_generate(_pyscf_self(reference=reference))

    @pytest.mark.parametrize("reference", ["RKS", "UKS", "ROKS"])
    def test_explicit_dft_references(self, reference):
        assert f"mf = dft.{reference}(mol)" in _pyscf_generate(_pyscf_self(category="DFT", reference=reference))

    @pytest.mark.parametrize("functional", _module.FUNCTIONALS)
    def test_all_calculator_functionals_produce_python(self, functional):
        code = _pyscf_generate(_pyscf_self(category="DFT", functional=functional, mol=water_mol()))
        ast.parse(code)
        assert repr(_module.XC_ALIASES.get(functional, functional)) in code

    def test_lda_includes_correlation(self):
        code = _pyscf_generate(_pyscf_self(category="DFT", functional="lda"))
        assert "mf.xc = 'lda,vwn'" in code

    @pytest.mark.parametrize("basis, cartesian", [
        ("6-31g*", True), ("6-31+g*", True), ("6-31++g**", True),
        ("6-31g", False), ("6-311g*", False), ("cc-pvdz", False), ("def2-svp", False),
    ])
    def test_only_the_polarized_6_31g_sets_are_cartesian(self, basis, cartesian):
        code = _pyscf_generate(_pyscf_self(basis=basis, mol=water_mol()))
        ast.parse(code)
        assert ("cart=True" in code) is cartesian

    @pytest.mark.parametrize("post_hf", ["CCSD", "CCSD(T)"])
    def test_unconverged_ccsd_stops_the_script(self, post_hf):
        code = _pyscf_generate(_pyscf_self(category="Post-HF (MP2, CCSD)", post_hf=post_hf))
        ast.parse(code)
        lines = code.splitlines()
        i = lines.index("if not mycc.converged:")
        assert lines[i - 1] == "mycc.kernel()"
        assert lines[i + 1].startswith("    raise RuntimeError(")
        assert ("mycc.ccsd_t()" in code) is (post_hf == "CCSD(T)")

    def test_rejects_double_counted_dispersion(self):
        with pytest.raises(ValueError, match="VV10"):
            _pyscf_generate(_pyscf_self(category="DFT", functional="wb97x-v", dispersion="D3(BJ)"))

    def test_solvent_dispersion_and_resources(self):
        code = _pyscf_generate(_pyscf_self(category="DFT", solvent="Water", dispersion="D4"))
        ast.parse(code)
        for line in ["lib.num_threads(2)", "    max_memory=4000,", "mf.max_cycle = 100",
                     "mf.conv_tol = 1e-09", "mf.disp = 'd4'", "mf.with_solvent.eps = 78.2"]:
            assert line in code.splitlines()
        assert "mol.build()" not in code
        assert "if not mf.converged:" in code

    def test_chkfile_uses_filename_hint(self):
        content = _pyscf_generate(_pyscf_self(), filename_hint="myjob")
        assert "mf.chkfile = 'myjob.chk'" in content


class TestPyscfSaveFile:
    def _save(self, tmp_path, content, target_name="final_job.py"):
        target = tmp_path / target_name
        qfd = MagicMock()
        qfd.getSaveFileName.return_value = (str(target), "")
        fn = _extract_method_as_fn(
            PYSCF_PATH,
            "PyscfSetupDialog",
            "save_file",
            extra_globals={"QFileDialog": qfd, "QMessageBox": MagicMock()},
        )
        self = MagicMock()
        self.filename = None
        self._generation_error = None
        self.preview_text = FakeText(content)
        fn(self)
        return target.read_text(encoding="utf-8")

    def test_chkfile_placeholder_replaced_with_basename(self, tmp_path):
        content = _pyscf_generate(_pyscf_self())  # contains job.chk hint default
        saved = self._save(tmp_path, content, "water_opt.py")
        assert "mf.chkfile = 'water_opt.chk'" in saved
        assert "job.chk" not in saved

    def test_preview_placeholder_replaced(self, tmp_path):
        content = _pyscf_generate(_pyscf_self(), filename_hint="[filename]")
        saved = self._save(tmp_path, content, "water_opt.py")
        assert "mf.chkfile = 'water_opt.chk'" in saved
        assert "[filename]" not in saved

    def test_missing_chkfile_inserted_before_kernel(self, tmp_path):
        content = "mf = scf.RHF(mol)\nmf.kernel()\n"
        saved = self._save(tmp_path, content, "abc.py")
        assert "mf.chkfile = 'abc.chk'\nmf.kernel()" in saved

    def test_no_kernel_appends_chk_line(self, tmp_path):
        content = "print('hello')"
        saved = self._save(tmp_path, content, "abc.py")
        assert "mf.chkfile = 'abc.chk'" in saved


# ---------------------------------------------------------------------------
# update_method_options / calc_initial_charge_mult
# ---------------------------------------------------------------------------

import pytest
from conftest import extract_function as _cf_extract


class _EnableRecorder:
    def __init__(self):
        self.enabled = []

    def setEnabled(self, flag):
        self.enabled.append(flag)


class _ValueRecorder:
    def __init__(self, value=0):
        self._value = value
        self.set_values = []

    def value(self):
        return self._value

    def setValue(self, v):
        self.set_values.append(v)
        self._value = v


class TestPyscfMethodOptions:
    def _run(self, category):
        fn = _cf_extract(PYSCF_PATH, "PyscfSetupDialog", "update_method_options")
        fake = MagicMock()
        fake.category_combo = FakeCombo(category)
        fake.functional_combo = _EnableRecorder()
        fake.post_hf_combo = _EnableRecorder()
        fake.post_hf_ref_combo = _EnableRecorder()
        fn(fake)
        return fake

    @pytest.mark.parametrize(
        "category, functional, post_hf",
        [
            ("Hartree-Fock", False, False),
            ("DFT", True, False),
            ("Post-HF (MP2, CCSD)", False, True),
        ],
    )
    def test_widget_enabling_matches_category(self, category, functional, post_hf):
        fake = self._run(category)
        assert fake.functional_combo.enabled == [functional]
        assert fake.post_hf_combo.enabled == [post_hf]
        assert fake.post_hf_ref_combo.enabled == [post_hf]


class _MolWithAtoms:
    def __init__(self, atomic_nums):
        self._nums = atomic_nums

    def __init_radicals__(self):
        pass

    def GetAtoms(self):
        atoms = [FakeAtom("X", n) for n in self._nums]
        for a, r in zip(atoms, getattr(self, "_rads", [])):
            a._radicals = r
        return atoms


class TestPyscfInitialChargeMult:
    def _run(self, mol, formal_charge):
        chem = MagicMock()
        chem.GetFormalCharge.return_value = formal_charge
        fn = _cf_extract(
            PYSCF_PATH, "PyscfSetupDialog", "calc_initial_charge_mult",
            extra_globals={"Chem": chem, "logging": __import__("logging")},
        )
        fake = MagicMock()
        fake.mol = mol
        fake.charge_spin = _ValueRecorder()
        fake.mult_spin = _ValueRecorder()
        fn(fake)
        return fake

    def test_triplet_is_not_reported_as_a_singlet(self):
        """O2 has an even electron count but two unpaired electrons.

        Deriving multiplicity from parity alone called it a singlet.
        """
        mol = _MolWithAtoms([8, 8])
        mol._rads = [1, 1]
        fake = self._run(mol, 0)
        assert fake.mult_spin.set_values == [3]

    def test_carbene_is_a_triplet(self):
        mol = _MolWithAtoms([6, 1, 1])
        mol._rads = [2, 0, 0]
        fake = self._run(mol, 0)
        assert fake.mult_spin.set_values == [3]

    def test_impossible_pairing_is_reconciled_by_parity(self):
        """An odd electron count can never be a singlet."""
        mol = _MolWithAtoms([26])  # Fe, 26 electrons, charge +3 -> 23
        fake = self._run(mol, 3)
        assert fake.mult_spin.set_values[0] % 2 == 0

    def test_even_electrons_singlet(self):
        fake = self._run(_MolWithAtoms([8, 1, 1]), 0)
        assert fake.charge_spin.set_values == [0]
        assert fake.mult_spin.set_values == [1]

    def test_odd_electrons_doublet(self):
        fake = self._run(_MolWithAtoms([6, 1, 1, 1]), 0)  # CH3 radical
        assert fake.mult_spin.set_values == [2]

    def test_no_molecule_is_noop(self):
        fake = self._run(None, 0)
        assert fake.charge_spin.set_values == []
