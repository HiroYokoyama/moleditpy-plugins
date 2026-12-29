"""
Headless GUI tests for the Animated XYZ Giffer plugin.

Covers: AnimatedXYZPlayer (QDialog) + parse_multi_frame_xyz.

All tests use real PySide6 (QT_QPA_PLATFORM=offscreen).
Chemistry libraries are mocked via mock_chemistry_imports().
"""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace
from unittest.mock import MagicMock, patch

import pytest

from conftest import load_plugin_for_gui, mock_chemistry_imports

PLUGINS_DIR = Path(__file__).resolve().parents[1] / "plugins"

GIFFER_PATH = PLUGINS_DIR / "Animated_XYZ_Giffer" / "animated_xyz_giffer.py"

with mock_chemistry_imports():
    _giffer = load_plugin_for_gui(GIFFER_PATH)


# ===========================================================================
# AnimatedXYZPlayer  (Animated XYZ Giffer — real QDialog)
# ===========================================================================
# try_import_from_mainwindow() accesses self.mw.init_manager which fails if
# mw is None; patch it to a no-op so the dialog constructs cleanly.


def _giffer_ctx() -> MagicMock:
    ctx = MagicMock()
    ctx.get_main_window.return_value = None  # keeps QDialog parent = None
    return ctx


class TestAnimatedXYZPlayer:
    """AnimatedXYZPlayer dialog with try_import_from_mainwindow patched."""

    @pytest.fixture
    def player(self, qapp):
        ctx = _giffer_ctx()
        with patch.object(
            _giffer.AnimatedXYZPlayer,
            "try_import_from_mainwindow",
            lambda self: None,
        ):
            w = _giffer.AnimatedXYZPlayer(context=ctx)
        yield w
        w.timer.stop()
        w.destroy()

    def test_creates_without_error(self, player):
        assert player is not None

    def test_window_title(self, player):
        assert player.windowTitle() == "Animated XYZ Player"

    def test_slider_initially_disabled(self, player):
        assert not player.slider.isEnabled()

    def test_play_button_initially_disabled(self, player):
        assert not player.btn_play.isEnabled()

    def test_prev_button_initially_disabled(self, player):
        assert not player.btn_prev.isEnabled()

    def test_next_button_initially_disabled(self, player):
        assert not player.btn_next.isEnabled()

    def test_fps_spin_default(self, player):
        assert player.spin_fps.value() == 10

    def test_fps_spin_range(self, player):
        assert player.spin_fps.minimum() == 1
        assert player.spin_fps.maximum() == 60

    def test_dynamic_bonds_checked_by_default(self, player):
        assert player.chk_dynamic_bonds.isChecked()

    def test_loop_checked_by_default(self, player):
        assert player.chk_loop.isChecked()

    def test_save_gif_button_disabled_initially(self, player):
        assert not player.btn_save_gif.isEnabled()

    def test_status_label_initial_text(self, player):
        assert "0" in player.lbl_status.text()

    def test_frames_initially_empty(self, player):
        assert player.frames == []

    def test_is_playing_initially_false(self, player):
        assert player.is_playing is False

    def test_timer_not_active_initially(self, player):
        assert not player.timer.isActive()


# ===========================================================================
# parse_multi_frame_xyz  (method on AnimatedXYZPlayer — pure file parser)
# ===========================================================================


@pytest.fixture(scope="module")
def _player_instance(qapp):
    """One AnimatedXYZPlayer used only to call parse_multi_frame_xyz."""
    ctx = _giffer_ctx()
    with patch.object(
        _giffer.AnimatedXYZPlayer,
        "try_import_from_mainwindow",
        lambda self: None,
    ):
        w = _giffer.AnimatedXYZPlayer(context=ctx)
    yield w
    w.timer.stop()
    w.destroy()


_SINGLE_FRAME_XYZ = """\
3
water molecule
O  0.000  0.000  0.117
H  0.757  0.000 -0.468
H -0.757  0.000 -0.468
"""

_TWO_FRAME_XYZ = """\
2
frame 1
C  0.0  0.0  0.0
H  1.0  0.0  0.0
2
frame 2
C  0.0  0.0  0.1
H  1.0  0.0  0.1
"""

_EMPTY_XYZ = ""


class TestAnimatedXYZParser:
    """parse_multi_frame_xyz() — pure text parsing, no chemistry or Qt needed."""

    def test_empty_file_returns_empty_list(self, tmp_path, _player_instance):
        p = tmp_path / "empty.xyz"
        p.write_text(_EMPTY_XYZ)
        assert _player_instance.parse_multi_frame_xyz(str(p)) == []

    def test_single_frame_count(self, tmp_path, _player_instance):
        p = tmp_path / "single.xyz"
        p.write_text(_SINGLE_FRAME_XYZ)
        frames = _player_instance.parse_multi_frame_xyz(str(p))
        assert len(frames) == 1

    def test_single_frame_symbols(self, tmp_path, _player_instance):
        p = tmp_path / "single.xyz"
        p.write_text(_SINGLE_FRAME_XYZ)
        frames = _player_instance.parse_multi_frame_xyz(str(p))
        assert frames[0]["symbols"] == ["O", "H", "H"]

    def test_single_frame_coords(self, tmp_path, _player_instance):
        p = tmp_path / "single.xyz"
        p.write_text(_SINGLE_FRAME_XYZ)
        frames = _player_instance.parse_multi_frame_xyz(str(p))
        ox, oy, oz = frames[0]["coords"][0]
        assert abs(ox) < 1e-6
        assert abs(oz - 0.117) < 1e-6

    def test_single_frame_comment(self, tmp_path, _player_instance):
        p = tmp_path / "single.xyz"
        p.write_text(_SINGLE_FRAME_XYZ)
        frames = _player_instance.parse_multi_frame_xyz(str(p))
        assert frames[0]["comment"] == "water molecule"

    def test_two_frames_count(self, tmp_path, _player_instance):
        p = tmp_path / "two.xyz"
        p.write_text(_TWO_FRAME_XYZ)
        frames = _player_instance.parse_multi_frame_xyz(str(p))
        assert len(frames) == 2

    def test_two_frames_second_coord_z(self, tmp_path, _player_instance):
        p = tmp_path / "two.xyz"
        p.write_text(_TWO_FRAME_XYZ)
        frames = _player_instance.parse_multi_frame_xyz(str(p))
        _, _, z = frames[1]["coords"][0]
        assert abs(z - 0.1) < 1e-6

    def test_incomplete_frame_skipped(self, tmp_path, _player_instance):
        bad = "3\nincomplete\nC 0 0 0\n"  # only 1 atom line of 3
        p = tmp_path / "bad.xyz"
        p.write_text(bad)
        frames = _player_instance.parse_multi_frame_xyz(str(p))
        assert frames == []

    def test_non_integer_atom_count_skipped(self, tmp_path, _player_instance):
        content = "NOT_A_NUMBER\n2\nframe1\nH 0 0 0\nO 0 0 1\n"
        p = tmp_path / "garbage.xyz"
        p.write_text(content)
        frames = _player_instance.parse_multi_frame_xyz(str(p))
        assert len(frames) == 1

    def test_bad_coord_line_is_rejected(self, tmp_path, _player_instance):
        content = "2\nbad\nH 0 0 0\nO not_a_float 0 1\n"
        p = tmp_path / "bad_coord.xyz"
        p.write_text(content)
        with pytest.raises(ValueError, match="coordinates"):
            _player_instance.parse_multi_frame_xyz(str(p))


# ===========================================================================
# Fake chemistry primitives — real RDKit is mocked out in this test module,
# so we drive AnimatedXYZPlayer's chemistry-touching methods with small,
# deterministic stand-ins for Chem/rdGeometry/rdDetermineBonds/PIL.Image.
# This lets us exercise real Qt widget instances (buttons, sliders, dialogs)
# together with realistic (not MagicMock-random) molecule bookkeeping.
# ===========================================================================


class FakeBond:
    def __init__(self, a, b, order="SINGLE"):
        self._a = a
        self._b = b
        self._order = order

    def GetBeginAtomIdx(self):
        return self._a

    def GetEndAtomIdx(self):
        return self._b

    def GetBondType(self):
        return self._order


class FakeConformer:
    def __init__(self, n):
        self.positions = [None] * n

    def SetAtomPosition(self, idx, pt):
        self.positions[idx] = pt


class FakeAtom:
    def __init__(self, sym):
        self.sym = sym


class FakeMol:
    """Minimal stand-in for an RDKit RWMol/Mol as used by the giffer."""

    def __init__(self, n_atoms=0, bonds=None, props=None):
        self._n_atoms = n_atoms
        self.bonds = list(bonds or [])
        self._conformer = None
        self._props = dict(props or {})

    def AddAtom(self, atom):
        self._n_atoms += 1
        return self._n_atoms - 1

    def AddConformer(self, conf):
        self._conformer = conf

    def GetConformer(self):
        if self._conformer is None:
            self._conformer = FakeConformer(self._n_atoms)
        return self._conformer

    def GetNumAtoms(self):
        return self._n_atoms

    def GetNumBonds(self):
        return len(self.bonds)

    def GetBonds(self):
        return list(self.bonds)

    def GetBondWithIdx(self, i):
        return self.bonds[i]

    def RemoveBond(self, a, b):
        self.bonds = [
            bd for bd in self.bonds
            if not (bd.GetBeginAtomIdx() == a and bd.GetEndAtomIdx() == b)
        ]

    def AddBond(self, a, b, order="SINGLE"):
        self.bonds.append(FakeBond(a, b, order))

    def SetIntProp(self, name, value):
        self._props[name] = value

    def HasProp(self, name):
        return name in self._props

    def GetMol(self):
        return self

    def copy(self):
        return FakeMol(
            self._n_atoms,
            [FakeBond(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), b.GetBondType()) for b in self.bonds],
            self._props,
        )


class FakeChem(SimpleNamespace):
    """Stand-in for the ``rdkit.Chem`` module used by the giffer."""

    def __init__(self, xyz_block_mol_factory=None):
        super().__init__()
        self._xyz_factory = xyz_block_mol_factory or (lambda block: FakeMol(0))
        self.RWMol = lambda: FakeMol()
        self.Atom = FakeAtom
        self.Conformer = lambda n: FakeConformer(n)
        self.Mol = lambda m: m.copy()
        self.MolFromXYZBlock = lambda block: self._xyz_factory(block)


class FakeImage:
    def __init__(self):
        self.mode = "RGB"
        self.saved_path = None
        self.saved_kwargs = None

    def convert(self, mode):
        self.mode = mode
        return self

    def split(self):
        return [self, self, self, self]

    def quantize(self, colors=255):
        return self

    def paste(self, idx, mask):
        return None

    def save(self, path, **kwargs):
        self.saved_path = path
        self.saved_kwargs = kwargs


class FakePILImageModule(SimpleNamespace):
    def __init__(self):
        super().__init__()
        self.created = []
        self.fromarray = self._fromarray
        self.eval = lambda img, fn: FakeImage()

    def _fromarray(self, arr):
        img = FakeImage()
        self.created.append(img)
        return img


def _make_multiframe_xyz(tmp_path, n_frames=3, n_atoms=2, name="traj.xyz"):
    lines = []
    for i in range(n_frames):
        lines.append(str(n_atoms))
        lines.append(f"frame {i}")
        for a in range(n_atoms):
            lines.append(f"C {float(a)} {float(i)} 0.0")
    p = tmp_path / name
    p.write_text("\n".join(lines), encoding="utf-8")
    return str(p)


@pytest.fixture
def loaded_player(qapp, tmp_path):
    """A real AnimatedXYZPlayer with a 3-frame trajectory loaded, using
    deterministic fake chemistry primitives instead of MagicMock chemistry."""
    ctx = _giffer_ctx()
    ctx.plotter = MagicMock()
    fake_chem = FakeChem()
    patches = [
        patch.object(_giffer, "Chem", fake_chem),
        patch.object(_giffer, "rdGeometry", SimpleNamespace(Point3D=lambda x, y, z: (x, y, z))),
        patch.object(_giffer, "rdDetermineBonds", SimpleNamespace(
            DetermineConnectivity=lambda m: None,
            DetermineBondOrders=lambda m: None,
        )),
        patch.object(_giffer, "HAS_PIL", True),
        patch.object(_giffer.AnimatedXYZPlayer, "try_import_from_mainwindow", lambda self: None),
    ]
    for p in patches:
        p.start()
    w = None
    try:
        w = _giffer.AnimatedXYZPlayer(context=ctx)
        w.mw = MagicMock()
        path = _make_multiframe_xyz(tmp_path)
        w.load_from_path(path)
        yield w
    finally:
        if w is not None:
            w.timer.stop()
            w._reload_timer.stop()
            w.destroy()
        for p in patches:
            p.stop()


class TestGifferLoadedPlayerBasics:
    def test_frames_loaded(self, loaded_player):
        assert len(loaded_player.frames) == 3

    def test_base_mol_created(self, loaded_player):
        assert loaded_player.base_mol is not None
        assert loaded_player.base_mol.GetNumAtoms() == 2

    def test_slider_range_matches_frame_count(self, loaded_player):
        assert loaded_player.slider.maximum() == 2

    def test_controls_enabled_after_load(self, loaded_player):
        assert loaded_player.slider.isEnabled()
        assert loaded_player.btn_prev.isEnabled()
        assert loaded_player.btn_play.isEnabled()
        assert loaded_player.btn_next.isEnabled()
        assert loaded_player.btn_save_gif.isEnabled()

    def test_status_label_reflects_first_frame(self, loaded_player):
        assert loaded_player.lbl_status.text() == "Frame: 1 / 3"

    def test_comment_label_set(self, loaded_player):
        assert loaded_player.lbl_comment.text() == "frame 0"


class TestGifferFrameNavigationReal:
    def test_next_frame_advances_and_updates_ui(self, loaded_player):
        w = loaded_player
        w.next_frame()
        assert w.current_frame_idx == 1
        assert w.lbl_status.text() == "Frame: 2 / 3"

    def test_prev_frame_from_start_wraps_with_loop(self, loaded_player):
        w = loaded_player
        assert w.chk_loop.isChecked()
        w.prev_frame()
        assert w.current_frame_idx == 2

    def test_next_frame_wraps_at_end_with_loop(self, loaded_player):
        w = loaded_player
        w.slider.setValue(2)
        w.next_frame()
        assert w.current_frame_idx == 0

    def test_next_frame_stops_at_end_without_loop(self, loaded_player):
        w = loaded_player
        w.chk_loop.setChecked(False)
        w.slider.setValue(2)
        w.next_frame()
        assert w.current_frame_idx == 2  # unchanged, no wrap

    def test_slider_change_schedules_update(self, loaded_player):
        w = loaded_player
        w.slider.setValue(1)
        assert w.current_frame_idx == 1
        assert w.lbl_status.text() == "Frame: 2 / 3"


class TestGifferPlaybackReal:
    def test_toggle_play_starts_and_stops_timer(self, loaded_player):
        w = loaded_player
        w.toggle_play()
        assert w.is_playing is True
        assert w.timer.isActive()
        assert w.btn_play.text() == "Pause"

        w.toggle_play()
        assert w.is_playing is False
        assert not w.timer.isActive()
        assert w.btn_play.text() == "Play"

    def test_on_timer_advances_frame(self, loaded_player):
        w = loaded_player
        w.on_timer()
        assert w.current_frame_idx == 1

    def test_set_fps_updates_value(self, loaded_player):
        w = loaded_player
        w.spin_fps.setValue(30)
        assert w.fps == 30

    def test_set_fps_restarts_timer_while_playing(self, loaded_player):
        w = loaded_player
        w.toggle_play()
        w.set_fps(25)
        assert w.fps == 25
        assert w.timer.isActive()

    def test_play_from_last_frame_restarts_at_zero(self, loaded_player):
        w = loaded_player
        w.slider.setValue(2)
        assert w.current_frame_idx == 2
        w.toggle_play()
        assert w.current_frame_idx == 0

    def test_pause_pushes_last_display_mol_to_context(self, loaded_player):
        w = loaded_player
        w.toggle_play()
        w.toggle_play()
        assert w.context.current_molecule is w.last_display_mol


class TestGifferDynamicBondsReal:
    def test_dynamic_bonds_default_reconstructs_topology(self, loaded_player):
        """Default (checked) path: a fresh mol is built per frame."""
        w = loaded_player
        assert w.chk_dynamic_bonds.isChecked()
        w.next_frame()
        assert w.last_display_mol is not None

    def test_dynamic_bonds_off_restores_original_topology(self, loaded_player):
        w = loaded_player
        w.chk_dynamic_bonds.setChecked(False)
        # Simulate a stale extra bond only on base_mol (not on original_topology)
        w.base_mol.AddBond(0, 1, "SINGLE")
        assert w.base_mol.GetNumBonds() == 1
        w.next_frame()
        assert w.base_mol.GetNumBonds() == 0  # restored from original_topology

    def test_dynamic_bonds_rebuild_without_xyz_text(self, loaded_player, tmp_path):
        # MolFromXYZBlock drops fractional coordinates under a comma-decimal
        # numeric locale (HiroYokoyama/python_molecular_editor#185), so frames never go through it.
        def _forbidden(_block):
            raise AssertionError("MolFromXYZBlock must not be called")

        ctx = _giffer_ctx()
        ctx.plotter = MagicMock()
        fake_chem = FakeChem(xyz_block_mol_factory=_forbidden)
        with patch.object(_giffer, "Chem", fake_chem), \
             patch.object(_giffer, "rdGeometry", SimpleNamespace(Point3D=lambda x, y, z: (x, y, z))), \
             patch.object(_giffer, "rdDetermineBonds", SimpleNamespace(
                 DetermineConnectivity=lambda m: None,
                 DetermineBondOrders=lambda m: None,
             )), \
             patch.object(_giffer.AnimatedXYZPlayer, "try_import_from_mainwindow", lambda self: None):
            w = _giffer.AnimatedXYZPlayer(context=ctx)
            w.mw = MagicMock()
            path = _make_multiframe_xyz(tmp_path, name="fallback.xyz")
            w.load_from_path(path)
            w.next_frame()
            assert w.last_display_mol is not None
            assert w.last_display_mol is not w.base_mol
            w.timer.stop()
            w._reload_timer.stop()
            w.destroy()

    def test_dynamic_bonds_exception_falls_back_to_base_mol(self, loaded_player, tmp_path):
        ctx = _giffer_ctx()
        ctx.plotter = MagicMock()
        fake_chem = FakeChem()

        def _raise(m):
            raise RuntimeError("boom")

        with patch.object(_giffer, "Chem", fake_chem), \
             patch.object(_giffer, "rdGeometry", SimpleNamespace(Point3D=lambda x, y, z: (x, y, z))), \
             patch.object(_giffer, "rdDetermineBonds", SimpleNamespace(
                 DetermineConnectivity=_raise,
                 DetermineBondOrders=lambda m: None,
             )), \
             patch.object(_giffer.AnimatedXYZPlayer, "try_import_from_mainwindow", lambda self: None):
            w = _giffer.AnimatedXYZPlayer(context=ctx)
            w.mw = MagicMock()
            path = _make_multiframe_xyz(tmp_path, name="exc.xyz")
            w.load_from_path(path)
            w.next_frame()
            assert w.last_display_mol is w.base_mol
            w.timer.stop()
            w._reload_timer.stop()
            w.destroy()


class TestGifferTryImportFromMainwindowReal:
    def test_real_import_path_loads_xyz(self, qapp, tmp_path):
        """Exercise the actual try_import_from_mainwindow body (unpatched)."""
        ctx = _giffer_ctx()
        ctx.plotter = MagicMock()
        path = _make_multiframe_xyz(tmp_path, name="auto.xyz")
        mw = MagicMock()
        mw.init_manager.current_file_path = path
        fake_chem = FakeChem()
        with patch.object(_giffer, "Chem", fake_chem), \
             patch.object(_giffer, "rdGeometry", SimpleNamespace(Point3D=lambda x, y, z: (x, y, z))), \
             patch.object(_giffer, "rdDetermineBonds", SimpleNamespace(
                 DetermineConnectivity=lambda m: None,
                 DetermineBondOrders=lambda m: None,
             )):
            ctx.get_main_window.return_value = None  # QDialog parent stays valid (None)
            with patch.object(
                _giffer.AnimatedXYZPlayer, "try_import_from_mainwindow", lambda self: None
            ):
                w = _giffer.AnimatedXYZPlayer(context=ctx)
            # try_import_from_mainwindow was skipped during __init__ (self.mw was
            # still None at that point); set self.mw now and invoke the real,
            # unpatched body directly to exercise it deterministically.
            w.mw = mw
            w.try_import_from_mainwindow()
            assert len(w.frames) == 3
            w.timer.stop()
            w._reload_timer.stop()
            w.destroy()

    def test_non_xyz_path_is_skipped(self, qapp):
        ctx = _giffer_ctx()
        mw = MagicMock()
        mw.init_manager.current_file_path = "molecule.pdb"
        with patch.object(_giffer.AnimatedXYZPlayer, "try_import_from_mainwindow", lambda self: None):
            w = _giffer.AnimatedXYZPlayer(context=ctx)
        w.mw = mw
        w.try_import_from_mainwindow()
        assert w.frames == []
        w.timer.stop()
        w._reload_timer.stop()
        w.destroy()


class TestGifferLoadFileReal:
    def test_load_file_dialog_selection_loads_trajectory(self, loaded_player, tmp_path):
        w = loaded_player
        new_path = _make_multiframe_xyz(tmp_path, n_frames=5, name="picked.xyz")
        with patch.object(_giffer.QFileDialog, "getOpenFileName", return_value=(new_path, "")):
            w.load_file()
        assert len(w.frames) == 5

    def test_load_file_dialog_cancel_noop(self, loaded_player):
        w = loaded_player
        with patch.object(_giffer.QFileDialog, "getOpenFileName", return_value=("", "")):
            w.load_file()
        assert len(w.frames) == 3  # unchanged


class TestGifferLoadFromPathErrors:
    def test_empty_frames_shows_warning(self, qapp, tmp_path):
        ctx = _giffer_ctx()
        p = tmp_path / "empty.xyz"
        p.write_text("", encoding="utf-8")
        with patch.object(_giffer.AnimatedXYZPlayer, "try_import_from_mainwindow", lambda self: None), \
             patch.object(_giffer, "QMessageBox", MagicMock()) as qmb:
            w = _giffer.AnimatedXYZPlayer(context=ctx)
            w.load_from_path(str(p))
            qmb.warning.assert_called_once()
        assert w.base_mol is None
        w.timer.stop()
        w._reload_timer.stop()
        w.destroy()

    def test_parse_exception_shows_critical(self, qapp):
        ctx = _giffer_ctx()
        with patch.object(_giffer.AnimatedXYZPlayer, "try_import_from_mainwindow", lambda self: None), \
             patch.object(_giffer, "QMessageBox", MagicMock()) as qmb:
            w = _giffer.AnimatedXYZPlayer(context=ctx)
            w.load_from_path("/does/not/exist.xyz")
            qmb.critical.assert_called_once()
        w.timer.stop()
        w._reload_timer.stop()
        w.destroy()


class TestGifferSaveAsGifReal:
    def test_no_frames_is_noop(self, qapp):
        ctx = _giffer_ctx()
        with patch.object(_giffer.AnimatedXYZPlayer, "try_import_from_mainwindow", lambda self: None):
            w = _giffer.AnimatedXYZPlayer(context=ctx)
        with patch.object(_giffer, "QDialog") as qd:
            w.save_as_gif()
            qd.assert_not_called()
        w.timer.stop()
        w._reload_timer.stop()
        w.destroy()

    def test_dialog_cancel_resumes_playback(self, loaded_player):
        w = loaded_player
        w.toggle_play()
        assert w.is_playing is True
        with patch.object(_giffer.QDialog, "exec", return_value=_giffer.QDialog.DialogCode.Rejected):
            w.save_as_gif()
        assert w.is_playing is True  # resumed after cancel

    def test_file_dialog_cancel_resumes_playback(self, loaded_player):
        w = loaded_player
        w.toggle_play()
        with patch.object(_giffer.QDialog, "exec", return_value=_giffer.QDialog.DialogCode.Accepted), \
             patch.object(_giffer.QFileDialog, "getSaveFileName", return_value=("", "")):
            w.save_as_gif()
        assert w.is_playing is True

    def test_success_writes_gif_and_appends_extension(self, loaded_player, tmp_path):
        w = loaded_player
        out_path = str(tmp_path / "out")  # no .gif suffix
        fake_image_mod = FakePILImageModule()
        w.context.plotter.screenshot.return_value = object()
        with patch.object(_giffer, "Image", fake_image_mod), \
             patch.object(_giffer, "QMessageBox", MagicMock()) as qmb, \
             patch.object(_giffer.QFileDialog, "getSaveFileName", return_value=(out_path, "")), \
             patch.object(_giffer.QDialog, "exec", return_value=_giffer.QDialog.DialogCode.Accepted):
            w.save_as_gif()
        assert fake_image_mod.created, "no frames captured"
        assert fake_image_mod.created[0].saved_path == out_path + ".gif"
        qmb.information.assert_called_once()

    @pytest.mark.parametrize("replace", [True, False])
    def test_existing_file_without_typed_extension_is_asked(
        self, loaded_player, tmp_path, replace
    ):
        """Regression: typing "movie" overwrote movie.gif without a question."""
        w = loaded_player
        (tmp_path / "movie.gif").write_bytes(b"old")
        images = FakePILImageModule()
        w.context.plotter.screenshot.return_value = object()
        with patch.object(_giffer, "Image", images), \
             patch.object(_giffer, "QMessageBox", MagicMock()) as qmb, \
             patch.object(_giffer.QFileDialog, "getSaveFileName", return_value=(str(tmp_path / "movie"), "")), \
             patch.object(_giffer.QDialog, "exec", return_value=_giffer.QDialog.DialogCode.Accepted):
            if replace:
                qmb.question.return_value = qmb.StandardButton.Yes
            w.save_as_gif()
        qmb.question.assert_called_once()
        assert bool(images.created) is replace

    def test_dialog_shows_the_speed_the_gif_will_have(self, loaded_player):
        from PySide6.QtWidgets import QLabel, QSpinBox

        w = loaded_player
        w.spin_fps.setValue(60)
        seen = {}

        def _exec(dialog):
            spin = dialog.findChild(QSpinBox)
            seen["max"] = spin.value()
            spin.setValue(15)
            seen["labels"] = [x.text() for x in dialog.findChildren(QLabel)]
            return _giffer.QDialog.DialogCode.Rejected

        with patch.object(_giffer.QDialog, "exec", _exec):
            w.save_as_gif()
        assert seen["max"] == 50
        assert "14.3 FPS" in seen["labels"]

    def test_screenshot_none_shows_warning(self, loaded_player):
        w = loaded_player
        w.context.plotter.screenshot.return_value = None
        with patch.object(_giffer, "QMessageBox", MagicMock()) as qmb, \
             patch.object(_giffer.QFileDialog, "getSaveFileName", return_value=("out.gif", "")), \
             patch.object(_giffer.QDialog, "exec", return_value=_giffer.QDialog.DialogCode.Accepted):
            w.save_as_gif()
        qmb.warning.assert_called_once()

    def test_save_exception_shows_critical(self, loaded_player):
        w = loaded_player

        class RaisingImage(FakeImage):
            def save(self, path, **kwargs):
                raise OSError("disk full")

        fake_image_mod = FakePILImageModule()
        fake_image_mod.fromarray = lambda arr: RaisingImage()
        w.context.plotter.screenshot.return_value = object()
        with patch.object(_giffer, "Image", fake_image_mod), \
             patch.object(_giffer, "QMessageBox", MagicMock()) as qmb, \
             patch.object(_giffer.QFileDialog, "getSaveFileName", return_value=("out.gif", "")), \
             patch.object(_giffer.QDialog, "exec", return_value=_giffer.QDialog.DialogCode.Accepted):
            w.save_as_gif()
        qmb.critical.assert_called_once()

    def test_pauses_running_playback_then_resumes(self, loaded_player):
        w = loaded_player
        w.toggle_play()
        fake_image_mod = FakePILImageModule()
        w.context.plotter.screenshot.return_value = object()
        with patch.object(_giffer, "Image", fake_image_mod), \
             patch.object(_giffer, "QMessageBox", MagicMock()), \
             patch.object(_giffer.QFileDialog, "getSaveFileName", return_value=("resumed.gif", "")), \
             patch.object(_giffer.QDialog, "exec", return_value=_giffer.QDialog.DialogCode.Accepted):
            w.save_as_gif()
        assert w.is_playing is True  # resumed in the finally block


class TestGifferDocumentResetReal:
    def test_clears_state(self, loaded_player):
        w = loaded_player
        w.on_document_reset()
        assert w.frames == []
        assert w.base_mol is None
        assert w.lbl_file.text() == "No file loaded"
        assert not w.slider.isEnabled()
        assert not w.btn_play.isEnabled()

    def test_stops_playback(self, loaded_player):
        w = loaded_player
        w.toggle_play()
        assert w.is_playing is True
        w.on_document_reset()
        assert w.is_playing is False
        assert not w.timer.isActive()

    def test_reload_poll_loads_new_path_when_visible(self, loaded_player, tmp_path):
        w = loaded_player
        w.on_document_reset()
        new_path = _make_multiframe_xyz(tmp_path, n_frames=4, name="reloaded.xyz")
        w.mw.init_manager.current_file_path = new_path
        with patch.object(w, "isVisible", return_value=True):
            w._on_reload_poll()
        assert len(w.frames) == 4
        assert not w._reload_timer.isActive()

    def test_reload_poll_keeps_polling_without_path(self, loaded_player):
        w = loaded_player
        w.on_document_reset()
        w.mw.init_manager.current_file_path = None
        with patch.object(w, "isVisible", return_value=True):
            w._on_reload_poll()
        assert w._reload_attempts == 1

    def test_reload_poll_stops_when_hidden(self, loaded_player):
        w = loaded_player
        w.on_document_reset()
        with patch.object(w, "isVisible", return_value=False):
            w._on_reload_poll()
        assert not w._reload_timer.isActive()

    def test_reload_poll_gives_up_after_max_attempts(self, loaded_player):
        w = loaded_player
        w.on_document_reset()
        w._reload_attempts = 14
        w.mw.init_manager.current_file_path = None
        with patch.object(w, "isVisible", return_value=True):
            w._on_reload_poll()
        assert not w._reload_timer.isActive()


class TestGifferCloseEventReal:
    def test_close_pushes_last_display_mol(self, loaded_player):
        from PySide6.QtGui import QCloseEvent

        w = loaded_player
        w.next_frame()
        assert w.last_display_mol is not None
        w.closeEvent(QCloseEvent())
        assert w.context.current_molecule is w.last_display_mol
        w.context.push_undo_checkpoint.assert_called_once()

    def test_close_does_not_call_draw_molecule_3d(self, loaded_player):
        """Regression: draw_molecule_3d must NOT be called on close (v1.3.2 fix)."""
        from PySide6.QtGui import QCloseEvent

        w = loaded_player
        w.closeEvent(QCloseEvent())
        w.context.draw_molecule_3d.assert_not_called()


# ===========================================================================
# Multi-image XYZ (different structures per frame) with real RDKit
# ===========================================================================
# A file of unrelated structures is not a trajectory: atom count and elements
# change between frames. Writing such a frame into the frame-0 conformer grew
# it past the atom count and the 3D draw died on RDKit's Conformer
# pre-condition (dp_mol->getNumAtoms() == d_positions.size()).

_MULTI_IMAGE_XYZ = """3
water
O 0.0 0.0 0.0
H 0.9572 0.0 0.0
H -0.2400 0.9266 -7.2e-05
5
methane
C 0.0 0.0 0.0
H 0.6291 0.6291 0.6291
H -0.6291 -0.6291 0.6291
H -0.6291 0.6291 -0.6291
H 0.6291 -0.6291 -0.6291
"""


@pytest.fixture
def real_rdkit_player(qapp, tmp_path):
    pytest.importorskip("rdkit")
    from rdkit import Chem, Geometry
    from rdkit.Chem import rdDetermineBonds

    drawn = []

    def _draw(mol):
        # What the host's draw does: read every atom position.
        conf = mol.GetConformer()
        [list(conf.GetAtomPosition(i)) for i in range(mol.GetNumAtoms())]
        drawn.append(mol)

    ctx = _giffer_ctx()
    type(ctx).current_molecule = property(lambda s: None, lambda s, m: _draw(m))
    patches = [
        patch.object(_giffer, "Chem", Chem),
        patch.object(_giffer, "rdGeometry", Geometry),
        patch.object(_giffer, "rdDetermineBonds", rdDetermineBonds),
        patch.object(_giffer.AnimatedXYZPlayer, "try_import_from_mainwindow", lambda self: None),
    ]
    for p in patches:
        p.start()
    w = None
    try:
        w = _giffer.AnimatedXYZPlayer(context=ctx)
        w.mw = SimpleNamespace(io_manager=SimpleNamespace())
        path = tmp_path / "images.xyz"
        path.write_text(_MULTI_IMAGE_XYZ, encoding="utf-8")
        w.load_from_path(str(path))
        w.drawn = drawn
        yield w
    finally:
        if w is not None:
            w.timer.stop()
            w._reload_timer.stop()
            w.destroy()
        for p in patches:
            p.stop()


class TestMultiImageXYZRealRDKit:
    @pytest.mark.parametrize("dynamic", [True, False])
    def test_stepping_to_different_structure_draws_it(self, real_rdkit_player, dynamic):
        w = real_rdkit_player
        w.chk_dynamic_bonds.setChecked(dynamic)
        w.next_frame()
        mol = w.drawn[-1]
        assert [a.GetSymbol() for a in mol.GetAtoms()] == ["C", "H", "H", "H", "H"]
        assert mol.GetConformer().GetNumAtoms() == 5
        # frame-0 conformer must not have been grown
        assert w.base_mol.GetConformer().GetNumAtoms() == 3

    def test_xyz_block_failure_fallback_does_not_corrupt_conformer(self, real_rdkit_player):
        w = real_rdkit_player
        with patch.object(_giffer.Chem, "MolFromXYZBlock", lambda block: None):
            w.next_frame()
            mol = w.drawn[-1]
        assert mol.GetNumAtoms() == 5
        assert w.base_mol.GetConformer().GetNumAtoms() == 3

    def test_e_notation_frame_parses_with_dynamic_bonds(self, real_rdkit_player):
        w = real_rdkit_player
        w.next_frame()
        w.next_frame()  # loops back to the e-notation water frame
        mol = w.drawn[-1]
        assert mol is not w.base_mol  # rebuilt from the frame, not a fallback
        assert mol.GetNumBonds() == 2


# ===========================================================================
# Atom labels and ions with real RDKit
# ===========================================================================

_PYRIDINIUM_ATOMS = """N 0.0000 1.3800 0.0000
C 1.1800 0.7000 0.0000
C 1.2000 -0.6800 0.0000
C 0.0000 -1.3900 0.0000
C -1.2000 -0.6800 0.0000
C -1.1800 0.7000 0.0000
H 0.0000 2.4000 0.0000
H 2.0900 1.2900 0.0000
H 2.1500 -1.2000 0.0000
H 0.0000 -2.4700 0.0000
H -2.1500 -1.2000 0.0000
H -2.0900 1.2900 0.0000
"""
_PYRIDINIUM_XYZ = f"12\npyridinium\n{_PYRIDINIUM_ATOMS}" * 3


class TestLabelsAndChargeRealRDKit:
    @pytest.fixture
    def load(self, qapp, tmp_path):
        """Player on real RDKit whose main window holds *current*."""
        pytest.importorskip("rdkit")
        from rdkit import Chem, Geometry
        from rdkit.Chem import rdDetermineBonds

        players = []
        patches = [
            patch.object(_giffer, "Chem", Chem),
            patch.object(_giffer, "rdGeometry", Geometry),
            patch.object(_giffer, "rdDetermineBonds", rdDetermineBonds),
            patch.object(
                _giffer.AnimatedXYZPlayer, "try_import_from_mainwindow", lambda self: None
            ),
        ]

        def _load(text, current=None):
            ctx = _giffer_ctx()
            ctx.current_molecule = current
            w = _giffer.AnimatedXYZPlayer(context=ctx)
            players.append(w)
            w.mw = SimpleNamespace(io_manager=SimpleNamespace())
            path = tmp_path / "labels.xyz"
            path.write_text(text, encoding="utf-8")
            w.load_from_path(str(path))
            return w

        for p in patches:
            p.start()
        try:
            yield _load
        finally:
            for w in players:
                w.timer.stop()
                w._reload_timer.stop()
                w.destroy()
            for p in patches:
                p.stop()

    @staticmethod
    def _state(mol):
        """(number of aromatic bonds, total formal charge)"""
        return (
            sum(b.GetIsAromatic() for b in mol.GetBonds()),
            sum(a.GetFormalCharge() for a in mol.GetAtoms()),
        )

    @pytest.mark.parametrize("dynamic", [True, False])
    def test_labels_are_read_as_elements_or_dummies(self, load, dynamic):
        w = load("5\nlabels\nCL 0 0 0\nC1 5 0 0\n8 10 0 0\nBq 15 0 0\nX 20 0 0\n")
        w.chk_dynamic_bonds.setChecked(dynamic)
        symbols = [a.GetSymbol() for a in w.context.current_molecule.GetAtoms()]
        assert symbols == ["Cl", "C", "O", "*", "*"]
        assert "Bq, X" in w.lbl_notice.text()
        assert "CL" not in w.lbl_notice.text()
        assert "dummy atoms." in w.lbl_notice.text()

    def test_pdb_atom_names_read_as_elements_are_listed(self, load):
        w = load("4\nresidue\nN 0 0 0\nCA 5 0 0\nCB 10 0 0\nCD 15 0 0\n")
        assert "CB" in w.lbl_notice.text()
        assert "CA = Ca, CD = Cd" in w.lbl_notice.text()
        # calcium and cadmium in a file with element symbols only
        w = load("2\nions\nCA 0 0 0\nCD 5 0 0\n")
        assert "PDB" not in w.lbl_notice.text()

    def test_ion_without_charge_is_never_half_assigned(self, load):
        from rdkit import Chem

        w = load(_PYRIDINIUM_XYZ)
        mol = w.context.current_molecule
        assert w.spin_charge.value() == 0
        assert mol.GetNumBonds() == 12
        assert {b.GetBondType() for b in mol.GetBonds()} == {Chem.BondType.SINGLE}
        assert [a.GetFormalCharge() for a in mol.GetAtoms()] == [0] * 12
        assert "charge 0" in w.lbl_notice.text()

    def test_charge_box_gives_aromatic_ring_and_charge(self, load):
        w = load(_PYRIDINIUM_XYZ)
        w.spin_charge.setValue(1)
        assert self._state(w.context.current_molecule) == (6, 1)
        assert w.lbl_notice.text() == ""
        w.next_frame()
        assert self._state(w.context.current_molecule) == (6, 1)

    def test_charge_comes_from_the_same_molecule_in_the_main_window(self, load):
        first = load(_PYRIDINIUM_XYZ)
        first.spin_charge.setValue(1)
        shown = first.context.current_molecule

        again = load(_PYRIDINIUM_XYZ, current=shown)
        assert again.spin_charge.value() == 1
        assert self._state(again.context.current_molecule) == (6, 1)

        # no stored charge, as in a project: sum of the formal charges
        shown.ClearProp("_xyz_charge")
        assert load(_PYRIDINIUM_XYZ, current=shown).spin_charge.value() == 1

    def test_charge_of_another_molecule_is_not_used(self, load):
        first = load(_PYRIDINIUM_XYZ)
        first.spin_charge.setValue(1)
        shown = first.context.current_molecule
        water = "3\nwater\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n"
        assert load(water, current=shown).spin_charge.value() == 0

    def test_rdkit_without_iteration_limit_still_gives_bond_orders(self, load):
        from rdkit.Chem import rdDetermineBonds

        def _older(mol, charge=0):  # signature before RDKit 2025.09
            rdDetermineBonds.DetermineBondOrders(mol, charge=charge)

        older = SimpleNamespace(
            DetermineConnectivity=rdDetermineBonds.DetermineConnectivity,
            DetermineBondOrders=_older,
        )
        with patch.object(_giffer, "rdDetermineBonds", older):
            w = load(_PYRIDINIUM_XYZ)
            w.spin_charge.setValue(1)
        assert self._state(w.context.current_molecule) == (6, 1)
        assert w.lbl_notice.text() == ""

    def test_failed_search_is_limited_and_not_repeated(self, load):
        from rdkit.Chem import rdDetermineBonds

        calls = []

        def _search(mol, **kwargs):
            calls.append(kwargs)
            rdDetermineBonds.DetermineBondOrders(mol, **kwargs)

        counted = SimpleNamespace(
            DetermineConnectivity=rdDetermineBonds.DetermineConnectivity,
            DetermineBondOrders=_search,
        )
        with patch.object(_giffer, "rdDetermineBonds", counted):
            w = load(_PYRIDINIUM_XYZ)
            w.next_frame()
            w.next_frame()
            assert len(calls) == 1
            assert calls[0]["maxIterations"] > 0
            assert "charge 0" in w.lbl_notice.text()
            w.spin_charge.setValue(1)  # another charge is a new search
            assert len(calls) == 2

    def test_fixed_bonds_keep_the_aromatic_ring(self, load):
        """Regression: with Dynamic Bonds off every bond was single."""
        w = load(_PYRIDINIUM_XYZ)
        w.spin_charge.setValue(1)
        w.chk_dynamic_bonds.setChecked(False)
        assert self._state(w.context.current_molecule) == (6, 1)
        w.next_frame()
        assert self._state(w.context.current_molecule) == (6, 1)
        assert w.lbl_notice.text() == ""

    def test_charge_box_works_for_fixed_bonds(self, load):
        w = load(_PYRIDINIUM_XYZ)
        w.chk_dynamic_bonds.setChecked(False)
        assert "charge 0" in w.lbl_notice.text()
        assert w.spin_charge.isEnabled()
        w.spin_charge.setValue(1)
        assert self._state(w.context.current_molecule) == (6, 1)

    def test_fixed_bonds_of_a_different_structure_have_orders(self, load):
        text = (
            "3\nwater\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n"
            "4\nformaldehyde\nC 0 0 0\nO 1.21 0 0\nH -0.59 0.94 0\nH -0.59 -0.94 0\n"
        )
        w = load(text)
        w.chk_dynamic_bonds.setChecked(False)
        w.next_frame()
        orders = [b.GetBondTypeAsDouble() for b in w.context.current_molecule.GetBonds()]
        assert sorted(orders) == [1.0, 1.0, 2.0]


class TestConfirmReplacing:
    """The frames replace the main window's structure only after a question."""

    @pytest.fixture
    def ask(self, qapp):
        players = []

        def _ask(document, unsaved, current, shown=None, answer="Yes"):
            ctx = _giffer_ctx()
            ctx.current_molecule = current
            with patch.object(
                _giffer.AnimatedXYZPlayer, "try_import_from_mainwindow", lambda self: None
            ):
                w = _giffer.AnimatedXYZPlayer(context=ctx)
            players.append(w)
            w.last_display_mol = shown
            w.mw = SimpleNamespace(
                init_manager=SimpleNamespace(current_file_path=document),
                state_manager=SimpleNamespace(has_unsaved_changes=unsaved),
            )
            button = getattr(_giffer.QMessageBox.StandardButton, answer)
            with patch.object(
                _giffer.QMessageBox, "question", return_value=button
            ) as question:
                return w._confirm_replacing("traj.xyz"), question.called

        yield _ask
        for w in players:
            w.destroy()

    def test_open_project_is_asked(self, ask):
        assert ask("mol.pmeprj", False, object()) == (True, True)
        assert ask("mol.pmeprj", False, None, answer="No") == (False, True)

    def test_unsaved_changes_are_asked(self, ask):
        assert ask("traj.xyz", True, object(), answer="No") == (False, True)
        assert ask(None, True, object()) == (True, True)

    def test_unchanged_same_file_is_not_asked(self, ask):
        assert ask("traj.xyz", False, object()) == (True, False)
        assert ask(None, False, None) == (True, False)

    def test_own_frame_is_not_asked(self, ask):
        frame = object()
        assert ask("mol.pmeprj", True, frame, shown=frame) == (True, False)
