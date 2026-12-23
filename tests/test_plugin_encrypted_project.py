"""
Tests for the Encrypted Project plugin.

Visible: true in REGISTRY/plugins.json.
All tests run headlessly — PySide6, rdkit, cryptography, etc. are mocked.
"""
from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace
from unittest.mock import MagicMock, patch

import pytest

from conftest import load_plugin, make_context, mock_optional_imports

PLUGINS_DIR = Path(__file__).resolve().parents[1] / "plugins"
ENCRYPTED_PATH = PLUGINS_DIR / "Encrypted_Project" / "encrypted_project.py"

# Load module once at module scope
with mock_optional_imports():
    ENC = load_plugin(ENCRYPTED_PATH)


# ---------------------------------------------------------------------------
# Encrypted Project — on_drop
# ---------------------------------------------------------------------------

class TestEncryptedProjectOnDrop:
    def _make_plugin(self):
        with mock_optional_imports():
            ctx = make_context()
            return ENC.PmeencPlugin(ctx)

    def test_pmeenc_extension_returns_true(self):
        assert self._make_plugin().on_drop("file.pmeenc") is True

    def test_pmeenc_extension_case_insensitive(self):
        assert self._make_plugin().on_drop("FILE.PMEENC") is True

    def test_pmeenc_full_path_returns_true(self):
        assert self._make_plugin().on_drop("/home/user/mol.pmeenc") is True

    def test_mol_extension_returns_false(self):
        assert self._make_plugin().on_drop("file.mol") is False

    def test_xyz_extension_returns_false(self):
        assert self._make_plugin().on_drop("file.xyz") is False

    def test_empty_string_returns_false(self):
        assert self._make_plugin().on_drop("") is False

    def test_pdf_extension_returns_false(self):
        assert self._make_plugin().on_drop("report.pdf") is False


# ---------------------------------------------------------------------------
# Encrypted Project — on_document_reset
# ---------------------------------------------------------------------------

class TestEncryptedProjectDocumentReset:
    def test_clears_key_and_salt(self):
        with mock_optional_imports():
            ctx = make_context()
            plugin = ENC.PmeencPlugin(ctx)
        plugin.current_key = b"somekey"
        plugin.current_salt = b"somesalt"
        plugin.on_document_reset()
        assert plugin.current_key is None
        assert plugin.current_salt is None

    def test_reset_from_none_does_not_raise(self):
        with mock_optional_imports():
            ctx = make_context()
            plugin = ENC.PmeencPlugin(ctx)
        # current_key / current_salt already None
        plugin.on_document_reset()  # must not raise


# ---------------------------------------------------------------------------
# Encrypted Project — _patch_method / _unpatch_all
#
# The window has the structure of MoleditPy 5: the save methods are on
# io_manager, and the main window itself has none.
# ---------------------------------------------------------------------------


class _IOManager:
    def __init__(self):
        self.calls = []

    def save_project(self):
        self.calls.append("save_project")

    def save_project_as(self):
        self.calls.append("save_project_as")


class _Window:
    def __init__(self, path=None, io_manager=None):
        self.io_manager = io_manager if io_manager is not None else _IOManager()
        self.init_manager = SimpleNamespace(current_file_path=path)
        self.menuBar = lambda: SimpleNamespace(actions=list)


def _plugin_on(window):
    with mock_optional_imports():
        plugin = ENC.PmeencPlugin(make_context())
    plugin.mw = window
    plugin.export_encrypted = MagicMock()
    return plugin


class TestEncryptedProjectPatchMethod:
    def test_patch_replaces_method_on_io_manager(self):
        plugin = _plugin_on(_Window())
        assert plugin._patch_method("save_project") is True
        hook = plugin.mw.io_manager.save_project
        assert hook._is_pmeenc_patch is True
        assert not hasattr(plugin.mw, "save_project")

    def test_unpatch_restores_class_method(self):
        plugin = _plugin_on(_Window())
        plugin._patch_method("save_project")
        plugin._unpatch_all()
        assert "save_project" not in vars(plugin.mw.io_manager)

    def test_unpatch_restores_a_replacement_made_by_others(self):
        plugin = _plugin_on(_Window())
        calls = []
        other = lambda: calls.append("other")
        plugin.mw.io_manager.save_project = other
        plugin._patch_method("save_project")
        plugin.mw.io_manager.save_project()
        assert calls == ["other"]
        plugin._unpatch_all()
        assert plugin.mw.io_manager.save_project is other

    def test_unpatch_leaves_a_later_hook_of_others_alone(self):
        plugin = _plugin_on(_Window())
        plugin._patch_method("save_project")
        ours = plugin.mw.io_manager.save_project
        later = lambda: ours()
        plugin.mw.io_manager.save_project = later
        plugin._unpatch_all()
        assert plugin.mw.io_manager.save_project is later
        later()
        assert plugin.mw.io_manager.calls == ["save_project"]

    def test_no_double_patch(self):
        """Second _patch_method call on already-patched method is a no-op."""
        plugin = _plugin_on(_Window())
        plugin._patch_method("save_project")
        first_patch = plugin.mw.io_manager.save_project
        assert plugin._patch_method("save_project") is True
        assert plugin.mw.io_manager.save_project is first_patch

    def test_patch_missing_method_is_reported(self):
        plugin = _plugin_on(_Window(io_manager=SimpleNamespace()))
        assert plugin._patch_method("save_project") is False
        plugin.mw = object()
        assert plugin._patch_method("save_project") is False

    def test_missing_hooks_warn_the_user_once_per_document(self):
        plugin = _plugin_on(_Window("a.pmeenc", SimpleNamespace()))
        warn = MagicMock()
        with patch.object(ENC, "QMessageBox", SimpleNamespace(warning=warn)):
            plugin._apply_patches()
            plugin._apply_patches()
            assert warn.call_count == 1
            assert "not encrypted" in warn.call_args.args[2]
            plugin.on_document_reset()
            plugin._apply_patches()
            assert warn.call_count == 2


# ---------------------------------------------------------------------------
# Encrypted Project — initialize() registrations
# ---------------------------------------------------------------------------

class TestEncryptedProjectInitialize:
    def test_initialize_registers_file_opener_for_pmeenc(self):
        with mock_optional_imports():
            ctx = make_context()
            ENC.initialize(ctx)
        assert ctx.register_file_opener.called
        ext = ctx.register_file_opener.call_args[0][0]
        assert ext == ".pmeenc"

    def test_initialize_registers_export_action(self):
        with mock_optional_imports():
            ctx = make_context()
            ENC.initialize(ctx)
        assert ctx.add_export_action.called

    def test_initialize_registers_document_reset_handler(self):
        with mock_optional_imports():
            ctx = make_context()
            ENC.initialize(ctx)
        assert ctx.register_document_reset_handler.called

    def test_initialize_registers_drop_handler(self):
        with mock_optional_imports():
            ctx = make_context()
            ENC.initialize(ctx)
        assert ctx.register_drop_handler.called




# ---------------------------------------------------------------------------
# derive_key, export/import flow, salt header
# ---------------------------------------------------------------------------

import base64
import json


def _enc_plugin(mod):
    ctx = make_context()
    plugin = mod.PmeencPlugin(ctx)
    return plugin, ctx


class TestEncryptedDeriveKey:
    def test_pbkdf2_parameters(self):
        with mock_optional_imports():
            mod = load_plugin(ENCRYPTED_PATH)
            captured = {}

            class FakeKDF:
                def __init__(self, **kwargs):
                    captured.update(kwargs)

                def derive(self, pw_bytes):
                    captured["password"] = pw_bytes
                    return b"K" * 32

            mod.PBKDF2HMAC = FakeKDF
            plugin, _ = _enc_plugin(mod)
            key = plugin.derive_key("hunter2", b"S" * 16)

            assert captured["length"] == 32
            assert captured["iterations"] == 1_200_000
            assert captured["salt"] == b"S" * 16
            assert captured["password"] == b"hunter2"
            assert key == base64.urlsafe_b64encode(b"K" * 32)


class TestEncryptedExport:
    def _export(self, mod, tmp_path, cached=False, cancel=False, fname="proj.pmeenc"):
        plugin, ctx = _enc_plugin(mod)
        target = tmp_path / fname

        mod.QInputDialog.getText.reset_mock()
        if cancel:
            mod.QInputDialog.getText.return_value = ("", False)
        else:
            mod.QInputDialog.getText.return_value = ("pw", True)

        plugin.derive_key = MagicMock(return_value=b"DERIVED_KEY")
        plugin._apply_patches = MagicMock()
        plugin.mw.state_manager.create_json_data.return_value = {"atoms": [1]}

        fernet_obj = MagicMock()
        fernet_obj.encrypt.return_value = b"ENCRYPTED_BLOB"
        mod.Fernet = MagicMock(return_value=fernet_obj)

        if cached:
            plugin.current_key = b"CACHED_KEY"
            plugin.current_salt = b"C" * 16
            plugin.mw.init_manager.current_file_path = str(target)
        else:
            plugin.mw.init_manager.current_file_path = None

        with patch("os.urandom", return_value=b"R" * 16):
            plugin.export_encrypted(str(target))
        return plugin, ctx, target

    def test_file_layout_header_salt_then_ciphertext(self, tmp_path):
        with mock_optional_imports():
            mod = load_plugin(ENCRYPTED_PATH)
            plugin, _, target = self._export(mod, tmp_path)
            data = target.read_bytes()
            assert data[:9] == b"PMEENC\r\n\x01"
            assert int.from_bytes(data[9:13], "big") == 1_200_000
            assert data[13:29] == b"R" * 16
            assert data[29:] == b"ENCRYPTED_BLOB"

    def test_key_and_salt_cached_after_save(self, tmp_path):
        with mock_optional_imports():
            mod = load_plugin(ENCRYPTED_PATH)
            plugin, _, target = self._export(mod, tmp_path)
            assert plugin.current_key == b"DERIVED_KEY"
            assert plugin.current_salt == b"R" * 16
            assert plugin.mw.state_manager.has_unsaved_changes is False
            assert plugin.mw.init_manager.current_file_path == str(target)

    def test_patches_applied_after_successful_save(self, tmp_path):
        with mock_optional_imports():
            mod = load_plugin(ENCRYPTED_PATH)
            plugin, _, _ = self._export(mod, tmp_path)
            plugin._apply_patches.assert_called_once()

    def test_cached_key_skips_password_prompt(self, tmp_path):
        with mock_optional_imports():
            mod = load_plugin(ENCRYPTED_PATH)
            plugin, _, target = self._export(mod, tmp_path, cached=True)
            mod.QInputDialog.getText.assert_not_called()
            assert mod.unpack_file(target.read_bytes()) == (
                1_200_000, b"C" * 16, b"ENCRYPTED_BLOB"
            )

    def test_cancel_writes_nothing(self, tmp_path):
        with mock_optional_imports():
            mod = load_plugin(ENCRYPTED_PATH)
            plugin, ctx, target = self._export(mod, tmp_path, cancel=True)
            assert not target.exists()
            ctx.show_status_message.assert_called_with("Export cancelled.")


class TestEncryptedFileHeader:
    @staticmethod
    def _mod():
        with mock_optional_imports():
            return load_plugin(ENCRYPTED_PATH)

    def test_rounds_of_the_key_are_written(self):
        mod = self._mod()
        blob = mod.pack_file(600_000, b"S" * 16, b"TOKEN")
        assert mod.unpack_file(blob) == (600_000, b"S" * 16, b"TOKEN")
        assert mod.unpack_file(b"S" * 16 + b"TOKEN") == (100_000, b"S" * 16, b"TOKEN")

    @pytest.mark.parametrize("rounds", [0, 99_999, 10_000_001, 2**32 - 1])
    def test_absurd_number_of_rounds_is_refused(self, rounds):
        mod = self._mod()
        with pytest.raises(ValueError, match="damaged"):
            mod.unpack_file(mod.pack_file(rounds, b"S" * 16, b"TOKEN"))

    def test_newer_format_is_named(self):
        mod = self._mod()
        blob = mod.HEADER.pack(mod.MAGIC, 2, 1_200_000) + b"S" * 16 + b"TOKEN"
        with pytest.raises(ValueError, match="newer version"):
            mod.unpack_file(blob)

    @pytest.mark.parametrize("length", [8, 12, 13, 28, 29])
    def test_cut_file_is_refused(self, length):
        mod = self._mod()
        with pytest.raises(ValueError, match="truncated"):
            mod.unpack_file(mod.pack_file(1_200_000, b"S" * 16, b"TOKEN")[:length])


class TestEncryptedPatchedSave:
    @pytest.mark.parametrize("method", ["save_project", "save_project_as"])
    def test_pmeenc_path_routes_to_encrypted_export(self, method):
        plugin = _plugin_on(_Window("C:/data/proj.PMEENC"))
        plugin._patch_method(method)
        getattr(plugin.mw.io_manager, method)()
        plugin.export_encrypted.assert_called_once_with("C:/data/proj.PMEENC")
        assert plugin.mw.io_manager.calls == []

    @pytest.mark.parametrize("path", ["C:/data/proj.pmeprj", None])
    @pytest.mark.parametrize("method", ["save_project", "save_project_as"])
    def test_plain_path_falls_back_to_original(self, method, path):
        plugin = _plugin_on(_Window(path))
        plugin._patch_method(method)
        # A menu entry passes its checked state; the host method takes nothing.
        getattr(plugin.mw.io_manager, method)(False)
        assert plugin.mw.io_manager.calls == [method]
        plugin.export_encrypted.assert_not_called()

    def test_original_is_looked_up_at_call_time(self):
        """Reaction Sketcher exchanges the class method while its mode is on."""

        class Manager(_IOManager):
            pass

        plugin = _plugin_on(_Window("a.pmeprj", Manager()))
        plugin._patch_method("save_project")
        Manager.save_project = lambda self: self.calls.append("sketcher")
        plugin.mw.io_manager.save_project()
        assert plugin.mw.io_manager.calls == ["sketcher"]


class TestEncryptedImport:
    def test_cancel_raises_value_error(self):
        with mock_optional_imports():
            mod = load_plugin(ENCRYPTED_PATH)
            plugin, _ = _enc_plugin(mod)
            mod.QInputDialog.getText.return_value = ("", False)
            with pytest.raises(ValueError, match="cancelled"):
                plugin.on_import("x.pmeenc")

    def test_salt_read_from_first_16_bytes(self, tmp_path):
        with mock_optional_imports():
            mod = load_plugin(ENCRYPTED_PATH)
            plugin, _ = _enc_plugin(mod)
            target = tmp_path / "in.pmeenc"
            target.write_bytes(b"S" * 16 + b"CIPHER")

            mod.QInputDialog.getText.return_value = ("pw", True)
            plugin.derive_key = MagicMock(return_value=b"KEY")
            fernet_obj = MagicMock()
            fernet_obj.decrypt.return_value = json.dumps({"a": 1}).encode()
            mod.Fernet = MagicMock(return_value=fernet_obj)

            plugin._apply_patches = MagicMock()
            plugin.on_import(str(target))

            opened, renewed = plugin.derive_key.call_args_list
            assert opened.args == ("pw", b"S" * 16, 100_000)
            fernet_obj.decrypt.assert_called_once_with(b"CIPHER")
            # The next save uses the new number of rounds, with a salt of its own.
            assert renewed.args == ("pw", plugin.current_salt, 1_200_000)
            assert plugin.current_rounds == 1_200_000
            assert plugin.current_salt != b"S" * 16
            plugin.mw.state_manager.load_from_json_data.assert_called_once_with(
                {"a": 1}
            )
            plugin._apply_patches.assert_called_once()
            plugin.mw.edit_actions_manager.clear_all.assert_called_once_with()

    def test_declined_unsaved_question_keeps_the_open_document(self, tmp_path):
        """clear_all() asks as the host does for .pmeprj; False means keep."""
        with mock_optional_imports():
            mod = load_plugin(ENCRYPTED_PATH)
            plugin, _ = _enc_plugin(mod)
            target = tmp_path / "in.pmeenc"
            target.write_bytes(b"S" * 16 + b"CIPHER")
            mod.QMessageBox.critical.reset_mock()
            mod.QInputDialog.getText.return_value = ("pw", True)
            plugin.derive_key = MagicMock(return_value=b"KEY")
            fernet_obj = MagicMock()
            fernet_obj.decrypt.return_value = json.dumps({"a": 1}).encode()
            mod.Fernet = MagicMock(return_value=fernet_obj)
            plugin.current_key = b"OLD"
            plugin.mw.init_manager.current_file_path = "old.pmeenc"
            plugin.mw.edit_actions_manager.clear_all.return_value = False

            with pytest.raises(ValueError, match="cancelled"):
                plugin.on_import(str(target))

            plugin.mw.state_manager.load_from_json_data.assert_not_called()
            assert plugin.current_key == b"OLD"
            assert plugin.mw.init_manager.current_file_path == "old.pmeenc"
            mod.QMessageBox.critical.assert_not_called()
