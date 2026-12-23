"""
Headless GUI tests for the Encrypted Project plugin.

Covers: PmeencPlugin. Saving through the host's own code and menu is in
test_gui_encrypted_project_host_saving.py.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from types import SimpleNamespace
from unittest import mock
from unittest.mock import MagicMock

import pytest

from conftest import load_plugin_for_gui, mock_chemistry_imports

PLUGINS_DIR = Path(__file__).resolve().parents[1] / "plugins"

ENC_PATH = PLUGINS_DIR / "Encrypted_Project" / "encrypted_project.py"

with mock_chemistry_imports():
    _enc = load_plugin_for_gui(ENC_PATH)


class _InvalidToken(Exception):
    pass

_enc.InvalidToken = _InvalidToken


# ===========================================================================
# PmeencPlugin  (Encrypted Project)
# ===========================================================================


def _enc_plugin(mw=None):
    ctx = MagicMock()
    ctx.get_main_window.return_value = mw if mw is not None else MagicMock()
    plugin = _enc.PmeencPlugin(ctx)
    return plugin, ctx


class TestPmeencPlugin:
    def test_cryptography_flag_true_in_test_env(self):
        assert _enc.CRYPTOGRAPHY_AVAILABLE

    def test_initialize_registers_hooks(self, qapp):
        plugin, ctx = _enc_plugin()
        plugin.initialize()
        ctx.register_file_opener.assert_called_once()
        assert ctx.register_file_opener.call_args.args[0] == ".pmeenc"
        ctx.add_export_action.assert_called_once()
        ctx.register_document_reset_handler.assert_called_once()
        ctx.register_drop_handler.assert_called_once()

    def test_drop_accepts_pmeenc(self, qapp):
        plugin, _ = _enc_plugin()
        plugin.on_import = MagicMock()  # keep the deferred QTimer call harmless
        assert plugin.on_drop("project.pmeenc") is True

    def test_drop_rejects_other_extensions(self, qapp):
        plugin, _ = _enc_plugin()
        assert plugin.on_drop("project.pmeprj") is False

    def test_document_reset_clears_keys(self, qapp):
        plugin, ctx = _enc_plugin()
        plugin.current_key = b"key"
        plugin.current_salt = b"salt"
        ctx.current_molecule = None
        plugin.on_document_reset()
        assert plugin.current_key is None
        assert plugin.current_salt is None

    def test_document_reset_clears_colorizer_overrides(self, qapp):
        plugin, ctx = _enc_plugin()
        plugin.mw._plugin_color_overrides = {0: "#ff0000"}
        plugin.on_document_reset()
        assert plugin.mw._plugin_color_overrides == {}
        ctx.draw_molecule_3d.assert_called_once()

    def test_initialize_disabled_without_cryptography(self, qapp, monkeypatch, capsys):
        monkeypatch.setattr(_enc, "CRYPTOGRAPHY_AVAILABLE", False)
        plugin, ctx = _enc_plugin()
        plugin.initialize()
        ctx.register_file_opener.assert_not_called()
        out = capsys.readouterr().out
        assert "disabled" in out

    def test_drop_safe_import_swallows_value_error(self, qapp):
        plugin, _ = _enc_plugin()
        plugin.on_import = MagicMock(side_effect=ValueError("cancelled"))
        assert plugin.on_drop("project.pmeenc") is True
        qapp.processEvents()
        plugin.on_import.assert_called_once_with("project.pmeenc")

    def test_drop_safe_import_shows_critical_on_unexpected_error(self, qapp):
        plugin, _ = _enc_plugin()
        plugin.on_import = MagicMock(side_effect=RuntimeError("boom"))
        with mock.patch.object(_enc.QMessageBox, "critical") as crit:
            assert plugin.on_drop("project.pmeenc") is True
            qapp.processEvents()
            crit.assert_called_once()
            assert "boom" in crit.call_args.args[-1]


class TestPmeencExportImportFlow:
    """Real-Qt tests for on_export/export_encrypted/on_import driving the
    QInputDialog/QFileDialog/QMessageBox code paths for coverage."""

    def _plugin(self, qapp):
        from PySide6.QtWidgets import QWidget

        mw = QWidget()
        mw.state_manager = MagicMock()
        mw.init_manager = MagicMock()
        mw.ui_manager = MagicMock()
        mw.edit_actions_manager = MagicMock()
        plugin, ctx = _enc_plugin(mw)
        plugin.mw.state_manager.data.atoms = [1]
        plugin.mw.state_manager.create_json_data.return_value = {"atoms": [1]}
        plugin._apply_patches = MagicMock()
        plugin.derive_key = MagicMock(return_value=b"DERIVED_KEY")
        return plugin, ctx, mw

    def test_on_export_no_data_shows_status_message(self, qapp):
        plugin, ctx, mw = self._plugin(qapp)
        mw.state_manager.data.atoms = []
        ctx.current_molecule = None
        plugin.on_export()
        ctx.show_status_message.assert_called_once_with("Error: Nothing to save.")

    def test_on_export_cancelled_file_dialog_returns_early(self, qapp, tmp_path):
        plugin, ctx, mw = self._plugin(qapp)
        mw.init_manager.current_file_path = str(tmp_path / "proj.pmeprj")
        with mock.patch.object(
            _enc.QFileDialog, "getSaveFileName", return_value=("", "")
        ):
            plugin.on_export()
        assert not (tmp_path / "proj.pmeenc").exists()

    def test_on_export_appends_extension_and_encrypts(self, qapp, tmp_path):
        plugin, ctx, mw = self._plugin(qapp)
        mw.init_manager.current_file_path = None
        target = tmp_path / "myproj"
        with mock.patch.object(
            _enc.QFileDialog, "getSaveFileName", return_value=(str(target), "")
        ), mock.patch.object(
            _enc.QInputDialog, "getText", return_value=("pw", True)
        ), mock.patch.object(
            _enc, "Fernet"
        ) as fernet_cls:
            fernet_obj = MagicMock()
            fernet_obj.encrypt.return_value = b"CIPHER"
            fernet_cls.return_value = fernet_obj
            plugin.on_export()
        out = target.with_suffix(".pmeenc")
        assert out.exists()
        assert _enc.unpack_file(out.read_bytes())[2] == b"CIPHER"

    def test_export_encrypted_empty_password_warns_then_succeeds(self, qapp, tmp_path):
        plugin, ctx, mw = self._plugin(qapp)
        target = tmp_path / "proj.pmeenc"
        mw.init_manager.current_file_path = None
        answers = iter([("", True), ("pw", True), ("pw", True)])
        with mock.patch.object(
            _enc.QInputDialog, "getText", side_effect=lambda *a, **k: next(answers)
        ), mock.patch.object(
            _enc.QMessageBox, "warning"
        ) as warn, mock.patch.object(
            _enc, "Fernet"
        ) as fernet_cls:
            fernet_obj = MagicMock()
            fernet_obj.encrypt.return_value = b"CIPHER"
            fernet_cls.return_value = fernet_obj
            plugin.export_encrypted(str(target))
        warn.assert_called_once()
        assert target.exists()

    def test_export_encrypted_exception_shows_critical(self, qapp, tmp_path):
        plugin, ctx, mw = self._plugin(qapp)
        target = tmp_path / "proj.pmeenc"
        mw.init_manager.current_file_path = None
        mw.state_manager.create_json_data.side_effect = RuntimeError("nope")
        with mock.patch.object(
            _enc.QInputDialog, "getText", return_value=("pw", True)
        ), mock.patch.object(_enc.QMessageBox, "critical") as crit:
            plugin.export_encrypted(str(target))
        crit.assert_called_once()
        assert not target.exists()

    def test_on_import_empty_password_warns_then_retries(self, qapp, tmp_path):
        plugin, ctx, mw = self._plugin(qapp)
        target = tmp_path / "in.pmeenc"
        target.write_bytes(b"S" * 16 + b"CIPHER")
        answers = iter([("", True), ("pw", True)])
        with mock.patch.object(
            _enc.QInputDialog, "getText", side_effect=lambda *a, **k: next(answers)
        ), mock.patch.object(
            _enc.QMessageBox, "warning"
        ) as warn, mock.patch.object(
            _enc, "Fernet"
        ) as fernet_cls:
            fernet_obj = MagicMock()
            fernet_obj.decrypt.return_value = json.dumps({"a": 1}).encode()
            fernet_cls.return_value = fernet_obj
            plugin.on_import(str(target))
        warn.assert_called_once()
        mw.state_manager.load_from_json_data.assert_called_once_with({"a": 1})

    def test_on_import_decrypt_failure_warns_and_retries(self, qapp, tmp_path):
        plugin, ctx, mw = self._plugin(qapp)
        target = tmp_path / "in.pmeenc"
        target.write_bytes(b"S" * 16 + b"CIPHER")
        answers = iter([("wrongpw", True), ("rightpw", True)])
        with mock.patch.object(
            _enc.QInputDialog, "getText", side_effect=lambda *a, **k: next(answers)
        ), mock.patch.object(
            _enc.QMessageBox, "warning"
        ) as warn, mock.patch.object(
            _enc, "Fernet"
        ) as fernet_cls:
            fernet_obj = MagicMock()
            fernet_obj.decrypt.side_effect = [_enc.InvalidToken(), json.dumps({"b": 2}).encode()]
            fernet_cls.return_value = fernet_obj
            plugin.on_import(str(target))
        warn.assert_called_once()
        assert "Decryption Failed" in warn.call_args.args[1]
        mw.state_manager.load_from_json_data.assert_called_once_with({"b": 2})

    def test_on_import_unexpected_error_shows_critical_and_reraises(
        self, qapp, tmp_path, monkeypatch
    ):
        monkeypatch.setattr(_enc, "_host_accepts_false", lambda: False)
        plugin, ctx, mw = self._plugin(qapp)
        target = tmp_path / "in.pmeenc"
        target.write_bytes(b"S" * 16 + b"CIPHER")
        plugin.derive_key = MagicMock(side_effect=RuntimeError("kaboom"))
        with mock.patch.object(
            _enc.QInputDialog, "getText", return_value=("pw", True)
        ), mock.patch.object(_enc.QMessageBox, "critical") as crit:
            with pytest.raises(RuntimeError, match="kaboom"):
                plugin.on_import(str(target))
        crit.assert_called_once()


class TestEncryptedSafety:
    def test_failed_atomic_replace_preserves_project(self, qapp, tmp_path, monkeypatch):
        target = tmp_path / 'existing.pmeenc'
        target.write_bytes(b'original')
        plugin, ctx = _enc_plugin()
        plugin.current_key = b'key'
        plugin.current_salt = b'S' * 16
        plugin.mw.init_manager.current_file_path = str(target)
        plugin.mw.state_manager.create_json_data.return_value = {'atoms': []}
        cipher = MagicMock()
        cipher.encrypt.return_value = b'ciphertext'
        monkeypatch.setattr(_enc, 'Fernet', lambda key: cipher)
        monkeypatch.setattr(_enc.os, 'replace', MagicMock(side_effect=OSError('disk failure')))
        monkeypatch.setattr(_enc.QMessageBox, 'critical', MagicMock())
        plugin.export_encrypted(str(target))
        assert target.read_bytes() == b'original'
        assert list(tmp_path.iterdir()) == [target]
        assert plugin.current_key == b'key'
        ctx.refresh_ui.assert_not_called()

    @pytest.mark.parametrize('payload', [b'', b'S' * 15, b'S' * 16])
    def test_truncated_project_never_changes_document(self, qapp, tmp_path, monkeypatch, payload):
        target = tmp_path / 'broken.pmeenc'
        target.write_bytes(payload)
        plugin, ctx = _enc_plugin()
        monkeypatch.setattr(_enc.QInputDialog, 'getText', lambda *a: ('pw', True))
        monkeypatch.setattr(_enc.QMessageBox, 'critical', MagicMock())
        plugin.derive_key = MagicMock()
        monkeypatch.setattr(_enc, '_host_accepts_false', lambda: False)
        with pytest.raises(ValueError, match='truncated'):
            plugin.on_import(str(target))
        plugin.derive_key.assert_not_called()
        plugin.mw.state_manager.load_from_json_data.assert_not_called()

    def test_internal_typeerror_is_not_retried(self):
        original = MagicMock(side_effect=TypeError('internal bug'))
        with pytest.raises(TypeError, match='internal bug'):
            _enc._call_original(original, (True,), {})
        original.assert_called_once_with(True)

    def test_real_encryption_roundtrip(self, qapp, tmp_path, monkeypatch):
        from cryptography.fernet import Fernet, InvalidToken
        from cryptography.hazmat.primitives import hashes
        from cryptography.hazmat.primitives.kdf.pbkdf2 import PBKDF2HMAC
        for name, value in dict(Fernet=Fernet, InvalidToken=InvalidToken, hashes=hashes, PBKDF2HMAC=PBKDF2HMAC).items():
            monkeypatch.setattr(_enc, name, value)
        plugin, ctx = _enc_plugin()
        plugin._apply_patches = MagicMock()
        plugin.mw.init_manager.current_file_path = None
        payload = {'atoms': [{'element': 'C'}], 'title': '水'}
        plugin.mw.state_manager.create_json_data.return_value = payload
        monkeypatch.setattr(_enc.QInputDialog, 'getText', lambda *a: ('password', True))
        target = tmp_path / 'roundtrip.pmeenc'
        plugin.export_encrypted(str(target))
        assert b'element' not in target.read_bytes()
        plugin.on_document_reset()
        plugin.on_import(str(target))
        plugin.mw.state_manager.load_from_json_data.assert_called_once_with(payload)

    @pytest.mark.parametrize(
        'version, accepts',
        [('5.4.0', True), ('5.2.0', True), ('5.1.3', False), ('5.0.0', False), ('Unknown', False)],
    )
    def test_host_version_decides_how_a_failure_is_returned(self, monkeypatch, version, accepts):
        constants = SimpleNamespace(VERSION=version)
        for name in ('moleditpy', 'moleditpy.utils'):
            monkeypatch.setitem(sys.modules, name, MagicMock())
        monkeypatch.setitem(sys.modules, 'moleditpy.utils.constants', constants)
        assert _enc._host_accepts_false() is accepts

    def test_cancel_and_damage_return_false_without_an_error_record(
        self, qapp, tmp_path, monkeypatch, caplog
    ):
        # The host opens a second window for every ERROR record.
        monkeypatch.setattr(_enc, '_host_accepts_false', lambda: True)
        critical = MagicMock()
        monkeypatch.setattr(_enc.QMessageBox, 'critical', critical)
        target = tmp_path / 'broken.pmeenc'
        target.write_bytes(b'short')
        plugin, _ = _enc_plugin()
        monkeypatch.setattr(_enc.QInputDialog, 'getText', lambda *a: ('', False))
        assert plugin.on_import(str(target)) is False
        critical.assert_not_called()
        monkeypatch.setattr(_enc.QInputDialog, 'getText', lambda *a: ('pw', True))
        assert plugin.on_import(str(target)) is False
        critical.assert_called_once()
        assert [r for r in caplog.records if r.levelname == 'ERROR'] == []

    def test_file_written_by_the_first_format_still_opens(self, qapp, tmp_path, monkeypatch):
        """Salt, then a Fernet token; 100,000 rounds. Saving it renews the format."""
        import base64
        import hashlib

        from cryptography.fernet import Fernet, InvalidToken
        from cryptography.hazmat.primitives import hashes
        from cryptography.hazmat.primitives.kdf.pbkdf2 import PBKDF2HMAC
        for name, value in dict(Fernet=Fernet, InvalidToken=InvalidToken, hashes=hashes, PBKDF2HMAC=PBKDF2HMAC).items():
            monkeypatch.setattr(_enc, name, value)

        def cipher(salt, rounds=100000):
            raw = hashlib.pbkdf2_hmac('sha256', b'made-up', salt, rounds, 32)
            return Fernet(base64.urlsafe_b64encode(raw))

        payload = {'format': 'PME Project', '2d_structure': {'atoms': [], 'bonds': []}}
        target = tmp_path / 'older.pmeenc'
        target.write_bytes(b'S' * 16 + cipher(b'S' * 16).encrypt(json.dumps(payload).encode()))
        plugin, _ = _enc_plugin()
        plugin._apply_patches = MagicMock()
        monkeypatch.setattr(_enc.QInputDialog, 'getText', lambda *a: ('made-up', True))
        plugin.on_import(str(target))
        plugin.mw.state_manager.load_from_json_data.assert_called_once_with(payload)

        plugin.mw.state_manager.create_json_data.return_value = payload
        new = tmp_path / 'new.pmeenc'
        for path in (target, new):  # with the key in use, and with a new one
            plugin.export_encrypted(str(path))
            blob = path.read_bytes()
            assert blob[:13] == b'PMEENC\r\n\x01' + (1200000).to_bytes(4, 'big')
            assert json.loads(cipher(blob[13:29], 1200000).decrypt(blob[29:])) == payload
            plugin.on_import(str(path))
        assert plugin.mw.state_manager.load_from_json_data.call_count == 3
