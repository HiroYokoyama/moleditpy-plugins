#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import json
import base64
import stat
import struct
import tempfile
import inspect

from PySide6.QtWidgets import QInputDialog, QLineEdit, QMessageBox, QFileDialog
from PySide6.QtGui import QAction
from PySide6.QtCore import QTimer
import logging

# Cryptography imports
try:
    from cryptography.fernet import Fernet, InvalidToken
    from cryptography.hazmat.primitives import hashes
    from cryptography.hazmat.primitives.kdf.pbkdf2 import PBKDF2HMAC

    CRYPTOGRAPHY_AVAILABLE = True
except ImportError:
    CRYPTOGRAPHY_AVAILABLE = False

PLUGIN_NAME = "Encrypted Project"
PLUGIN_VERSION = "2026.12.24.1"
PLUGIN_SUPPORTED_MOLEDITPY_VERSION = ">=5.0.0, <6.0.0"
PLUGIN_AUTHOR = "HiroYokoyama"
PLUGIN_DEPENDENCIES = ["cryptography"]
MAX_PROJECT_BYTES = 64 * 1024 * 1024

# A file is MAGIC + version (1 byte) + PBKDF2 rounds (4 bytes, big-endian)
# + salt (16) + Fernet token. Files from before 2026.12.24.1 start with the salt.
MAGIC = b"PMEENC\r\n"
FORMAT_VERSION = 1
HEADER = struct.Struct(">8sBI")
KDF_ROUNDS = 1_200_000  # as the cryptography library recommends for Fernet
OLD_KDF_ROUNDS = 100_000
MAX_KDF_ROUNDS = 10_000_000


def pack_file(rounds, salt, token):
    """Content of a .pmeenc file."""
    return HEADER.pack(MAGIC, FORMAT_VERSION, rounds) + salt + token


def unpack_file(content):
    """Return (rounds, salt, token) of a .pmeenc file of either format."""
    rounds = OLD_KDF_ROUNDS
    if content.startswith(MAGIC):
        if len(content) < HEADER.size:
            raise ValueError("Encrypted project is truncated.")
        _magic, version, rounds = HEADER.unpack_from(content)
        if version != FORMAT_VERSION:
            raise ValueError(
                "The file was written by a newer version of Encrypted Project. "
                "Update the plugin."
            )
        if not OLD_KDF_ROUNDS <= rounds <= MAX_KDF_ROUNDS:
            raise ValueError("The encrypted project is damaged.")
        content = content[HEADER.size :]
    salt, token = content[:16], content[16:]
    if len(salt) != 16 or not token:
        raise ValueError("Encrypted project is truncated.")
    return rounds, salt, token


def _call_original(method, args, kwargs):
    """Adapt QAction checked arguments before calling, without retrying failures."""
    signature = inspect.signature(method)
    try:
        signature.bind(*args, **kwargs)
    except TypeError:
        if len(args) == 1 and isinstance(args[0], bool) and not kwargs:
            signature.bind()
            return method()
        raise
    return method(*args, **kwargs)


def _host_accepts_false():
    """Whether the host takes False from a file opener as "not opened" (5.2+)."""
    try:
        from moleditpy.utils.constants import VERSION

        major, minor = str(VERSION).split(".")[:2]
        return (int(major), int(minor)) >= (5, 2)
    except (ImportError, ValueError):
        return False


def _check_project(data):
    """Refuse a damaged project before the open document is cleared."""
    if not isinstance(data, dict):
        raise ValueError("Project data must be a JSON object.")
    if data.get("format", "PME Project") != "PME Project":
        raise ValueError("The file does not hold a MoleditPy project.")
    try:
        from moleditpy.core.project_validation import validate_project_data
    except ImportError:
        return  # MoleditPy 5.0.0 to 5.0.2 have no such check
    try:
        validate_project_data(data)
    except Exception as e:
        raise ValueError(f"The project data is damaged: {e}") from e


class _ImportCancelled(ValueError):
    """The user kept the open document instead of loading the encrypted one."""


PLUGIN_DESCRIPTION = "Securely saves molecular data using AES-128 encryption with password protection (.pmeenc file)."


class PmeencPlugin:
    def __init__(self, context):
        self.context = context
        self.mw = context.get_main_window()
        self._save_hooks = {}  # io_manager method name -> (hook, replaced attribute)
        self._replaced_actions = {}  # host menu text -> (menu, host action, ours)
        self._plain_save_confirmed = False
        self._warned_unprotected = False
        self.current_key = None  # Store the derived key
        self.current_salt = None  # Store the salt used for the key
        self.current_rounds = KDF_ROUNDS  # Rounds the key was derived with

    def initialize(self):
        if not CRYPTOGRAPHY_AVAILABLE:
            print("PmeencPlugin: cryptography library not found. Plugin disabled.")
            return

        # Register file opener for .pmeenc
        self.context.register_file_opener(".pmeenc", self.on_import)

        # Register export action
        self.context.add_export_action("Export Encrypted (.pmeenc)...", self.on_export)

        # Register document reset handler
        self.context.register_document_reset_handler(self.on_document_reset)

        # Register drop handler
        self.context.register_drop_handler(self.on_drop)

        self._take_over_from_previous()

    def _take_over_from_previous(self):
        """Replace the hooks of the instance from before a plugin reload.

        A reload makes a new instance but keeps the document, the hooks and the
        menu entries. Left in place, the old hooks would encrypt the next file
        with the old password, and two entries would share Ctrl+S.
        """
        if self.mw is None:
            return
        previous = getattr(self.mw, "__dict__", {}).get("_pmeenc_plugin")
        self.mw._pmeenc_plugin = self
        if previous is None:
            return
        self.current_key = previous.current_key
        self.current_salt = previous.current_salt
        # An instance from before 2026.12.24.1 has no such attribute.
        self.current_rounds = getattr(previous, "current_rounds", OLD_KDF_ROUNDS)
        previous.current_key = None
        previous.current_salt = None
        # A hook that has to stay below another plugin's passes everything on.
        previous._plain_save_confirmed = True
        previous._unpatch_all()
        if self.current_key or self._is_encrypted_document():
            self._apply_patches()

    def on_drop(self, file_path: str) -> bool:
        """Handle file drops. Returns True if handled."""
        if file_path.lower().endswith(".pmeenc"):
            # Use QTimer to avoid blocking the drop event's GUI thread with a dialog
            def safe_import():
                try:
                    self.on_import(file_path)
                except ValueError as _e:
                    # Silently handle cancelled or failed authentication from UI
                    logging.warning("[encrypted_project.py:60] silenced: %s", _e)
                except Exception as e:
                    logging.exception("Unexpected import error: %s", e)
                    QMessageBox.critical(
                        self.mw, "Import Error", f"Unexpected error: {e}"
                    )

            QTimer.singleShot(0, safe_import)
            return True
        return False

    def _apply_patches(self):
        """Send the host's saves of an open .pmeenc through the encryption."""
        # The host saves from three places: the File menu, the close question
        # (io_manager.save_project) and the unsaved-changes question
        # (io_manager.save_project_as for any file that is not a .pmeprj).
        missing = [
            f"io_manager.{name}"
            for name in ("save_project", "save_project_as")
            if not self._patch_method(name)
        ]
        # Qt keeps the methods the menu was connected to at startup, so the two
        # menu entries are replaced. Reconnecting them instead would make them
        # run twice once Reaction Sketcher moves them to its own slot.
        if not self._replace_action("Save Project", self._on_save_action):
            missing.append("File > Save Project")
        if not self._replace_action(
            "Save Project As...",
            self._on_save_as_action,
            "Save Project &As (Not Encrypted)...",
        ):
            missing.append("File > Save Project As")

        if not missing:
            return
        logging.warning("Encrypted Project could not take over: %s", ", ".join(missing))
        if not self._warned_unprotected:
            self._warned_unprotected = True
            QMessageBox.warning(
                self.mw,
                "Saving Is Not Protected",
                "This version of MoleditPy does not let the plugin take over "
                "saving. Save and Save As may write a plain .pmeprj file that "
                "is not encrypted.\n\nTo save this project, use File > Export > "
                "Export Encrypted (.pmeenc)...",
            )

    def _is_encrypted_document(self):
        path = self.mw.init_manager.current_file_path
        return bool(path) and str(path).lower().endswith(".pmeenc")

    def _patch_method(self, method_name):
        """Put a hook on one save method of io_manager; False if there is none."""
        manager = getattr(self.mw, "io_manager", None)
        current = getattr(manager, method_name, None)
        if not callable(current):
            return False
        # Avoid patching our own patches
        if getattr(current, "_is_pmeenc_patch", False) is True:
            return True

        replaced = vars(manager).get(method_name)

        def new_method(*args, **kwargs):
            if self._is_encrypted_document() and not self._plain_save_confirmed:
                # For encrypted saving, we ignore external args
                self.export_encrypted(self.mw.init_manager.current_file_path)
                return None

            def save_plain():
                # The class method is looked up now, not kept: Reaction Sketcher
                # exchanges it when its mode is switched on and off.
                original = replaced or getattr(type(manager), method_name).__get__(
                    manager
                )
                return _call_original(original, args, kwargs)

            if self.current_key and not self._plain_save_confirmed:
                # Export > PME Raw Format and the result viewers give the open
                # document another path, but its content is still this project.
                return self._save_plain_if_confirmed(save_plain)
            return save_plain()

        new_method._is_pmeenc_patch = True
        setattr(manager, method_name, new_method)
        self._save_hooks[method_name] = (new_method, replaced)
        return True

    def _find_menu_action(self, text):
        """Return (menu, action) of a menu bar entry by its exact text."""
        for top_action in self.mw.menuBar().actions():
            menu = top_action.menu()
            if menu is None:
                continue
            for action in menu.actions():
                if action.text().replace("&", "") == text:
                    return menu, action
        return None

    def _replace_action(self, text, handler, new_text=None):
        """Hide a host menu entry and show ours in its place; False if not found."""
        if text in self._replaced_actions:
            return True
        found = self._find_menu_action(text)
        if found is None:
            return False
        menu, host_action = found

        new_action = QAction(new_text or host_action.text(), self.mw)
        new_action.setShortcut(host_action.shortcut())
        new_action.triggered.connect(handler)
        # After the host's entry, so a search by text still finds that one first.
        entries = menu.actions()
        position = entries.index(host_action) + 1
        menu.insertAction(
            entries[position] if position < len(entries) else None, new_action
        )
        # A hidden action also gives up its shortcut.
        host_action.setVisible(False)
        self._replaced_actions[text] = (menu, host_action, new_action)
        return True

    def _unpatch_all(self):
        """Give the host its own save methods and menu entries back."""
        manager = getattr(self.mw, "io_manager", None)
        for method_name, (hook, replaced) in self._save_hooks.items():
            # Left alone if another plugin has put its own hook on top: ours
            # passes everything on when no .pmeenc is open.
            if vars(manager).get(method_name) is not hook:
                continue
            if replaced is None:
                delattr(manager, method_name)
            else:
                setattr(manager, method_name, replaced)
        self._save_hooks = {}

        for menu, host_action, new_action in self._replaced_actions.values():
            menu.removeAction(new_action)
            new_action.deleteLater()
            host_action.setVisible(True)
        self._replaced_actions = {}

    def _on_save_action(self, _checked=False):
        self.mw.io_manager.save_project()

    def _on_save_as_action(self, _checked=False):
        """File > Save Project As writes a plain file: ask before it does."""
        self._save_plain_if_confirmed(lambda: self.mw.io_manager.save_project_as())

    def _save_plain_if_confirmed(self, save):
        """Run a save that writes a plain project once the user has agreed."""
        encrypted = self._is_encrypted_document()
        if encrypted or self.current_key:
            keep = "File > Export > Export Encrypted (.pmeenc)..."
            if encrypted:
                keep = "Save, or " + keep
            reply = QMessageBox.warning(
                self.mw,
                "Save Without Encryption",
                "This project comes from an encrypted file, but this writes a "
                "plain .pmeprj file that is NOT encrypted. Anyone can read it "
                "without the password, and later saves go to that file.\n\n"
                f"To keep the project encrypted, press Cancel and use {keep}\n\n"
                "Save without encryption?",
                QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.Cancel,
                QMessageBox.StandardButton.Cancel,
            )
            if reply != QMessageBox.StandardButton.Yes:
                self.context.show_status_message("Save cancelled.")
                return

        self._plain_save_confirmed = True
        try:
            save()
        finally:
            self._plain_save_confirmed = False

        path = self.mw.init_manager.current_file_path
        if path and str(path).lower().endswith(".pmeprj"):
            # The open file is a plain project now.
            self.current_key = None
            self.current_salt = None
            self._unpatch_all()

    def on_document_reset(self):
        """Called when document is cleared or a new one is created."""
        self.current_key = None
        self.current_salt = None

        # Reset colors from Atom Colorizer plugin if present
        if hasattr(self.mw, "_plugin_color_overrides"):
            self.mw._plugin_color_overrides = {}
            # Trigger a redraw if there is a molecule
            mol = self.context.current_molecule
            if mol:
                self.context.draw_molecule_3d(mol)

        self._warned_unprotected = False
        self._unpatch_all()

        # MCP Server's document reset clears, loads the content again and puts
        # the .pmeenc path back: look once that is done.
        QTimer.singleShot(0, self._protect_restored_document)

    def _protect_restored_document(self):
        # The flag also marks an instance that was replaced by a reload.
        if self._is_encrypted_document() and not self._plain_save_confirmed:
            self._apply_patches()

    def derive_key(self, password: str, salt: bytes, rounds: int = KDF_ROUNDS) -> bytes:
        kdf = PBKDF2HMAC(
            algorithm=hashes.SHA256(),
            length=32,
            salt=salt,
            iterations=rounds,
        )
        return base64.urlsafe_b64encode(kdf.derive(password.encode()))

    def on_export(self):
        """Export as .pmeenc file."""
        if not self.mw.state_manager.data.atoms and not self.context.current_molecule:
            self.context.show_status_message("Error: Nothing to save.")
            return

        default_name = "untitled"
        if self.mw.init_manager.current_file_path:
            base = os.path.basename(self.mw.init_manager.current_file_path)
            default_name = os.path.splitext(base)[0]

        default_path = default_name
        if self.mw.init_manager.current_file_path:
            default_path = os.path.join(
                os.path.dirname(self.mw.init_manager.current_file_path), default_name
            )
        # With the extension, so that the dialog asks about an existing file.
        default_path += ".pmeenc"

        file_path, _ = QFileDialog.getSaveFileName(
            self.mw,
            "Export Encrypted",
            default_path,
            "Encrypted Files (*.pmeenc);;All Files (*)",
        )

        if not file_path:
            return

        if not file_path.lower().endswith(".pmeenc"):
            file_path += ".pmeenc"
            if os.path.exists(file_path):
                reply = QMessageBox.question(
                    self.mw,
                    "Replace File",
                    f"{file_path}\nalready exists. Replace it?",
                    QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                    QMessageBox.StandardButton.No,
                )
                if reply != QMessageBox.StandardButton.Yes:
                    self.context.show_status_message("Export cancelled.")
                    return

        self.export_encrypted(file_path, ask_password=True)

    def _ask_new_password(self, prompt_text):
        """Ask twice for the password of a file to write; None if cancelled."""
        while True:
            password, ok = QInputDialog.getText(
                self.mw,
                "Encryption Password",
                f"{prompt_text}\n(A lost password cannot be recovered.)",
                QLineEdit.EchoMode.Password,
            )
            if not ok:
                return None
            if not password:
                QMessageBox.warning(self.mw, "Error", "Password cannot be empty.")
                continue

            repeated, ok = QInputDialog.getText(
                self.mw,
                "Confirm Password",
                "Confirm password:",
                QLineEdit.EchoMode.Password,
            )
            if not ok:
                return None
            if repeated == password:
                return password
            QMessageBox.warning(self.mw, "Error", "The passwords do not match.")

    def export_encrypted(self, file_path: str, ask_password: bool = False):
        """The core encryption and saving logic."""
        # Check if we can do a seamless overwrite with cached key/salt
        if (
            not ask_password
            and self.current_key
            and self.current_salt
            and file_path == self.mw.init_manager.current_file_path
        ):
            key = self.current_key
            salt = self.current_salt
            rounds = self.current_rounds
        else:
            # Export menu or no cached key: prompt for password
            password = self._ask_new_password(
                "Enter encryption password:"
                if not self.current_key
                else "Enter password for the exported file:"
            )
            if password is None:
                self.context.show_status_message("Export cancelled.")
                return

            # Derive new key with fresh salt
            salt = os.urandom(16)
            rounds = KDF_ROUNDS
            key = self.derive_key(password, salt, rounds)

        try:
            # Prepare data
            json_data = self.mw.state_manager.create_json_data()
            raw_data = json.dumps(json_data, allow_nan=False).encode("utf-8")
            if len(raw_data) > MAX_PROJECT_BYTES:
                raise ValueError("Project exceeds 64 MiB.")

            # Encrypt
            f = Fernet(key)
            encrypted_data = f.encrypt(raw_data)

            # A symbolic link stays one: the file it points to is replaced.
            destination = os.path.realpath(file_path)
            try:
                existing_mode = stat.S_IMODE(os.stat(destination).st_mode)
            except FileNotFoundError:
                existing_mode = None
            fd, staged = tempfile.mkstemp(
                dir=os.path.dirname(destination), suffix='.pmeenc.tmp'
            )
            try:
                with os.fdopen(fd, 'wb') as file:
                    file.write(pack_file(rounds, salt, encrypted_data))
                    file.flush()
                    os.fsync(file.fileno())
                if existing_mode is not None:
                    # mkstemp is owner-only; keep the access of the old file.
                    os.chmod(staged, existing_mode)
                os.replace(staged, destination)
            finally:
                if os.path.exists(staged):
                    os.remove(staged)

            # Update app state
            self.current_key = key
            self.current_salt = salt
            self.current_rounds = rounds
            self.mw.state_manager.has_unsaved_changes = False
            self.mw.init_manager.current_file_path = file_path
            self.context.refresh_ui()

            # Patch only after successful save
            self._apply_patches()

            self.context.show_status_message(f"Encrypted project saved to {file_path}")

        except Exception as e:
            logging.exception("Encryption error: %s", e)
            QMessageBox.critical(self.mw, "Encryption Error", f"Failed to encrypt: {e}")

    def on_import(self, file_path: str):
        """Open a .pmeenc file; False if it was cancelled or failed."""
        try:
            self._import_encrypted(file_path)
        except Exception as e:
            # Already told to the user. MoleditPy 5.0 and 5.1 ignore the return
            # value and would give the open document this path.
            if not _host_accepts_false():
                raise
            logging.info("Encrypted project not opened: %s", e)
            return False
        return True

    def _import_encrypted(self, file_path: str):
        """Ask for the password, decrypt and load; raises if nothing was loaded."""
        while True:
            password, ok = QInputDialog.getText(
                self.mw,
                "Decryption Password",
                "Enter password for decryption:",
                QLineEdit.EchoMode.Password,
            )

            if not ok:
                # User cancelled explicitly
                raise ValueError("Import cancelled by user.")

            if not password:
                QMessageBox.warning(self.mw, "Error", "Password cannot be empty.")
                continue

            try:
                with open(file_path, "rb") as file:
                    content = file.read(MAX_PROJECT_BYTES * 2 + HEADER.size + 17)
                rounds, salt, encrypted_data = unpack_file(content)
                if len(encrypted_data) > MAX_PROJECT_BYTES * 2:
                    raise ValueError("Encrypted project exceeds the size limit.")

                key = self.derive_key(password, salt, rounds)
                f = Fernet(key)

                try:
                    decrypted_data = f.decrypt(encrypted_data)
                except InvalidToken:
                    QMessageBox.warning(
                        self.mw,
                        "Decryption Failed",
                        "Incorrect password or corrupted file.",
                    )
                    # Loop back to ask again
                    continue

                if len(decrypted_data) > MAX_PROJECT_BYTES:
                    raise ValueError("Decrypted project exceeds 64 MiB.")
                json_data = json.loads(decrypted_data.decode("utf-8"))
                _check_project(json_data)

                if rounds < KDF_ROUNDS:
                    # The next save protects the password with more rounds.
                    rounds, salt = KDF_ROUNDS, os.urandom(16)
                    key = self.derive_key(password, salt, rounds)

                # As the host does for .pmeprj: ask about unsaved changes, then
                # clear, so no plugin data of the previous project stays behind.
                if not self.mw.edit_actions_manager.clear_all():
                    raise _ImportCancelled("Import cancelled by user.")

                self.mw.ui_manager.restore_ui_for_editing()
                self.mw.state_manager.load_from_json_data(json_data)

                # Reset app state to loaded file
                self.current_key = key
                self.current_salt = salt
                self.current_rounds = rounds
                self.mw.state_manager.reset_undo_stack()
                self.mw.state_manager.has_unsaved_changes = False
                self.mw.init_manager.current_file_path = file_path
                self.context.refresh_ui()

                # Patch only after successful load
                self._apply_patches()

                self.context.show_status_message(
                    f"Encrypted project loaded from {file_path}"
                )
                QTimer.singleShot(0, self.context.fit_2d_view)

                # Success: break the retry loop
                break

            except _ImportCancelled:
                raise
            except Exception as e:
                # Not an error record: the host shows those in a second window.
                logging.warning("Decryption error: %s", e, exc_info=True)
                QMessageBox.critical(
                    self.mw, "Decryption Error", f"Failed to decrypt: {e}"
                )
                raise


def initialize(context):
    plugin = PmeencPlugin(context)
    plugin.initialize()
