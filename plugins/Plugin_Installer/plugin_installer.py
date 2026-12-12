#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Plugin installer
Checks for updates of moleditpy plugins.
"""

import sys
import os
import json
import zipfile
import time
import urllib.parse
import urllib.request
import urllib.error
import ast
import gc
import html
import logging
from PySide6.QtCore import QThread, Signal, Qt, QTimer, QUrl
from PySide6.QtWidgets import (
    QDialog,
    QVBoxLayout,
    QHBoxLayout,
    QLabel,
    QTableWidget,
    QTableWidgetItem,
    QPushButton,
    QHeaderView,
    QMessageBox,
    QAbstractItemView,
    QApplication,
    QCheckBox,
    QLineEdit,
    QProgressBar,
    QProgressDialog,
)
from PySide6.QtGui import QColor, QDesktopServices
import importlib.metadata
import hashlib
import re

import shutil
import tempfile

# --- Metadata ---
PLUGIN_NAME = "Plugin Installer"
PLUGIN_VERSION = "2026.12.12"
PLUGIN_SUPPORTED_MOLEDITPY_VERSION = ">=5.0.0, <6.0.0"
PLUGIN_SUPPORTED_PYTHON_VERSION = ">=3.9, <3.15"
PLUGIN_SUPPORTED_OS = ["Windows", "macOS", "Linux", "WSL"]
PLUGIN_DEPENDENCIES = ["PySide6-Essentials"]
PLUGIN_AUTHOR = "HiroYokoyama"
PLUGIN_DESCRIPTION = (
    "Checks for updates, installs new plugins, and allows manual reinstallation."
)

REMOTE_JSON_URL = (
    "https://hiroyokoyama.github.io/moleditpy-plugins/REGISTRY/plugins.json"
)
SETTINGS_FILE = os.path.join(os.path.dirname(__file__), "plugin_installer.json")

_startup_check_performed = False
_context = None

_STARTUP_CHECK_PROP = "_plugin_installer_startup_check_performed"


def _is_startup_check_performed() -> bool:
    """True if the startup check has already been scheduled this process lifetime.

    Checks the module-level flag first (same import), then the QApplication
    property (survives a module reload triggered by discover_plugins after install).
    """
    if _startup_check_performed:
        return True
    app = QApplication.instance()
    if app is not None:
        return bool(app.property(_STARTUP_CHECK_PROP))
    return False


def _mark_startup_check_performed() -> None:
    global _startup_check_performed
    _startup_check_performed = True
    app = QApplication.instance()
    if app is not None:
        app.setProperty(_STARTUP_CHECK_PROP, True)


# --- Host app identification -----------------------------------------------
# Import name -> PyPI distribution name. Order matters: the first one that
# resolves wins, and both the package name and the version must come from the
# SAME entry or the update check compares one build against the other's version.
_APP_PACKAGES = {
    "moleditpy": "moleditpy",
    "moleditpy_linux": "moleditpy-linux",
}

#: How far up from the launch directory to look for a pyproject.toml.
_PYPROJECT_SEARCH_DEPTH = 6


def _is_usable_version(value) -> bool:
    """A version string is usable unless it is empty or the app's 'Unknown'."""
    return bool(value) and value != "Unknown"


def _source_checkout_dirs():
    """Directories to search when the app runs from a source checkout.

    Launching ``main.py`` from a checkout leaves the package's parent
    directory off sys.path, so the import below would fail even though the
    source is right there.
    """
    if not (sys.argv and sys.argv[0]):
        return []
    try:
        main_dir = os.path.dirname(os.path.abspath(sys.argv[0]))
    except OSError as e:
        logging.debug("Plugin Installer: path resolution failed: %s", e)
        return []
    return [d for d in (main_dir, os.path.dirname(main_dir)) if d]


def _import_app_constants(pkg):
    """Import ``<pkg>.utils.constants``, returning None when unavailable."""
    try:
        return importlib.import_module(f"{pkg}.utils.constants")
    except ImportError:
        return None


def _resolve_app_package():
    """Return the import name of the running MoleditPy build, or None.

    Prefers a package the app has already imported, then one that is
    importable, then one reachable from a source checkout.
    """
    for pkg in _APP_PACKAGES:
        if sys.modules.get(pkg) is not None:
            return pkg

    for pkg in _APP_PACKAGES:
        if _import_app_constants(pkg) is not None:
            return pkg

    for directory in _source_checkout_dirs():
        if directory not in sys.path:
            sys.path.append(directory)
    for pkg in _APP_PACKAGES:
        if _import_app_constants(pkg) is not None:
            return pkg

    return None


def _version_from_pyproject_text(text):
    """Return the ``[project] version`` declared in *text*, or None.

    Only the ``[project]`` table is honoured — a ``version`` key under
    ``[tool.*]`` belongs to that tool, not to the application.
    """
    in_project = False
    for line in text.splitlines():
        stripped = line.strip()
        if stripped.startswith("["):
            in_project = stripped == "[project]"
            continue
        if not in_project:
            continue
        key, sep, raw = stripped.partition("=")
        if sep and key.strip() == "version":
            value = raw.strip().strip('"').strip("'")
            if _is_usable_version(value):
                return value
    return None


def _version_from_pyproject():
    """Search upward from the launch directory for a pyproject.toml version."""
    starts = []
    if sys.argv and sys.argv[0]:
        starts.append(sys.argv[0])
    starts.append(os.getcwd())

    for base_path in starts:
        try:
            curr = os.path.abspath(
                os.path.dirname(base_path) if os.path.isfile(base_path) else base_path
            )
        except OSError:
            continue

        for _ in range(_PYPROJECT_SEARCH_DEPTH):
            toml_path = os.path.join(curr, "pyproject.toml")
            if os.path.exists(toml_path):
                try:
                    text = open(toml_path, "r", encoding="utf-8").read()
                except (OSError, UnicodeDecodeError) as e:
                    logging.debug(
                        "Plugin Installer: failed to read %s: %s", toml_path, e
                    )
                else:
                    version = _version_from_pyproject_text(text)
                    if version is not None:
                        return version
            parent = os.path.dirname(curr)
            if parent == curr:
                break
            curr = parent
    return None


def _read_plugin_version_ast(filepath: str) -> str:
    """Read PLUGIN_VERSION from a .py file using AST — no import, no side effects."""
    try:
        with open(filepath, "r", encoding="utf-8", errors="replace") as f:
            source = f.read()
        tree = ast.parse(source, filename=filepath)
        for node in ast.walk(tree):
            if isinstance(node, ast.Assign):
                for target in node.targets:
                    if isinstance(target, ast.Name) and target.id == "PLUGIN_VERSION":
                        if isinstance(node.value, ast.Constant):
                            return str(node.value.value)
    except (OSError, ValueError, SyntaxError) as e:
        # SyntaxError is not a ValueError: a plugin file that does not parse
        # must report "Unknown", not propagate out of a version probe.
        logging.warning(
            "Plugin Installer: AST version read failed for %s: %s", filepath, e
        )
    return "Unknown"


def _is_allowed_download_url(url: str) -> bool:
    """Return True only for plain http/https URLs.

    Blocks schemes like ``file://``, ``ftp://`` or ``data:`` that the installer
    should never fetch — a malformed or malicious registry entry could otherwise
    make ``urlopen`` read a local file or an unexpected resource.
    """
    try:
        scheme = urllib.parse.urlparse(url).scheme.lower()
    except Exception:
        return False
    return scheme in ("http", "https")


def _project_page_url(remote_info):
    """Return the registry entry's ``projectUrl`` if it is a safe http(s) link."""
    if not remote_info:
        return None
    url = remote_info.get("projectUrl")
    if not isinstance(url, str) or not url.strip():
        return None
    url = url.strip()
    return url if _is_allowed_download_url(url) else None


def _project_page_label(url: str) -> str:
    """Button text for a project link: name GitHub when that is where it goes."""
    host = (urllib.parse.urlparse(url).hostname or "").lower()
    if host == "github.com" or host.endswith(".github.com"):
        return "Open GitHub Page"
    return "Open Project Page"


def _is_plugin_disabled(local_info) -> bool:
    """True for a plugin the host's Plugin Manager has disabled (not loaded).

    MoleditPy registers a disabled plugin with ``"disabled": True`` (and
    ``"status": "Disabled"``); older releases have no such concept.
    """
    if not local_info:
        return False
    return bool(local_info.get("disabled")) or local_info.get("status") == "Disabled"


MAX_DOWNLOAD_BYTES = 100 * 1024 * 1024
MAX_ARCHIVE_BYTES = 256 * 1024 * 1024
MAX_ARCHIVE_MEMBERS = 10000


def _validate_plugin_archive(archive, destination):
    members = archive.infolist()
    if len(members) > MAX_ARCHIVE_MEMBERS or sum(m.file_size for m in members) > MAX_ARCHIVE_BYTES:
        raise ValueError('Plugin archive exceeds extraction limits.')
    for member in members:
        if not _is_within_directory(destination, os.path.join(destination, member.filename)):
            raise ValueError('Unsafe zip entry: ' + member.filename)
        if (member.external_attr >> 16) & 0o170000 == 0o120000:
            raise ValueError('Symbolic links are not allowed in plugin archives.')
    return members


def _is_within_directory(base_dir: str, target_path: str) -> bool:
    """Return True if *target_path* resolves to a location inside *base_dir*.

    Used to reject zip entries that would extract outside the intended directory
    (zip-slip / path traversal). Uses ``commonpath`` so a sibling such as
    ``/x/extracted_evil`` is not mistaken for being inside ``/x/extracted`` (the
    bug a plain ``startswith`` prefix check has).
    """
    try:
        base_abs = os.path.abspath(base_dir)
        target_abs = os.path.abspath(target_path)
        return os.path.commonpath([base_abs, target_abs]) == base_abs
    except ValueError:
        # Raised e.g. for paths on different drives on Windows.
        return False


def _refresh_plugin_menus(mw):
    global _context
    if _context is not None and hasattr(_context, "rebuild_menus"):
        _context.rebuild_menus()
        return
    if hasattr(mw, "plugin_menu_manager"):
        try:
            mw.plugin_menu_manager.rebuild_plugin_menus()
        except Exception as e:
            logging.warning("Plugin Installer: menu rebuild error: %s", e)


def load_settings():
    if os.path.exists(SETTINGS_FILE):
        try:
            with open(SETTINGS_FILE, "r", encoding="utf-8") as f:
                return json.load(f)
        except (OSError, ValueError) as e:
            logging.warning("Plugin Installer: failed to load settings: %s", e)
    return {}


def save_settings(settings):
    try:
        with open(SETTINGS_FILE, "w", encoding="utf-8") as f:
            json.dump(settings, f)
    except (OSError, ValueError) as e:
        logging.warning("Plugin Installer: failed to save settings: %s", e)


def initialize(context):
    global _startup_check_performed, _context
    _context = context

    def _open_installer():
        dlg = PluginInstallerWindow(context.get_main_window())
        dlg.exec()

    # pin="header" asks to sit next to "Plugin Manager...", above the first
    # divider, rather than among the plugins this installs. MoleditPy < 4.8.1
    # has no such parameter and would raise TypeError out of initialize(),
    # dropping the plugin entirely; those releases recognise the installer by
    # name instead, so plain registration lands in the same place.
    try:
        context.add_menu_action(
            "Plugin/Plugin Installer...", _open_installer, pin="header"
        )
    except TypeError:
        context.add_menu_action("Plugin/Plugin Installer...", _open_installer)

    mw = context.get_main_window()
    if not mw:
        return

    if not _is_startup_check_performed():
        _mark_startup_check_performed()
        settings = load_settings()
        if "check_at_startup" not in settings:
            QTimer.singleShot(3000, lambda: ask_user_permission(mw))
        elif settings.get("check_at_startup"):
            QTimer.singleShot(2000, lambda: perform_startup_check(mw))


def ask_user_permission(mw):
    # Re-check settings: the 3-second timer may have fired after the user
    # already saved a preference via the Plugin Installer dialog.
    settings = load_settings()
    if "check_at_startup" in settings:
        if settings.get("check_at_startup"):
            perform_startup_check(mw)
        return

    reply = QMessageBox.question(
        mw,
        "Plugin Installer",
        "Do you want to enable automatic plugin update checks at startup?\n\n(You can change this later in the Plugin Installer)",
        QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
        QMessageBox.StandardButton.No,
    )
    settings = load_settings()
    if reply == QMessageBox.StandardButton.Yes:
        settings["check_at_startup"] = True
        save_settings(settings)
        perform_startup_check(mw)
    else:
        settings["check_at_startup"] = False
        save_settings(settings)


def perform_startup_check(mw):
    try:
        checker = PluginInstallerWindow(mw, auto_check=True)
        if checker.updates_found:
            reply = QMessageBox.question(
                mw,
                "Plugin Installer",
                "Updates are available for MoleditPy or installed plugins.\nDo you want to check them now?",
                QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                QMessageBox.StandardButton.Yes,
            )
            if reply == QMessageBox.StandardButton.Yes:
                checker.show()
                checker.raise_()
            else:
                checker.deleteLater()
        else:
            checker.deleteLater()
    except Exception as e:
        logging.warning("Plugin Installer: auto-run failed: %s", e)


def is_app_version_compatible(app_version: str, specifier: str) -> bool:
    if not specifier or specifier.strip() in ("*", ""):
        return True

    def parse_ver(v_str):
        parts = [int(x) for x in re.findall(r"\d+", v_str)]
        while len(parts) < 3:
            parts.append(0)
        return tuple(parts[:3])

    try:
        app_v = parse_ver(app_version)
    except Exception:
        return True

    specs = [s.strip() for s in specifier.split(",")]
    for spec in specs:
        if not spec:
            continue
        if "*" in spec:
            clean_spec = spec.replace("==", "").strip()
            prefix = clean_spec.split("*")[0].rstrip(".")
            try:
                prefix_parts = [int(x) for x in re.findall(r"\d+", prefix)]
                if app_v[: len(prefix_parts)] != tuple(prefix_parts):
                    return False
            except (IndexError, TypeError, ValueError):
                pass
            continue

        match = re.match(r"^(?P<op>>=|<=|~=|>=|>|<|==|!=)?\s*(?P<ver>[\d\.]+)", spec)
        if not match:
            continue
        op = match.group("op") or "=="
        spec_v_str = match.group("ver")
        try:
            spec_v = parse_ver(spec_v_str)
            if op == "==":
                spec_parts = [int(x) for x in re.findall(r"\d+", spec_v_str)]
                if app_v[: len(spec_parts)] != tuple(spec_parts):
                    return False
            elif op == "!=":
                spec_parts = [int(x) for x in re.findall(r"\d+", spec_v_str)]
                if app_v[: len(spec_parts)] == tuple(spec_parts):
                    return False
            elif op == ">=":
                if app_v < spec_v:
                    return False
            elif op == "<=":
                if app_v > spec_v:
                    return False
            elif op == ">":
                if app_v <= spec_v:
                    return False
            elif op == "<":
                if app_v >= spec_v:
                    return False
            elif op == "~=":
                spec_parts = [int(x) for x in re.findall(r"\d+", spec_v_str)]
                if not spec_parts:
                    return False
                if app_v < spec_v:
                    return False
                n_prefix = len(spec_parts) - 1
                if n_prefix > 0:
                    if app_v[:n_prefix] != tuple(spec_parts[:n_prefix]):
                        return False
                else:
                    if app_v[0] != spec_parts[0]:
                        return False
        except Exception:
            pass
    return True


def get_python_version() -> str:
    return "%d.%d.%d" % sys.version_info[:3]


def _running_under_wsl() -> bool:
    """True when this interpreter is inside the Windows Subsystem for Linux.

    WSL reports sys.platform == "linux", so it is only distinguishable via the
    kernel release string or the distro env var WSL sets.
    """
    if not sys.platform.startswith("linux"):
        return False
    if os.environ.get("WSL_DISTRO_NAME"):
        return True
    try:
        with open("/proc/version", "r", encoding="utf-8", errors="ignore") as f:
            return "microsoft" in f.read().lower()
    except OSError:
        return False


def get_current_os() -> str:
    """Return this machine's canonical OS token from PLUGIN_SUPPORTED_OS."""
    if sys.platform.startswith("win"):
        return "Windows"
    if sys.platform == "darwin":
        return "macOS"
    if sys.platform.startswith("linux"):
        return "WSL" if _running_under_wsl() else "Linux"
    return "Unknown"


def is_os_compatible(current_os: str, supported_os) -> bool:
    """Check the running OS against a registry supported_os list.

    An empty or unparseable list means "unspecified", which is treated as
    compatible — the installer only warns about a stated incompatibility.
    WSL satisfies a plain "Linux" entry, since WSL is a Linux userland.
    """
    if not supported_os or not isinstance(supported_os, (list, tuple)):
        return True
    normalized = {str(entry).strip().lower() for entry in supported_os}
    if not normalized:
        return True
    if current_os == "Unknown":
        return True
    if current_os.lower() in normalized:
        return True
    if current_os == "WSL" and "linux" in normalized:
        return True
    return False


def format_supported_os(supported_os) -> str:
    if isinstance(supported_os, (list, tuple)) and supported_os:
        return ", ".join(str(entry) for entry in supported_os)
    if isinstance(supported_os, str) and supported_os.strip():
        return supported_os.strip()
    return "Unknown"


def os_incompatibility_hint(current_os: str, supported_os) -> str:
    """Extra guidance appended to the incompatible-OS warning, if any."""
    if not isinstance(supported_os, (list, tuple)):
        return ""
    normalized = {str(entry).strip().lower() for entry in supported_os}
    if current_os == "Windows" and ("wsl" in normalized or "linux" in normalized):
        return (
            "\n\nThis plugin does not run natively on Windows, but it is "
            "supported under WSL (Windows Subsystem for Linux)."
        )
    return ""


def parse_dependency(dep_str: str) -> tuple[str, str]:
    if ":" in dep_str:
        return "", ""
    dep_str = dep_str.strip()
    if not dep_str:
        return "", ""
    match = re.match(r"^([a-zA-Z0-9_\-\.]+)(.*)$", dep_str)
    if not match:
        return dep_str, ""
    name = match.group(1)
    rest = match.group(2).strip()
    if rest.startswith("["):
        bracket_count = 0
        end_idx = -1
        for idx, char in enumerate(rest):
            if char == "[":
                bracket_count += 1
            elif char == "]":
                bracket_count -= 1
                if bracket_count == 0:
                    end_idx = idx
                    break
        if end_idx != -1:
            rest = rest[end_idx + 1 :].strip()
    if ";" in rest:
        rest = rest.split(";", 1)[0].strip()
    return name, rest


def check_dependency_satisfied(dep_str: str) -> bool:
    name, specifier = parse_dependency(dep_str)
    if not name:
        return False
    try:
        dist = importlib.metadata.distribution(name)
        installed_ver = dist.version
    except importlib.metadata.PackageNotFoundError:
        return False
    if not specifier:
        return True
    return is_app_version_compatible(installed_ver, specifier)


def sanitize_and_quote_dependency(dep_str: str) -> str:
    if ";" in dep_str:
        return ""
    name, specifier = parse_dependency(dep_str)
    if not name:
        return ""
    # Quoting does not stop pip interpreting a leading '-' as an option.
    if not re.fullmatch(r"[a-zA-Z0-9](?:[a-zA-Z0-9_\-.]*[a-zA-Z0-9])?", name):
        return ""
    if specifier:
        if not re.match(r"^[a-zA-Z0-9_\-\.\*>=<!~,\s]+$", specifier):
            return ""
        return f'"{name}{specifier}"'
    return name


# ---------------------------------------------------------------------------
# Qt-free core shared by the dialog and the command line
# ---------------------------------------------------------------------------

_FETCH_RETRIES = 3
_DOWNLOAD_RETRIES = 3


def compare_versions(v1, v2) -> int:
    """Compare two version strings numerically: 1, 0 or -1."""
    try:

        def parse(v):
            return [int(x) for x in re.findall(r"\d+", v)]

        p1 = parse(v1)
        p2 = parse(v2)
        length = max(len(p1), len(p2))
        p1 += [0] * (length - len(p1))
        p2 += [0] * (length - len(p2))
        if p1 > p2:
            return 1
        if p1 < p2:
            return -1
        return 0
    except (IndexError, TypeError, ValueError) as e:
        logging.warning(
            "Plugin Installer: version comparison failed (%r vs %r): %s", v1, v2, e
        )
        if v1 > v2:
            return 1
        if v1 < v2:
            return -1
        return 0


def get_app_version() -> str:
    """Version of the running MoleditPy, or "0.0.0" when it cannot be found."""
    main_mod = sys.modules.get("__main__")
    main_version = getattr(main_mod, "VERSION", None) if main_mod else None
    if _is_usable_version(main_version):
        return main_version

    pkg = _resolve_app_package()
    if pkg is not None:
        constants = _import_app_constants(pkg)
        version = getattr(constants, "VERSION", None) if constants else None
        if _is_usable_version(version):
            return version

    version = _version_from_pyproject()
    if version is not None:
        return version

    return "0.0.0"


def get_package_name() -> str:
    """PyPI distribution name of the running app (for the update check)."""
    pkg = _resolve_app_package()
    return _APP_PACKAGES.get(pkg, "moleditpy")


def _sha256_file(filepath) -> str:
    sha256_hash = hashlib.sha256()
    with open(filepath, "rb") as f:
        for byte_block in iter(lambda: f.read(4096), b""):
            sha256_hash.update(byte_block)
    return sha256_hash.hexdigest()


def _fetch_pypi_version(package_name: str) -> str:
    """Latest version of *package_name* on PyPI, or "Unknown"."""
    url = f"https://pypi.org/pypi/{package_name}/json"
    for attempt in range(1, _FETCH_RETRIES + 1):
        try:
            with urllib.request.urlopen(url, timeout=5) as r:
                if r.status == 200:
                    return json.loads(r.read().decode("utf-8"))["info"]["version"]
        except (OSError, KeyError, IndexError, ValueError) as e:
            logging.warning(
                "Plugin Installer: PyPI fetch attempt %d/%d failed: %s",
                attempt,
                _FETCH_RETRIES,
                e,
            )
            if attempt < _FETCH_RETRIES:
                time.sleep(2)
    return "Unknown"


def _fetch_registry(url=None) -> list:
    """The plugin registry entries, or [] when it cannot be fetched."""
    url = url or REMOTE_JSON_URL
    for attempt in range(1, _FETCH_RETRIES + 1):
        try:
            with urllib.request.urlopen(url, timeout=5) as r:
                if r.status == 200:
                    return json.loads(r.read().decode("utf-8-sig"))
        except (OSError, ValueError) as e:
            logging.warning(
                "Plugin Installer: registry fetch attempt %d/%d failed: %s",
                attempt,
                _FETCH_RETRIES,
                e,
            )
            if attempt < _FETCH_RETRIES:
                time.sleep(2)
    return []


class DownloadError(Exception):
    """A plugin download failed; the message is meant for the user."""


def _download_file(url: str, dest_path: str, on_progress=None) -> bool:
    """Download *url* to *dest_path* in 8 KB chunks.

    *on_progress(received, total)* is called after each chunk; returning False
    aborts, and this returns False. Network errors are retried; when every
    attempt fails, or the download is refused (too large, malformed), raises
    DownloadError.
    """
    last_exc: Exception = Exception("unknown")
    for attempt in range(1, _DOWNLOAD_RETRIES + 1):
        try:
            with urllib.request.urlopen(url, timeout=15) as response:
                total = int(response.headers.get("Content-Length") or 0)
                if total < 0 or total > MAX_DOWNLOAD_BYTES:
                    raise ValueError("Plugin download exceeds 100 MiB.")
                received = 0
                with open(dest_path, "wb") as f:
                    while True:
                        chunk = response.read(8192)
                        if not chunk:
                            break
                        received += len(chunk)
                        if received > MAX_DOWNLOAD_BYTES:
                            raise ValueError("Plugin download exceeds 100 MiB.")
                        f.write(chunk)
                        if on_progress is not None:
                            if not on_progress(received, total):
                                return False
                if total and received != total:
                    raise urllib.error.URLError("Incomplete plugin download.")
            return True
        except (urllib.error.URLError, TimeoutError, OSError) as e:
            last_exc = e
            logging.warning(
                "Plugin Installer: download attempt %d/%d failed from %s: %s",
                attempt,
                _DOWNLOAD_RETRIES,
                url,
                e,
            )
            if attempt < _DOWNLOAD_RETRIES:
                time.sleep(2)
        except (TypeError, ValueError) as e:
            logging.exception("Plugin Installer: download failed from %s: %s", url, e)
            raise DownloadError(f"Download failed:\n{e}") from e
    logging.error(
        "Plugin Installer: download failed after %d attempts from %s: %s",
        _DOWNLOAD_RETRIES,
        url,
        last_exc,
    )
    raise DownloadError(
        f"Download failed after {_DOWNLOAD_RETRIES} attempts:\n{last_exc}"
    ) from last_exc


def _resolve_download_url(download_url: str) -> str:
    """Make a registry-relative download URL absolute."""
    if download_url.startswith("http"):
        return download_url
    base_url = REMOTE_JSON_URL.rsplit("/", 1)[0]
    return urllib.parse.urljoin(base_url + "/", download_url)


def _download_filename(final_url: str, target_file) -> str:
    """Name to save a download under: an installed single file keeps its name."""
    download_url_path = urllib.parse.urlparse(final_url).path
    is_zip_download = download_url_path.lower().endswith(".zip")
    if target_file and os.path.exists(target_file):
        existing = os.path.basename(target_file)
        if (
            existing != "__init__.py"
            and existing.endswith(".py")
            and not is_zip_download
        ):
            return existing
    filename = os.path.basename(download_url_path)
    if filename:
        return filename
    return "plugin_update.zip" if is_zip_download else "plugin_update.py"


def _overwrite_folder_plugin(source_dir: str, target_dir: str) -> None:
    """Replace an installed folder plugin with the freshly downloaded copy.

    Prepare the complete replacement before moving the installed copy.
    Keep the original as a backup until the replacement is in place, and
    restore it if promotion fails. Settings survive and stale files vanish.
    """
    settings_backup = None
    settings_path = os.path.join(target_dir, "settings.json")
    if os.path.exists(settings_path):
        with open(settings_path, "rb") as f:
            settings_backup = f.read()

    target_dir = os.path.abspath(target_dir)
    # A sibling staging area keeps renames on the same filesystem.
    stage = tempfile.mkdtemp(prefix=".plugin-update-", dir=os.path.dirname(target_dir))
    replacement = os.path.join(stage, "replacement")
    backup = os.path.join(stage, "backup")
    committed = False
    try:
        shutil.copytree(source_dir, replacement)
        if settings_backup is not None:
            with open(os.path.join(replacement, "settings.json"), "wb") as f:
                f.write(settings_backup)

        had_target = os.path.isdir(target_dir)
        if had_target:
            os.replace(target_dir, backup)
        try:
            os.replace(replacement, target_dir)
        except OSError:
            if had_target:
                os.replace(backup, target_dir)
            raise
        committed = True
    finally:
        if committed or not os.path.exists(backup):
            shutil.rmtree(stage, ignore_errors=True)
        else:
            # If rollback itself fails, preserve the only intact old copy.
            logging.error("Plugin Installer: recovery copy retained at %s", backup)


def _install_download(
    download_path,
    filename,
    target_file,
    temp_dir,
    install_plugin,
    overwrite_folder=_overwrite_folder_plugin,
    pump=None,
) -> None:
    """Put a verified download in place of *target_file*, or install it fresh.

    An installed single file is overwritten in place and an installed folder
    plugin is replaced from the ZIP, both keeping their location. Anything
    else goes through the host's *install_plugin(path) -> (ok, message)*,
    which also removes the other form when a plugin changes between a single
    file and a folder. Raises on failure. *pump* is called between steps so a
    GUI can repaint.
    """
    pump = pump or (lambda: None)
    is_zip_download = filename.lower().endswith(".zip")
    did_manual_overwrite = False

    if target_file and os.path.exists(target_file):
        file_name_existing = os.path.basename(target_file)
        if (
            file_name_existing != "__init__.py"
            and file_name_existing.endswith(".py")
            and not is_zip_download
        ):
            try:
                logging.info("Plugin Installer: overwriting %s", target_file)
                shutil.copy2(download_path, target_file)
                did_manual_overwrite = True
            except OSError as e:
                logging.warning(
                    "Plugin Installer: manual overwrite failed: %s "
                    "— falling back to manager",
                    e,
                )

        elif file_name_existing == "__init__.py" and is_zip_download:
            try:
                target_dir = os.path.dirname(target_file)
                logging.info(
                    "Plugin Installer: overwriting folder plugin %s", target_dir
                )
                extract_temp = os.path.join(temp_dir, "extracted")
                os.makedirs(extract_temp, exist_ok=True)
                with zipfile.ZipFile(download_path, "r") as z:
                    for member in _validate_plugin_archive(z, extract_temp):
                        target_path = os.path.join(extract_temp, member.filename)
                        if not _is_within_directory(extract_temp, target_path):
                            raise ValueError("Unsafe zip entry: " + member.filename)
                        z.extract(member, extract_temp)

                items = os.listdir(extract_temp)
                if len(items) == 1 and os.path.isdir(
                    os.path.join(extract_temp, items[0])
                ):
                    source = os.path.join(extract_temp, items[0])
                else:
                    source = extract_temp

                overwrite_folder(source, target_dir)
                pump()

                did_manual_overwrite = True
            except Exception as e:
                logging.warning(
                    "Plugin Installer: manual folder overwrite failed: %s"
                    " — keeping installed plugin",
                    e,
                )
                raise

    if did_manual_overwrite:
        return

    saved_settings_content = None
    target_dir_for_restore = None

    if target_file and os.path.exists(target_file):
        if os.path.basename(target_file) == "__init__.py":
            folder_dir = os.path.dirname(target_file)
            settings_json = os.path.join(folder_dir, "settings.json")
            if os.path.exists(settings_json):
                try:
                    with open(settings_json, "r", encoding="utf-8") as f:
                        saved_settings_content = f.read()
                    target_dir_for_restore = folder_dir
                except (OSError, ValueError) as e:
                    logging.warning(
                        "Plugin Installer: failed to backup settings.json: %s", e
                    )

    pump()
    success, message = install_plugin(download_path)
    if not success:
        raise RuntimeError(message or "Host plugin installation failed")
    pump()

    if saved_settings_content and target_dir_for_restore:
        if os.path.exists(target_dir_for_restore):
            settings_json = os.path.join(target_dir_for_restore, "settings.json")
            try:
                with open(settings_json, "w", encoding="utf-8") as f:
                    f.write(saved_settings_content)
                logging.info("Plugin Installer: restored settings.json")
            except (OSError, ValueError) as e:
                logging.warning(
                    "Plugin Installer: failed to restore settings.json: %s", e
                )

    if target_file and os.path.exists(target_file):
        old_is_py = target_file.lower().endswith(".py")
        old_is_init = os.path.basename(target_file) == "__init__.py"

        if is_zip_download and old_is_py and not old_is_init:
            try:
                os.remove(target_file)
            except OSError as e:
                logging.warning("Plugin Installer: failed to remove old .py: %s", e)
        elif not is_zip_download and old_is_init:
            try:
                shutil.rmtree(os.path.dirname(target_file))
            except OSError as e:
                logging.warning("Plugin Installer: failed to remove old folder: %s", e)


def _is_registry_hidden(remote_info) -> bool:
    """Only an explicit hidden flag retires a known registry entry."""
    return isinstance(remote_info, dict) and remote_info.get("visible") is False


def _migration_target_name(remote_info, registry) -> str:
    """Resolve the curated migration target ID to its current display name."""
    if not isinstance(remote_info, dict):
        return ""
    target = remote_info.get("migration_to")
    if not isinstance(target, str) or not target.strip():
        return ""
    target = target.strip()
    for entry in registry:
        if isinstance(entry, dict) and entry.get("id") == target:
            name = entry.get("name")
            if isinstance(name, str) and name.strip():
                return name.strip()
    return target


def _classify_plugin(
    name, remote_info, local_info, app_ver, registry, compare=compare_versions
):
    """Status of one plugin, as the installer table shows it.

    Returns None for a hidden registry entry that is not installed, which is
    never offered. Otherwise returns a dict whose ``status`` is one of
    "Update Available", "Up to date", "Newer", "Version Mismatch", "Stale",
    "Not in Registry", "Incompatible" or "Not Installed"; ``status_text`` adds
    the disabled state.
    """
    local_ver = "-"
    remote_ver = "Unknown"
    status = "Unknown"
    author = "Unknown"
    is_installed = local_info is not None
    is_disabled = _is_plugin_disabled(local_info)
    is_stale = is_installed and _is_registry_hidden(remote_info)
    migration_target = _migration_target_name(remote_info, registry)

    is_compatible = True
    py_compatible = True
    os_compatible = True
    supported_ver_str = ""
    supported_py_str = ""
    supported_os_list = None
    if remote_info:
        supported_ver_str = remote_info.get("supported_moleditpy_version", "")
        if supported_ver_str:
            is_compatible = is_app_version_compatible(app_ver, supported_ver_str)
        supported_py_str = remote_info.get("supported_python_version", "")
        if supported_py_str:
            py_compatible = is_app_version_compatible(
                get_python_version(), supported_py_str
            )
            is_compatible = is_compatible and py_compatible
        supported_os_list = remote_info.get("supported_os")
        if supported_os_list:
            os_compatible = is_os_compatible(get_current_os(), supported_os_list)
            is_compatible = is_compatible and os_compatible

    if remote_info and not is_installed:
        if not remote_info.get("visible", True):
            return None

    can_update = False
    can_download = False
    target_file = None

    if is_installed:
        target_file = local_info.get("filepath", None)
        if target_file and os.path.isfile(target_file):
            local_ver = _read_plugin_version_ast(target_file)
        else:
            local_ver = local_info.get("version", "Unknown")

    if remote_info:
        remote_ver = remote_info.get("version", "Unknown")
        author = remote_info.get("author", "Unknown")

    if author == "Unknown" and is_installed:
        author = local_info.get("author", "Unknown")

    if is_installed:
        if is_stale:
            status = "Stale"
            # Keep manual reinstallation, but never recommend a hidden
            # entry as an update or include it in Update All.
            can_update = True
        elif remote_info:
            if local_ver != "Unknown" and remote_ver != "Unknown":
                comp = compare(remote_ver, local_ver)
                if comp > 0:
                    status = "Update Available"
                elif comp == 0:
                    status = "Up to date"
                else:
                    status = "Newer"
            else:
                status = "Version Mismatch"
            can_update = True
        else:
            status = "Not in Registry"
    else:
        status = "Not Installed" if is_compatible else "Incompatible"
        can_download = True
        if remote_info and "downloadUrl" in remote_info:
            filename = os.path.basename(remote_info["downloadUrl"])
            base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
            target_file = os.path.join(base_dir, filename)

    # A disabled plugin keeps its update logic (it can still be updated
    # or reinstalled); only what the Status cell says changes.
    status_text = status
    if is_disabled:
        if is_stale:
            status_text = "Stale (Disabled)"
        elif status == "Update Available":
            status_text = "Update Available (Disabled)"
        else:
            status_text = "Disabled"

    return dict(
        name=name,
        author=author,
        local_ver=local_ver,
        remote_ver=remote_ver,
        status=status,
        status_text=status_text,
        is_disabled=is_disabled,
        is_stale=is_stale,
        migration_target=migration_target,
        is_installed=is_installed,
        is_compatible=is_compatible,
        py_compatible=py_compatible,
        os_compatible=os_compatible,
        supported_ver_str=supported_ver_str,
        supported_py_str=supported_py_str,
        supported_os_list=supported_os_list,
        can_update=can_update,
        can_download=can_download,
        target_file=target_file,
        remote_info=remote_info,
        local_info=local_info,
    )


_STATUS_COLORS = {
    "Stale": "#fff3cd",
    "Update Available": "#f8d7da",
    "Up to date": "#d4edda",
    "Newer": "#cce5ff",
    "Not in Registry": "#e2e3e5",
    "Incompatible": "#fff3cd",
}


def _row_color(row):
    """Background colour (hex) of a row's Status cell, or None."""
    color = _STATUS_COLORS.get(row["status"])
    if not row["is_compatible"]:
        color = "#fff3cd"
    if (
        row["is_disabled"]
        and not row["is_stale"]
        and row["status"] != "Update Available"
    ):
        color = "#d6d8db"
    return color


# ---------------------------------------------------------------------------
# Background worker: fetches PyPI version + remote registry without blocking
# ---------------------------------------------------------------------------


def _collect_garbage_on_main_thread() -> None:
    """Free pending reference cycles here, before the fetch thread starts.

    The cyclic collector runs on whichever thread is allocating, and the fetch
    thread allocates heavily while parsing JSON. A Qt object caught in a cycle
    (another plugin's menu action, say) would then be destroyed on that thread,
    and macOS aborts the process when a main-menu item is removed off the main
    thread. Collecting first destroys such objects on the main thread instead.
    """
    gc.collect()


class _FetchWorker(QThread):
    """Fetches the PyPI app version and remote registry JSON in a background thread."""

    done = Signal(str, list)  # (pypi_version, remote_entries)

    def __init__(self, package_name: str, remote_url: str) -> None:
        super().__init__()
        self._pkg = package_name
        self._url = remote_url

    def run(self) -> None:
        pypi_ver = self._fetch_pypi()
        remote = self._fetch_remote()
        self.done.emit(pypi_ver, remote)

    _MAX_RETRIES = _FETCH_RETRIES

    def _fetch_pypi(self) -> str:
        return _fetch_pypi_version(self._pkg)

    def _fetch_remote(self) -> list:
        return _fetch_registry(self._url)


# ---------------------------------------------------------------------------
# Details dialog
# ---------------------------------------------------------------------------


class PluginDetailsDialog(QDialog):
    def __init__(
        self,
        parent,
        name,
        author,
        version,
        description,
        dependencies,
        local_info,
        target_file,
        supported_version="Unknown",
        supported_python="Unknown",
        supported_os=None,
        optional_dependencies=None,
        project_url=None,
        plugin_license=None,
        registry_hidden=False,
        migration_target="",
    ):
        super().__init__(parent)
        self.setWindowTitle(f"{name} - Details")
        self.resize(400, 470 if optional_dependencies else 395)
        self.parent_installer = parent
        self.plugin_name = name
        self.target_file = target_file
        self.project_url = project_url

        layout = QVBoxLayout(self)

        lbl_name = QLabel(f"<h2>{name}</h2>")
        lbl_author = QLabel(f"<b>Author:</b> {author}")
        lbl_ver = QLabel(f"<b>Version:</b> {version}")
        license_text = str(plugin_license or "").strip()
        if not license_text or license_text == "NOASSERTION":
            license_text = "Not specified"
        lbl_license = QLabel(f"<b>License:</b> {html.escape(str(license_text))}")
        lbl_license.setWordWrap(True)
        lbl_license.setToolTip("Plugin code license. Dependencies may have different terms; see the project notices.")
        lbl_supported = QLabel(
            f"<b>Supported MoleditPy:</b> {html.escape(str(supported_version))}"
        )
        lbl_supported_py = QLabel(
            f"<b>Supported Python:</b> {html.escape(str(supported_python))}"
        )
        lbl_supported_os = QLabel(
            f"<b>Supported OS:</b> {html.escape(format_supported_os(supported_os))}"
        )
        if supported_os and not is_os_compatible(get_current_os(), supported_os):
            lbl_supported_os.setToolTip(
                f"This plugin does not list {get_current_os()} as supported."
            )
        lbl_desc = QLabel(f"<b>Description:</b><br>{description}")
        lbl_desc.setWordWrap(True)

        layout.addWidget(lbl_name)
        layout.addWidget(lbl_author)
        layout.addWidget(lbl_ver)
        layout.addWidget(lbl_license)
        layout.addWidget(lbl_supported)
        layout.addWidget(lbl_supported_py)
        layout.addWidget(lbl_supported_os)
        if registry_hidden:
            lbl_stale = QLabel(
                "<b>Status:</b> Stale — hidden in the plugin registry; "
                "no longer offered for new installations."
            )
            lbl_stale.setWordWrap(True)
            layout.addWidget(lbl_stale)
            if migration_target:
                lbl_migration = QLabel(
                    f"<b>Migration to:</b> {html.escape(str(migration_target))}"
                )
                lbl_migration.setWordWrap(True)
                layout.addWidget(lbl_migration)
        if _is_plugin_disabled(local_info):
            lbl_disabled = QLabel(
                "<b>Status:</b> <span style='color:gray'>Disabled</span> "
                "(turned off in the Plugin Manager; not loaded)"
            )
            lbl_disabled.setWordWrap(True)
            layout.addWidget(lbl_disabled)
        layout.addSpacing(10)
        layout.addWidget(lbl_desc)

        if dependencies:
            self.missing_deps = self._add_dependency_section(
                layout,
                "Dependencies:",
                dependencies,
                missing_word="Missing",
                missing_color="red",
                on_copy=self.copy_install_all_command,
                button_label="Copy install command",
            )

        # Optional dependencies unlock extra features; a missing one is never a
        # reason to warn on install, so this section is purely informational.
        if optional_dependencies:
            self.missing_optional_deps = self._add_dependency_section(
                layout,
                "Optional dependencies:",
                optional_dependencies,
                missing_word="Not installed",
                missing_color="#b8860b",
                on_copy=self.copy_optional_install_command,
                button_label="Copy optional install command",
                note="Only needed for the extra features listed in the description.",
            )

        layout.addStretch()

        btn_layout = QHBoxLayout()
        if local_info:
            btn_delete = QPushButton("Delete Plugin")
            btn_delete.setStyleSheet("color: red;")
            btn_delete.clicked.connect(self.on_delete)
            btn_layout.addWidget(btn_delete)

        if project_url:
            btn_project = QPushButton(_project_page_label(project_url))
            btn_project.setToolTip(project_url)
            btn_project.clicked.connect(self.open_project_page)
            btn_layout.addWidget(btn_project)

        btn_layout.addStretch()
        btn_close = QPushButton("Close")
        btn_close.clicked.connect(self.accept)
        btn_close.setDefault(True)
        btn_close.setFocus()
        btn_layout.addWidget(btn_close)
        layout.addLayout(btn_layout)

    def _add_dependency_section(
        self,
        layout,
        header,
        deps,
        missing_word,
        missing_color,
        on_copy,
        button_label,
        note=None,
    ):
        """Render one dependency block and return its missing entries."""
        layout.addSpacing(10)
        layout.addWidget(QLabel(f"<b>{header}</b>"))

        installed_deps = []
        missing_deps = []
        for dep in deps:
            if check_dependency_satisfied(dep):
                installed_deps.append(dep)
            else:
                missing_deps.append(dep)

        dep_text_parts = []
        if installed_deps:
            text = ", ".join(installed_deps)
            dep_text_parts.append(
                f"<span style='color:green'>{text} (Installed)</span>"
            )
        if missing_deps:
            text = ", ".join(missing_deps)
            dep_text_parts.append(
                f"<span style='color:{missing_color}'>{text} ({missing_word})</span>"
            )

        lbl_deps = QLabel("<br>".join(dep_text_parts))
        lbl_deps.setWordWrap(True)
        layout.addWidget(lbl_deps)

        if missing_deps:
            if note:
                lbl_note = QLabel(f"<i>{note}</i>")
                lbl_note.setWordWrap(True)
                lbl_note.setStyleSheet("color: gray;")
                layout.addWidget(lbl_note)
            btn_install_all = QPushButton(f"{button_label} ({len(missing_deps)})")
            btn_install_all.setStyleSheet("color: blue;")
            btn_install_all.clicked.connect(on_copy)
            layout.addWidget(btn_install_all)

        return missing_deps

    def open_project_page(self):
        if self.project_url:
            QDesktopServices.openUrl(QUrl(self.project_url))

    def copy_optional_install_command(self):
        self._copy_install_command(getattr(self, "missing_optional_deps", None))

    def copy_install_all_command(self):
        self._copy_install_command(getattr(self, "missing_deps", None))

    def _copy_install_command(self, deps):
        if not deps:
            return
        safe_deps = []
        for d in deps:
            sanitized = sanitize_and_quote_dependency(d)
            if sanitized:
                safe_deps.append(sanitized)
        if len(safe_deps) != len(deps):
            QMessageBox.warning(
                self,
                "Security Warning",
                "Some dependencies contain invalid characters and were skipped.",
            )
        if not safe_deps:
            return
        deps_str = " ".join(safe_deps)
        cmd = f"pip install {deps_str}"
        QApplication.clipboard().setText(cmd)
        QMessageBox.information(
            self,
            "Install Command",
            f"Command copied to clipboard:\n\n{cmd}\n\nPlease close MoleditPy and run this terminal command.",
        )

    def on_delete(self):
        ret = QMessageBox.question(
            self,
            "Delete Plugin",
            f"Are you sure you want to delete '{self.plugin_name}'?\nThis cannot be undone.",
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
        )
        if ret != QMessageBox.StandardButton.Yes:
            return
        try:
            if self.target_file and os.path.exists(self.target_file):
                if os.path.basename(self.target_file) == "__init__.py":
                    dir_to_delete = os.path.dirname(self.target_file)
                    shutil.rmtree(dir_to_delete)
                else:
                    os.remove(self.target_file)
            else:
                QMessageBox.warning(self, "Error", "Plugin file not found.")
                return

            QMessageBox.information(self, "Success", f"Deleted '{self.plugin_name}'.")
            self.accept()

            mw = self.parent_installer.main_window
            mw.plugin_manager.discover_plugins(mw)
            _refresh_plugin_menus(mw)
            self.parent_installer.check_updates()
        except Exception as e:
            QMessageBox.warning(self, "Delete Error", f"Failed to delete plugin:\n{e}")


# ---------------------------------------------------------------------------
# Main installer window
# ---------------------------------------------------------------------------


class PluginInstallerWindow(QDialog):
    def __init__(self, main_window, auto_check=False):
        super().__init__(main_window)
        self.setWindowTitle("Plugin Installer")
        self.resize(800, 500)
        self.main_window = main_window
        self.remote_data = []
        self.settings = load_settings()
        self.auto_check_mode = auto_check
        self.updates_found = False
        self._fetch_worker = None
        self._batch_updating = False
        self._batch_progress = None
        # Plugins installed this session but not yet reloaded into the host.
        # Keyed by plugin name; holds a minimal dict for table display so the
        # table shows correct status immediately without calling discover_plugins.
        # discover_plugins is called exactly once, in closeEvent.
        self._pending_installs: dict = {}
        self._needs_plugin_reload = False

        self.init_ui()
        self.finished.connect(self._on_finished)

        if auto_check:
            self.check_updates_silent()
        else:
            self.check_updates()

    # ------------------------------------------------------------------
    # UI construction
    # ------------------------------------------------------------------

    def init_ui(self):
        self.latest_app_version = "Checking..."
        layout = QVBoxLayout(self)

        app_ver = self.get_app_version()
        pkg_name = self._get_package_name()

        info_layout = QHBoxLayout()

        self.lbl_current_version = QLabel(f"<b>{pkg_name} Version:</b> {app_ver}")
        self.lbl_current_version.setStyleSheet("font-size: 14px;")
        info_layout.addWidget(self.lbl_current_version)

        info_layout.addSpacing(20)

        self.lbl_latest_version = QLabel(
            f"<b>Latest ({pkg_name} on PyPI):</b> {self.latest_app_version}"
        )
        self.lbl_latest_version.setStyleSheet("font-size: 14px; color: gray;")
        info_layout.addWidget(self.lbl_latest_version)

        self.btn_upgrade_app = QPushButton("Copy upgrade command")
        self.btn_upgrade_app.setVisible(False)
        self.btn_upgrade_app.setStyleSheet("color: blue; font-weight: bold;")
        self.btn_upgrade_app.clicked.connect(self.copy_upgrade_command)
        info_layout.addWidget(self.btn_upgrade_app)

        info_layout.addStretch()
        layout.addLayout(info_layout)

        # Thin indeterminate progress bar shown while fetching
        self._progress_bar = QProgressBar()
        self._progress_bar.setRange(0, 0)  # indeterminate
        self._progress_bar.setMaximumHeight(5)
        self._progress_bar.setTextVisible(False)
        self._progress_bar.setVisible(False)
        layout.addWidget(self._progress_bar)

        line = QLabel()
        line.setFrameStyle(QLabel.Shape.HLine | QLabel.Shadow.Sunken)
        layout.addWidget(line)

        search_layout = QHBoxLayout()
        self.search_input = QLineEdit()
        self.search_input.setPlaceholderText("Search plugins by name or author...")
        self.search_input.textChanged.connect(self.filter_plugins)
        search_layout.addWidget(QLabel("Search:"))
        search_layout.addWidget(self.search_input)
        layout.addLayout(search_layout)

        self.table = QTableWidget()
        self.table.setColumnCount(6)
        self.table.setHorizontalHeaderLabels(
            ["Plugin Name", "Author", "Local Ver", "Latest Ver", "Status", "Action"]
        )
        header = self.table.horizontalHeader()
        header.setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        header.setSectionResizeMode(1, QHeaderView.ResizeMode.Stretch)
        header.setSectionResizeMode(2, QHeaderView.ResizeMode.ResizeToContents)
        header.setSectionResizeMode(3, QHeaderView.ResizeMode.ResizeToContents)
        header.setSectionResizeMode(4, QHeaderView.ResizeMode.ResizeToContents)
        header.setSectionResizeMode(5, QHeaderView.ResizeMode.ResizeToContents)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.cellDoubleClicked.connect(self.show_plugin_details)
        layout.addWidget(self.table)

        self.chk_startup = QCheckBox("Check for updates at startup")
        self.chk_startup.setChecked(self.settings.get("check_at_startup", False))
        self.chk_startup.toggled.connect(self.save_settings_ui)
        layout.addWidget(self.chk_startup)

        self._status_label = QLabel("")
        self._status_label.setStyleSheet("color: #856404; font-weight: bold;")
        layout.addWidget(self._status_label)

        btn_layout = QHBoxLayout()

        self._btn_refresh = QPushButton("Refresh")
        self._btn_refresh.clicked.connect(self.check_updates)
        btn_layout.addWidget(self._btn_refresh)

        self.btn_update_all = QPushButton("Update All")
        self.btn_update_all.clicked.connect(self.update_all_plugins)
        self.btn_update_all.setEnabled(False)
        btn_layout.addWidget(self.btn_update_all)

        btn_layout.addStretch()

        close_btn = QPushButton("Close")
        close_btn.clicked.connect(self.on_close_clicked)
        btn_layout.addWidget(close_btn)

        layout.addLayout(btn_layout)

    # ------------------------------------------------------------------
    # Fetch: non-blocking path (visible dialog)
    # ------------------------------------------------------------------

    def _set_ui_busy(self, busy: bool) -> None:
        self._progress_bar.setVisible(busy)
        self._btn_refresh.setEnabled(not busy)
        if busy:
            self.btn_update_all.setEnabled(False)

    def check_updates(self):
        if self._fetch_worker is not None and self._fetch_worker.isRunning():
            return
        pkg_name = self._get_package_name()
        self.lbl_latest_version.setText(
            f"<b>Latest ({pkg_name} on PyPI):</b> Fetching..."
        )
        self._set_ui_busy(True)
        QApplication.processEvents()  # paint the bar before the thread starts

        # Disconnect a completed worker before replacing it, including queued results.
        if self._fetch_worker is not None:
            try:
                self._fetch_worker.done.disconnect()
            except (RuntimeError, AttributeError, TypeError):
                pass

        self._fetch_worker = _FetchWorker(pkg_name, REMOTE_JSON_URL)
        self._fetch_worker.done.connect(self._on_fetch_done)
        _collect_garbage_on_main_thread()
        self._fetch_worker.start()

    def _on_fetch_done(self, pypi_ver: str, remote_data: list) -> None:
        self._set_ui_busy(False)
        self.latest_app_version = pypi_ver
        self.remote_data = remote_data

        pkg_name = self._get_package_name()
        app_ver = self.get_app_version()

        color = "gray"
        if pypi_ver != "Unknown":
            comp = self.compare_versions(pypi_ver, app_ver)
            if comp > 0:
                color = "#dc3545"
                status_text = f"{pypi_ver} (Update Available)"
            elif comp == 0:
                color = "green"
                status_text = f"{pypi_ver} (Up to date)"
            else:
                color = "blue"
                status_text = f"{pypi_ver} (Dev/Newer)"
        else:
            status_text = "Unknown"

        self.lbl_latest_version.setText(
            f"<b>Latest ({pkg_name} on PyPI):</b> "
            f"<span style='color:{color}'>{status_text}</span>"
        )
        self.populate_table()

    # ------------------------------------------------------------------
    # Fetch: synchronous path (auto_check mode only — dialog not yet shown)
    # ------------------------------------------------------------------

    def check_updates_silent(self):
        pkg_name = self._get_package_name()
        worker = _FetchWorker(pkg_name, REMOTE_JSON_URL)
        latest = worker._fetch_pypi()
        self.latest_app_version = latest
        app_ver = self.get_app_version()

        if latest != "Unknown" and self.compare_versions(latest, app_ver) > 0:
            self.updates_found = True

        self.remote_data = worker._fetch_remote()
        self.populate_table(silent=True)

        if self.updates_found:
            self.setWindowTitle("Plugin Installer (Updates Available!)")

    # ------------------------------------------------------------------
    # Download helper — chunked reads, callback per chunk
    # ------------------------------------------------------------------

    def _download_chunked(self, url: str, dest_path: str, on_progress=None) -> bool:
        """
        Download *url* to *dest_path* in 8 KB chunks.

        *on_progress(received: int, total: int) -> bool*
        Called after each chunk; return False to abort the download.
        If omitted the download still runs without cancellation support.

        Returns True on success, False if aborted or on network error.
        Retries up to 3 times on network errors before showing an error dialog.
        The caller is responsible for showing any progress UI — this method
        only drives the data transfer and reports progress via the callback.
        """
        try:
            return _download_file(url, dest_path, on_progress)
        except DownloadError as e:
            QMessageBox.warning(self, "Download Error", str(e))
            return False

    _overwrite_folder_plugin = staticmethod(_overwrite_folder_plugin)

    # ------------------------------------------------------------------
    # Table population
    # ------------------------------------------------------------------

    def populate_table(self, silent=False):
        self.table.setRowCount(0)
        self.updates_found = False
        plugin_update_count = 0

        app_ver = self.get_app_version()
        if (
            self.latest_app_version != "Checking..."
            and self.latest_app_version != "Unknown"
        ):
            try:
                if self.compare_versions(self.latest_app_version, app_ver) > 0:
                    self.updates_found = True
                    self.btn_upgrade_app.setVisible(True)
                    self.btn_upgrade_app.setText(
                        f"Copy upgrade command (v{self.latest_app_version})"
                    )
                else:
                    self.btn_upgrade_app.setVisible(False)
            except (RuntimeError, AttributeError) as e:
                logging.warning(
                    "Plugin Installer: upgrade button version check failed: %s", e
                )
                self.btn_upgrade_app.setVisible(False)

        remote_map = {entry.get("name", ""): entry for entry in self.remote_data}
        installed_plugins = self.main_window.plugin_manager.plugins
        installed_map = {p.get("name"): p for p in installed_plugins}
        # Merge plugins installed this session so the table shows correct status
        # without waiting for discover_plugins (which only runs on close).
        for name, info in self._pending_installs.items():
            if name not in installed_map:
                installed_map[name] = info
        all_names = sorted(set(remote_map.keys()) | set(installed_map.keys()))

        # Collect row descriptors, then sort before rendering
        rows = []
        for name in all_names:
            row = _classify_plugin(
                name,
                remote_map.get(name),
                installed_map.get(name),
                app_ver,
                self.remote_data,
                self.compare_versions,
            )
            if row is None:
                continue
            if row["status"] == "Update Available":
                self.updates_found = True
                plugin_update_count += 1
            color = _row_color(row)
            row["color"] = QColor(color) if color else None
            rows.append(row)

        rows.sort(key=lambda r: r["name"].lower())

        # Disable repaints during bulk insertion so the table doesn't redraw
        # after every row — avoids visible stutter on 40+ plugins.
        self.table.setUpdatesEnabled(False)
        for row_data in rows:
            row = self.table.rowCount()
            self.table.insertRow(row)
            name = row_data["name"]
            remote_info = row_data["remote_info"]

            self.table.setItem(row, 0, QTableWidgetItem(name))
            self.table.setItem(row, 1, QTableWidgetItem(row_data["author"]))
            self.table.setItem(row, 2, QTableWidgetItem(str(row_data["local_ver"])))
            self.table.setItem(row, 3, QTableWidgetItem(str(row_data["remote_ver"])))

            status_item = QTableWidgetItem(row_data["status_text"])
            status_item.setData(Qt.ItemDataRole.UserRole, row_data["status"])
            if row_data["color"]:
                status_item.setBackground(row_data["color"])
            tips = []
            if row_data["is_stale"]:
                tips.append(
                    "Hidden in the plugin registry; no longer offered for new installations."
                )
                if row_data["migration_target"]:
                    tips.append(f"Migration to: {row_data['migration_target']}")
            if row_data["is_disabled"]:
                tips.append(
                    "Disabled in the Plugin Manager - installed but not loaded. "
                    "Re-enable it from Plugin > Plugin Manager."
                )
            if not row_data["is_compatible"]:
                if row_data["supported_ver_str"]:
                    tips.append(
                        f"Requires MoleditPy {row_data['supported_ver_str']} "
                        f"(Current: {app_ver})"
                    )
                if not row_data["py_compatible"] and row_data["supported_py_str"]:
                    tips.append(
                        f"Requires Python {row_data['supported_py_str']} "
                        f"(Current: {get_python_version()})"
                    )
                if not row_data["os_compatible"] and row_data["supported_os_list"]:
                    tips.append(
                        f"Requires OS {format_supported_os(row_data['supported_os_list'])} "
                        f"(Current: {get_current_os()})"
                    )
            if tips:
                status_item.setToolTip("\n".join(tips))
                if row_data["is_stale"]:
                    self.table.item(row, 0).setToolTip("\n".join(tips))
            self.table.setItem(row, 4, status_item)

            if remote_info and "downloadUrl" in remote_info:
                label = ""
                if row_data["can_update"]:
                    label = (
                        "Update"
                        if row_data["status"] == "Update Available"
                        else "Reinstall"
                    )
                elif row_data["can_download"]:
                    label = "Install"

                if label:
                    btn_action = QPushButton(label)
                    btn_action.setProperty("plugin_name", name)
                    btn_action.setProperty("download_url", remote_info["downloadUrl"])
                    btn_action.setProperty("target_file", row_data["target_file"])
                    btn_action.setProperty(
                        "dependencies", remote_info.get("dependencies", [])
                    )
                    btn_action.setProperty(
                        "optional_dependencies",
                        remote_info.get("optional_dependencies", []),
                    )
                    if not row_data["is_installed"] and not row_data["is_compatible"]:
                        req_parts = []
                        if row_data["supported_ver_str"]:
                            req_parts.append(
                                f"MoleditPy {row_data['supported_ver_str']}"
                            )
                        if (
                            not row_data["py_compatible"]
                            and row_data["supported_py_str"]
                        ):
                            req_parts.append(f"Python {row_data['supported_py_str']}")
                        if (
                            not row_data["os_compatible"]
                            and row_data["supported_os_list"]
                        ):
                            req_parts.append(
                                f"OS {format_supported_os(row_data['supported_os_list'])}"
                            )
                        btn_action.setToolTip(
                            f"Warning: Incompatible (Requires: {'; '.join(req_parts)})"
                        )
                    btn_action.clicked.connect(self.on_update_clicked)
                    self.table.setCellWidget(row, 5, btn_action)
            else:
                self.table.setItem(row, 5, QTableWidgetItem(""))

        self.table.setUpdatesEnabled(True)

        if getattr(self, "btn_update_all", None) is not None:
            self.btn_update_all.setEnabled(plugin_update_count > 0)

        self._stale_plugin_count = sum(row["is_stale"] for row in rows)
        self._update_status_label(plugin_update_count)

        if getattr(self, "search_input", None) is not None:
            self.filter_plugins()

    def _update_status_label(self, plugin_update_count: int) -> None:
        if getattr(self, "_status_label", None) is None:
            return
        if plugin_update_count == 1:
            self._status_label.setStyleSheet("color: #856404; font-weight: bold;")
            self._status_label.setText("1 plugin has an update available")
        elif plugin_update_count > 1:
            self._status_label.setStyleSheet("color: #856404; font-weight: bold;")
            self._status_label.setText(
                f"{plugin_update_count} plugins have updates available"
            )
        elif self.table.rowCount() > 0:
            self._status_label.setStyleSheet("color: #155724; font-weight: bold;")
            self._status_label.setText("All plugins are up to date")
        else:
            self._status_label.setText("")
        stale_count = getattr(self, "_stale_plugin_count", 0)
        if stale_count:
            stale_text = (
                "1 installed plugin is stale"
                if stale_count == 1
                else f"{stale_count} installed plugins are stale"
            )
            if plugin_update_count:
                stale_text = f"{self._status_label.text()}; {stale_text}"
            self._status_label.setStyleSheet("color: #856404; font-weight: bold;")
            self._status_label.setText(stale_text)

    # ------------------------------------------------------------------
    # Misc helpers
    # ------------------------------------------------------------------

    def save_settings_ui(self):
        self.settings["check_at_startup"] = self.chk_startup.isChecked()
        save_settings(self.settings)

    def calculate_sha256(self, filepath):
        return _sha256_file(filepath)

    def compare_versions(self, v1, v2):
        return compare_versions(v1, v2)

    def _get_package_name(self):
        """PyPI distribution name of the running app (for the update check)."""
        return get_package_name()

    def get_app_version(self):
        return get_app_version()

    def filter_plugins(self):
        text = self.search_input.text().lower()
        for r in range(self.table.rowCount()):
            name_item = self.table.item(r, 0)
            author_item = self.table.item(r, 1)
            name = name_item.text().lower() if name_item else ""
            author = author_item.text().lower() if author_item else ""
            self.table.setRowHidden(r, not ((text in name) or (text in author)))

    # ------------------------------------------------------------------
    # Batch update with a shared progress dialog
    # ------------------------------------------------------------------

    def update_all_plugins(self):
        rows_to_update = []
        for row in range(self.table.rowCount()):
            status_item = self.table.item(row, 4)
            if (
                status_item
                and status_item.data(Qt.ItemDataRole.UserRole) == "Update Available"
            ):
                btn = self.table.cellWidget(row, 5)
                if btn and isinstance(btn, QPushButton):
                    rows_to_update.append(btn)

        if not rows_to_update:
            QMessageBox.information(
                self, "Update All", "No plugins with available updates found."
            )
            return

        names = [btn.property("plugin_name") for btn in rows_to_update]
        name_list = "\n".join(f"  - {n}" for n in names)
        ret = QMessageBox.question(
            self,
            "Update All",
            f"Update the following {len(names)} plugin(s)?\n\n{name_list}",
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
            QMessageBox.StandardButton.Yes,
        )
        if ret != QMessageBox.StandardButton.Yes:
            return

        progress = QProgressDialog(
            "Preparing updates...", "Cancel", 0, len(rows_to_update), self
        )
        progress.setWindowTitle("Updating Plugins")
        progress.setWindowModality(Qt.WindowModality.WindowModal)
        progress.setMinimumDuration(0)
        progress.setValue(0)
        QApplication.processEvents()

        self._batch_updating = True
        self._batch_progress = progress
        succeeded = []
        failed = []

        try:
            for i, btn in enumerate(rows_to_update):
                if progress.wasCanceled():
                    break
                name = btn.property("plugin_name")
                progress.setLabelText(
                    f"Updating {name}  ({i + 1} / {len(rows_to_update)})"
                )
                progress.setValue(i)
                QApplication.processEvents()

                try:
                    self._last_install_succeeded = False
                    btn.click()
                    if self._last_install_succeeded:
                        succeeded.append(name)
                    else:
                        failed.append(f"{name} (Skipped/Cancelled)")
                except Exception as e:
                    failed.append(f"{name}: {e}")

            progress.setValue(len(rows_to_update))
        finally:
            self._batch_updating = False
            self._batch_progress = None
            progress.close()
            # discover_plugins / _refresh_plugin_menus run once in closeEvent.
            # _pending_installs was populated per-plugin inside on_update_clicked.
            QApplication.processEvents()
            self.populate_table()

        lines = [f"Updated {len(succeeded)} of {len(names)} plugin(s)."]
        if succeeded:
            lines.append("\nSucceeded:\n" + "\n".join(f"  - {n}" for n in succeeded))
        if failed:
            lines.append(
                "\nFailed / Skipped:\n" + "\n".join(f"  - {n}" for n in failed)
            )
        QMessageBox.information(self, "Update All Complete", "\n".join(lines))

    # ------------------------------------------------------------------
    # Details dialog
    # ------------------------------------------------------------------

    def show_plugin_details(self, row, col):
        name_item = self.table.item(row, 0)
        if not name_item:
            return
        name = name_item.text()

        remote_info = next((e for e in self.remote_data if e.get("name") == name), None)
        local_info = next(
            (
                p
                for p in self.main_window.plugin_manager.plugins
                if p.get("name") == name
            ),
            None,
        )

        description = "No description available."
        author = "Unknown"
        version = "Unknown"
        dependencies = []
        optional_dependencies = []
        target_file = None

        if remote_info:
            description = remote_info.get("description", description)
            author = remote_info.get("author", author)
            version = remote_info.get("version", version)
            dependencies = remote_info.get("dependencies", [])
            optional_dependencies = remote_info.get("optional_dependencies", [])

        if local_info:
            if description == "No description available.":
                description = local_info.get("description", description)
            if author == "Unknown":
                author = local_info.get("author", author)
            local_ver = local_info.get("version", "Unknown")
            target_file = local_info.get("filepath", None)
            if remote_info:
                version = f"Installed: {local_ver}\nLatest: {version}"
            else:
                version = f"Installed: {local_ver}"

        supported_version = (
            remote_info.get("supported_moleditpy_version", "Unknown")
            if remote_info
            else "Unknown"
        )
        supported_python = (
            remote_info.get("supported_python_version", "Unknown")
            if remote_info
            else "Unknown"
        )
        supported_os = remote_info.get("supported_os") if remote_info else None

        dialog = PluginDetailsDialog(
            self,
            name,
            author,
            version,
            description,
            dependencies,
            local_info,
            target_file,
            supported_version,
            supported_python,
            supported_os,
            optional_dependencies,
            project_url=_project_page_url(remote_info),
            plugin_license=remote_info.get("license") if remote_info else None,
            registry_hidden=_is_registry_hidden(remote_info),
            migration_target=_migration_target_name(remote_info, self.remote_data),
        )
        dialog.exec()

    # ------------------------------------------------------------------
    # Install / update click handler
    # ------------------------------------------------------------------

    def on_update_clicked(self):
        btn = self.sender()
        if not btn:
            return

        plugin_name = btn.property("plugin_name")
        download_url = btn.property("download_url")
        target_file = btn.property("target_file")
        dependencies = btn.property("dependencies") or []
        optional_dependencies = btn.property("optional_dependencies") or []
        missing_deps = []
        user_confirmed_intent = False
        self._last_install_succeeded = False

        is_installed = bool(target_file and os.path.exists(target_file))

        remote_info = next(
            (e for e in self.remote_data if e.get("name") == plugin_name), None
        )

        # App version compatibility check
        if remote_info:
            supported_ver_str = remote_info.get("supported_moleditpy_version", "")
            app_ver = self.get_app_version()
            if not is_app_version_compatible(app_ver, supported_ver_str):
                action_word = "update" if is_installed else "install"
                ret = QMessageBox.warning(
                    self,
                    "Incompatible Version Warning",
                    f"Warning: '{plugin_name}' requires MoleditPy version "
                    f"'{supported_ver_str}', but you are running version "
                    f"'{app_ver}'.\n\nThis plugin may fail to function correctly.\n\n"
                    f"Do you want to proceed with the {action_word} anyway?",
                    QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                    QMessageBox.StandardButton.No,
                )
                if ret != QMessageBox.StandardButton.Yes:
                    return
                user_confirmed_intent = True

        # Python version compatibility check
        if remote_info:
            supported_py_str = remote_info.get("supported_python_version", "")
            py_ver = get_python_version()
            if not is_app_version_compatible(py_ver, supported_py_str):
                action_word = "update" if is_installed else "install"
                ret = QMessageBox.warning(
                    self,
                    "Incompatible Python Version Warning",
                    f"Warning: '{plugin_name}' requires Python version "
                    f"'{supported_py_str}', but you are running Python "
                    f"'{py_ver}'.\n\nThis plugin may fail to function correctly.\n\n"
                    f"Do you want to proceed with the {action_word} anyway?",
                    QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                    QMessageBox.StandardButton.No,
                )
                if ret != QMessageBox.StandardButton.Yes:
                    return
                user_confirmed_intent = True

        # OS compatibility check. Warn only, never block: the registry data is
        # advisory (a user may have the backend working through some route we
        # cannot detect), so the final call stays with the user.
        if remote_info:
            supported_os_list = remote_info.get("supported_os")
            current_os = get_current_os()
            if supported_os_list and not is_os_compatible(
                current_os, supported_os_list
            ):
                action_word = "update" if is_installed else "install"
                ret = QMessageBox.warning(
                    self,
                    "Incompatible OS Warning",
                    f"Warning: '{plugin_name}' supports "
                    f"{format_supported_os(supported_os_list)}, but you are running "
                    f"{current_os}."
                    f"{os_incompatibility_hint(current_os, supported_os_list)}\n\n"
                    f"This plugin may fail to function correctly.\n\n"
                    f"Do you want to proceed with the {action_word} anyway?",
                    QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                    QMessageBox.StandardButton.No,
                )
                if ret != QMessageBox.StandardButton.Yes:
                    return
                user_confirmed_intent = True

        # Dependency check — only for a fresh install. When updating a plugin
        # that is already installed, skip the missing-dependency warning: the
        # user already chose to run this plugin, and an update should not nag
        # about libraries that were just as missing before the update.
        if dependencies and not is_installed:
            missing_deps = [
                d for d in dependencies if not check_dependency_satisfied(d)
            ]
            if missing_deps:
                local_info = next(
                    (
                        p
                        for p in self.main_window.plugin_manager.plugins
                        if p.get("name") == plugin_name
                    ),
                    None,
                )
                description = remote_info.get("description", "") if remote_info else ""
                author = (
                    remote_info.get("author", "Unknown") if remote_info else "Unknown"
                )
                version = (
                    remote_info.get("version", "Unknown") if remote_info else "Unknown"
                )
                if local_info:
                    local_ver = local_info.get("version", "Unknown")
                    version = f"Installed: {local_ver}\nLatest: {version}"

                ret = QMessageBox.question(
                    self,
                    "Missing Dependencies",
                    f"The following dependencies are missing: {', '.join(missing_deps)}.\n\n"
                    f"The plugin may not work without them.\nDo you want to install it anyway?",
                    QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                )
                if ret == QMessageBox.StandardButton.No:
                    supported_version = (
                        remote_info.get("supported_moleditpy_version", "Unknown")
                        if remote_info
                        else "Unknown"
                    )
                    supported_python = (
                        remote_info.get("supported_python_version", "Unknown")
                        if remote_info
                        else "Unknown"
                    )
                    supported_os = (
                        remote_info.get("supported_os") if remote_info else None
                    )
                    dialog = PluginDetailsDialog(
                        self,
                        plugin_name,
                        author,
                        version,
                        description,
                        dependencies,
                        local_info,
                        target_file,
                        supported_version,
                        supported_python,
                        supported_os,
                        optional_dependencies,
                        project_url=_project_page_url(remote_info),
                        plugin_license=remote_info.get("license") if remote_info else None,
                        registry_hidden=_is_registry_hidden(remote_info),
                        migration_target=_migration_target_name(remote_info, self.remote_data),
                    )
                    dialog.exec()
                    return
                user_confirmed_intent = True

        if not download_url:
            QMessageBox.warning(self, "Error", "Cannot update: Missing download URL.")
            return

        is_installed = bool(target_file and os.path.exists(target_file))
        action_verb = "Update" if is_installed else "Install"

        if not user_confirmed_intent and not self._batch_updating:
            ret = QMessageBox.question(
                self,
                f"{action_verb} Plugin",
                f"{action_verb} '{plugin_name}'?\n"
                f"This will download and install the plugin.",
                QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
            )
            if ret != QMessageBox.StandardButton.Yes:
                return

        final_url = _resolve_download_url(download_url)

        if not _is_allowed_download_url(final_url):
            QMessageBox.warning(
                self,
                "Error",
                f"Refusing to download '{plugin_name}': the download URL uses an "
                f"unsupported or unsafe scheme (only http/https are allowed).",
            )
            return

        logging.info(
            "Plugin Installer: %sing %s from: %s", action_verb, plugin_name, final_url
        )

        temp_dir = tempfile.mkdtemp()
        try:
            filename = _download_filename(final_url, target_file)
            download_path = os.path.join(temp_dir, filename)
            dl_label = (
                f"{'Updating' if is_installed else 'Installing'} {plugin_name}..."
            )

            # ---- Download with progress ----
            if self._batch_updating:
                # Batch mode: update the shared dialog label; no own dialog created,
                # so the batch dialog's range (0..N plugins) is never touched.
                batch_prog = self._batch_progress

                def _batch_cb(recv, total):
                    if batch_prog is None or batch_prog.wasCanceled():
                        return False
                    kb = recv // 1024
                    suffix = f" / {total // 1024} KB" if total else " KB"
                    batch_prog.setLabelText(
                        f"Downloading {plugin_name}...\n{kb}{suffix}"
                    )
                    QApplication.processEvents()
                    return not batch_prog.wasCanceled()

                ok = self._download_chunked(final_url, download_path, _batch_cb)
            else:
                # Single mode: own QProgressDialog with byte-level progress
                prog = QProgressDialog(dl_label, "Cancel", 0, 0, self)
                prog.setWindowTitle("Downloading")
                prog.setWindowModality(Qt.WindowModality.WindowModal)
                prog.setMinimumDuration(0)
                prog.setValue(0)
                QApplication.processEvents()

                def _single_cb(recv, total):
                    if total > 0:
                        prog.setRange(0, total)
                        prog.setValue(recv)
                    kb = recv // 1024
                    suffix = f" / {total // 1024} KB" if total else " KB"
                    prog.setLabelText(f"{dl_label}\n{kb}{suffix}")
                    QApplication.processEvents()
                    return not prog.wasCanceled()

                ok = self._download_chunked(final_url, download_path, _single_cb)
                prog.close()

            if not ok:
                return  # Cancelled or network error (already shown to user)

            QApplication.processEvents()

            # ---- SHA256 verification ----
            remote_sha256 = remote_info.get("sha256") if remote_info else None

            if not remote_sha256:
                ret = QMessageBox.warning(
                    self,
                    "Security Warning",
                    f"SHA256 checksum is not available for '{plugin_name}'.\n\n"
                    f"The plugin file's integrity cannot be verified.\n\n"
                    f"Do you want to proceed anyway?",
                    QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                    QMessageBox.StandardButton.No,
                )
                if ret != QMessageBox.StandardButton.Yes:
                    return
            else:
                calculated_sha256 = self.calculate_sha256(download_path)
                QApplication.processEvents()
                if calculated_sha256 != remote_sha256:
                    detail_msg = (
                        f"SHA256 Checksum Mismatch for '{plugin_name}'!\n\n"
                        f"Expected: {remote_sha256}\n"
                        f"Calculated: {calculated_sha256}\n\n"
                        f"This could indicate:\n"
                        f"• The file was corrupted during download\n"
                        f"• The file has been tampered with\n"
                        f"• The plugin registry data is outdated\n\n"
                        f"Installation has been stopped for your safety.\n\n"
                        f"Please report this issue to the plugin author or visit:\n"
                        f"https://github.com/HiroYokoyama/moleditpy-plugins/issues"
                    )
                    QMessageBox.critical(self, "Security Error", detail_msg)
                    return

            # ---- Install / update ----
            try:
                _install_download(
                    download_path,
                    filename,
                    target_file,
                    temp_dir,
                    self.main_window.plugin_manager.install_plugin,
                    overwrite_folder=self._overwrite_folder_plugin,
                    pump=QApplication.processEvents,
                )

                verb_past = "updated" if is_installed else "installed"
                self._last_install_succeeded = True

                # Record installed plugin for immediate table display.
                # discover_plugins / _refresh_plugin_menus run once in closeEvent.
                installed_ver = (
                    remote_info.get("version", "Unknown") if remote_info else "Unknown"
                )
                installed_author = (
                    remote_info.get("author", "Unknown") if remote_info else "Unknown"
                )
                self._pending_installs[plugin_name] = {
                    "name": plugin_name,
                    "version": installed_ver,
                    "filepath": target_file or "",
                    "author": installed_author,
                }
                self._needs_plugin_reload = True

                if missing_deps:
                    QMessageBox.warning(
                        self,
                        "Installation Complete (Dependencies Missing)",
                        f"Successfully {verb_past} '{plugin_name}'.\n\n"
                        f"However, you must install the missing dependencies for it "
                        f"to work.\n\nOpening details window...",
                    )
                    local_info = next(
                        (
                            p
                            for p in self.main_window.plugin_manager.plugins
                            if p.get("name") == plugin_name
                        ),
                        None,
                    )
                    description = (
                        remote_info.get("description", "") if remote_info else ""
                    )
                    author = (
                        remote_info.get("author", "Unknown")
                        if remote_info
                        else "Unknown"
                    )
                    version = (
                        remote_info.get("version", "Unknown")
                        if remote_info
                        else "Unknown"
                    )
                    supported_version = (
                        remote_info.get("supported_moleditpy_version", "Unknown")
                        if remote_info
                        else "Unknown"
                    )
                    supported_python = (
                        remote_info.get("supported_python_version", "Unknown")
                        if remote_info
                        else "Unknown"
                    )
                    supported_os = (
                        remote_info.get("supported_os") if remote_info else None
                    )
                    dialog = PluginDetailsDialog(
                        self,
                        plugin_name,
                        author,
                        version,
                        description,
                        dependencies,
                        local_info,
                        target_file,
                        supported_version,
                        supported_python,
                        supported_os,
                        optional_dependencies,
                        project_url=_project_page_url(remote_info),
                        plugin_license=remote_info.get("license") if remote_info else None,
                        registry_hidden=_is_registry_hidden(remote_info),
                        migration_target=_migration_target_name(remote_info, self.remote_data),
                    )
                    dialog.exec()
                elif not self._batch_updating:
                    QMessageBox.information(
                        self,
                        "Success",
                        f"Successfully {verb_past} '{plugin_name}'.",
                    )

                if not self._batch_updating:
                    self.populate_table()

            except Exception as e:
                logging.exception(
                    "Plugin Installer: installation error for %s: %s", plugin_name, e
                )
                QMessageBox.warning(
                    self,
                    "Installation Error",
                    f"Failed to install plugin:\n{e}",
                )

        finally:
            if os.path.exists(temp_dir):
                shutil.rmtree(temp_dir, ignore_errors=True)

    # ------------------------------------------------------------------
    # Close
    # ------------------------------------------------------------------

    def on_close_clicked(self):
        self.close()

    def _on_finished(self, _result: int) -> None:
        """Runs after the dialog closes regardless of how it was closed."""
        if not (
            self._needs_plugin_reload
            and self.main_window
            and hasattr(self.main_window, "plugin_manager")
        ):
            return

        try:
            self.main_window.plugin_manager.discover_plugins(self.main_window)
            _refresh_plugin_menus(self.main_window)
        except Exception as e:
            logging.warning("Plugin Installer: reload on close failed: %s", e)
        finally:
            self._pending_installs.clear()
            self._needs_plugin_reload = False

        for widget in QApplication.topLevelWidgets():
            if type(widget).__name__ == "PluginManagerWindow":
                if hasattr(widget, "refresh_plugin_list"):
                    try:
                        widget.refresh_plugin_list()
                    except (RuntimeError, AttributeError) as e:
                        logging.warning(
                            "Plugin Installer: failed to sync PluginManagerWindow: %s",
                            e,
                        )

    def _stop_fetch_worker(self):
        """Stop any in-flight fetch thread and stop it talking to this window.

        Called from done(), which every way out of a QDialog reaches: Esc and
        the Close button go through reject() -> done() and raise no
        QCloseEvent, so doing this in closeEvent alone left the thread running
        and still connected, free to emit `done` into a window that had gone.
        """
        if self._fetch_worker and self._fetch_worker.isRunning():
            try:
                self._fetch_worker.done.disconnect()
            except (RuntimeError, AttributeError, TypeError):
                pass
            self._fetch_worker.quit()
            if not self._fetch_worker.wait(500):
                if not getattr(self, '_fetch_close_connected', False):
                    self._fetch_worker.finished.connect(self._complete_pending_close)
                    self._fetch_close_connected = True
                return False
        return True

    def _complete_pending_close(self):
        self._fetch_worker = None
        self._fetch_close_connected = False
        result = getattr(self, '_pending_close_result', None)
        self._pending_close_result = None
        if result is not None:
            self.done(result)

    def done(self, result: int):
        if not self._stop_fetch_worker():
            self._pending_close_result = result
            return
        super().done(result)

    def closeEvent(self, event):
        # QDialog's own closeEvent calls reject() only while the dialog is
        # visible, so done() does not cover a window closed before it is shown.
        if not self._stop_fetch_worker():
            self._pending_close_result = QDialog.DialogCode.Rejected
            event.ignore()
            return
        super().closeEvent(event)

    def copy_upgrade_command(self):
        package_name = self._get_package_name()
        cmd = f"pip install --upgrade {package_name}"
        QApplication.clipboard().setText(cmd)
        QMessageBox.information(
            self,
            "Upgrade Command",
            f"Command copied to clipboard:\n\n{cmd}\n\n"
            f"Please close MoleditPy and run this command in your terminal.",
        )


# ---------------------------------------------------------------------------
# Command line: moleditpy -r plugin_installer COMMAND ...  (MoleditPy 5.3.2+)
# ---------------------------------------------------------------------------

EXIT_OK = 0
EXIT_FAILED = 1
EXIT_USAGE = 2
EXIT_UNAVAILABLE = 3


class _CliError(Exception):
    """Stops a command; ``code`` becomes the exit status."""

    def __init__(self, message, code=EXIT_USAGE):
        super().__init__(message)
        self.code = code


def _installed_plugin_infos():
    """Installed plugins as the dialog's ``local_info`` dicts, keyed by name.

    Read from the plugin folder without importing any plugin, the way
    ``moleditpy --list-plugins`` does.
    """
    try:
        from moleditpy.plugins.plugin_runner import installed_plugins
    except ImportError as e:
        raise _CliError(
            "The command line needs MoleditPy 5.3.2 or later "
            f"(moleditpy.plugins.plugin_runner is not available: {e}).",
            EXIT_UNAVAILABLE,
        ) from e

    infos = {}
    for plugin in installed_plugins():
        filepath = (
            os.path.join(plugin.path, "__init__.py") if plugin.package else plugin.path
        )
        infos.setdefault(
            plugin.display_name,
            {
                "name": plugin.display_name,
                "version": plugin.version,
                "filepath": filepath,
                "disabled": not plugin.enabled,
            },
        )
    return infos


def _host_install_plugin(path):
    from moleditpy.plugins.plugin_manager import PluginManager

    return PluginManager().install_plugin(path)


def _collect_rows(registry, installed):
    """Every plugin the dialog would list, in the same order."""
    remote_map = {entry.get("name", ""): entry for entry in registry}
    app_ver = get_app_version()
    rows = []
    for name in sorted(set(remote_map) | set(installed), key=str.lower):
        row = _classify_plugin(
            name, remote_map.get(name), installed.get(name), app_ver, registry
        )
        if row is not None:
            rows.append(row)
    return rows


def _row_id(row):
    remote = row["remote_info"] or {}
    return remote.get("id") or ""


def _find_rows(rows, wanted):
    """Resolve each requested plugin by registry id or by name (any case)."""
    found = []
    for request in wanted:
        key = request.strip().lower()
        matches = [
            r for r in rows if key and key in (r["name"].lower(), _row_id(r).lower())
        ]
        if not matches:
            raise _CliError(
                f"No plugin named '{request}'. "
                "'list --all' shows the names and ids that can be used."
            )
        for row in matches:
            if row not in found:
                found.append(row)
    return found


def _incompatibility(row):
    """Why a plugin does not suit this MoleditPy/Python/OS, or ""."""
    if row["is_compatible"]:
        return ""
    reasons = []
    if row["supported_ver_str"] and not is_app_version_compatible(
        get_app_version(), row["supported_ver_str"]
    ):
        reasons.append(
            f"MoleditPy {row['supported_ver_str']} (running {get_app_version()})"
        )
    if not row["py_compatible"] and row["supported_py_str"]:
        reasons.append(
            f"Python {row['supported_py_str']} (running {get_python_version()})"
        )
    if not row["os_compatible"] and row["supported_os_list"]:
        reasons.append(
            f"OS {format_supported_os(row['supported_os_list'])} "
            f"(running {get_current_os()})"
        )
    return "requires " + "; ".join(reasons) if reasons else "incompatible"


def _print_table(rows, out):
    if not rows:
        print("No plugins to show.", file=out)
        return
    headers = ("Name", "Id", "Installed", "Latest", "Status")
    data = [
        (r["name"], _row_id(r), str(r["local_ver"]), str(r["remote_ver"]), r["status_text"])
        for r in rows
    ]
    widths = [max(len(h), *(len(d[i]) for d in data)) for i, h in enumerate(headers)]
    line = "  ".join(f"{{:<{w}}}" for w in widths)
    print(line.format(*headers).rstrip(), file=out)
    print(line.format(*("-" * w for w in widths)).rstrip(), file=out)
    for d in data:
        print(line.format(*d).rstrip(), file=out)


def _row_json(row):
    return {
        "name": row["name"],
        "id": _row_id(row) or None,
        "installed_version": row["local_ver"] if row["is_installed"] else None,
        "latest_version": None
        if row["remote_ver"] == "Unknown"
        else row["remote_ver"],
        "status": row["status"],
        "disabled": row["is_disabled"],
        "compatible": row["is_compatible"],
        "path": row["local_info"].get("filepath") if row["local_info"] else None,
    }


def _load_registry():
    registry = _fetch_registry()
    if not registry:
        raise _CliError(
            f"Could not fetch the plugin registry from {REMOTE_JSON_URL}.",
            EXIT_UNAVAILABLE,
        )
    return [entry for entry in registry if isinstance(entry, dict)]


def _cmd_list(args, out, err):
    installed = _installed_plugin_infos()
    registry = _load_registry()
    rows = _collect_rows(registry, installed)
    if not args.all:
        rows = [r for r in rows if r["is_installed"]]
    if args.json:
        json.dump([_row_json(r) for r in rows], out, indent=2)
        print(file=out)
    else:
        _print_table(rows, out)
    return EXIT_OK


def _cmd_check(args, out, err):
    installed = _installed_plugin_infos()
    registry = _load_registry()
    rows = [r for r in _collect_rows(registry, installed) if r["is_installed"]]
    updates = [r for r in rows if r["status"] == "Update Available"]
    stale = [r for r in rows if r["is_stale"]]

    app_ver = get_app_version()
    package = get_package_name()
    latest_app = _fetch_pypi_version(package)
    app_update = latest_app != "Unknown" and compare_versions(latest_app, app_ver) > 0

    if args.json:
        json.dump(
            {
                "app": {
                    "package": package,
                    "installed_version": app_ver,
                    "latest_version": None if latest_app == "Unknown" else latest_app,
                    "update_available": app_update,
                },
                "updates": [_row_json(r) for r in updates],
                "stale": [_row_json(r) for r in stale],
            },
            out,
            indent=2,
        )
        print(file=out)
    else:
        if app_update:
            print(
                f"MoleditPy {latest_app} is available (running {app_ver}): "
                f"pip install --upgrade {package}",
                file=out,
            )
        elif latest_app == "Unknown":
            print(f"MoleditPy {app_ver} (could not check PyPI)", file=out)
        else:
            print(f"MoleditPy {app_ver} is up to date.", file=out)
        if updates:
            print(
                f"{len(updates)} plugin update(s) available:",
                file=out,
            )
            _print_table(updates, out)
            print(
                "\nRun 'moleditpy -r plugin_installer update --all' to install them.",
                file=out,
            )
        else:
            print("All installed plugins are up to date.", file=out)
        for row in stale:
            note = f"{row['name']} is no longer offered by the registry"
            if row["migration_target"]:
                note += f"; it has moved to {row['migration_target']}"
            print(note + ".", file=out)

    if args.exit_code and (updates or app_update):
        return EXIT_FAILED
    return EXIT_OK


def _confirm(prompt, args, out):
    if args.yes:
        return True
    stdin = sys.stdin
    if stdin is None or not stdin.isatty():
        raise _CliError(
            "Not asking for confirmation without a terminal; pass --yes to proceed."
        )
    print(prompt + " [y/N] ", end="", file=out, flush=True)
    try:
        answer = stdin.readline()
    except (OSError, KeyboardInterrupt):
        return False
    return answer.strip().lower() in ("y", "yes")


def _install_row(row, args, out, err):
    """Download, verify and install one plugin; True on success."""
    name = row["name"]
    remote_info = row["remote_info"] or {}
    download_url = remote_info.get("downloadUrl")
    if not download_url:
        print(f"{name}: the registry has no download URL.", file=err)
        return False

    final_url = _resolve_download_url(download_url)
    if not _is_allowed_download_url(final_url):
        print(
            f"{name}: refusing to download from an unsupported or unsafe URL "
            "(only http/https are allowed).",
            file=err,
        )
        return False

    expected_sha256 = remote_info.get("sha256")
    if not expected_sha256 and not args.allow_unverified:
        print(
            f"{name}: the registry has no SHA256 checksum, so the download "
            "cannot be verified. Pass --allow-unverified to install it anyway.",
            file=err,
        )
        return False

    target_file = row["target_file"]
    temp_dir = tempfile.mkdtemp()
    try:
        filename = _download_filename(final_url, target_file)
        download_path = os.path.join(temp_dir, filename)
        try:
            _download_file(final_url, download_path)
        except DownloadError as e:
            print(f"{name}: {e}", file=err)
            return False

        if expected_sha256:
            actual = _sha256_file(download_path)
            if actual != expected_sha256:
                print(
                    f"{name}: SHA256 checksum mismatch; installation stopped.\n"
                    f"  expected: {expected_sha256}\n  received: {actual}\n"
                    "Please report this at "
                    "https://github.com/HiroYokoyama/moleditpy-plugins/issues",
                    file=err,
                )
                return False

        try:
            _install_download(
                download_path, filename, target_file, temp_dir, _host_install_plugin
            )
        except Exception as e:
            logging.exception("Plugin Installer: installation error for %s", name)
            print(f"{name}: installation failed: {e}", file=err)
            return False
    finally:
        shutil.rmtree(temp_dir, ignore_errors=True)

    verb = "updated" if row["is_installed"] else "installed"
    print(f"{name}: {verb} to {row['remote_ver']}.", file=out)
    return True


def _missing_dependency_note(row):
    deps = (row["remote_info"] or {}).get("dependencies") or []
    missing = [d for d in deps if not check_dependency_satisfied(d)]
    if not missing:
        return ""
    quoted = [q for q in (sanitize_and_quote_dependency(d) for d in missing) if q]
    note = f"  missing dependencies: {', '.join(missing)}"
    if quoted:
        note += f"\n  install them with: pip install {' '.join(quoted)}"
    return note


def _run_installs(rows, args, out, err, action):
    """Shared tail of update/install: filter, confirm, install, report."""
    selected = []
    for row in rows:
        reason = _incompatibility(row)
        if reason and not args.force:
            print(f"{row['name']}: skipped, {reason} (use --force to {action} anyway).", file=err)
            continue
        selected.append(row)

    if not selected:
        return EXIT_FAILED if rows else EXIT_OK

    print(f"Plugins to {action}:", file=out)
    for row in selected:
        current = row["local_ver"] if row["is_installed"] else "not installed"
        print(f"  {row['name']}  {current} -> {row['remote_ver']}", file=out)
        if not row["is_installed"]:
            note = _missing_dependency_note(row)
            if note:
                print(note, file=out)

    if args.dry_run:
        print("Dry run: nothing was changed.", file=out)
        return EXIT_OK
    if not _confirm("Proceed?", args, out):
        print("Cancelled.", file=out)
        return EXIT_FAILED

    failed = [row for row in selected if not _install_row(row, args, out, err)]
    done = len(selected) - len(failed)
    if done:
        print(
            "Restart MoleditPy if it is running to load the new plugin code.",
            file=out,
        )
    if failed or len(selected) < len(rows):
        return EXIT_FAILED
    return EXIT_OK


def _cmd_update(args, out, err):
    if not args.plugins and not args.all:
        raise _CliError("Name the plugins to update, or pass --all.")
    if args.plugins and args.all:
        raise _CliError("Pass plugin names or --all, not both.")

    rows = _collect_rows(_load_registry(), _installed_plugin_infos())

    if args.all:
        targets = [
            r for r in rows if r["is_installed"] and r["status"] == "Update Available"
        ]
        if not targets:
            print("All installed plugins are up to date.", file=out)
            return EXIT_OK
        return _run_installs(targets, args, out, err, "update")

    targets = []
    for row in _find_rows(rows, args.plugins):
        if not row["is_installed"]:
            raise _CliError(
                f"{row['name']} is not installed; use 'install' to add it."
            )
        if not (row["remote_info"] or {}).get("downloadUrl"):
            print(f"{row['name']}: not in the registry, nothing to update.", file=err)
            continue
        if row["status"] != "Update Available" and not args.reinstall:
            print(
                f"{row['name']}: {row['status_text'].lower()} ({row['local_ver']}); "
                "pass --reinstall to install it again.",
                file=out,
            )
            continue
        targets.append(row)
    if not targets:
        return EXIT_OK
    return _run_installs(targets, args, out, err, "update")


def _cmd_install(args, out, err):
    rows = _collect_rows(_load_registry(), _installed_plugin_infos())
    targets = []
    for row in _find_rows(rows, args.plugins):
        if row["is_installed"]:
            print(
                f"{row['name']} is already installed ({row['local_ver']}); "
                "use 'update' to change it.",
                file=out,
            )
            continue
        targets.append(row)
    if not targets:
        return EXIT_OK
    return _run_installs(targets, args, out, err, "install")


def _build_parser():
    import argparse

    parser = argparse.ArgumentParser(
        prog="moleditpy -r plugin_installer",
        description="List, check, update and install MoleditPy plugins "
        "from the official registry, without opening the editor.",
    )
    sub = parser.add_subparsers(dest="command", metavar="COMMAND")

    p_list = sub.add_parser("list", help="list installed plugins and their status")
    p_list.add_argument(
        "--all", action="store_true", help="include plugins that are not installed"
    )
    p_list.add_argument("--json", action="store_true", help="print JSON")
    p_list.set_defaults(func=_cmd_list)

    p_check = sub.add_parser(
        "check", help="report available MoleditPy and plugin updates"
    )
    p_check.add_argument("--json", action="store_true", help="print JSON")
    p_check.add_argument(
        "--exit-code",
        action="store_true",
        help="exit with status 1 when an update is available",
    )
    p_check.set_defaults(func=_cmd_check)

    def add_install_options(p, action):
        p.add_argument(
            "-y", "--yes", action="store_true", help="do not ask for confirmation"
        )
        p.add_argument(
            "--dry-run", action="store_true", help=f"show what would {action}, change nothing"
        )
        p.add_argument(
            "--force",
            action="store_true",
            help=f"{action} even when the plugin requires another "
            "MoleditPy, Python or OS",
        )
        p.add_argument(
            "--allow-unverified",
            action="store_true",
            help="install a download that has no SHA256 checksum in the registry",
        )

    p_update = sub.add_parser("update", help="update installed plugins")
    p_update.add_argument(
        "plugins", nargs="*", metavar="PLUGIN", help="plugin name or registry id"
    )
    p_update.add_argument(
        "--all", action="store_true", help="update every plugin with an update"
    )
    p_update.add_argument(
        "--reinstall",
        action="store_true",
        help="reinstall a named plugin even when it is up to date",
    )
    add_install_options(p_update, "update")
    p_update.set_defaults(func=_cmd_update)

    p_install = sub.add_parser("install", help="install plugins from the registry")
    p_install.add_argument(
        "plugins", nargs="+", metavar="PLUGIN", help="plugin name or registry id"
    )
    add_install_options(p_install, "install")
    p_install.set_defaults(func=_cmd_install)
    return parser


def cli_main(argv=None, out=None, err=None) -> int:
    """Entry point of ``moleditpy -r plugin_installer``; returns the exit status."""
    out = out or sys.stdout
    err = err or sys.stderr
    parser = _build_parser()
    try:
        args = parser.parse_args(argv)
    except SystemExit as e:
        return e.code if isinstance(e.code, int) else EXIT_USAGE
    if not getattr(args, "func", None):
        parser.print_help(out)
        return EXIT_USAGE
    try:
        return args.func(args, out, err)
    except _CliError as e:
        print(f"Error: {e}", file=err)
        return e.code
    except KeyboardInterrupt:
        print("Interrupted.", file=err)
        return EXIT_FAILED


if __name__ == "__main__":
    sys.exit(cli_main(sys.argv[1:]))
