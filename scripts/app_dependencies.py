"""Leave packages every MoleditPy installation has out of the registry."""

from __future__ import annotations

import re

# The unconditional dependencies of the main application (moleditpy/pyproject.toml).
# "PySide6" is not one of them: the application installs only PySide6-Essentials.
APP_DEPENDENCIES = frozenset(
    {"numpy", "pyside6-essentials", "pyvista", "pyvistaqt", "rdkit"}
)


def is_app_dependency(dependency: str) -> bool:
    """True for a bare application package; a version constraint is information to keep."""
    return re.sub(r"[-_.]+", "-", dependency.strip()).lower() in APP_DEPENDENCIES


def drop_app_dependencies(entries: list[dict]) -> int:
    """Remove application packages from visible entries; returns how many changed."""
    changed = 0
    for entry in entries:
        dependencies = entry.get("dependencies")
        if not entry.get("visible", True) or not dependencies:
            continue
        kept = [dep for dep in dependencies if not is_app_dependency(dep)]
        if kept != dependencies:
            entry["dependencies"] = kept
            changed += 1
    return changed
