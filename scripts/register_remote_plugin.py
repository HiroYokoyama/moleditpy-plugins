#!/usr/bin/env python3
"""
Register or update a remote plugin in REGISTRY/plugins.json.

This script parses a GitHub Release URL, downloads the corresponding .py or .zip asset,
performs strict validation on the version tag and internal code version constants,
and automatically updates or registers the plugin entry in REGISTRY/plugins.json.

Usage:
    python scripts/register_remote_plugin.py <release_url> [--id <plugin_id>] [--tags <tags>] [--dependencies <dependencies>] [--optional-dependencies <dependencies>] [--visible <true|false>]
"""

import argparse
import datetime
import hashlib
import json
import os
import re
import sys
import tempfile
import urllib.request
import zipfile
from pathlib import Path

from app_dependencies import drop_app_dependencies
from qt_dependency_metadata import normalize_inherited_qt_dependencies
from license_metadata import resolve_license

# Match metadata constants in python files
PLUGIN_NAME_RE = re.compile(r"^\s*PLUGIN_NAME\s*=\s*(['\"])(?P<val>.*?)\1", re.MULTILINE)
PLUGIN_VERSION_RE = re.compile(r"^\s*PLUGIN_VERSION\s*=\s*(['\"])(?P<val>.*?)\1", re.MULTILINE)
PLUGIN_AUTHOR_RE = re.compile(r"^\s*PLUGIN_AUTHOR\s*=\s*(['\"])(?P<val>.*?)\1", re.MULTILINE)
PLUGIN_DESCRIPTION_RE = re.compile(r"^\s*PLUGIN_DESCRIPTION\s*=\s*(['\"])(?P<val>.*?)\1", re.MULTILINE)
PLUGIN_LICENSE_RE = re.compile(r"^\s*PLUGIN_LICENSE\s*=\s*(['\"])(?P<val>.*?)\1", re.MULTILINE)
PLUGIN_TAGS_RE = re.compile(r"^\s*PLUGIN_TAGS\s*=\s*(?P<val>.*?)\s*$", re.MULTILINE)
PLUGIN_DEPENDENCIES_RE = re.compile(r"^\s*PLUGIN_DEPENDENCIES\s*=\s*(?P<val>.*?)\s*$", re.MULTILINE)
PLUGIN_OPTIONAL_DEPENDENCIES_RE = re.compile(r"^\s*PLUGIN_OPTIONAL_DEPENDENCIES\s*=\s*(?P<val>.*?)\s*$", re.MULTILINE)
PLUGIN_SUPPORTED_MOLEDITPY_VERSION_RE = re.compile(r"^\s*PLUGIN_SUPPORTED_MOLEDITPY_VERSION\s*=\s*(['\"])(?P<val>.*?)\1", re.MULTILINE)
PLUGIN_SUPPORTED_PYTHON_VERSION_RE = re.compile(r"^\s*PLUGIN_SUPPORTED_PYTHON_VERSION\s*=\s*(['\"])(?P<val>.*?)\1", re.MULTILINE)
PLUGIN_SUPPORTED_OS_RE = re.compile(r"^\s*PLUGIN_SUPPORTED_OS\s*=\s*(?P<val>.*?)\s*$", re.MULTILINE)

# Applied to visible plugins that do not declare PLUGIN_SUPPORTED_PYTHON_VERSION.
DEFAULT_PYTHON_SPEC = ">=3.10"

# Canonical OS tokens. "WSL" means Windows support exists only through the
# Windows Subsystem for Linux, never natively.
VALID_OS = ("Windows", "macOS", "Linux", "WSL")

# Applied to visible plugins that do not declare PLUGIN_SUPPORTED_OS.
DEFAULT_OS_LIST = ["Windows", "macOS", "Linux", "WSL"]


def split_authors(value: str) -> list[str]:
    """Names in PLUGIN_AUTHOR: the repository owner first, then any co-authors.

    Co-authors are separated by commas; empty parts and surrounding spaces are dropped.
    """
    return [part.strip() for part in str(value).split(",") if part.strip()]


def canonicalize_os_list(items) -> list:
    """Map arbitrary OS spellings onto VALID_OS, dropping unknown tokens."""
    if isinstance(items, str):
        items = [v.strip() for v in items.split(",")]
    lookup = {name.lower(): name for name in VALID_OS}
    result = []
    for item in items or []:
        canonical = lookup.get(str(item).strip().lower())
        if canonical and canonical not in result:
            result.append(canonical)
    return result


def _set_after(entry: dict, anchor_key: str, key: str, value) -> None:
    """Set entry[key], inserting it right after anchor_key when it is new.

    Registry entries are written in a canonical field order, so appending a
    newly introduced key at the end would churn the diff of every entry.
    """
    if key in entry or anchor_key not in entry:
        entry[key] = value
        return
    rebuilt = {}
    for k, v in entry.items():
        rebuilt[k] = v
        if k == anchor_key:
            rebuilt[key] = value
    entry.clear()
    entry.update(rebuilt)


def parse_python_list_or_string(raw_val: str) -> list:
    """Parses a Python representation of a list, tuple, or string into a list of strings."""
    raw_val = raw_val.strip()
    # List or tuple format, e.g. ["a", "b"] or ('a', 'b')
    if (raw_val.startswith("[") and raw_val.endswith("]")) or (raw_val.startswith("(") and raw_val.endswith(")")):
        strings = re.findall(r"['\"](.*?)['\"]", raw_val)
        return [s.strip() for s in strings if s.strip()]
    # Quoted string literal, e.g. "a, b" or 'a, b'
    match = re.match(r"^(['\"])(?P<val>.*?)\1$", raw_val)
    if match:
        val = match.group("val")
        if "," in val:
            return [s.strip() for s in val.split(",") if s.strip()]
        return [val.strip()] if val.strip() else []
    # Raw unquoted comma-separated fallback
    if "," in raw_val:
        return [s.strip() for s in raw_val.split(",") if s.strip()]
    return [raw_val] if raw_val else []

def parse_github_release_url(url: str) -> dict:
    """
    Parses GitHub release asset URL.
    Expected format: https://github.com/{owner}/{repo}/releases/download/{tag}/{filename}
    """
    pattern = r"^https://github\.com/(?P<owner>[^/]+)/(?P<repo>[^/]+)/releases/download/(?P<tag>[^/]+)/(?P<filename>[^/]+)$"
    match = re.match(pattern, url.strip())
    if not match:
        raise ValueError(
            f"Invalid GitHub Release asset URL format: '{url}'.\n"
            f"Expected: https://github.com/{{owner}}/{{repo}}/releases/download/{{tag}}/{{filename}}"
        )
    return match.groupdict()

def parse_version(v_str: str) -> tuple:
    """Parses a version string into a tuple for semantic comparison."""
    v_str = v_str.strip().lstrip('vV')
    parts = []
    for part in v_str.split('.'):
        try:
            parts.append(int(part))
        except ValueError:
            parts.append(part)
    return tuple(parts)

def extract_metadata_from_code_regex(code_text: str) -> dict:
    """Extracts plugin metadata constants from python code using regular expressions."""
    meta = {}
    for key, regex in [
        ("name", PLUGIN_NAME_RE),
        ("version", PLUGIN_VERSION_RE),
        ("author", PLUGIN_AUTHOR_RE),
        ("description", PLUGIN_DESCRIPTION_RE),
        ("license", PLUGIN_LICENSE_RE),
    ]:
        match = regex.search(code_text)
        if match:
            meta[key] = match.group("val").strip()
            
    # Parse tags and dependencies lists/tuples/strings
    for key, regex in [
        ("tags", PLUGIN_TAGS_RE),
        ("dependencies", PLUGIN_DEPENDENCIES_RE),
        ("optional_dependencies", PLUGIN_OPTIONAL_DEPENDENCIES_RE),
    ]:
        match = regex.search(code_text)
        if match:
            meta[key] = parse_python_list_or_string(match.group("val"))
            
    match_supported = PLUGIN_SUPPORTED_MOLEDITPY_VERSION_RE.search(code_text)
    if match_supported:
        meta["supported_moleditpy_version"] = match_supported.group("val").strip()

    match_supported_py = PLUGIN_SUPPORTED_PYTHON_VERSION_RE.search(code_text)
    if match_supported_py:
        meta["supported_python_version"] = match_supported_py.group("val").strip()

    match_supported_os = PLUGIN_SUPPORTED_OS_RE.search(code_text)
    if match_supported_os:
        parsed_os = canonicalize_os_list(parse_python_list_or_string(match_supported_os.group("val")))
        if parsed_os:
            meta["supported_os"] = parsed_os

    return meta

def extract_metadata_from_code(code_text: str) -> dict:
    """Extracts plugin metadata constants from python code using AST (falling back to regex)."""
    meta = {}
    try:
        import ast
        import textwrap
        dedented_code = textwrap.dedent(code_text)
        tree = ast.parse(dedented_code)
        for node in ast.walk(tree):
            if isinstance(node, ast.Assign):
                for target in node.targets:
                    if isinstance(target, ast.Name) and target.id in [
                        "PLUGIN_NAME", "PLUGIN_VERSION", "PLUGIN_AUTHOR", "PLUGIN_DESCRIPTION", "PLUGIN_TAGS", "PLUGIN_DEPENDENCIES", "PLUGIN_OPTIONAL_DEPENDENCIES", "PLUGIN_SUPPORTED_MOLEDITPY_VERSION", "PLUGIN_SUPPORTED_PYTHON_VERSION", "PLUGIN_SUPPORTED_OS", "PLUGIN_LICENSE"
                    ]:
                        try:
                            val = ast.literal_eval(node.value)
                            if target.id == "PLUGIN_NAME":
                                meta["name"] = str(val).strip()
                            elif target.id == "PLUGIN_VERSION":
                                meta["version"] = str(val).strip()
                            elif target.id == "PLUGIN_AUTHOR":
                                meta["author"] = str(val).strip()
                            elif target.id == "PLUGIN_DESCRIPTION":
                                meta["description"] = str(val).strip()
                            elif target.id == "PLUGIN_LICENSE":
                                if node in tree.body:
                                    meta["license"] = val
                            elif target.id == "PLUGIN_SUPPORTED_MOLEDITPY_VERSION":
                                meta["supported_moleditpy_version"] = str(val).strip()
                            elif target.id == "PLUGIN_SUPPORTED_PYTHON_VERSION":
                                meta["supported_python_version"] = str(val).strip()
                            elif target.id == "PLUGIN_SUPPORTED_OS":
                                parsed_os = canonicalize_os_list(val)
                                if parsed_os:
                                    meta["supported_os"] = parsed_os
                            elif target.id == "PLUGIN_TAGS":
                                if isinstance(val, (list, tuple)):
                                    meta["tags"] = [str(x).strip() for x in val if x]
                                elif isinstance(val, str):
                                    meta["tags"] = [x.strip() for x in val.split(",") if x.strip()]
                                else:
                                    meta["tags"] = [str(val).strip()]
                            elif target.id in ("PLUGIN_DEPENDENCIES", "PLUGIN_OPTIONAL_DEPENDENCIES"):
                                dep_key = "dependencies" if target.id == "PLUGIN_DEPENDENCIES" else "optional_dependencies"
                                if isinstance(val, (list, tuple)):
                                    meta[dep_key] = [str(x).strip() for x in val if x]
                                elif isinstance(val, str):
                                    meta[dep_key] = [x.strip() for x in val.split(",") if x.strip()]
                                else:
                                    meta[dep_key] = [str(val).strip()]
                        except Exception as e:
                            print(f"Warning: Failed to evaluate constant {target.id}: {e}")
        # Validate we got at least some fields before returning, otherwise fallback
        if "name" in meta or "version" in meta:
            return meta
    except Exception as e:
        print(f"Warning: AST parse failed, falling back to regex: {e}")
        
    return extract_metadata_from_code_regex(code_text)

def extract_metadata_from_file(file_path: Path) -> dict:
    """Extracts metadata from a .py or .zip file."""
    suffix = file_path.suffix.lower()
    
    if suffix == ".py":
        try:
            content = file_path.read_text(encoding="utf-8", errors="ignore")
            return extract_metadata_from_code(content)
        except Exception as e:
            raise ValueError(f"Failed to read python source file metadata: {e}")
            
    elif suffix == ".zip":
        try:
            with zipfile.ZipFile(file_path, 'r') as z:
                # Find all .py files inside zip
                py_files = [name for name in z.namelist() if name.endswith(".py")]
                
                # Check for __init__.py files first
                init_files = [name for name in py_files if name.endswith("__init__.py")]
                search_order = init_files + [name for name in py_files if not name.endswith("__init__.py")]
                
                for py_file in search_order:
                    with z.open(py_file) as f:
                        content = f.read().decode("utf-8", errors="ignore")
                        meta = extract_metadata_from_code(content)
                        if "version" in meta:
                            print(f"Extracted metadata from {py_file} inside zip.")
                            return meta
        except Exception as e:
            raise ValueError(f"Failed to read metadata from zip package: {e}")
            
    raise ValueError(f"Unsupported file format '{suffix}'. Only .py and .zip are supported.")

def derive_plugin_id(filename: str) -> str:
    """Derives a clean plugin ID from filename, omitting trailing version string."""
    stem = Path(filename).stem.lower().replace("-", "_")
    # Strip trailing version patterns like _0.4.0, _v1.2.3, _2026.09.21, -1.0.0
    stem = re.sub(r"[_.-]v?\d+([_.-]\d+)*$", "", stem)
    return stem

def find_existing_plugin(plugins: list, owner: str, repo: str, filename: str, plugin_id: str = None) -> dict:
    """Searches for an existing plugin entry in registry."""
    if plugin_id:
        for p in plugins:
            if p.get("id") == plugin_id:
                return p

    target_repo = f"github.com/{owner}/{repo}".lower()
    for p in plugins:
        dl_url = p.get("downloadUrl", "")
        if dl_url.startswith("http") and target_repo in dl_url.lower():
            # Match the file name or file name stem (excluding version tags in zip names if necessary)
            existing_filename = dl_url.split("/")[-1]
            existing_stem = Path(existing_filename).stem
            new_stem = Path(filename).stem
            if existing_filename == filename or existing_stem == new_stem:
                return p
                
        project_url = p.get("projectUrl", "").lower().rstrip(".git").rstrip("/")
        target_project = f"https://github.com/{owner}/{repo}".lower().rstrip(".git").rstrip("/")
        if project_url == target_project:
            return p

    derived_id = derive_plugin_id(filename)
    if derived_id:
        for p in plugins:
            if p.get("id") == derived_id:
                return p
            
    return None

def main():
    parser = argparse.ArgumentParser(description="Register or update a remote plugin in the registry.")
    parser.add_argument("release_url", help="GitHub Release file URL")
    parser.add_argument("--id", dest="plugin_id", help="Plugin ID (optional, derived for new plugins if omitted)")
    parser.add_argument("--tags", help="Comma-separated tags, used only when the code declares no PLUGIN_TAGS.")
    parser.add_argument("--license", dest="plugin_license", help="License SPDX identifier/expression, used when PLUGIN_LICENSE is absent")
    parser.add_argument("--dependencies", help="Comma-separated dependencies for new plugins")
    parser.add_argument("--optional-dependencies", dest="optional_dependencies", help="Comma-separated optional dependencies (packages that unlock extra features but are not needed to run the plugin)")
    parser.add_argument("--visible", default=None, help="Set visibility of the plugin (new plugins default to true; for an existing plugin the current value is kept unless this is passed)")
    parser.add_argument("--dry-run", action="store_true", help="Perform checks and downloads but do not write to the registry")
    parser.add_argument("--expected-sha256", dest="expected_sha256", help="Expected SHA-256 hash (Required for non-HiroYokoyama plugins)")
    parser.add_argument("--date", help="Override registration date (YYYY-MM-DD, optional)")
    parser.add_argument("--supported-version", dest="supported_version", help="Supported MoleditPy version (e.g., 3.*). Required for visible plugins.")
    parser.add_argument("--supported-python", dest="supported_python", help=f"Supported Python version spec (e.g., '>=3.10' or '>=3.10, <3.15'). Optional; visible plugins default to '{DEFAULT_PYTHON_SPEC}'.")
    parser.add_argument("--allow-same-version", action="store_true", dest="allow_same_version", help="Allow re-registering with the same version (bypasses same-version error)")
    
    args = parser.parse_args()
    
    # 1. Parse and validate GitHub Release URL
    try:
        url_info = parse_github_release_url(args.release_url)
    except ValueError as e:
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(1)
        
    owner = url_info["owner"]
    repo = url_info["repo"]
    tag = url_info["tag"]
    filename = url_info["filename"]
    
    print("GitHub Release Details:")
    print(f"  Owner:    {owner}")
    print(f"  Repo:     {repo}")
    print(f"  Tag:      {tag}")
    print(f"  Filename: {filename}")
    if args.dry_run:
        print("  Running in DRY-RUN mode.")
    
    # Validate tag format (X.X.X or vX.X.X)
    tag_match = re.match(r"^v?(?P<ver>\d+\.\d+\.\d+)$", tag)
    if not tag_match:
        print(f"Error: Release tag '{tag}' does not match expected format (X.X.X or vX.X.X).", file=sys.stderr)
        sys.exit(1)
    tag_version = tag_match.group("ver")
    print(f"  Semantic Tag Version: {tag_version}")
    
    # 2. Locate registry file
    repo_root = Path(__file__).resolve().parents[1]
    registry_path = repo_root / "REGISTRY" / "plugins.json"
    if not registry_path.exists():
        print(f"Error: Registry file not found at '{registry_path}'", file=sys.stderr)
        sys.exit(1)
        
    with open(registry_path, "r", encoding="utf-8-sig") as f:
        plugins = json.load(f)
        
    # 3. Detect Mode (Update vs Add)
    existing_entry = find_existing_plugin(plugins, owner, repo, filename, args.plugin_id)
    mode = "UPDATE" if existing_entry else "ADD"
    print(f"Detected execution mode: {mode}")
    
    # If adding, validate plugin ID uniqueness
    plugin_id = args.plugin_id
    if mode == "ADD":
        if not plugin_id:
            # Derive ID from filename (excluding extension and version suffix, converted to lowercase, dashes to underscores)
            plugin_id = derive_plugin_id(filename)
            print(f"Derived plugin ID from filename: '{plugin_id}'")
            
        # Ensure unique ID
        for p in plugins:
            if p.get("id") == plugin_id:
                print(f"Error: Plugin ID '{plugin_id}' already exists in registry.", file=sys.stderr)
                sys.exit(1)
    else:
        plugin_id = existing_entry["id"]
        print(f"Matching existing entry: ID='{plugin_id}', Name='{existing_entry['name']}'")
        
    # 4. Download Release Asset
    print(f"Downloading release asset from '{args.release_url}'...")
    try:
        with urllib.request.urlopen(args.release_url) as response:
            asset_data = response.read()
    except Exception as e:
        print(f"Error downloading asset: {e}", file=sys.stderr)
        sys.exit(1)
        
    sha256_hash = hashlib.sha256(asset_data).hexdigest()
    print(f"Downloaded successfully. SHA-256: {sha256_hash}")
    
    # Security Validation for non-HiroYokoyama repositories
    is_hiroyokoyama = owner.lower() == "hiroyokoyama"
    if not is_hiroyokoyama:
        if not args.expected_sha256:
            print(
                "Error: Security Violation: A manual --expected-sha256 hash is required for "
                f"plugins registered from non-HiroYokoyama repositories ('{owner}').",
                file=sys.stderr
            )
            sys.exit(1)
            
    if args.expected_sha256:
        clean_expected = args.expected_sha256.strip().lower()
        if clean_expected != sha256_hash:
            print(
                f"Error: Security Verification Failed: The provided expected SHA-256 ('{clean_expected}') "
                f"does not match the actual calculated SHA-256 of the downloaded asset ('{sha256_hash}').",
                file=sys.stderr
            )
            sys.exit(1)
        print("  Security Verification Passed: Manual SHA-256 match confirmed.")
    elif is_hiroyokoyama:
        print("  Bypassing manual SHA-256 confirmation for owner HiroYokoyama.")
    
    # Save to temp file to read metadata
    with tempfile.TemporaryDirectory() as temp_dir:
        temp_file_path = Path(temp_dir) / filename
        temp_file_path.write_bytes(asset_data)
        
        # 5. Extract and Validate Metadata
        try:
            meta = extract_metadata_from_file(temp_file_path)
        except ValueError as e:
            print(f"Error validating downloaded asset: {e}", file=sys.stderr)
            sys.exit(1)
            
    code_version = meta.get("version")
    if not code_version:
        print("Error: Strict Validation Failed: PLUGIN_VERSION constant is missing from the plugin source code.", file=sys.stderr)
        sys.exit(1)
        
    code_author = meta.get("author")
    if not code_author:
        print("Error: Strict Validation Failed: PLUGIN_AUTHOR constant is missing from the plugin source code.", file=sys.stderr)
        sys.exit(1)
        
    # PLUGIN_AUTHOR may list co-authors after the owner, comma-separated.
    authors = split_authors(code_author)
    if not authors or authors[0].lower() != owner.lower():
        print(
            f"Error: Strict Consistency Failed: the first name in PLUGIN_AUTHOR ('{code_author}') "
            f"must match the GitHub username from the Release URL ('{owner}').",
            file=sys.stderr
        )
        sys.exit(1)
        
    # Verify version matches tag
    normalized_code_version = code_version.strip().lstrip('vV')
    if normalized_code_version != tag_version:
        print(
            f"Error: Strict Consistency Failed: Version in code ('{code_version}') "
            f"does not match tag version in Release URL ('{tag}')",
            file=sys.stderr
        )
        sys.exit(1)
        
    print("Metadata extracted successfully:")
    print(f"  Name:        {meta.get('name')}")
    print(f"  Version:     {code_version}")
    print(f"  Author:      {meta.get('author')}")
    print(f"  Description: {meta.get('description')}")
    if meta.get("supported_moleditpy_version"):
        print(f"  Supported MoleditPy: {meta.get('supported_moleditpy_version')}")
    
    # 6. Apply Registry updates
    if args.date:
        try:
            datetime.date.fromisoformat(args.date)
            today_str = args.date
        except ValueError:
            print(f"Error: Invalid date format '{args.date}'. Expected YYYY-MM-DD.", file=sys.stderr)
            sys.exit(1)
            return
    else:
        today_str = datetime.date.today().isoformat()
    
    if mode == "UPDATE":
        # Check that version increases
        old_version = existing_entry.get("version", "0.0.0")
        try:
            new_v = parse_version(normalized_code_version)
            old_v = parse_version(old_version)
            if new_v < old_v:
                print(
                    f"Error: Version Check Failed: New version '{code_version}' "
                    f"is less than existing version '{old_version}' in registry.",
                    file=sys.stderr
                )
                sys.exit(1)
            elif new_v == old_v:
                if args.allow_same_version:
                    print(
                        f"Warning: New version '{code_version}' equals existing version '{old_version}' in registry. Proceeding anyway (--allow-same-version)."
                    )
                elif args.dry_run:
                    print(
                        f"Warning: [Dry Run] New version '{code_version}' is equal to existing version '{old_version}' in registry."
                    )
                else:
                    print(
                        f"Error: Version Check Failed: New version '{code_version}' "
                        f"is not greater than existing version '{old_version}' in registry.",
                        file=sys.stderr
                    )
                    sys.exit(1)
        except SystemExit:
            raise
        except Exception as e:
            print(f"Warning: Error comparing versions ({e}), defaulting current version to 0.0.0 for safety.")
            old_version = "0.0.0"
            
        # A value the code declares always wins; CLI arguments only fill gaps the
        # code leaves, and the existing registry value is the last fallback.
        supported_ver = meta.get("supported_moleditpy_version") or args.supported_version or existing_entry.get("supported_moleditpy_version")
            
        if supported_ver:
            if "supported_moleditpy_version" in existing_entry:
                existing_entry["supported_moleditpy_version"] = supported_ver
            else:
                rebuilt_entry = {}
                for k, v in existing_entry.items():
                    rebuilt_entry[k] = v
                    if k == "visible":
                        rebuilt_entry["supported_moleditpy_version"] = supported_ver
                existing_entry.clear()
                existing_entry.update(rebuilt_entry)
        # An explicit --visible is the only way to un-hide (or hide) a plugin that
        # is already in the registry; without it the stored value is kept.
        if args.visible is not None:
            existing_entry["visible"] = args.visible.lower() == "true"

        # Name, description, author and tags follow the code on every version bump, so a
        # release is the one way to change them -- no separate metadata request.
        # --tags only applies when the code declares no PLUGIN_TAGS.
        if meta.get("tags"):
            existing_entry["tags"] = list(meta["tags"])
        elif args.tags is not None:
            existing_entry["tags"] = [tag.strip() for tag in args.tags.split(",") if tag.strip()]
        if meta.get("name"):
            existing_entry["name"] = meta["name"].strip()
        if meta.get("description"):
            existing_entry["description"] = meta["description"].strip()
        # The author line follows the code too (its first name was checked against
        # the repository owner above), so co-authors can be added in a release.
        if meta.get("author"):
            existing_entry["author"] = meta["author"].strip()

        # Dependencies are not curated: they are a fact about the release, and a
        # plugin that gains one had no way to say so before this.
        code_deps = meta.get("dependencies")
        if code_deps is not None:
            existing_entry["dependencies"] = [str(dep).strip() for dep in code_deps if str(dep).strip()]
        elif args.dependencies is not None:
            existing_entry["dependencies"] = [
                dep.strip() for dep in args.dependencies.split(",") if dep.strip()
            ]

        # Same for optional dependencies. The key is only written once a plugin
        # declares one, so entries without any stay byte-identical.
        code_opt_deps = meta.get("optional_dependencies")
        if code_opt_deps is not None:
            optional_deps = [str(dep).strip() for dep in code_opt_deps if str(dep).strip()]
        elif args.optional_dependencies is not None:
            optional_deps = [dep.strip() for dep in args.optional_dependencies.split(",") if dep.strip()]
        else:
            optional_deps = None
        if optional_deps is not None:
            if optional_deps or "optional_dependencies" in existing_entry:
                _set_after(existing_entry, "dependencies", "optional_dependencies", optional_deps)

        supported_py = meta.get("supported_python_version") or args.supported_python or existing_entry.get("supported_python_version")
        if not supported_py and existing_entry.get("visible", True):
            supported_py = DEFAULT_PYTHON_SPEC
        if supported_py:
            existing_entry["supported_python_version"] = supported_py

        # supported_os is mandatory for visible entries, so a plugin turned
        # visible here needs one even though the update path never set it before.
        supported_os = canonicalize_os_list(
            meta.get("supported_os") or existing_entry.get("supported_os") or []
        )
        if not supported_os and existing_entry.get("visible", True):
            supported_os = list(DEFAULT_OS_LIST)
        if supported_os:
            existing_entry["supported_os"] = supported_os

        existing_entry["version"] = normalized_code_version
        existing_entry["downloadUrl"] = args.release_url
        existing_entry["sha256"] = sha256_hash
        existing_entry["lastUpdated"] = today_str
        plugin_name = existing_entry["name"]
        target_entry = existing_entry
        
    else: # mode == "ADD"
        # Validate other required fields are present in the code metadata
        missing = [k for k in ["name", "author", "description"] if not meta.get(k)]
        if missing:
            print(f"Error: Strict Validation Failed: Missing required metadata constants: {', '.join([f'PLUGIN_{k.upper()}' for k in missing])}", file=sys.stderr)
            sys.exit(1)
            
        # Parse inputs, falling back to parsed metadata constants if defined in the script
        tags_list = meta.get("tags")
        if not tags_list and args.tags:
            tags_list = [t.strip() for t in args.tags.split(",")]
        elif not tags_list:
            tags_list = []
            
        deps_list = meta.get("dependencies")
        if not deps_list and args.dependencies:
            deps_list = [d.strip() for d in args.dependencies.split(",")]
        elif not deps_list:
            deps_list = []

        optional_deps_list = meta.get("optional_dependencies")
        if not optional_deps_list and args.optional_dependencies:
            optional_deps_list = [d.strip() for d in args.optional_dependencies.split(",") if d.strip()]
        elif not optional_deps_list:
            optional_deps_list = []

        visible_flag = args.visible is None or args.visible.lower() == "true"
        # Determine supported MoleditPy version (the code constant wins, then the CLI argument)
        supported_ver = meta.get("supported_moleditpy_version") or args.supported_version
        
        if visible_flag and not supported_ver:
            print("Error: Strict Validation Failed: --supported-version or PLUGIN_SUPPORTED_MOLEDITPY_VERSION in code is required for visible plugins.", file=sys.stderr)
            sys.exit(1)
            return
            
        supported_py = meta.get("supported_python_version") or args.supported_python
        if not supported_py and visible_flag:
            supported_py = DEFAULT_PYTHON_SPEC

        supported_os = canonicalize_os_list(meta.get("supported_os") or [])
        if not supported_os and visible_flag:
            supported_os = list(DEFAULT_OS_LIST)

        # Build in the canonical field order used by existing registry entries.
        new_entry = {
            "id": plugin_id,
            "visible": visible_flag,
        }
        if supported_ver:
            new_entry["supported_moleditpy_version"] = supported_ver
        new_entry.update({
            "name": meta["name"],
            "version": normalized_code_version,
            "author": meta["author"],
            "authorUrl": f"https://github.com/{owner}",
            "projectUrl": f"https://github.com/{owner}/{repo}",
            "description": meta["description"],
            "tags": tags_list,
            "dependencies": deps_list,
        })
        if optional_deps_list:
            new_entry["optional_dependencies"] = optional_deps_list
        new_entry.update({
            "downloadUrl": args.release_url,
            "lastUpdated": today_str,
            "sha256": sha256_hash,
            "firstAppeared": today_str
        })
        if supported_py:
            new_entry["supported_python_version"] = supported_py
        if supported_os:
            new_entry["supported_os"] = supported_os
        plugins.append(new_entry)
        plugin_name = meta["name"]
        target_entry = new_entry
        
    target_entry["license"] = resolve_license(
        meta.get("license"), args.plugin_license, target_entry.get("license")
    )
    if meta.get("dependencies") is None:
        normalize_inherited_qt_dependencies(target_entry)
    drop_app_dependencies(plugins)

    if args.dry_run:
        print("[Dry Run] Verification complete. Skipping writing modifications to registry.")
        print("[Dry Run] Proposed registry entry changes:")
        print(json.dumps(target_entry, indent=2, ensure_ascii=False))
    else:
        # Write back to JSON
        # newline="\n": plugins.json is committed LF (.gitattributes: * -text), so
        # letting Windows translate would rewrite all ~2300 lines as CRLF.
        with open(registry_path, "w", encoding="utf-8", newline="\n") as f:
            json.dump(plugins, f, indent=2, ensure_ascii=False)
            f.write("\n")
        print("Successfully saved changes to REGISTRY/plugins.json!")
    
    # 7. Write outputs to GitHub Actions environment if present
    if "GITHUB_OUTPUT" in os.environ:
        with open(os.environ["GITHUB_OUTPUT"], "a") as f:
            f.write(f"plugin_id={plugin_id}\n")
            f.write(f"plugin_name={plugin_name}\n")
            f.write(f"version={normalized_code_version}\n")
            f.write(f"mode={mode}\n")
            
    print("Execution completed successfully.")

if __name__ == "__main__":
    main()
