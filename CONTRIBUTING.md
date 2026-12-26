# Contributing to MoleditPy Plugins

Thank you for your interest in contributing to the MoleditPy plugin collection! This repository serves as a hub for official and community-developed plugins.

## Starting a New Plugin: Use the Template

The fastest way to start an external plugin is the
**[plugin template repository](https://github.com/HiroYokoyama/moleditpy-plugin-template)** — press *Use this template* on
GitHub and you get a working plugin plus the scaffolding that this repository
expects:

| What it gives you | Why it matters here |
|---|---|
| An example plugin with every `PLUGIN_*` constant already in place | Registration reads these constants; a missing or misspelled one fails validation |
| `initialize(context)`, one menu entry, and the save/load/reset handlers | The shapes described further down this document, already wired |
| Metadata and registration tests | Catches the usual mistakes (wrong version format, duplicate menu entry, writing to a project the user never touched) |
| A host **API compatibility check** (`tests/test_api.py`) | Fails the build if you call a `mw.*` / `context.*` attribute that does not exist, instead of crashing on a user's machine |
| A release workflow triggered by a `v*.*.*` tag | Produces exactly the kind of release asset the registration flow below expects, and refuses a tag that disagrees with `PLUGIN_VERSION` |

Two notes on the template's defaults:

* **CI is off by default.** A freshly copied template should not start failing
  before you have written anything, so the test workflow only runs when you
  dispatch it by hand; uncomment two lines in `.github/workflows/test.yml` to
  enable it on every push.
* **Registration is not automatic for third parties.** The release workflow
  attempts a registry dispatch only when a `REGISTRY_PAT` secret exists, which
  only the registry maintainer can issue. Without it the step is a harmless
  no-op that prints the manual route — the registration issue described below.

Using the template is a recommendation, not a requirement: any repository that
satisfies the requirements below can be registered.

## Plugin Development Requirements

All plugins must follow the standard MoleditPy plugin structure. For detailed API documentation, please refer to the [Plugin Development Manual](https://hiroyokoyama.github.io/python_molecular_editor/docs/PLUGIN_DEVELOPMENT_MANUAL_V5.html).

### Basic Structure
A plugin should define its metadata constants and an `initialize` function:

```python
PLUGIN_NAME = "My Plugin"
PLUGIN_VERSION = "1.0.0"
PLUGIN_AUTHOR = "YourGitHubUsername"                  # Must start with your GitHub username; co-authors may follow: "YourGitHubUsername, CoAuthorUsername"
PLUGIN_LICENSE = "LGPL-3.0-or-later"                  # Your plugin's actual license; SPDX identifier/expression
PLUGIN_DESCRIPTION = "Brief description of what the plugin does."
PLUGIN_SUPPORTED_MOLEDITPY_VERSION = ">=5.0.0, <6.0.0"  # Parsed automatically by script
PLUGIN_SUPPORTED_PYTHON_VERSION = ">=3.10"              # Optional: parsed automatically by script; visible plugins default to ">=3.10" when omitted
PLUGIN_SUPPORTED_OS = ["Windows", "macOS", "Linux", "WSL"]  # Optional: only declare it when the plugin is OS-restricted
PLUGIN_TAGS = ["Visualization", "Utility"]             # Optional: parsed automatically by script
PLUGIN_DEPENDENCIES = ["numpy>=1.20", "rdkit>=2022.03"] # Optional: parsed automatically by script (supports PEP-508 constraints)
PLUGIN_OPTIONAL_DEPENDENCIES = ["matplotlib>=3.5"]     # Optional: extra-feature packages the plugin runs without

def initialize(context):
    # Register hooks, menus, and tools using the context API
    context.add_menu_action("My Plugin/Action", my_callback)
```

## Contribution Workflow

### License metadata

`PLUGIN_LICENSE` is optional and describes the plugin's own code. Use an SPDX
identifier or expression, such as `MIT`, `LGPL-3.0-or-later` or
`MIT OR Apache-2.0`, matching the license documents you distribute. This metadata
does not change the license or cover separately licensed dependencies and data.

Registration and metadata workflows use **code constant → workflow `license`
input → existing registry value → `NOASSERTION`**. `NOASSERTION` is displayed as
**Not specified**. Existing plugins do not need a source change or new release:
maintainers can populate the registry from their existing license documents.
Missing or blank constants never erase a stored license. A later release with
an explicit constant updates it automatically, including on auto-registration.

For reviewed registry-only changes (without downloading or modifying plugins):

```sh
python scripts/update_registry_licenses.py --set my_plugin_id=MIT
```

Multiple `--set` arguments are supported. This only changes `license`, leaving
release versions, hashes, URLs and dates intact; retired entries stay unchanged.

Contributions are handled differently depending on whether the plugin's source code is hosted inside this repository (intra-repo) or externally (inter-repo).

### 1. External (Inter-Repo) Plugins
*Plugins hosted in external repositories, typically distributed via GitHub Releases.*

All new registrations and updates to external plugins **must be requested by opening a GitHub Issue**. Direct Pull Requests modifying the registry file (`REGISTRY/plugins.json`) for external URLs will be closed.

#### Standard Flow for External Developers:
0.  **Start from the [template repository](https://github.com/HiroYokoyama/moleditpy-plugin-template)** (optional but recommended): it ships the metadata, tests, API check and release workflow that the steps below assume.
1.  **Host your plugin**: Upload your plugin file (`.py`) or package (`.zip`) to a public repository. **The plugin must be hosted in your own GitHub repository** (the repository owner must match your GitHub username and the `PLUGIN_AUTHOR` metadata constant). We recommend using GitHub Releases to host stable tag versions (e.g. `v1.2.0` or `1.2.0`).
2.  **Ensure Metadata Consistency**: Your plugin code **must** define the required metadata constants (`PLUGIN_NAME`, `PLUGIN_VERSION`, etc.) at the top of your python file. The version constant must match the release tag version.
3.  **Calculate SHA-256**: Calculate the SHA-256 hash of your release file.
4.  **Open a Registration Issue**: Open a new issue on GitHub using the **Request Plugin Registration / Update** template.
5.  **Review**: A repository maintainer will trigger the automated workflow with your inputs, which downloads, strictly validates (version tag alignment and SHA-256 match), and commits the update to `plugins.json`.

> [!NOTE]
> **Metadata Follows Your Code on Every Release**:
> Each version bump re-reads `PLUGIN_NAME`, `PLUGIN_DESCRIPTION`, `PLUGIN_TAGS`, the dependency lists and the supported versions from the release asset and writes them to the registry. To change a display name, description or tags, edit the constant and publish a new release — there is no separate metadata-only request. Constants your code does not declare keep their current registry values.


### 2. Internal (Intra-Repo) Plugins
*Plugins whose source code lives directly inside the `plugins/` directory of this repository.*

> [!IMPORTANT]
> **No New Internal Plugins by Third Parties**: Third-party developers are **not allowed to add new plugins** to the `plugins/` directory. Any new third-party plugins must be hosted in your own GitHub repository and registered as **External (Inter-Repo) Plugins** (see the flow above).
> 
> However, Pull Requests from any contributor to update, bugfix, or improve **existing** internal plugins in the `plugins/` folder are highly welcome.

#### Standard Flow for Updating Internal Plugins:
1.  **Clone / Fork** the repository: `git clone https://github.com/HiroYokoyama/moleditpy-plugins.git`
2.  **Create a branch**: `git checkout -b update/plugin-name`
3.  **Update Source**: Modify the existing plugin file or folder located in the `plugins/` directory.
4.  **Update Registry**: Run `python scripts/update_intra_repo_metadata.py` to automatically update the version, SHA-256, timestamps, and every metadata field your code declares (name, description, tags, dependencies, supported versions and OS) in `REGISTRY/plugins.json`.
5.  **Submit PR**: Commit and push your changes to your branch and open a Pull Request for review.

## Registering in `plugins.json`

The `REGISTRY/plugins.json` file is the registry that the application uses to discover and install plugins. 

### Field Descriptions
- `id`: A unique string identifier (e.g., `my_plugin_id`). For a new plugin, make it the same as the plugin's file name without `.py` (for a package, the package folder name): lowercase snake_case taken from `PLUGIN_NAME` without abbreviation, and a valid Python identifier, with no `-`, spaces or leading digit (`Bond Length Table` -> `bond_length_table.py`, id `bond_length_table`). That name is also what `moleditpy -r NAME` runs and what `moleditpy -r plugin_installer update ID` takes, so keeping them equal means one name everywhere. Do not put a version in it; only a release ZIP's asset name carries one. Existing plugins keep their IDs and file names, because renaming the file moves users' installed copies and settings.
- `visible`: Whether the plugin is shown in the registry interface (`true` or `false`).
- `supported_moleditpy_version`: The supported version of MoleditPy. Required for visible plugins. Supports:
    - Wildcards (e.g., `3.*` to match any v3 version).
    - Range specifiers (e.g., `>=3.5` or `>=3.5, <4` for version boundaries).
    - Operator expressions (e.g., `==3.5.1` or `!=3.6`).
- `supported_python_version`: The Python versions the plugin runs on, using the same specifier syntax (e.g., `>=3.10`, or `>=3.10, <3.15` when a dependency has no wheels for newer Python). Optional in plugin code (`PLUGIN_SUPPORTED_PYTHON_VERSION`); the registry scripts fill in `>=3.10` for visible plugins that omit it. The Plugin Installer warns before installing a plugin whose spec does not match the running Python.
- `supported_os`: Array of operating systems the plugin runs on. Every visible plugin carries this field. Valid tokens are exactly `"Windows"`, `"macOS"`, `"Linux"`, and `"WSL"`; unrestricted plugins list all four. Declare `PLUGIN_SUPPORTED_OS` in plugin code only when the plugin is genuinely OS-restricted — for example `["macOS", "Linux", "WSL"]` for a plugin whose backend has no native Windows build at all (PySCF). The Plugin Installer warns before installing a plugin that does not list the running OS, but never blocks it; the user can always proceed.
    - `"WSL"` means the plugin works on Windows *only* through the Windows Subsystem for Linux, never natively. Because WSL reports itself as Linux, a machine running under WSL also satisfies a plain `"Linux"` entry. Listing `"WSL"` without `"Windows"` is what makes the installer tell a native-Windows user that WSL is a working route.
    - An OS counts as supported if *any* install channel works there, not just PyPI. `xtb_optimizer` stays unrestricted because conda-forge ships `tblite-python` for win-64, even though PyPI has no Windows wheels; that caveat goes in `PLUGIN_DESCRIPTION` instead, where the installer already shows it.
    - Restriction is about what the plugin *executes*, not what it is named after. The MOPAC/GAMESS/Psi4/NWChem/PySCF **input generators** only write text files, so they run everywhere; only plugins that import or invoke an OS-restricted backend need a narrower list.
- `name`: **Critical Identifier**. This must be unique across all plugins. It is used as the primary identifier by the application for indexing, updates, and UI display.
- `version`: Version string (e.g., `2026.02.18` or `1.0.0`).
- `author`: Your GitHub username (must match your release repository owner).
- `license`: SPDX identifier/expression for the plugin code, or `NOASSERTION` when unconfirmed. Dependencies may have different licenses; consult the plugin's own notices. Automatically synchronized from `PLUGIN_LICENSE` when declared; otherwise curated registry values are retained.
- `authorUrl`: URL to your GitHub profile.
- `projectUrl`: URL to the plugin's source code repository.
- `description`: A clear, concise description.
- `tags`: Array of categories (e.g., `["Analysis", "Visualization"]`).
- `dependencies`: Array of required Python packages. Supports standard PEP-508 version constraints (e.g. `numpy>=1.20`, `rdkit>=2022.03,<2023.0`, or `rdkit~=2022.03.1`). A library without any version constraint (e.g. just `matplotlib`) is also fully supported. Packages MoleditPy itself always installs (`numpy`, `rdkit`, `pyvista`, `pyvistaqt`, `PySide6-Essentials`) are left out when the registry is written, unless they carry a version constraint.
- `optional_dependencies`: Optional array, same format, for packages that enable **extra features** but are not needed for the plugin to run. Omit the field entirely when there are none. A missing optional package is shown as "Not installed" in the Plugin Installer and never blocks or warns during installation, so anything the plugin cannot start without belongs in `dependencies` instead.
- `downloadUrl`: 
    - For external: `https://github.com/.../my_plugin.zip`
    - For internal: `../plugins/My_Plugin/my_plugin.py`
- `sha256`: The SHA256 hash of the downloaded file.
- `lastUpdated`: The date of the last update (YYYY-MM-DD).
- `firstAppeared`: The date the plugin was first added to the registry (YYYY-MM-DD).

### Example JSON Block
When adding or updating a plugin, use the following structure:

```json
{
  "id": "my_awesome_plugin",
  "visible": true,
  "supported_moleditpy_version": ">=5.0.0, <6.0.0",
  "supported_python_version": ">=3.10",
  "supported_os": ["Windows", "macOS", "Linux", "WSL"],
  "name": "My Awesome Plugin",
  "version": "1.0.0",
  "author": "Your Name",
  "license": "LGPL-3.0-or-later",
  "authorUrl": "https://github.com/YourUsername",
  "projectUrl": "https://github.com/YourUsername/my-awesome-plugin",
  "description": "A brief description of what your plugin does.",
  "tags": ["Utility", "Visualization"],
  "dependencies": ["numpy>=1.20", "rdkit>=2022.03,<2023.0"],
  "optional_dependencies": ["matplotlib>=3.5"],
  "downloadUrl": "https://github.com/YourUsername/my-awesome-plugin/releases/download/v1.0.0/my_plugin.py",
  "sha256": "YOUR_SHA256_HASH_HERE",
  "lastUpdated": "2026-02-18",
  "firstAppeared": "2026-02-18"
}
```

> [!IMPORTANT]
> **Security Verification**: The **Plugin Installer** plugin automatically checks the `sha256` hash after downloading a plugin. If the hash does not match, the installation will be aborted to protect users from tampered files.

### Calculating SHA256
On Windows (PowerShell):
```powershell
Get-FileHash ./my_plugin.py -Algorithm SHA256
```
On Linux/macOS:
```bash
shasum -a 256 my_plugin.py
```

## Best Practices
- **Isolation**: Ensure your plugin does not interfere with core application functions unless intended.
- **Error Handling**: Wrap UI callbacks in `try...except` blocks to prevent application crashes.
- **Dependencies**: Keep dependencies to a minimum. If you use external libraries, list them in the `dependencies` field in `plugins.json` — or in `optional_dependencies` when the plugin still works without them (guard the import and degrade gracefully).
- **Cross-Platform CI Testing**: If possible, add Continuous Integration (CI) (e.g., GitHub Actions) to test your plugin across platforms (Windows, Linux, macOS) and supported Python versions. This helps catch platform-specific issues (such as file path separators, platform-specific libraries, or GUI backend differences) early. If using the [plugin template](https://github.com/HiroYokoyama/moleditpy-plugin-template), you can easily enable the pre-configured cross-platform test matrix in `.github/workflows/test.yml` for push and pull requests.

## Security and Verification Policy

To ensure the safety and integrity of the MoleditPy ecosystem, the following policies are strictly enforced:

1.  **Human Verification Required**: Only plugins that have been manually reviewed and verified by a human maintainer are acceptable for inclusion in the official registry (`plugins.json`).
2.  **No Autonomous AI Submissions**: Direct pushes or automated registry updates by autonomous AI agents (e.g., **OpenClaw**) are strictly prohibited.
3.  **Mandatory Registration Request**: All contributions must be submitted via a **GitHub Issue** using the registration template. Direct Pull Requests to edit the registry file bypass our security validations and will be closed.
4.  **Registry Access**: The application's **Plugin Installer** will only provide access to plugins that have passed this verification process.
5.  **Repository Ownership**: All registered remote plugins must be hosted in the contributor's own GitHub repository. The repository owner name parsed from the release URL must match the first name in the `PLUGIN_AUTHOR` constant declared in the plugin's source code. Co-authors may follow it, separated by commas (`PLUGIN_AUTHOR = "OwnerUsername, CoAuthorUsername"`); the Explorer links each name to its GitHub profile.
6.  **Maintainer Plugin Deprecation**: If a new, more powerful external plugin is contributed by the community, the maintainer (`HiroYokoyama`) will deprecate and hide their own corresponding official plugin (by setting its `"visible"` flag to `false` in the registry) in favor of the superior community alternative.


