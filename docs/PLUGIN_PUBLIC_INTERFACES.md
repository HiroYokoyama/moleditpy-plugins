# Public interfaces between plugins — 2026-12-09

MoleditPy plugins run inside one host process and cannot stand alone. Most of them
expose nothing beyond their menu entries. A few expose an interface that other
plugins, command-line tools or AI agents are meant to use. This page lists those
interfaces as they are implemented: how a caller finds one, how it is called, how it
is versioned, what it requires for authentication, and who uses it today.

It was compiled by reading the source of every `HiroYokoyama/moleditpy_*` checkout
and the single-file plugins under `plugins/`. Each repository's own documentation
is the reference for details. This page only says where each interface lives and
how they relate.

## Summary

| Interface | Provider | Kind | Version | Authentication |
| --- | --- | --- | --- | --- |
| Trajectory hub and reader table | Large System Viewer | Attributes on the main window | `api_version = 1`; stable from LSV 1.0.0 | None (same process) |
| `moleditpy_trajectory` molecule property | Large System Viewer | JSON on the RDKit molecule | `api_version` key, `1` | None |
| `moleditpy_cell` molecule property | Cell tools (no single owner) | JSON on the RDKit molecule | `version` key, `1`; a missing key means 1 | None |
| `custom_symbol` atom property | Label and ghost tools (no single owner) | String on an RDKit atom | None | None |
| CIF Viewer API | CIF Viewer | Attribute on the main window | `api_version = 1`, from CIF Viewer 2.1.0 | None (same process) |
| `open_file(path)` | ORCA NICS Analyzer | Module function found through the plugin list | None (name and signature are the contract), from NICS Analyzer 0.8.2 | None (same process) |
| `submit_file()` / `submit_job()` | Job Manager | Module functions found through the plugin list | None (name and signature are the contract) | None (same process) |
| Local API | Job Manager | HTTP on `127.0.0.1`, `/api/v1` | In the path, and `api_version` in `api.json` | Bearer token |
| `moleditpy-job` command and agent skill | Job Manager | Command line over the Local API | Follows the Local API | Token, found automatically |
| Job Server REST API | Job Server | HTTP(S), `/api/v1` | In the path; `features` list from `/capabilities` | User account; password sign-in or Ed25519 device key, then a bearer token |
| MCP server | MCP Server | MCP Streamable HTTP on `127.0.0.1` | MCP protocol version negotiated | Bearer token |
| Web monitor | Job Manager | Read-only HTTP page on `127.0.0.1` | None | Its own token |

Versions examined: Large System Viewer 0.6.1 (`3e7526d`; 1.0.0 since, with no code change), MD Trajectory Viewer
0.1.1 (`1566b09`), Job Manager 3.21.2 (`60c7760`), Job Server 1.10.0 (`c313cd7`),
MCP Server 3.0.0 (`e279913`), Cell Editor 0.3.0 (`99a0fb7`), periodic-shared
(`a00c7ae`). The cell record version and the CIF Viewer API were added afterwards:
periodic-shared 1.4.0 and CIF Viewer 2.1.0, with the plugins listed in their sections.

## Trajectory API (Large System Viewer)

Reference: `moleditpy_large_system_viewer/docs/TRAJECTORY_API.md`; code in
`large_system_viewer/api.py`.

**Stability.** From LSV 1.0.0, version 1 is frozen. Patch releases only fix bugs,
minor releases only add, and removing or changing anything needs a new major
version. `TRAJECTORY_API.md` section 8 lists what is covered.

**Finding it.** Two attributes on the host's main window. Callers use `getattr`
and import nothing from the provider, so either plugin may load first.

| Attribute | Type | Purpose |
| --- | --- | --- |
| `mw.moleditpy_trajectory_readers` | `dict` | Lower-case extension (`".xtc"`) to `reader(path, n_atoms)` returning a frame source |
| `mw.moleditpy_trajectory` | `TrajectoryHub` | What is open, opening files, change notification |

Whichever side runs first creates the reader table if it is missing.

**Frame source contract.** A reader returns an object with `n_frames`, `n_atoms` and
`read_frame(i)`. `read_frame` returns `(positions, box)`: positions are
`[n_atoms, 3]` in Angstrom, and box is a 3×3 matrix with the cell vectors as rows,
or `None`. The optional members are `default_box`, `title(i)`, `time(i)` (in ps) and
`close()`. Problems are reported to the user; nothing is raised to the caller.

**Hub.** `api_version`, `current()`, `open(topology, trajectory=None, frame=0)`,
`trajectory_extensions()`, `subscribe(callback)` and `unsubscribe(callback)`.

- `current()` returns a `TrajectoryInfo` dict, or `None` when nothing was opened from
  a file. The keys are `api_version`, `source`, `topology`, `trajectory`, `n_atoms`,
  `n_frames`, `frame`, `time_ps`, `mode` and `detached`. `detached` was added in
  0.6.1 as an additive key within v1.
- Subscribers are called when a session opens or closes, when a frame is committed
  (pause, step, slider release) and when the molecule is edited away from the
  trajectory. They are never called for every frame during playback. A subscriber
  that raises is logged and does not affect the others.
- Reloading the plugin installs a new hub object and carries the subscriber list
  over. The old hub stops responding, so callers should not keep a reference to it.

**Consumers.**

- MD Trajectory Viewer registers readers for `.xtc`, `.trr` and `.dcd`. It calls
  `hub.open()` from its file openers, from drag and drop, from the command line and
  from its dialog (`md_trajectory_viewer/opener.py`).
- No other plugin reads the hub today.
- Trajectory Analysis reads trajectories itself and does not use this API.

## Molecule properties used as contracts

These are string properties on the host's RDKit molecule. There is no call and no
registration: a producer writes the JSON and a consumer reads it.

### `moleditpy_trajectory`

Written by Large System Viewer with the same JSON as `TrajectoryInfo`. It records
which files a molecule came from, so the link can survive outside the hub.

### `moleditpy_cell`

The periodic cell shared by the cell, builder and MD-input tools:

```json
{"version": 1, "lattice": [[ax, ay, az], [bx, by, bz], [cx, cy, cz]], "origin": [0, 0, 0], "pbc": [true, true, true]}
```

The lattice rows are cell vectors in Angstrom. `origin` and `pbc` are optional for
readers: Cell Editor rejects a value whose `origin` is not three finite numbers, or
whose `pbc` is not three booleans.

**Version.** `version` is the format version, the integer `1`. Records written
before the key existed have none and are version 1. Since periodic-shared 1.4.0,
every writer below writes `"version": 1`. Every reader refuses any other value,
including `"1"`, `1.0` and `true`, rather than read a later format as version 1.
Readers that return None ignore such a record. Readers that raise report the
version (LAMMPS, GROMACS, OpenMM, MD System Builder). Readers ignore keys they do
not know, so a new optional key can be added within version 1. Changing or
removing a key needs version 2. The format and its rules are in the
periodic-shared README.

The plugin versions that write and check the version are:

- Cell Editor 0.3.1
- MD System Builder 0.3.1
- Gaussian Result Analyzer 1.6.1
- LAMMPS, GROMACS and OpenMM input generators 0.2.1
- Large System Viewer 1.0.1
- Force Field Builder 0.2.3
- Trajectory Analysis 0.1.3
- the periodic-shared users at 1.4.0: Gaussian Input Generator Pro 2.4.1,
  VASP 0.13.0, Quantum ESPRESSO 0.16.0, CP2K 0.14.0 and Slab Builder 0.10.0

Older releases ignore the key.

There is no single owner. Each repository defines the constant `CELL_PROPERTY` (or
`PROP`) and its own reader:

| Role | Plugins |
| --- | --- |
| Write | Cell Editor (`cell_editor/host.py`), MD System Builder (`cellmeta.py`), Gaussian Result Analyzer (`gui.py`), and the LAMMPS / GROMACS / OpenMM input generators when they hand a structure back |
| Read | Cell Editor, Large System Viewer (`system.py`), LAMMPS / GROMACS / OpenMM input generators, Force Field Builder, Trajectory Analysis, periodic-shared (`cell_model.py`, used by the Gaussian and VASP input generators) |

The host does not interpret either property. Undo/redo snapshots and project files
store the 3D molecule with `Mol.ToBinary()`:

- Up to MoleditPy 5.3.6, the default pickle options were used, and these drop
  molecule properties. An undo, or saving and reopening a project, lost the cell.
- From MoleditPy 5.4.0, the host stores molecule, atom and bond properties too
  (python_molecular_editor #218 and #222). It keeps the separate
  `_original_atom_id` list too, so project files from older versions still load.

No plugin calls `Chem.SetDefaultPickleProperties`, and the GROMACS input
generator's `CLAUDE.md` forbids it. The Trajectory API and the GROMACS input
generator keep their own state through the host's save/load handlers, so they do
not depend on the property surviving.

### `custom_symbol`: atom labels and ghost atoms

`custom_symbol` is a string property on an atom of the current 3D molecule. When it
is set, it is the label written and shown in place of the element symbol. The host
neither reads nor writes it. Plugins use it between themselves, mainly for ghost
atoms. It has no version and no single owner.

**The rule.** Two kinds of label mark an atom that carries no electrons. Code
that reads `custom_symbol` should recognise both, and should count neither in the
electron count:

- **Ghost atom**: `Bq`, `El-Bq` (Gaussian, for example `H-Bq`) or `El:` (ORCA, for
  example `H:`). It has no nucleus and no electrons. A program may still place basis
  functions on it (a counterpoise ghost, ORCA's `H:`) or none (a NICS probe, `Bq`).
- **Dummy atom**: `DA` (ORCA), `X` (GAMESS), or an atom with atomic number 0 that has
  no label. It has no electrons and no basis functions.

Labels are compared without regard to case, after stripping whitespace. A code with
no ghost atoms (plane-wave and classical MD codes) leaves both kinds out of the
structure.

**Where the plugins stand.** This rule was written down after the plugins. They
implement parts of it, and each one should be brought into line when it is next
changed:

| Rule | Where | Ghost labels |
| --- | --- | --- |
| `GHOST_SYMBOLS` | NICS Placer `ghosts.py` | `Bq` and `H:` only |
| `is_ghost_symbol` | periodic-shared `cell_model.py` | `Bq`, `El-Bq`, any `El:`. An atom with atomic number 0 also counts. |
| `_is_ghost_symbol` | Gaussian Pro `main_dialog.py` | `Bq`, `El-Bq`, any `El:` |
| `_is_ghost_symbol` | ORCA Pro `main_dialog.py` | `Bq`, `El-Bq`, any `El:`, and `DA` |
| `_is_ghost_symbol` | GAMESS Pro `main_dialog.py` | `Bq`, `El-Bq`, any `El:`, and `X` |

**Writers.**

- NICS Placer adds each probe as an atom with atomic number 0 and `custom_symbol`
  `Bq` or `H:`, and relabels every atomic-number-0 atom to the one label chosen.
- XYZ Editor sets labels typed by the user. Its `H:` ghost is an atom with atomic
  number 1 carrying the label.
- The input loaders of ORCA Pro, Gaussian Pro and GAMESS Pro (`input_loading.py`) set
  the label read from an existing input file.

**Readers.**

- ORCA Pro, Gaussian Pro and GAMESS Pro write the label into the input and leave
  ghosts out of the electron count.
- The periodic-shared users (CP2K, Quantum ESPRESSO, VASP, LAMMPS, GROMACS, OpenMM,
  MD System Builder, Slab Builder) leave ghosts and atomic-number-0 atoms out of the
  structure. Otherwise they use the label as the site's element.
- Bond Editor, Charge Editor and XYZ Editor show the label.

**Undo and the project file.** Up to MoleditPy 5.3.6 the host serialized the 3D
molecule with `PropertyPickleOptions.MolProps`, which drops every atom property, and
restored only `_original_atom_id`. So `custom_symbol` was lost on undo/redo and in a
saved `.pmeprj`; a ghost then remained as a plain atom with atomic number 0 (or, for
XYZ Editor's `H:`, a real hydrogen). MoleditPy 5.4.0 keeps atom and bond properties
too (python_molecular_editor #222). NICS Placer (`bq_labels`) and XYZ Editor still
save their labels in their own project save handlers and apply them again on load,
which is what keeps them under 5.3.6 and earlier; undo/redo has no plugin hook, so
there they are kept only from 5.4.0.

### Host-defined properties that plugins also use

The host defines these for its own XYZ loading and its 2D-3D link. They are not a
plugin contract: the host may change them with its XYZ reader. Some plugins still
read them, or set them so that a molecule they build behaves like one the host
loaded from an XYZ file:

| Property | On | Host use | Plugins |
| --- | --- | --- | --- |
| `_original_atom_id` | Atom | The 2D editor atom an atom of the 3D molecule came from | 3D Molecule on 2D and the Chat with Molecule Neo plugins set it when they build a 3D molecule for the host. Molecule Styler, Reaction Sketcher and Structural Updater read it to match 3D atoms to editor atoms. |
| `xyz_unique_id` | Atom | Row number in the loaded XYZ file. Its presence marks the molecule as XYZ-derived, and the "XYZ index" atom labels show it. | Paste XYZ sets it on each pasted atom. Atom Index Mapper renumbers it after reordering atoms. |
| `xyz_original_symbol` | Atom | The label of an XYZ row that loaded as a dummy atom (atomic number 0), written back when the molecule is saved as XYZ | The ORCA, Gaussian and GAMESS Pro input loaders set it to the label read from an input file. Atom Index Mapper reads it for dummy atoms. |
| `_xyz_charge` | Molecule | Charge chosen when the XYZ file was loaded, written into a saved XYZ | Paste XYZ and the ORCA, Gaussian and GAMESS Pro input loaders set it. Bond Editor reads it as the molecule's charge. |
| `_xyz_skip_checks` | Molecule | Bond estimation and chemistry checks were skipped while loading; the host then marks the molecule XYZ-derived (`is_xyz_derived`) | Paste XYZ sets it when the checks are skipped for a pasted structure: by the user, by the app's setting, or for d- and f-block metals RDKit has no valence table for. |

Up to MoleditPy 5.3.6, all the atom properties here except `_original_atom_id` were
lost on undo/redo and in the project file, like `custom_symbol`. `_Name` (the RDKit
title) is not shared: each plugin reads it only on molecules it loaded itself.

## Job Manager

Job Manager has four interfaces. Three are documented in
`moleditpy_job_manager/docs/API.md`; the agent skill is in
`skills/moleditpy-job-manager/SKILL.md`.

### In-process handoff: `submit_file()` and `submit_job()`

Plugins cannot import each other by name. A caller searches
`mw.plugin_manager.plugins` for the entry named `"Job Manager"`, then checks that its
module has a callable `submit_file`. If it doesn't, Job Manager is treated as absent
and the caller's button is hidden.

- `submit_file(paths, name="")` opens the submit wizard prefilled with the files, so
  the user picks the host and confirms. It returns `True` if the wizard opened.
- `submit_job(request)` submits without a wizard. It takes the same dict as
  `POST /jobs` and returns the job record. It raises `api_core.ApiError` and must be
  called on the GUI thread.

The docstrings mark both functions as public API and say their names and signatures
must not change. Neither has a version number.

**Consumers of `submit_file`.** Each has its own copy of `find_job_manager`:

- Packaged input generators: ORCA Pro, Gaussian Pro and GAMESS Pro, CP2K, Quantum
  ESPRESSO and VASP (`cluster_link.py`), CFOUR and Molpro.
- Single-file input generators: MOPAC, NWChem, Psi4 and PySCF.
- No plugin calls `submit_job` today.

### Local API

- **Transport and versioning.** HTTP on `127.0.0.1` only; the bind address cannot be
  configured. The default port is 8765. Routes are under `/api/v1`, and
  `API_VERSION = 1` (`api_types.py`) is bumped when the meaning of a field changes.
- **Off by default.** The user turns it on in **Local API...**.
- **Discovery.** While listening, it writes `~/.moleditpy/job_manager/api.json` with
  `url`, `host`, `port`, `token`, `api_version`, `pid` and `started_at`. The file is
  deleted when the API stops. The token persists separately in `api_token`.
  `MOLEDITPY_JOB_API_URL` and `MOLEDITPY_JOB_API_TOKEN` override discovery. When
  several MoleditPy windows are open, they share one listener.
- **Authentication.**
  - Send `Authorization: Bearer <token>` or `X-Job-Manager-Token`. Tokens are
    compared in constant time.
  - A request with a browser `Origin` that is not loopback is refused.
  - The token is 32 random bytes, stored with mode `0600` on Unix.
  - Any program running as the user can read the token. That is the trust boundary.
- **Routes.** Hosts (list, queue control, status, files, download), presets, and
  jobs (list, submit, get, delete, cancel, download, log, files, force, priority,
  note, hold, release, recheck). `GET /ping` and every 404 list the routes.
- **Threading.** Handlers run on the GUI thread through a queued signal. Work that
  reaches a remote host returns a deferred result that the socket thread waits on.
  The timeout is 120 s, after which the client gets a 504.

### `moleditpy-job` command line and the agent skill

`job_manager/api_client.py` contains `JobManagerClient` and a command line. It uses
only the standard library and is meant to be copied next to the calling program if
that is easier.

- **Ways to run it.** As the console script `moleditpy-job` (pip package), as
  `python -m job_manager.api_client`, or, on MoleditPy 5.3+, as
  `moleditpy -r job_manager <command>`.
- **Exit codes.** `wait` exits 0 for `DONE` and 2 otherwise. `--json` prints the
  raw reply.
- **Agent skill.** `SKILL.md` is written for AI agents. It covers choosing one
  command prefix, reading hosts and presets instead of inventing them, giving full
  program paths, and asking before touching jobs the agent did not submit.

### Web monitor

`web_monitor.py` serves a read-only Host Monitor page on `127.0.0.1`. It uses a
separate token (`web_monitor_token`) and has no route that changes anything. To
reach it from elsewhere, the documentation uses `tailscale serve`; the plugin does
not bind a routable address itself.

## Job Server REST API and the copy inside Job Manager

Job Server (`moleditpy_job_server`) can run as a MoleditPy plugin with a window, or
as a headless daemon (`moleditpy-job-server`). It serves a FastAPI application under
`/api/v1` (`job_server/api.py`).

- **Listeners.** Loopback port 8766 by default. LAN HTTP is opt-in
  (`allow_lan_http`, `lan_bind_address`). Local HTTPS uses `lan_tls` on port 8767,
  with its CA published at `/tls/ca`.
- **Versioning.**
  - `/health` (unauthenticated) and `/capabilities` both return `api_version: "1"`
    and `server_version`.
  - `/capabilities` also lists `features` (for example `idempotency`,
    `resumable_upload`, `range_download`, `ed25519`, `dependencies`, `hold`,
    `job_notes`, `gpus`) and `max_chunk_bytes`. Clients check this list rather than
    comparing version numbers.
- **Authentication.**
  - Accounts have the role `admin` or `user`.
  - Sign-in is either by password (`/auth/login`, or `/auth/web-login` for the web
    UI), or by an enrolled Ed25519 device key (`/auth/devices`, then
    `/auth/challenge` and `/auth/token`).
  - Every later request sends `Authorization: Bearer <token>`. Sign-in attempts are
    rate-limited.
  - A Tailscale user login header is recorded when present.
- **Routes.**
  - `jobs`: submit, list, get, uploads, resumable file `PUT`, commit, hold, note,
    cancel, log, files, archive.
  - Also `browse`, `queue`, `system/resources` and `me`.
  - Administrator routes under `admin/`: users, devices, the queue, job priority,
    resources, owner, force-run, mark-lost, events and shutdown.

**Consumer.** Job Manager talks to Job Server through a copy of the client in
`job_manager/job_server_client/`:

- `PROVENANCE.json` records the upstream repository, the commit it was copied from
  (`5d34354`) and a SHA-256 for each file.
- `tests/test_job_server_optional.py` checks those hashes, so the copy cannot be
  edited by accident.
- Upstream has since changed `auth.py`, `connection.py`, `files.py` and `trust.py`.
  The copy is updated deliberately, not automatically.
- `server_backend.py` reads `features` from `/capabilities` to decide what it may
  ask for.

## MCP Server

`moleditpy-mcp_server/mcp_server` exposes the editor to MCP clients.

- **Transport.** MCP Streamable HTTP on `127.0.0.1`, port 7891 by default.
- **Starting it.** The user starts it from the plugin's menu; it starts on launch
  only when `auto_start` is set.
- **Protocol version.** It negotiates `2026-07-28`, and accepts the older protocol
  versions listed in `server.py`.
- **Authentication.**
  - A bearer token of 64 hex characters, generated once and kept in the plugin's
    settings, compared in constant time.
  - A browser request's `Origin` and `Host` must belong to this machine, which
    protects against DNS rebinding.
- **Tools.** 53 tools in `_TOOLS` (`server.py`): read the molecule (SMILES, XYZ,
  atoms, bonds, descriptors, images), load and edit it, control the 3D view, file
  input and output, plugin development helpers, and recovery.
  - File access is limited to configured extensions and to folders the user
    approved (`request_read_folder`).
  - `run_python` runs code in the app. The user sets it to Allowed, Ask each time or
    Off; when allowed, it is not limited by the file-access settings.
  - Every tool call runs on the Qt main thread through `bridge.py`.
- **Agent skill.** `mcp_server/skills/moleditpy-mcp/SKILL.md`.
- **Extension.** There is no registration mechanism. Other plugins cannot add tools,
  and the server does not call the Trajectory hub or Job Manager.
- `mcp_gui_tester/` (`mcp-gui-tester`) is a separate development client, not part of
  the plugin.

## CIF Viewer API

From CIF Viewer 2.1.0, `mw.moleditpy_cif_viewer` gives other plugins the structure
loaded in the CIF Viewer panel. The documentation is the docstring of
`cif_viewer/api.py`.

- `api_version` is `1`.
- `structure()` returns the panel's `CifStructure`, or None when nothing is loaded.
  It is the same object the panel uses, so callers must not modify it.
- `path()` returns the loaded file, or None.

A new document unloads the CIF from CIF Viewer 2.1.1 on. A new document is
File > New, or the host opening another file; both run the host's reset
handlers. After it, `structure()` and `path()` return None. In 2.1.0 the reset
cleared only the panel's overlays, so the old CIF was still returned.

The contract covers these structure fields: `name`, `lattice`, `cell_lengths`,
`cell_angles`, `space_group` and `is_asymmetric_unit_only`, plus `atoms` with
`label`, `element`, `fract` and `occupancy`. Other fields may change.

A reloaded CIF Viewer replaces the object, and the old one stops answering.

Callers use the API only when `api_version` is an `int` (not a `bool`) of 1 or
more, then call `structure()`; any other value means an older CIF Viewer.
These callers use the API first and fall back to the old window scan (listed
below) for older CIF Viewers:

- periodic-shared `find_cif_viewer_widget` from 1.4.0, so the CP2K, Quantum
  ESPRESSO, VASP, Gaussian Pro, GROMACS and OpenMM generators (1.4.0 compares
  `api_version >= 1` without the type check; 1.4.1 adds it);
- MD System Builder and Slab Builder (`cif_viewer_link.py`);
- the LAMMPS generator (`cell.find_cif_viewer`).

Checked on 2026-12-09 in a running MoleditPy window with CIF Viewer 2.1.0 and
SrTiO3.cif. The VASP, GROMACS, OpenMM, LAMMPS, Slab Builder and MD System
Builder lookups all received the viewer's own structure through the API. The
Slab Builder dialog built its bulk cell from it. With the attribute removed,
the window scan still found the panel.

## ORCA NICS Analyzer `open_file`

From NICS Analyzer 0.8.2, `open_file(path, context=None)` in
`orca_nics_analyzer/__init__.py` opens an ORCA output in the analyzer window. The
docstring marks it as public API: its name and signature must not change.

- A caller searches `mw.plugin_manager.plugins` for the entry whose module has
  `PLUGIN_NAME == "ORCA NICS Analyzer"`, then checks that the module has a callable
  `open_file`.
- `open_file(path)` uses the NICS Analyzer's own plugin context. A caller may pass its
  own context as the second argument, but does not need to.
- It returns `True` when the file was loaded. Problems are shown to the user, not
  raised.
- It has no version number.

**Consumers.** ORCA Result Analyzer, Python and Rust editions (`nics_bridge.py`), from
5.4.1: **Analysis > NICS Analysis...** hands over the open output. For NICS releases
before 0.8.2, which have no `open_file`, the bridge falls back to the private
`_open_file(path, _context)`. Without a file, it triggers the NICS Analyzer's menu
action instead.

## Informal cross-plugin links

These calls reach into another plugin without a documented interface. They are
listed because a change on the provider's side breaks them without any API notice.

| Caller | Provider | What it relies on |
| --- | --- | --- |
| ORCA Result Analyzer before 5.4.1 (Python before 5.4.1, Rust 5.0.6 and earlier), `nics_bridge.py` | ORCA NICS Analyzer | The Python analyzer called the private `_open_file(path, _context)`. The Rust analyzer called `open_file(path, _context)`, reading the provider's private `_context`. From 5.4.1 both use the public `open_file(path)` above. |
| MD System Builder and Slab Builder (`cif_viewer_link.py`), the LAMMPS generator (`cell.py`), and the structure panels in the CP2K, Quantum ESPRESSO, VASP, Gaussian Pro, GROMACS and OpenMM generators | CIF Viewer before 2.1.0 | Fallback only, after the CIF Viewer API above. Scans `mw.plugin_manager.plugin_windows` for a window whose key contains "cif" and "viewer", falling back to a widget class named `CifViewerWidget`, and reads its `.structure` attribute. |
| Job Manager `result_view.py` | Any plugin | Opens result files through the host's `plugin_manager.file_openers` registry, which is the host's API, not a plugin's. |

## Plugins with no public interface

Apart from the providers above and the informal links in the previous section, no
plugin exposes anything for other programs:

- the input generators (they only consume `submit_file`);
- the result analyzers;
- the viewers, exporters and builders;
- the single-file plugins in this repository.

Searches across all checkouts found no other `setattr` on the main window under a
public name, no other socket or HTTP listener, no other console script, and no other
agent skill.

Several plugins do touch the host in other ways that are not interfaces for others:

- **Patching host methods:** Encrypted Project, Structural Updater, and 3D Molecule
  on 2D.
- **Private attributes on the main window**, prefixed `_`: Encrypted Project, Large
  System Viewer, Molecule Styler, and Plugin Installer.
- **Functions labelled "public API" that are internal to their package:** the NMR
  predictors' `coupling.py`, and the ORCA Result Analyzer Rust parser.
