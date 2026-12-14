# MoleditPy Plugins

[![Plugin Tests](https://github.com/HiroYokoyama/moleditpy-plugins/actions/workflows/test-plugins.yml/badge.svg)](https://github.com/HiroYokoyama/moleditpy-plugins/actions/workflows/test-plugins.yml)
[![Coverage](https://img.shields.io/badge/coverage-%3E80%25-brightgreen)](https://github.com/HiroYokoyama/moleditpy-plugins/actions/workflows/test-plugins.yml)
[![MoleditPy](https://img.shields.io/badge/MoleditPy-5.x-3577F7)](https://github.com/HiroYokoyama/python_molecular_editor)
[![Plugin Explorer](https://img.shields.io/badge/Plugin%20Explorer-Live-3577F7)](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/)
[![License: LGPL v3](https://img.shields.io/badge/License-LGPLv3-blue.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.18140902.svg)](https://doi.org/10.5281/zenodo.18140902)
[![](https://img.shields.io/static/v1?label=Sponsor&message=%E2%9D%A4&logo=GitHub&color=%23fe8e86)](https://github.com/sponsors/HiroYokoyama)

The official plugin collection for [MoleditPy](https://github.com/HiroYokoyama/python_molecular_editor): input generators for twenty computational codes (fourteen quantum-chemistry, three periodic, and three molecular-dynamics), result and cube-file analyzers, rendering exports, and AI integrations.

**[Website](https://hiroyokoyama.github.io/moleditpy-plugins/)** · **[Plugin Explorer](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/)** · **[Plugin catalogue](https://github.com/HiroYokoyama/moleditpy-plugins/wiki/Official-Plugins)** · **[What you can do with plugins](https://github.com/HiroYokoyama/moleditpy-plugins/wiki/What-You-Can-Do-with-Plugins)**

<table>
  <tr>
    <td width="33%"><img src="img/orca-input-pro.png" alt="ORCA Input Generator Pro"><br><b>ORCA Input Generator Pro</b></td>
    <td width="33%"><img src="img/job-manager.png" alt="Job Manager"><br><b>Job Manager</b></td>
    <td width="33%"><img src="img/orca-result-mo.png" alt="ORCA Result Analyzer"><br><b>ORCA Result Analyzer</b></td>
  </tr>
  <tr>
    <td><img src="img/pyscf-calculator.png" alt="PySCF Calculator"><br><b>PySCF Calculator</b></td>
    <td><img src="img/nics-placer.png" alt="NICS Placer"><br><b>NICS Placer</b></td>
    <td><img src="img/esp-map.png" alt="Mapped Cube Viewer"><br><b>Mapped Cube Viewer</b></td>
  </tr>
</table>

## Featured plugins

| Plugin | What it does |
| :--- | :--- |
| [Gaussian Input Generator Pro](https://github.com/HiroYokoyama/moleditpy_gaussian_input_generator_pro) | Gaussian inputs with a route builder, presets, constraints, and a live preview |
| [ORCA Input Generator Pro](https://github.com/HiroYokoyama/moleditpy_orca_input_generator_pro) | ORCA 4–7 inputs (version selector, default 7) with a keyword builder and annotated %block templates |
| [Job Manager](https://github.com/HiroYokoyama/moleditpy_job_manager) | Submits jobs to remote clusters over SSH, tracks the queue, and fetches results |
| [ORCA Result Analyzer](https://github.com/HiroYokoyama/moleditpy_orca_result_analyzer_plugin) | Orbitals, vibrations, TDDFT, NMR, charges, and more from ORCA output files |
| [PySCF Calculator](https://github.com/HiroYokoyama/moleditpy_pyscf-calculator) | Runs PySCF single points, optimizations, and frequencies, then shows orbitals and ESP (macOS, Linux, WSL) |
| [NICS Placer](https://github.com/HiroYokoyama/moleditpy_nics_placer) | Places Bq ghost atoms at NICS(0)/NICS(1) points or across a 2D/3D grid |
| [MCP Server](https://github.com/HiroYokoyama/moleditpy-mcp_server) | Lets AI assistants such as Claude Desktop drive MoleditPy over the Model Context Protocol |
| xTB Optimizer | GFN2-xTB / GFN1-xTB geometry optimization through tblite |
| Mapped Cube Viewer | Maps a property such as ESP onto an isosurface from two cube files |

All 110+ plugins, with their requirements and supported platforms, are listed in the [Plugin Explorer](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/).

## Installation

The easiest way is the **Plugin Installer** plugin: download it from the [Plugin Explorer](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/?n=Plugin%20Installer), open **Plugin › Plugin Manager…** in MoleditPy, and drag the file into the window. Then use **Plugin › Plugin Installer…** to browse, install, and update plugins; every download is checked against the SHA-256 recorded in the registry to confirm that it is unchanged from the reviewed version. A mismatch blocks installation.

To install by hand, copy a plugin's `.py` file, or its folder containing `__init__.py`, into the plugin directory and restart MoleditPy:

- **Windows:** `C:\Users\<YourUser>\.moleditpy\plugins`
- **macOS / Linux:** `~/.moleditpy/plugins`

The maintained collection targets **MoleditPy 5 / PySide6**. For earlier hosts, use the matching historical snapshot:

| MoleditPy | Collection tag |
| :--- | :--- |
| 4 / PyQt6 | [`2026.10.19-MoleditPy_4`](https://github.com/HiroYokoyama/moleditpy-plugins/tree/2026.10.19-MoleditPy_4) |
| 3 | [`2026.06.19-MoleditPy_3`](https://github.com/HiroYokoyama/moleditpy-plugins/tree/2026.06.19-MoleditPy_3) |
| 2 | [`2026.03.31-MoleditPy_2`](https://github.com/HiroYokoyama/moleditpy-plugins/tree/2026.03.31-MoleditPy_2) |

Historical tags preserve the earlier collection and registry; they do not receive security updates. External plugins have their own releases and supported-host metadata.

## Writing a plugin

A plugin can be a single `.py` file with an `initialize(context)` function:

```python
PLUGIN_NAME = "My New Plugin"
PLUGIN_VERSION = "1.0"
PLUGIN_AUTHOR = "Your Name"

def initialize(context):
    context.add_menu_action("My Plugin/Say Hello", lambda: print("Hello!"))
```

For a new plugin, start from the [plugin template repository](https://github.com/HiroYokoyama/moleditpy-plugin-template), which includes headless tests, an API check against the application source, and a release workflow. The full API is in the [Plugin Development Manual (V5)](https://github.com/HiroYokoyama/python_molecular_editor/blob/main/docs/PLUGIN_DEVELOPMENT_MANUAL_V5.md). To list your plugin in the Explorer, see [CONTRIBUTING.md](CONTRIBUTING.md).

Plugin license information appears in the Explorer and Plugin Installer details.
New plugins can declare `PLUGIN_LICENSE = "LGPL-3.0-or-later"` (or their actual
SPDX license identifier/expression) for automatic registry updates. Existing
plugins can keep their source unchanged: maintainers record the documented
license in the registry, and subsequent updates preserve it when no constant is
declared. Unconfirmed licenses display as **Not specified**. The value describes
plugin code; dependencies, bundled data and additional permissions retain their
own terms. See [license metadata rules](CONTRIBUTING.md#license-metadata).

## Citation

If you use a plugin in your work, please cite it. Which DOI to cite depends on where the plugin lives:

| Plugin | Cite |
| :--- | :--- |
| **In-repo plugins** — everything under [`plugins/`](plugins/) in this repository | This collection: [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.18140902.svg)](https://doi.org/10.5281/zenodo.18140902) |
| **External plugins** — plugins distributed from their own repository (e.g. ORCA Input Generator Pro, PySCF Calculator) | That plugin's own DOI, shown as the DOI badge in its repository's README |

Click the DOI to open its Zenodo record; the **Citation** box there gives a ready-to-paste citation string (APA, BibTeX and other styles).

For reproducibility, it is better to also mention the versions you used: the plugin's exact name and version (both shown in the Plugin Installer), and the MoleditPy version. For example, in a methods section:

> Isotope patterns of the molecular ions were simulated with the MS Spectrum Simulation Neo plugin (version 2026.09.24) from the MoleditPy Plugin Collection (version 2026.09.26) in MoleditPy 4.11.0.

with the reference taken from the Citation box, e.g.:

```
Yokoyama, H. (2026). MoleditPy Plugin Collection (Version 2026.07.24) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.21522477
```

Please also cite MoleditPy itself: [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.17268532.svg)](https://doi.org/10.5281/zenodo.17268532)

## License & Disclaimer

This project is licensed under the GNU Lesser General Public License v3.0 (LGPLv3) - see the [LICENSE](LICENSE) file for details. As open-source software, it is provided 'as is' without warranty of any kind, and the author assumes no responsibility or liability for the results. Although outputs have been carefully verified, users are strongly encouraged to independently check and validate them for critical applications (such as publications). If you encounter any bugs, please open an issue.

## MoleditPy 5 compatibility

The maintained collection's active plugins and tests use
PySide6 for MoleditPy 5. Maintained first-party plugins use LGPL-3.0-or-later, except the components identified in LICENSING.md; historical releases and external plugins keep their own terms. External plugin entries still identify their published release assets; they will be updated through the registration scripts after each migrated plugin is released.

## Licensing scope

First-party code in this migration is LGPL-3.0-or-later. See [LICENSE](LICENSE), [COPYING](COPYING) and [dependency/provenance terms](LICENSING.md). Third-party components and historical releases retain their own terms.
