#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
POV-Ray Export Plugin for MoleditPy
Exports molecular structures as POV-Ray scene files for high-quality ray-traced rendering
"""

import logging

PLUGIN_NAME = "POV-Ray Export"
PLUGIN_VERSION = "2026.11.20"
PLUGIN_SUPPORTED_MOLEDITPY_VERSION = ">=5.0.0, <6.0.0"
PLUGIN_AUTHOR = "HiroYokoyama"
PLUGIN_DESCRIPTION = "Export molecular structures as POV-Ray scene files for professional ray-traced rendering"
PLUGIN_DEPENDENCIES = ["rdkit", "numpy", "PySide6-Essentials"]
PLUGIN_CONTEXT = None


def initialize(context):
    """Initialize the POV-Ray export plugin."""
    global PLUGIN_CONTEXT
    PLUGIN_CONTEXT = context
    context.add_export_action(
        "Export to POV-Ray Scene...", lambda: export_to_povray(context)
    )


def export_to_povray(context):
    """Main export function that generates a POV-Ray scene file."""
    from PySide6.QtWidgets import QFileDialog, QMessageBox
    import os

    # Get the main window and current molecule
    mw = context.get_main_window()
    mol = context.current_molecule

    # Check if there's a molecule to export
    if not mol or mol.GetNumAtoms() == 0:
        QMessageBox.warning(
            mw,
            "No Molecule",
            "No molecule loaded. Please create or load a molecule first.",
        )
        return

    # Check if the molecule has 3D coordinates
    if mol.GetNumConformers() == 0:
        QMessageBox.warning(
            mw,
            "No 3D Structure",
            "The molecule has no 3D coordinates. Please generate a 3D structure first.",
        )
        return

    # Get default directory from current file path
    default_dir = ""
    default_name = "molecule"
    try:
        if (
            hasattr(mw, "init_manager")
            and hasattr(mw.init_manager, "current_file_path")
            and mw.init_manager.current_file_path
        ):
            default_dir = os.path.dirname(mw.init_manager.current_file_path)
            base_name = os.path.splitext(
                os.path.basename(mw.init_manager.current_file_path)
            )[0]
            default_name = base_name
    except Exception as _e:  # noqa: BLE001 - path derivation falls back to a default name
        logging.warning("[povray_export.py:49] silenced: %s", _e)

    default_name += ".pov"
    default_path = (
        os.path.join(default_dir, default_name) if default_dir else default_name
    )

    # Ask user where to save the file
    file_path, _ = QFileDialog.getSaveFileName(
        mw,
        "Export to POV-Ray Scene",
        default_path,
        "POV-Ray Scene Files (*.pov);;All Files (*)",
    )

    if not file_path:
        return

    # Ensure .pov extension
    if not file_path.lower().endswith(".pov"):
        file_path += ".pov"
        # The dialog has checked the name without the extension only
        if os.path.exists(file_path) and (
            QMessageBox.question(
                mw, "Replace File?", f"{file_path}\nalready exists. Replace it?"
            )
            != QMessageBox.StandardButton.Yes
        ):
            return

    try:
        # Generate and save the POV-Ray scene
        scene_content, exp_w, exp_h = generate_povray_scene(mol, mw)

        with open(file_path, "w", encoding="utf-8") as f:
            f.write(scene_content)

        PLUGIN_CONTEXT.show_status_message(
            f"POV-Ray scene exported to {file_path}", 3000
        )

        unknown_style = _base_style(mw)[1]
        style_note = (
            f"\n\nThe 3D style '{unknown_style}' cannot be exported; "
            "ball and stick was written instead."
            if unknown_style
            else ""
        )

        # Show success message with instructions
        QMessageBox.information(
            mw,
            "Export Successful",
            f"POV-Ray scene saved to:\n{file_path}\n\n"
            "To render high quality:\n"
            "1. Install POV-Ray (www.povray.org)\n"
            "2. Open the .pov file in POV-Ray\n"
            "3. IMPORTANT: Select your resolution (e.g., 1920x1080 or better) from the dropdown menu in the top-left area of the POV-Ray window.\n\n"
            "Or use command line for recommended high quality:\n"
            f"povray +W{exp_w} +H{exp_h} +A0.01 +AM2 +R3 \"{os.path.basename(file_path)}\""
            + style_note,
        )

    except Exception as e:
        QMessageBox.critical(
            mw, "Export Failed", f"Failed to export POV-Ray scene:\n{str(e)}"
        )
        PLUGIN_CONTEXT.show_status_message(f"Export failed: {e}", 3000)


BASE_STYLES = ("ball_and_stick", "cpk", "wireframe", "stick")


def _base_style(mw):
    """``(base style, name)`` of the active 3D style; the name only if unknown."""
    raw = str(
        getattr(getattr(mw, "view_3d_manager", None), "current_3d_style", None)
        or "ball_and_stick"
    )
    # "Ball & Stick (Advanced Rendering)" draws the base style before the brackets
    words = raw.split("(")[0].lower().replace("&", " and ").replace("_", " ").split()
    name = "_".join(words)
    return (name, None) if name in BASE_STYLES else ("ball_and_stick", raw)


def _host_colors_are_current(mw, conf, n_atoms):
    """Whether the host's last own drawing was made for these coordinates.

    A 3D style of another plugin can leave the colors of an earlier molecule.
    """
    import numpy as np

    glyphs = getattr(getattr(mw, "view_3d_manager", None), "glyph_source", None)
    if glyphs is None:
        return True
    drawn = np.asarray(getattr(glyphs, "points", ()), dtype=float)
    if drawn.shape != (n_atoms, 3):
        return False
    now = [conf.GetAtomPosition(i) for i in range(n_atoms)]
    return np.allclose(drawn, [(p.x, p.y, p.z) for p in now], atol=1e-3)


def _aromatic_circles(mol, conf, settings, style, bond_radius, atom_color):
    """``(center, normal, radius, tube, color)`` per aromatic ring, as the host draws them."""
    import numpy as np

    if settings.get("display_kekule_3d", False) or not settings.get(
        "display_aromatic_circles_3d", False
    ):
        return []
    tube = bond_radius * settings.get("aromatic_torus_thickness_factor", 0.6)
    circles = []
    for ring in mol.GetRingInfo().AtomRings():
        if not all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
            continue
        points = np.array([list(conf.GetAtomPosition(i)) for i in ring])
        center = points.mean(axis=0)
        normal = np.cross(points[1] - points[0], points[2] - points[0])
        length = np.linalg.norm(normal)
        normal = normal / length if length > 0 else np.array([0.0, 0.0, 1.0])
        radius = np.linalg.norm(points - center, axis=1).mean() * 0.55
        if style == "ball_and_stick" and not settings.get(
            "ball_stick_use_cpk_bond_color", False
        ):
            from PySide6.QtGui import QColor

            q = QColor(settings.get("ball_stick_bond_color", "#7F7F7F"))
            color = (q.redF(), q.greenF(), q.blueF())
        else:
            symbols = [mol.GetAtomWithIdx(i).GetSymbol() for i in ring]
            color = atom_color(ring[symbols.index(max(symbols, key=symbols.count))])
        circles.append((center, normal, float(radius), float(tube), color))
    return circles


def _calculate_double_bond_offset(mol, bond, conf):
    """Calculate the offset direction for a double bond to make it planar."""
    import numpy as np

    begin_atom = mol.GetAtomWithIdx(bond.GetBeginAtomIdx())
    end_atom = mol.GetAtomWithIdx(bond.GetEndAtomIdx())

    begin_pos = np.array(conf.GetAtomPosition(bond.GetBeginAtomIdx()))
    end_pos = np.array(conf.GetAtomPosition(bond.GetEndAtomIdx()))

    bond_vec = end_pos - begin_pos
    bond_length = np.linalg.norm(bond_vec)
    if bond_length == 0:
        return np.array([0, 0, 1])

    bond_unit = bond_vec / bond_length

    # Check neighbors
    begin_neighbors = [
        np.array(conf.GetAtomPosition(n.GetIdx()))
        for n in begin_atom.GetNeighbors()
        if n.GetIdx() != bond.GetEndAtomIdx()
    ]
    end_neighbors = [
        np.array(conf.GetAtomPosition(n.GetIdx()))
        for n in end_atom.GetNeighbors()
        if n.GetIdx() != bond.GetBeginAtomIdx()
    ]

    normal_candidates = []

    for neighbors, pos in [(begin_neighbors, begin_pos), (end_neighbors, end_pos)]:
        for n_pos in neighbors:
            vec = n_pos - pos
            if np.linalg.norm(vec) > 1e-6:
                normal = np.cross(bond_vec, vec)
                norm_len = np.linalg.norm(normal)
                if norm_len > 1e-6:
                    normal_candidates.append(normal / norm_len)

    if normal_candidates:
        ref = normal_candidates[0]
        aligned = [n if np.dot(n, ref) >= 0 else -n for n in normal_candidates]
        avg_normal = np.mean(aligned, axis=0)
        avg_norm_len = np.linalg.norm(avg_normal)
        if avg_norm_len > 1e-6:
            avg_normal /= avg_norm_len
            offset_dir = np.cross(bond_unit, avg_normal)
            off_len = np.linalg.norm(offset_dir)
            if off_len > 1e-6:
                return offset_dir / off_len

    # Fallback
    v_arb = np.array([0, 0, 1])
    if np.allclose(np.abs(np.dot(bond_unit, v_arb)), 1.0):
        v_arb = np.array([0, 1, 0])
    off_dir = np.cross(bond_unit, v_arb)
    return off_dir / np.linalg.norm(off_dir)


def generate_povray_scene(mol, mw):
    """Generate the POV-Ray scene file content."""
    import math
    import numpy as np
    from rdkit import Chem

    pt = Chem.GetPeriodicTable()

    # Get 3D coordinates
    conf = mol.GetConformer()

    # Extract actual rendering data from the 3D view
    color_map = (
        getattr(mw.view_3d_manager, "_3d_color_map", {})
        if hasattr(mw, "view_3d_manager")
        else {}
    )
    colors_are_current = _host_colors_are_current(mw, conf, mol.GetNumAtoms())
    if not colors_are_current:
        color_map = {}
    current_style, unknown_style = _base_style(mw)
    settings = (
        getattr(mw.init_manager, "settings", {}) if hasattr(mw, "init_manager") else {}
    )

    # Kekulize if enabled in settings, as the host does for its 3D view
    if settings.get("display_kekule_3d", False):
        try:
            kekulized = Chem.Mol(mol)
            Chem.Kekulize(kekulized, clearAromaticFlags=True)
            mol = kekulized
        except (RuntimeError, AttributeError, TypeError, ValueError) as _e:
            logging.warning("Kekulize failed; aromatic bonds are kept: %s", _e)

    # Get actual atom radii from the glyph source if available
    actual_radii = None
    if (
        colors_are_current
        and not unknown_style
        and hasattr(mw, "view_3d_manager")
        and hasattr(mw.view_3d_manager, "glyph_source")
        and mw.view_3d_manager.glyph_source is not None
    ):
        try:
            actual_radii = mw.view_3d_manager.glyph_source["radii"]
        except (RuntimeError, AttributeError, KeyError, IndexError, TypeError, ValueError) as _e:
            logging.warning("[povray_export.py:167] silenced: %s", _e)

    # Bond parameters from settings
    if current_style == "wireframe":
        cyl_radius = settings.get("wireframe_bond_radius", 0.01)
        double_radius_factor = settings.get("wireframe_double_bond_radius_factor", 0.8)
        triple_radius_factor = settings.get("wireframe_triple_bond_radius_factor", 0.75)
        double_offset_factor = settings.get("wireframe_double_bond_offset_factor", 3.0)
        triple_offset_factor = settings.get("wireframe_triple_bond_offset_factor", 3.0)
    elif current_style == "stick":
        cyl_radius = settings.get("stick_bond_radius", 0.15)
        double_radius_factor = settings.get("stick_double_bond_radius_factor", 0.60)
        triple_radius_factor = settings.get("stick_triple_bond_radius_factor", 0.40)
        double_offset_factor = settings.get("stick_double_bond_offset_factor", 1.5)
        triple_offset_factor = settings.get("stick_triple_bond_offset_factor", 1.0)
    else:  # ball_and_stick
        cyl_radius = settings.get("ball_stick_bond_radius", 0.1)
        double_radius_factor = settings.get("ball_stick_double_bond_radius_factor", 0.8)
        triple_radius_factor = settings.get(
            "ball_stick_triple_bond_radius_factor", 0.75
        )
        double_offset_factor = settings.get("ball_stick_double_bond_offset_factor", 2.0)
        triple_offset_factor = settings.get("ball_stick_triple_bond_offset_factor", 2.0)

    # Background color from settings
    bg_hex = settings.get("background_color", "#4f4f4f")
    try:
        from PySide6.QtGui import QColor

        q_bg = QColor(bg_hex)
        bg_rgb = (q_bg.redF(), q_bg.greenF(), q_bg.blueF())
    except Exception:  # noqa: BLE001 - colour parse must fall back, not fail
        bg_rgb = (0.31, 0.31, 0.31)  # Default gray

    # Calculate molecule center and bounds for camera positioning (fallback only)
    atom_positions = []
    for atom in mol.GetAtoms():
        pos = conf.GetAtomPosition(atom.GetIdx())
        atom_positions.append(np.array([pos.x, pos.y, pos.z]))

    if atom_positions:
        center_x = sum(p[0] for p in atom_positions) / len(atom_positions)
        center_y = sum(p[1] for p in atom_positions) / len(atom_positions)
        center_z = sum(p[2] for p in atom_positions) / len(atom_positions)

        # Calculate bounds
        max_dist = 0
        for p in atom_positions:
            dist = math.sqrt(
                (p[0] - center_x) ** 2 + (p[1] - center_y) ** 2 + (p[2] - center_z) ** 2
            )
            max_dist = max(max_dist, dist)
    else:
        center_x = center_y = center_z = 0
        max_dist = 5

    # Get current camera and resolution from plotter if available
    camera_data = {
        "location": (center_x, center_y, center_z + max_dist * 3),
        "look_at": (center_x, center_y, center_z),
        "sky": (0, 1, 0),
        "angle": 45,
        "orthographic": False,
        "width": 1920,  # Initial fallback
        "height": 1080,
    }

    plotter = mw.plotter
    if plotter is not None:
        # Get resolution
        if hasattr(plotter, "window_size"):
            camera_data["width"], camera_data["height"] = plotter.window_size

        # Get camera
        if hasattr(plotter, "camera"):
            vtk_camera = plotter.camera
            pos = vtk_camera.GetPosition()
            focal = vtk_camera.GetFocalPoint()
            up = vtk_camera.GetViewUp()

            camera_data["location"] = pos
            camera_data["look_at"] = focal
            camera_data["sky"] = up

            # Determine if orthographic
            if vtk_camera.GetParallelProjection():
                camera_data["orthographic"] = True
                # For orthographic, we need to scale the "right" and "up" vectors by ParallelScale
                camera_data["parallel_scale"] = vtk_camera.GetParallelScale()

            # Get FOV (VTK ViewAngle is vertical FOV)
            camera_data["angle"] = vtk_camera.GetViewAngle()

    # CPK colors for common elements (RGB 0-1 range) - fallback only
    cpk_colors = {
        "H": (1.0, 1.0, 1.0),
        "He": (0.85, 1.0, 1.0),
        "Li": (0.8, 0.5, 1.0),
        "Be": (0.76, 1.0, 0.0),
        "B": (1.0, 0.7, 0.7),
        "C": (0.56, 0.56, 0.56),
        "N": (0.19, 0.31, 0.97),
        "O": (1.0, 0.05, 0.05),
        "F": (0.56, 0.88, 0.31),
        "Ne": (0.7, 0.89, 0.96),
        "Na": (0.67, 0.36, 0.95),
        "Mg": (0.54, 1.0, 0.0),
        "Al": (0.75, 0.65, 0.65),
        "Si": (0.94, 0.78, 0.63),
        "P": (1.0, 0.65, 0.0),
        "S": (1.0, 1.0, 0.19),
        "Cl": (0.12, 0.94, 0.12),
        "Ar": (0.5, 0.82, 0.89),
        "K": (0.56, 0.25, 0.83),
        "Ca": (0.24, 1.0, 0.0),
        "Fe": (0.88, 0.4, 0.2),
        "Cu": (0.78, 0.5, 0.2),
        "Zn": (0.49, 0.5, 0.69),
        "Br": (0.65, 0.16, 0.16),
        "I": (0.58, 0.0, 0.58),
        "Au": (1.0, 0.82, 0.14),
    }

    # Smart Resolution Scaling
    res_scale = 1.0
    if camera_data["width"] < 1280:
        res_scale = 2.0
    elif camera_data["width"] < 2560:
        res_scale = 1.5
    else:
        res_scale = 1.0

    exp_w = int(camera_data["width"] * res_scale)
    exp_h = int(camera_data["height"] * res_scale)

    # Extract specular/roughness from settings
    specular_val = settings.get("specular", 0.2)
    specular_power = settings.get("specular_power", 20)
    # Convert specular power to roughness (approximate)
    roughness_val = max(0.01, min(1.0, 1.0 - (specular_power / 100.0)))

    # Start building the scene
    lines = []

    # Header
    lines.append("#version 3.7;")
    lines.append("// POV-Ray Scene File")
    lines.append(f"// Generated from MoleditPy - {PLUGIN_NAME} v{PLUGIN_VERSION}")
    lines.append("// Molecular structure with atoms and bonds")
    lines.append("//")
    lines.append(
        "// NOTE: To get high-resolution output, select your desired resolution"
    )
    lines.append("// (e.g., 1280x1024) from the dropdown menu in the POV-Ray GUI.")
    lines.append("//")
    lines.append(f"// Recommended Command Line (Smart Scaling):")
    lines.append(f"// povray +W{exp_w} +H{exp_h} +A0.01 +AM2 +R3 <filename>.pov")
    lines.append("")

    # Global settings
    lines.append('#include "colors.inc"')
    lines.append('#include "textures.inc"')
    lines.append('#include "finish.inc"')
    lines.append('#include "rad_def.inc"')
    lines.append('#include "transforms.inc"')
    lines.append("")

    lines.append("global_settings {")
    lines.append("  assumed_gamma 1.0")
    lines.append("  max_trace_level 8")
    lines.append("  // Radiosity for realistic lighting")
    lines.append("  radiosity {")
    lines.append("    Rad_Settings(Radiosity_Final, off, off)")
    lines.append("  }")
    lines.append("}")
    lines.append("")

    # Background and Environment
    lines.append(
        f"background {{ color srgb <{bg_rgb[0]:.3f}, {bg_rgb[1]:.3f}, {bg_rgb[2]:.3f}> }}"
    )
    lines.append("")

    lines.append(
        "// Sky sphere for reflections - using bozo for smooth, edge-free background"
    )
    lines.append("sky_sphere {")
    lines.append("  pigment {")
    lines.append("    bozo")
    lines.append("    turbulence 0.6")
    lines.append("    color_map {")
    lines.append(
        f"      [0.0 color srgb <{bg_rgb[0] * 0.95:.3f}, {bg_rgb[1] * 0.95:.3f}, {bg_rgb[2] * 0.95:.3f}>]"
    )
    lines.append(
        f"      [0.5 color srgb <{bg_rgb[0]:.3f}, {bg_rgb[1]:.3f}, {bg_rgb[2]:.3f}>]"
    )
    lines.append(
        f"      [1.0 color srgb <{min(1.0, bg_rgb[0] * 1.05):.3f}, {min(1.0, bg_rgb[1] * 1.05):.3f}, {min(1.0, bg_rgb[2] * 1.05):.3f}>]"
    )
    lines.append("    }")
    lines.append("    scale 0.5")
    lines.append("  }")
    lines.append("}")
    lines.append("")

    # Camera
    loc = camera_data["location"]
    look = camera_data["look_at"]
    sky = camera_data["sky"]

    lines.append("camera {")
    if camera_data["orthographic"]:
        lines.append("  orthographic")
        # Scale the view area
        s = camera_data["parallel_scale"]
        lines.append(f"  up y*{s * 2}")
        lines.append(f"  right -x*{s * 2}*image_width/image_height")
    else:
        lines.append("  perspective")
        # Use negative x for right vector to match VTK's right-handed system
        lines.append("  right -x*image_width/image_height")
        # VTK's angle is vertical, POV-Ray's is horizontal
        lines.append(
            f"  angle 2*degrees(atan2(tan(radians({camera_data['angle']}/2))"
            "*image_width/image_height, 1))"
        )

    lines.append(f"  location <{loc[0]:.4f}, {loc[1]:.4f}, {loc[2]:.4f}>")
    lines.append(f"  look_at <{look[0]:.4f}, {look[1]:.4f}, {look[2]:.4f}>")
    lines.append(f"  sky <{sky[0]:.4f}, {sky[1]:.4f}, {sky[2]:.4f}>")
    lines.append("}")
    lines.append("")

    # Lighting
    # We'll use a main area light for soft shadows and some fill lights
    # The lights follow the camera, like the one of the main window
    light_dist = max_dist * 5
    back = np.array(loc, dtype=float) - np.array(look, dtype=float)
    side = np.cross(np.array(sky, dtype=float), back)
    if np.linalg.norm(side) > 1e-6:
        back /= np.linalg.norm(back)
        side /= np.linalg.norm(side)
    else:
        back, side = np.array([0.0, 0.0, 1.0]), np.array([1.0, 0.0, 0.0])
    above = np.cross(back, side)
    main_light = np.array(loc) + light_dist * (side + above + back)
    fill_light = np.array(loc) - light_dist * (side + back)
    rim_light = np.array(look) - light_dist * (above + back)
    lines.append("// High-quality Area Light")
    lines.append("light_source {")
    lines.append("  <{:.4f}, {:.4f}, {:.4f}>".format(*main_light))
    lines.append("  color rgb <1.0, 1.0, 1.0>")
    lines.append("  area_light <5, 0, 0>, <0, 5, 0>, 5, 5")
    lines.append("  adaptive 1")
    lines.append("  jitter")
    lines.append("  circular orient")
    lines.append("}")
    lines.append("")

    lines.append("// Fill light")
    lines.append("light_source {")
    lines.append("  <{:.4f}, {:.4f}, {:.4f}>".format(*fill_light))
    lines.append("  color rgb <0.3, 0.3, 0.3>")
    lines.append("  shadowless")
    lines.append("}")
    lines.append("")

    lines.append("// Back light for rim highlights")
    lines.append("light_source {")
    lines.append("  <{:.4f}, {:.4f}, {:.4f}>".format(*rim_light))
    lines.append("  color rgb <0.2, 0.2, 0.2>")
    lines.append("  shadowless")
    lines.append("}")
    lines.append("")

    # Define common finish for atoms
    lines.append("/*")
    lines.append("// Alternative Finish for atoms - Shiny Plastic")
    lines.append("#declare AtomFinish = finish {")
    lines.append("  ambient 0.1")
    lines.append("  diffuse 0.7")
    lines.append(f"  specular {specular_val:.2f}")
    lines.append(f"  roughness {roughness_val:.3f}")
    lines.append("  reflection { 0.05 }")
    lines.append("}")
    lines.append("// Alternative Finish for bonds - Matte")
    lines.append("#declare BondFinish = finish {")
    lines.append("  ambient 0.1")
    lines.append("  diffuse 0.8")
    lines.append(f"  specular {specular_val / 2:.2f}")
    lines.append(
        f"  roughness {roughness_val * 2 if roughness_val * 2 < 1.0 else 1.0:.3f}"
    )
    lines.append("}")
    lines.append("*/")
    lines.append("")

    lines.append("// Finish for atoms - ultra-metallic finish")
    lines.append("#declare AtomFinish = finish {")
    lines.append("  ambient 0.05")
    lines.append("  diffuse 0.4")
    lines.append("  brilliance 2.0")
    lines.append(f"  specular {min(1.0, specular_val * 2):.2f}")
    lines.append(f"  roughness {roughness_val * 0.5:.3f}")
    lines.append("  metallic 0.8")
    lines.append("  reflection {")
    lines.append("    0.3, 0.7")
    lines.append("    fresnel on")
    lines.append("    falloff 1.0")
    lines.append("    exponent 1.0")
    lines.append("    metallic 0.8")
    lines.append("  }")
    lines.append("  conserve_energy")
    lines.append("}")
    lines.append("")

    # Define common finish for bonds
    lines.append("// Finish for bonds - sleek chrome-like metal")
    lines.append("#declare BondFinish = finish {")
    lines.append("  ambient 0.1")
    lines.append("  diffuse 0.5")
    lines.append(f"  specular {min(1.0, specular_val):.2f}")
    lines.append(f"  roughness {max(0.001, roughness_val * 0.2):.3f}")
    lines.append("  metallic 0.6")
    lines.append("  reflection { 0.25, 0.5 metallic 0.6 }")
    lines.append("}")
    lines.append("")

    # Create atoms
    if current_style != "wireframe":
        lines.append("// ===== ATOMS =====")
        lines.append("")

        # In stick style, terminal atoms with double/triple bonds are split
        atoms_to_draw = []  # list of (pos, radius, color, symbol, idx)

        if current_style == "stick":
            skip_indices = set()
            for atom in mol.GetAtoms():
                idx = atom.GetIdx()
                if atom.GetDegree() == 1:
                    bond = atom.GetBonds()[0]
                    bt = bond.GetBondType()
                    if bt in [Chem.BondType.DOUBLE, Chem.BondType.TRIPLE]:
                        other_idx = (
                            bond.GetBeginAtomIdx()
                            if bond.GetEndAtomIdx() == idx
                            else bond.GetEndAtomIdx()
                        )
                        pos_i = np.array(conf.GetAtomPosition(idx))
                        pos_other = np.array(conf.GetAtomPosition(other_idx))
                        bond_vec = pos_i - pos_other
                        bond_unit = bond_vec / np.linalg.norm(bond_vec)

                        # Get offset parameters
                        if bt == Chem.BondType.DOUBLE:
                            off_dir = _calculate_double_bond_offset(mol, bond, conf)
                            off_dist = cyl_radius * double_offset_factor / 2
                            sphere_rad = cyl_radius * double_radius_factor
                            offsets = [off_dir * off_dist, -off_dir * off_dist]
                        else:  # TRIPLE
                            v_arb = np.array([0, 0, 1])
                            if np.allclose(np.abs(np.dot(bond_unit, v_arb)), 1.0):
                                v_arb = np.array([0, 1, 0])
                            off_dir = np.cross(bond_unit, v_arb)
                            off_dir /= np.linalg.norm(off_dir)
                            off_dist = cyl_radius * triple_offset_factor
                            sphere_rad = cyl_radius * triple_radius_factor
                            offsets = [
                                np.zeros(3),
                                off_dir * off_dist,
                                -off_dir * off_dist,
                            ]

                        # Get color
                        color_key = f"atom_{idx}"
                        if color_key in color_map:
                            color = tuple(c / 255.0 for c in color_map[color_key])
                        else:
                            color = cpk_colors.get(atom.GetSymbol(), (0.8, 0.8, 0.8))

                        for off in offsets:
                            atoms_to_draw.append(
                                (pos_i + off, sphere_rad, color, atom.GetSymbol(), idx)
                            )
                        skip_indices.add(idx)

            # Add remaining atoms
            for atom in mol.GetAtoms():
                idx = atom.GetIdx()
                if idx in skip_indices:
                    continue
                pos = conf.GetAtomPosition(idx)
                symbol = atom.GetSymbol()
                color_key = f"atom_{idx}"
                color = (
                    tuple(c / 255.0 for c in color_map[color_key])
                    if color_key in color_map
                    else cpk_colors.get(symbol, (0.8, 0.8, 0.8))
                )
                radius = (
                    float(actual_radii[idx])
                    if actual_radii is not None and idx < len(actual_radii)
                    else cyl_radius
                )
                atoms_to_draw.append(
                    (np.array([pos.x, pos.y, pos.z]), radius, color, symbol, idx)
                )
        else:
            # Standard ball_and_stick or cpk
            for atom in mol.GetAtoms():
                idx = atom.GetIdx()
                pos = conf.GetAtomPosition(idx)
                symbol = atom.GetSymbol()
                color_key = f"atom_{idx}"
                color = (
                    tuple(c / 255.0 for c in color_map[color_key])
                    if color_key in color_map
                    else cpk_colors.get(symbol, (0.8, 0.8, 0.8))
                )

                if actual_radii is not None and idx < len(actual_radii):
                    radius = float(actual_radii[idx])
                else:
                    if current_style == "cpk":
                        scale = settings.get("cpk_atom_scale", 1.0)
                        try:
                            r = pt.GetRvdw(pt.GetAtomicNumber(symbol))
                            radius = (r if r > 0.1 else 1.5) * scale
                        except (RuntimeError, AttributeError, TypeError, ValueError):
                            radius = 1.5 * scale
                    else:  # ball_and_stick
                        scale = settings.get("ball_stick_atom_scale", 1.0)
                        try:
                            # Use 0.3 factor matching app's constants.py VDW_RADII
                            r = pt.GetRvdw(pt.GetAtomicNumber(symbol))
                            radius = (r if r > 0.1 else 1.5) * 0.3 * scale
                        except (RuntimeError, AttributeError, TypeError, ValueError):
                            radius = 0.4 * scale
                atoms_to_draw.append(
                    (np.array([pos.x, pos.y, pos.z]), radius, color, symbol, idx)
                )

        for pos, radius, color, symbol, idx in atoms_to_draw:
            lines.append(f"// Atom {idx}: {symbol}")
            lines.append("sphere {")
            lines.append(f"  <{pos[0]:.4f}, {pos[1]:.4f}, {pos[2]:.4f}>, {radius:.4f}")
            lines.append("  texture {")
            lines.append(
                f"    pigment {{ color srgb <{color[0]:.3f}, {color[1]:.3f}, {color[2]:.3f}> }}"
            )
            lines.append("    finish { AtomFinish }")
            lines.append("  }")
            lines.append("  interior { ior 1.5 }  // used by the fresnel reflection")
            lines.append("}")
            lines.append("")
    # Always populate atom_positions for bonds
    for atom in mol.GetAtoms():
        idx = atom.GetIdx()
        pos = conf.GetAtomPosition(idx)
        atom_positions[idx] = np.array([pos.x, pos.y, pos.z])

    # Create bonds
    if current_style != "cpk":
        lines.append("// ===== BONDS =====")
        lines.append("")

        bond_counter = 0
        for bond in mol.GetBonds():
            begin_idx = bond.GetBeginAtomIdx()
            end_idx = bond.GetEndAtomIdx()
            bond_type = bond.GetBondType()

            pos1 = atom_positions[begin_idx]
            pos2 = atom_positions[end_idx]
            d = pos2 - pos1
            h = np.linalg.norm(d)
            if h == 0:
                continue

            # Helper to add a cylinder segment to POV-Ray lines
            def add_pov_segment(p1, p2, radius, rgb_255, comment):
                rgb = tuple(c / 255.0 for c in rgb_255)
                lines.append(f"// {comment}")
                lines.append("cylinder {")
                lines.append(f"  <{p1[0]:.4f}, {p1[1]:.4f}, {p1[2]:.4f}>,")
                lines.append(f"  <{p2[0]:.4f}, {p2[1]:.4f}, {p2[2]:.4f}>,")
                lines.append(f"  {radius:.4f}")
                lines.append("  texture {")
                lines.append(
                    f"    pigment {{ color srgb <{rgb[0]:.3f}, {rgb[1]:.3f}, {rgb[2]:.3f}> }}"
                )
                lines.append("    finish { BondFinish }")
                lines.append("  }")
                lines.append("}")

            # Every bond type other than double or triple (single, aromatic,
            # dative, zero, ...) is exported as one cylinder, like the host's
            # 3D view, so coordination bonds from MOL/SDF files are kept.
            if bond_type not in (
                Chem.rdchem.BondType.DOUBLE,
                Chem.rdchem.BondType.TRIPLE,
            ):
                if f"bond_{bond_counter}" in color_map:
                    # Uniform color
                    add_pov_segment(
                        pos1,
                        pos2,
                        cyl_radius,
                        color_map[f"bond_{bond_counter}"],
                        f"Bond {bond_counter}",
                    )
                elif f"bond_{bond_counter}_start" in color_map:
                    # CPK Split
                    mid = (pos1 + pos2) / 2
                    add_pov_segment(
                        pos1,
                        mid,
                        cyl_radius,
                        color_map[f"bond_{bond_counter}_start"],
                        f"Bond {bond_counter} start",
                    )
                    add_pov_segment(
                        mid,
                        pos2,
                        cyl_radius,
                        color_map[f"bond_{bond_counter}_end"],
                        f"Bond {bond_counter} end",
                    )
                else:
                    # Fallback to gray
                    add_pov_segment(
                        pos1,
                        pos2,
                        cyl_radius,
                        (153, 153, 153),
                        f"Bond {bond_counter} (fallback)",
                    )
            else:
                if bond_type == Chem.rdchem.BondType.DOUBLE:
                    r = cyl_radius * double_radius_factor
                    off_dir = _calculate_double_bond_offset(mol, bond, conf)
                    s_double = cyl_radius * double_offset_factor
                    p1_start, p1_end = (
                        pos1 + off_dir * (s_double / 2),
                        pos2 + off_dir * (s_double / 2),
                    )
                    p2_start, p2_end = (
                        pos1 - off_dir * (s_double / 2),
                        pos2 - off_dir * (s_double / 2),
                    )

                    # Colors for first segment
                    if f"bond_{bond_counter}_1" in color_map:
                        add_pov_segment(
                            p1_start,
                            p1_end,
                            r,
                            color_map[f"bond_{bond_counter}_1"],
                            f"Bond {bond_counter} segment 1",
                        )
                    else:
                        mid = (p1_start + p1_end) / 2
                        add_pov_segment(
                            p1_start,
                            mid,
                            r,
                            color_map.get(
                                f"bond_{bond_counter}_1_start", (153, 153, 153)
                            ),
                            f"Bond {bond_counter} seg 1 start",
                        )
                        add_pov_segment(
                            mid,
                            p1_end,
                            r,
                            color_map.get(
                                f"bond_{bond_counter}_1_end", (153, 153, 153)
                            ),
                            f"Bond {bond_counter} seg 1 end",
                        )

                    # Colors for second segment
                    if f"bond_{bond_counter}_2" in color_map:
                        add_pov_segment(
                            p2_start,
                            p2_end,
                            r,
                            color_map[f"bond_{bond_counter}_2"],
                            f"Bond {bond_counter} segment 2",
                        )
                    else:
                        mid = (p2_start + p2_end) / 2
                        add_pov_segment(
                            p2_start,
                            mid,
                            r,
                            color_map.get(
                                f"bond_{bond_counter}_2_start", (153, 153, 153)
                            ),
                            f"Bond {bond_counter} seg 2 start",
                        )
                        add_pov_segment(
                            mid,
                            p2_end,
                            r,
                            color_map.get(
                                f"bond_{bond_counter}_2_end", (153, 153, 153)
                            ),
                            f"Bond {bond_counter} seg 2 end",
                        )

                elif bond_type == Chem.rdchem.BondType.TRIPLE:
                    r = cyl_radius * triple_radius_factor
                    s_triple = cyl_radius * triple_offset_factor

                    bond_vec = pos2 - pos1
                    bond_unit = bond_vec / np.linalg.norm(bond_vec)
                    v_arb = np.array([0, 0, 1])
                    if np.allclose(np.abs(np.dot(bond_unit, v_arb)), 1.0):
                        v_arb = np.array([0, 1, 0])
                    off_dir = np.cross(bond_unit, v_arb)
                    off_dir /= np.linalg.norm(off_dir)

                    if f"bond_{bond_counter}_1" in color_map:
                        add_pov_segment(
                            pos1,
                            pos2,
                            r,
                            color_map[f"bond_{bond_counter}_1"],
                            f"Bond {bond_counter} center",
                        )
                    else:
                        mid = (pos1 + pos2) / 2
                        ccol1 = color_map.get(
                            f"bond_{bond_counter}_1_start", (153, 153, 153)
                        )
                        ccol2 = color_map.get(
                            f"bond_{bond_counter}_1_end", (153, 153, 153)
                        )
                        add_pov_segment(
                            pos1, mid, r, ccol1, f"Bond {bond_counter} center start"
                        )
                        add_pov_segment(
                            mid, pos2, r, ccol2, f"Bond {bond_counter} center end"
                        )

                    # Sides
                    for i, sign in enumerate([1, -1], 2):
                        offset = off_dir * s_triple * sign
                        p_start, p_end = pos1 + offset, pos2 + offset
                        suffix = f"_{i}"
                        if f"bond_{bond_counter}{suffix}" in color_map:
                            add_pov_segment(
                                p_start,
                                p_end,
                                r,
                                color_map[f"bond_{bond_counter}{suffix}"],
                                f"Bond {bond_counter} side {i - 1}",
                            )
                        else:
                            mid = (p_start + p_end) / 2
                            add_pov_segment(
                                p_start,
                                mid,
                                r,
                                color_map.get(
                                    f"bond_{bond_counter}{suffix}_start",
                                    (153, 153, 153),
                                ),
                                f"Bond {bond_counter} side {i - 1} start",
                            )
                            add_pov_segment(
                                mid,
                                p_end,
                                r,
                                color_map.get(
                                    f"bond_{bond_counter}{suffix}_end", (153, 153, 153)
                                ),
                                f"Bond {bond_counter} side {i - 1} end",
                            )

            bond_counter += 1
        lines.append("")

    def atom_color(idx):
        if f"atom_{idx}" in color_map:
            return tuple(c / 255.0 for c in color_map[f"atom_{idx}"])
        return cpk_colors.get(mol.GetAtomWithIdx(idx).GetSymbol(), (0.8, 0.8, 0.8))

    circles = _aromatic_circles(
        mol, conf, settings, current_style, cyl_radius, atom_color
    )
    for i, (center, normal, radius, tube, color) in enumerate(circles):
        lines.append(f"// Aromatic ring {i}")
        lines.append("torus {")
        lines.append(f"  {radius:.4f}, {tube:.4f}")
        lines.append("  texture {")
        lines.append(
            f"    pigment {{ color srgb <{color[0]:.3f}, {color[1]:.3f}, {color[2]:.3f}> }}"
        )
        lines.append("    finish { BondFinish }")
        lines.append("  }")
        # POV-Ray's torus lies in the xz plane
        lines.append(
            "  Reorient_Trans(y, <{:.6f}, {:.6f}, {:.6f}>)".format(*normal)
        )
        lines.append("  translate <{:.4f}, {:.4f}, {:.4f}>".format(*center))
        lines.append("}")
        lines.append("")

    # Optional reflecting floor (commented out by default to avoid "molecular shadow")
    lines.append("// Optional reflecting floor (uncomment to enable)")
    lines.append("/*")
    lines.append("plane {")
    lines.append(f"  y, {center_y - max_dist - 2}")
    lines.append("  texture {")
    lines.append(
        f"    pigment {{ color srgb <{bg_rgb[0] * 0.8:.3f}, {bg_rgb[1] * 0.8:.3f}, {bg_rgb[2] * 0.8:.3f}> }}"
    )
    lines.append("    finish { ")
    lines.append("      ambient 0.1 diffuse 0.6 ")
    lines.append("      reflection { 0.1, 0.3 fresnel on } ")
    lines.append("      conserve_energy")
    lines.append("    }")
    lines.append("  }")
    lines.append("  interior { ior 1.5 }")
    lines.append("}")
    lines.append("*/")
    lines.append("")

    lines.append(
        f"// End of scene - {mol.GetNumAtoms()} atoms, {mol.GetNumBonds()} bonds"
    )

    return "\n".join(lines), exp_w, exp_h


def run(mw):
    if not hasattr(mw, "plugin_manager"):
        return

    context = PLUGIN_CONTEXT
    if not context:
        return

    export_to_povray(context)
