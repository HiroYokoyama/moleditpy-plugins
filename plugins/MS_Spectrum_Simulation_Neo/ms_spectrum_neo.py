# -*- coding: utf-8 -*-
import sys
import math
import re
import base64
from io import BytesIO

try:
    import numpy as np
except ImportError:
    np = None
from PySide6.QtWidgets import (
    QDialog,
    QGroupBox, QFormLayout, QLineEdit, QComboBox, QSpinBox,
    QVBoxLayout,
    QHBoxLayout,
    QLabel,
    QWidget,
    QMessageBox,
    QPushButton,
    QFileDialog,
    QCheckBox,
    QDoubleSpinBox,
    QApplication,
)
from PySide6.QtGui import (
    QPainter,
    QPen,
    QColor,
    QFont,
    QPalette,
    QPageSize,
    QTextDocument,
    QImage,
    QPageLayout,
)
from PySide6.QtCore import (
    Qt,
    QRectF,
    QPointF,
    QTimer,
    QByteArray,
    QBuffer,
    QIODevice,
    QSizeF,
    QMarginsF,
    QLineF,
)
from PySide6.QtPrintSupport import QPrinter
import logging

try:
    from rdkit import Chem
    from rdkit.Chem import Descriptors, Draw
except ImportError:
    Chem = None
    Descriptors = None
    Draw = None

PLUGIN_VERSION = "2026.12.24"
PLUGIN_SUPPORTED_MOLEDITPY_VERSION = ">=5.0.0, <6.0.0"
PLUGIN_AUTHOR = "HiroYokoyama"

PLUGIN_NAME = "MS Spectrum Simulation Neo"
PLUGIN_DESCRIPTION = "Simulates the isotope pattern of the molecular ion (M, or an adduct ion such as [M+H]+ or [M+Na]+) for the currently loaded molecule. Fragment peaks are not simulated. Includes Gaussian broadening and interactive zoom/pan."
PLUGIN_DEPENDENCIES = ["rdkit", "numpy", "PySide6-Essentials"]

# RDKit's periodic table has no entry for the hydrogen isotope symbols.
HYDROGEN_ISOTOPE_MASSES = {"D": 2.0141017781, "T": 3.0160492779}

#: No natural isotope sits further than 10 mass units from its element's most
#: common isotope, so this half-width provably enumerates all of them.
ISOTOPE_SCAN_HALF_WIDTH = 12


def _isotope_mass(pt, sym):
    if sym in HYDROGEN_ISOTOPE_MASSES:
        return HYDROGEN_ISOTOPE_MASSES[sym]
    match = re.fullmatch(r"\[(\d+)([A-Z][a-z]?)\]", sym)
    if match:
        mass = pt.GetMassForIsotope(pt.GetAtomicNumber(match[2]), int(match[1]))
        if mass <= 0:
            raise ValueError("Unknown isotope: " + sym)
        return mass
    return None


def formula_charge(formula):
    """Net charge written at the end of a formula, e.g. -1 for "C7H5O2-"."""
    match = re.search(r"([+-])(\d*)$", re.sub(r"\s+", "", formula))
    if not match:
        return 0
    return int(match[1] + (match[2] or "1"))


MAX_ISOTOPE_ATOMS = 10000
MAX_PROFILE_POINTS = 500000


class MSSpectrumDialog(QDialog):
    def __init__(self, context):
        super().__init__(parent=context.get_main_window())
        self.setWindowTitle("MS Spectrum Simulation Neo")
        self.resize(500, 700)
        self.context = context
        self.mol = self.context.current_molecule
        self._synced_signature = None

        # Setup timer for auto-update
        self.timer = QTimer(self)
        self.timer.timeout.connect(self.check_update)
        # We start the timer later if sync is checked

        # Clean white look - forced light mode to prevent dark mode unreadability
        self.setStyleSheet("""
            QDialog {
                background-color: #ffffff;
                color: #000000;
            }
            QLabel {
                color: #333333;
                font-size: 14px;
                font-family: 'Segoe UI', sans-serif;
            }
            QGroupBox {
                border: 1px solid #dddddd;
                border-radius: 4px;
                margin-top: 20px;
                padding-top: 10px;
                color: #000000;
            }
            QGroupBox::title {
                subcontrol-origin: margin;
                subcontrol-position: top center;
                padding: 0 5px;
                color: #555555;
            }
            QLineEdit, QComboBox, QSpinBox, QDoubleSpinBox {
                background-color: #ffffff;
                color: #000000;
            }
            QComboBox QAbstractItemView {
                background-color: #ffffff;
                color: #000000;
            }
            QCheckBox {
                color: #000000;
            }
            QPushButton {
                background-color: #f0f0f0;
                color: #000000;
                border: 1px solid #cccccc;
                padding: 5px;
                border-radius: 3px;
            }
            QPushButton:hover {
                background-color: #e0e0e0;
            }
        """)

        # Register window for V3 lifecycle management
        self.context.register_window("main_panel", self)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(10, 10, 10, 10)

        # --- Settings Panel ---
        settings_group = QGroupBox("Configuration")
        settings_layout = QFormLayout(settings_group)

        # 1. Formula Input
        self.formula_input = QLineEdit()
        self.formula_input.setToolTip("Supports explicit isotope labels such as [13C] and D; up to 10,000 atoms per simulated ion.")
        if self.mol:
            # Initial calculation (usually from passed 3D molecule)
            try:
                formula = Chem.rdMolDescriptors.CalcMolFormula(self.mol, separateIsotopes=True)
                self.formula_input.setText(str(formula))
            except (RuntimeError, AttributeError, TypeError, ValueError) as _e:
                logging.warning("[ms_spectrum_neo.py:79] silenced: %s", _e)
        settings_layout.addRow("Formula:", self.formula_input)

        # 4. Sync & 2D Option
        self.sync_check = QCheckBox("Sync with Main Window")
        self.sync_check.stateChanged.connect(self.toggle_sync)

        self.use_2d_check = QCheckBox("Use 2D molecule")
        self.use_2d_check.setChecked(True)
        self.use_2d_check.toggled.connect(lambda: self.check_update())

        sync_layout = QHBoxLayout()
        sync_layout.addWidget(self.sync_check)
        sync_layout.addWidget(self.use_2d_check)
        sync_layout.addStretch()

        if self.context.get_main_window():
            self.sync_check.setChecked(True)
        else:
            self.sync_check.setChecked(False)
            self.sync_check.setEnabled(False)  # Disable in standalone/mock
            self.use_2d_check.setEnabled(False)
            self.use_2d_check.setChecked(False)

        settings_layout.addRow("Options:", sync_layout)

        # 2. Charge (Signed)
        self.charge_spin = QSpinBox()
        self.charge_spin.setRange(-10, 10)
        self.charge_spin.setValue(1)  # Default +1
        if self.mol is not None and Chem is not None:
            try:
                self.charge_spin.setValue(Chem.GetFormalCharge(self.mol) or 1)
            except (RuntimeError, AttributeError, TypeError, ValueError) as exc:
                logging.warning("Could not initialize ion charge: %s", exc)
        # Prevent 0
        self.charge_spin.valueChanged.connect(self.on_charge_changed)
        settings_layout.addRow("Charge (z):", self.charge_spin)

        # 3. Adduct Species
        self.adduct_combo = QComboBox()
        self.update_adduct_options()  # Populate initial
        settings_layout.addRow("Adduct:", self.adduct_combo)

        layout.addWidget(settings_group)

        # --- Info Labels ---
        info_group = QGroupBox("Mass Information")
        info_layout = QVBoxLayout(info_group)
        self.lbl_mw = QLabel("Neutral Avg Mass: -")
        self.lbl_em = QLabel("Neutral Exact Mass: -")
        self.lbl_ion = QLabel("Monoisotopic m/z: -")
        info_layout.addWidget(self.lbl_mw)
        info_layout.addWidget(self.lbl_em)
        info_layout.addWidget(self.lbl_ion)
        layout.addWidget(info_group)

        # --- Spectrum Display Group ---
        spectrum_group = QGroupBox("Spectrum Display")
        spectrum_layout = QVBoxLayout(spectrum_group)

        # Gaussian Options
        # (connected below with reset=False — a direct connect here would
        # pass the signal payload as `reset` and wipe the zoom)
        self.gauss_check = QCheckBox("Gaussian Broadening")
        self.gauss_check.setChecked(True)

        self.width_spin = QDoubleSpinBox()
        self.width_spin.setDecimals(3)
        self.width_spin.setRange(0.001, 5.0)
        self.width_spin.setSingleStep(0.01)
        self.width_spin.setValue(0.04)
        self.width_spin.setSuffix(" Da")
        self.width_spin.setToolTip("Peak width (Sigma)")

        # Layout for Gaussian
        gauss_layout = QHBoxLayout()
        gauss_layout.addWidget(self.gauss_check)
        gauss_layout.addWidget(QLabel("Width:"))
        gauss_layout.addWidget(self.width_spin)
        gauss_layout.addStretch()
        spectrum_layout.addLayout(gauss_layout)

        # --- Plot ---
        plot_container = QWidget()
        plot_container.setStyleSheet(
            "background-color: #ffffff; border: 1px solid #cccccc; border-radius: 4px;"
        )
        plot_layout = QVBoxLayout(plot_container)
        plot_layout.setContentsMargins(1, 1, 1, 1)

        self.plot_widget = HistogramWidget([])  # Init empty
        plot_layout.addWidget(self.plot_widget)
        spectrum_layout.addWidget(plot_container, 1)

        layout.addWidget(spectrum_group, 1)

        # Export Button
        btn_layout = QHBoxLayout()
        btn_layout.addStretch()
        self.export_btn = QPushButton("Export to Image")
        self.export_btn.clicked.connect(self.export_image)
        btn_layout.addWidget(self.export_btn)

        self.btn_export_csv = QPushButton("Export CSV")
        self.btn_export_csv.clicked.connect(self.export_csv)
        btn_layout.addWidget(self.btn_export_csv)

        # Report Button
        self.btn_report = QPushButton("PDF Report")
        self.btn_report.clicked.connect(self.create_report)
        btn_layout.addWidget(self.btn_report)

        layout.addLayout(btn_layout)

        # Signals
        # The adducts depend on the charge written in the formula
        self.formula_input.textChanged.connect(self.update_adduct_options)
        self.formula_input.textChanged.connect(lambda: self.recalc_peaks(reset=True))
        self.formula_input.textEdited.connect(lambda: self.sync_check.setChecked(False))
        self.adduct_combo.currentIndexChanged.connect(
            lambda: self.recalc_peaks(reset=True)
        )
        self.charge_spin.valueChanged.connect(lambda: self.recalc_peaks(reset=True))

        # Gaussian changes should NOT reset view (keep zoom)
        self.gauss_check.stateChanged.connect(lambda: self.recalc_peaks(reset=False))
        self.width_spin.valueChanged.connect(lambda: self.recalc_peaks(reset=False))

        # Initial Sync & Calc
        self.check_update()
        self.recalc_peaks(reset=True)

    def _stop_sync_timer(self):
        if getattr(self, "timer", None) is not None and self.timer.isActive():
            self.timer.stop()

    def done(self, result: int):
        # Every way out of a QDialog arrives here. Stopping the live-sync timer
        # in closeEvent alone left it polling the molecule twice a second after
        # the window was closed with Esc, which reaches reject() -> done() and
        # raises no QCloseEvent.
        self._stop_sync_timer()
        super().done(result)

    def closeEvent(self, event):
        self._stop_sync_timer()
        event.accept()

    def showEvent(self, event):
        if self.sync_check.isChecked():
            self.timer.start(500)
            self.check_update()
        super().showEvent(event)

    def toggle_sync(self, state):
        if getattr(self, "timer", None) is None:
            return

        if state == 2:  # Checked
            self.timer.start(500)
            if hasattr(self, "charge_spin"):
                self.check_update()
        else:
            self.timer.stop()

    def check_update(self):
        if not self.sync_check.isChecked():
            return
        if Chem is None:
            return

        try:
            # Use 2D molecule if checked to enable analysis without 3D generation
            from_2d = self.use_2d_check.isChecked()
            unreadable = False
            if from_2d:
                # V3 Architecture: Use state_manager.data.to_rdkit_mol()
                mw = self.context.get_main_window()
                if hasattr(mw, "state_manager") and hasattr(
                    mw.state_manager.data, "to_rdkit_mol"
                ):
                    new_mol = mw.state_manager.data.to_rdkit_mol()
                    if new_mol is None:
                        # Without a drawing (XYZ import) the 3D structure is
                        # used as it is; an unreadable drawing is only reported.
                        from_2d = False
                        unreadable = bool(getattr(mw.state_manager.data, "atoms", None))
                        if not unreadable:
                            new_mol = self.context.current_molecule
                else:
                    new_mol = self.context.current_molecule
            else:
                new_mol = self.context.current_molecule

            self.formula_input.setPlaceholderText(
                "The 2D drawing could not be read" if unreadable else ""
            )
            if new_mol is None:
                self.mol = None
                self._synced_signature = None
                self.formula_input.clear()
                return

            # Update internal molecule reference to stay in sync
            self.mol = new_mol

            # Generate formula from current molecule
            # For MS Spectrum, we usually want the formula including Hs
            # We don't modify the original mol, just calculate on a version with Hs
            mol_to_calc = (
                Chem.AddHs(self.mol) if from_2d else self.mol
            )
            current_formula = Chem.rdMolDescriptors.CalcMolFormula(mol_to_calc, separateIsotopes=True)

            net_charge = Chem.GetFormalCharge(self.mol)
            signature = (current_formula, net_charge)
            if self.formula_input.text() != current_formula:
                self.formula_input.setText(current_formula)
            if signature != self._synced_signature:
                previous = self._synced_signature
                self._synced_signature = signature
                if net_charge:
                    self.charge_spin.setValue(net_charge)
                    self.adduct_combo.setCurrentIndex(0)
                elif previous is not None and previous[1]:
                    self.charge_spin.setValue(1)
                    self.adduct_combo.setCurrentIndex(0)
        except Exception as _e:
            # Fail silently to avoid spamming errors in timer
            logging.warning("[ms_spectrum_neo.py:246] silenced: %s", _e)

    def export_image(self):
        filename, _ = QFileDialog.getSaveFileName(
            self, "Save Spectrum Image", "spectrum.png", "Images (*.png *.jpg)"
        )
        if filename:
            pixmap = self.plot_widget.grab()
            if pixmap.save(filename):
                QMessageBox.information(self, "Success", f"Image saved to {filename}")
            else:
                QMessageBox.critical(self, "Error", "Failed to save image.")

    def on_charge_changed(self, val):
        # Allow 0

        # Always update options to reflect new charge in strings
        # Always update options to reflect new charge in strings
        self.update_adduct_options()
        # Recalc is triggered by signals if values change, but charge spin change
        # manually connected? No, above we connected charge_spin.valueChanged.
        # But wait, update_adduct_options clears combo?
        # Let's rely on signals.
        # self.recalc_peaks() -> Will be called by signal.

    def to_superscript(self, txt):
        mapping = {
            "0": "⁰",
            "1": "¹",
            "2": "²",
            "3": "³",
            "4": "⁴",
            "5": "⁵",
            "6": "⁶",
            "7": "⁷",
            "8": "⁸",
            "9": "⁹",
            "+": "⁺",
            "-": "⁻",
        }
        return "".join(mapping.get(c, c) for c in str(txt))

    def to_subscript(self, txt):
        mapping = {
            "0": "₀",
            "1": "₁",
            "2": "₂",
            "3": "₃",
            "4": "₄",
            "5": "₅",
            "6": "₆",
            "7": "₇",
            "8": "₈",
            "9": "₉",
        }
        return "".join(mapping.get(c, c) for c in str(txt))

    def adduct_count(self):
        """Number of adduct ions that takes the drawn charge to z."""
        charge_val = self.charge_spin.value()
        drawn = formula_charge(self.formula_input.text())
        return charge_val - drawn if charge_val >= 0 else drawn - charge_val

    def update_adduct_options(self):
        # Save current choice
        current_idx = self.adduct_combo.currentIndex()
        if current_idx < 0:
            current_idx = 0

        self.adduct_combo.blockSignals(True)
        self.adduct_combo.clear()

        charge_val = self.charge_spin.value()
        z = abs(charge_val)

        if charge_val == 0:
            items = ["M (Neutral) [M]", "None"]
            self.adduct_combo.addItems(items)
            self.adduct_combo.blockSignals(False)
            return

        sign = "⁺" if charge_val > 0 else "⁻"

        # Format Charge Superscript (e.g. ²⁺ or ⁺)
        z_super = self.to_superscript(z) if z > 1 else ""
        charge_str = f"{z_super}{sign}"

        # Format Count (coefficient) (e.g. 2 or "")
        n = self.adduct_count()
        n_str = str(n) if n > 1 else ""

        if charge_val > 0:  # Positive
            items = [
                f"M [M]{charge_str}",
                f"H (Proton) [M+{n_str}H]{charge_str}",
                f"Na (Sodium) [M+{n_str}Na]{charge_str}",
                f"K (Potassium) [M+{n_str}K]{charge_str}",
                f"NH4 (Ammonium) [M+{n_str}NH{self.to_subscript(4)}]{charge_str}",
                f"CH3CN+H (Acetonitrile) [M+{n_str}H+{n_str}CH{self.to_subscript(3)}CN]{charge_str}",
            ]
        else:  # Negative
            items = [
                f"M [M]{charge_str}",
                f"H (Deprotonation) [M-{n_str}H]{charge_str}",
                f"Cl (Chloride) [M+{n_str}Cl]{charge_str}",
                f"HCOO (Formate) [M+{n_str}HCOO]{charge_str}",
                f"CH3COO (Acetate) [M+{n_str}CH{self.to_subscript(3)}COO]{charge_str}",
            ]

        if n < 1:
            items = items[:1]  # M already has this charge
        self.adduct_combo.addItems(items)

        # Restore index if safe, else 0
        if current_idx < self.adduct_combo.count():
            self.adduct_combo.setCurrentIndex(current_idx)
        else:
            self.adduct_combo.setCurrentIndex(0)

        self.adduct_combo.blockSignals(False)

    def parse_formula_str(self, formula):

        if len(formula) > 4096:
            return None
        formula = re.sub(r"\s+", "", formula)
        formula = re.sub(r"[+-]\d*$", "", formula)
        tokens = re.findall(r"(\[\d+[A-Z][a-z]?\]|[A-Z][a-z]?|\d+|\(|\))", formula)
        if "".join(tokens) != formula:
            return None
        stack = [{}]
        i = 0
        while i < len(tokens):
            token = tokens[i]
            if token == "(":
                stack.append({})
                i += 1
                continue
            if token == ")":
                if len(stack) == 1 or not stack[-1]:
                    return None
                counts = stack.pop()
            elif token[0].isalpha() or token.startswith("["):
                counts = {token: 1}
            else:
                return None
            multiplier = 1
            if i + 1 < len(tokens) and tokens[i + 1].isdigit():
                multiplier = int(tokens[i + 1])
                if multiplier <= 0:
                    return None
                i += 1
            for sym, count in counts.items():
                stack[-1][sym] = stack[-1].get(sym, 0) + count * multiplier
            i += 1
        return stack[0] if len(stack) == 1 else None

    def get_adduct_delta(self, species_idx, mode, charge):
        # Map index to species logic
        # Positive: 0:M, 1:H, 2:Na, 3:K, 4:NH4, 5:CH3CN+H
        # Negative: 0:M, 1:H(-), 2:Cl, 3:HCOO, 4:CH3COO

        delta = {}

        # NOTE: Indices shifted because M is now 0
        if mode == "Positive":
            if species_idx == 0:  # M
                pass
            elif species_idx == 1:  # H
                delta = {"H": 1 * charge}
            elif species_idx == 2:  # Na
                delta = {"Na": 1 * charge}
            elif species_idx == 3:  # K
                delta = {"K": 1 * charge}
            elif species_idx == 4:  # NH4
                delta = {"N": 1 * charge, "H": 4 * charge}
            elif species_idx == 5:  # CH3CN+H
                delta = {"C": 2 * charge, "H": 4 * charge, "N": 1 * charge}

        else:  # Negative
            if species_idx == 0:  # M
                pass
            elif species_idx == 1:  # H (Deprotonation -H)
                delta = {"H": -1 * charge}
            elif species_idx == 2:  # Cl
                delta = {"Cl": 1 * charge}
            elif species_idx == 3:  # HCOO
                delta = {"C": 1 * charge, "H": 1 * charge, "O": 2 * charge}
            elif species_idx == 4:  # CH3COO
                delta = {"C": 2 * charge, "H": 3 * charge, "O": 2 * charge}

        return delta

    def isotope_distribution(self, pt, sym):
        """Normalized [(exact_mass, fraction)] of the natural isotopes of `sym`.

        Raises RuntimeError (from RDKit) for an unrecognized element symbol.
        """
        mass = _isotope_mass(pt, sym)
        if mass is not None:
            return [(mass, 1.0)]

        atomic_num = pt.GetAtomicNumber(sym)
        center = pt.GetMostCommonIsotope(atomic_num)

        dist = []
        for m in range(
            max(1, center - ISOTOPE_SCAN_HALF_WIDTH),
            center + ISOTOPE_SCAN_HALF_WIDTH + 1,
        ):
            abundance = pt.GetAbundanceForIsotope(atomic_num, m)
            if abundance > 0.0:
                dist.append((pt.GetMassForIsotope(atomic_num, m), abundance))

        total_p = sum(p for _m, p in dist)
        if total_p <= 0.0:
            # Synthetic elements (Tc, Pm, ...) have no natural abundances at
            # all; treat them as pure most-common isotope rather than dropping
            # them silently out of the spectrum.
            return [(pt.GetMassForIsotope(atomic_num, center), 1.0)]

        return [(m, p / total_p) for m, p in dist]

    def average_mass(self, pt, counts):
        """Average (molecular-weight) mass of a composition."""
        total = 0.0
        for sym, count in counts.items():
            mass = _isotope_mass(pt, sym)
            if mass is not None:
                total += mass * count
            else:
                total += pt.GetAtomicWeight(sym) * count
        return total

    def monoisotopic_mass(self, pt, counts):
        """Mass built from each element's most abundant isotope."""
        total = 0.0
        for sym, count in counts.items():
            mass = _isotope_mass(pt, sym)
            if mass is not None:
                total += mass * count
            else:
                anum = pt.GetAtomicNumber(sym)
                total += (
                    pt.GetMassForIsotope(anum, pt.GetMostCommonIsotope(anum)) * count
                )
        return total

    def export_csv(self):
        filename, _ = QFileDialog.getSaveFileName(
            self, "Save Spectrum CSV", "spectrum.csv", "CSV Files (*.csv)"
        )
        if not filename:
            return

        try:
            with open(filename, "w", encoding="utf-8") as f:
                f.write("m/z,Intensity\n")
                data = self.plot_widget.peaks
                for m, i in data:
                    f.write(f"{m:.5f},{i:.5f}\n")
            QMessageBox.information(self, "Success", f"Saved to {filename}")
        except (OSError, RuntimeError, AttributeError, TypeError, ValueError) as e:
            QMessageBox.critical(self, "Error", f"Failed to save CSV: {e}")

    def recalc_peaks(self, reset=True):
        peaks, final_mw, neutral_exact_mw, ion_mz = self._calculate_peaks()

        # Apply Gaussian if checked
        if self.gauss_check.isChecked() and peaks:
            sigma = self.width_spin.value()
            try:
                display_peaks = self.apply_gaussian_broadening(peaks, sigma)
            except (ImportError, ValueError):
                # Gaussian profiles are optional; keep the default enabled even
                # in lightweight installations that do not provide NumPy.
                logging.warning(
                    "Gaussian profile unavailable; displaying the theoretical stick spectrum."
                )
                display_peaks = peaks
                self.plot_widget.draw_mode = "stick"
            else:
                self.plot_widget.draw_mode = "profile"
        else:
            display_peaks = peaks
            self.plot_widget.draw_mode = "stick"

        self.peaks = display_peaks
        self.plot_widget.peaks = display_peaks
        self.plot_widget.stick_peaks = peaks  # Save theoretical peaks for labels

        if reset:
            self.plot_widget.reset_view()
        else:
            self.plot_widget.update()

        # Prepare Info Text for Graph
        formula_raw = self.formula_input.text().strip()

        # Format formula (C6H6 -> C₆H₆)
        sub_map = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")
        formula_formatted = formula_raw.translate(sub_map)
        # The charge of the ion follows the brackets
        base_formatted = re.sub(r"[+-]\d*$", "", formula_raw).translate(sub_map)

        full_adduct_str = self.adduct_combo.currentText()

        match = re.search(r"\[.*?\][⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻˙]*", full_adduct_str)
        if match:
            adduct_display = match.group(0)
        else:
            adduct_display = full_adduct_str

        adduct_display = adduct_display.replace("M", base_formatted)

        if self.charge_spin.value() == 0:
            adduct_display = "Neutral"
            self.plot_widget.info_text = f"{formula_formatted}\n{adduct_display}"
        else:
            self.plot_widget.info_text = f"{adduct_display}"

        self.plot_widget.update()

        # Update Info
        try:
            self.lbl_ion.setText(f"<b>Monoisotopic m/z:</b> {ion_mz:.4f}")
            self.lbl_mw.setText(f"<b>Neutral Avg Mass:</b> {final_mw:.4f}")
            self.lbl_em.setText(f"<b>Neutral Exact Mass:</b> {neutral_exact_mw:.4f}")
            if self._formula_error:
                self.lbl_ion.setText(self._formula_error)
        except (RuntimeError, AttributeError) as _e:
            logging.warning("[ms_spectrum_neo.py:500] silenced: %s", _e)

    def apply_gaussian_broadening(self, peaks, sigma):
        if not peaks:
            return []

        sigma = max(1e-5, sigma)

        # Dynamic margin to avoid clipping wide peaks
        margin = max(2.0, 6.0 * sigma)
        min_mz = min(p[0] for p in peaks) - margin
        max_mz = max(p[0] for p in peaks) + margin

        if np is None:
            raise ImportError("NumPy is unavailable.")
        # Grid - Finer resolution to minimize peak shift artifacts

        # 10 points per sigma is better for appearance, 20 is good for peak top approx
        step = max(1e-5, min(0.005, sigma / 10.0))
        if (max_mz - min_mz) / step > MAX_PROFILE_POINTS:
            raise ValueError("Spectrum profile exceeds the supported grid size.")
        x_vals = np.arange(min_mz, max_mz, step)
        # Insert the exact stick masses: an isolated peak's apex (and the
        # normalization max) then falls exactly on the theoretical m/z
        # instead of the nearest grid point.
        x_vals = np.union1d(x_vals, np.array([p[0] for p in peaks]))
        y_vals = np.zeros_like(x_vals)

        # Sum Gaussians
        for center, intensity in peaks:
            indices = np.where(
                (x_vals >= center - 5 * sigma) & (x_vals <= center + 5 * sigma)
            )
            if len(indices[0]) == 0:
                continue

            xs = x_vals[indices]
            ys = intensity * np.exp(-((xs - center) ** 2) / (2 * sigma**2))
            y_vals[indices] += ys

        if np.max(y_vals) > 0:
            y_vals = (y_vals / np.max(y_vals)) * 100.0

        return list(zip(x_vals, y_vals))

    def _calculate_peaks(self):
        self._formula_error = ""
        formula_str = self.formula_input.text().strip()
        if not formula_str:
            return [], 0.0, 0.0, 0.0

        # 1. Base composition
        base_counts = self.parse_formula_str(formula_str)
        if not base_counts:
            return [], 0.0, 0.0, 0.0
        if sum(base_counts.values()) > MAX_ISOTOPE_ATOMS:
            self._formula_error = "Formula exceeds the 10,000-atom simulation limit."
            return [], 0.0, 0.0, 0.0

        # 2. Adduct adjustments
        charge_val = self.charge_spin.value()  # Signed
        charge = abs(charge_val)
        mode = "Positive" if charge_val > 0 else "Negative"
        species_idx = self.adduct_combo.currentIndex()

        delta = self.get_adduct_delta(species_idx, mode, self.adduct_count())

        # Merge counts
        final_counts = base_counts.copy()
        for el, count in delta.items():
            final_counts[el] = final_counts.get(el, 0) + count

        # An adduct that removes more atoms than M has is not a real species.
        if any(v < 0 for v in final_counts.values()):
            return [], 0.0, 0.0, 0.0
        final_counts = {k: v for k, v in final_counts.items() if v > 0}

        if not final_counts:
            return [], 0.0, 0.0, 0.0

        if sum(final_counts.values()) > MAX_ISOTOPE_ATOMS:
            self._formula_error = "Ion exceeds the 10,000-atom simulation limit."
            return [], 0.0, 0.0, 0.0
        # 3. Dynamic Isotope Calc
        pt = Chem.GetPeriodicTable()
        current_dist = [(0.0, 1.0)]
        electron_mass = 0.00054858

        try:
            # The neutral masses describe M itself, so they are computed from
            # base_counts — the adduct must not leak into them.
            total_mw = self.average_mass(pt, base_counts)
            neutral_exact_mass = self.monoisotopic_mass(pt, base_counts)
            exact_mass_sum = self.monoisotopic_mass(pt, final_counts)
            iso_dists = {
                sym: self.isotope_distribution(pt, sym) for sym in final_counts
            }
        except Exception:
            # Unrecognized element -> Invalid Formula -> Hide Spectrum
            return [], 0.0, 0.0, 0.0

        def _convolve(dist_a, dist_b):
            new_peaks = {}
            for m1, p1 in dist_a:
                for m2, p2 in dist_b:
                    m = m1 + m2
                    p = p1 * p2
                    if p <= 0.0:
                        continue
                    m_bin = round(m, 6)
                    weighted_mass, probability = new_peaks.get(m_bin, (0.0, 0.0))
                    new_peaks[m_bin] = (weighted_mass + m * p, probability + p)

            sorted_p = sorted(
                (weighted_mass / probability, probability)
                for weighted_mass, probability in new_peaks.values()
                if probability > 0.0
            )

            merged = []
            if sorted_p:
                curr_m, curr_p = sorted_p[0]
                for m, p in sorted_p[1:]:
                    if m - curr_m < 0.005:
                        total = curr_p + p
                        curr_m = (curr_m * curr_p + m * p) / total
                        curr_p = total
                    else:
                        merged.append((curr_m, curr_p))
                        curr_m, curr_p = m, p
                merged.append((curr_m, curr_p))

            if not merged:
                return []
            max_p = max(p for _m, p in merged)
            pruned = [(m, p) for m, p in merged if p > max_p * 1e-8]
            if len(pruned) > 1000:
                pruned.sort(key=lambda x: x[1], reverse=True)
                pruned = pruned[:1000]
                pruned.sort(key=lambda x: x[0])
            total_p = sum(p for _m, p in pruned)
            if total_p > 0.0:
                pruned = [(m, p / total_p) for m, p in pruned]
            return pruned

        def _power_dist(dist, count):
            result = [(0.0, 1.0)]
            base = dist
            n = count
            while n > 0:
                if n & 1:
                    result = _convolve(result, base)
                n >>= 1
                if n > 0:
                    base = _convolve(base, base)
            return result

        for sym, count in final_counts.items():
            elem_dist = _power_dist(iso_dists[sym], count)
            current_dist = _convolve(current_dist, elem_dist)

        # 4. Adjust for Charge (m/z)
        if charge_val == 0:
            # Neutral Mode: Hide Spectrum
            # Return empty peaks, but valid neutral masses
            return [], total_mw, neutral_exact_mass, 0.0

        # Apply electron mass correction
        total_ion_mass_dist = []

        e_params = 0
        if mode == "Positive":
            e_params = -1 * charge * electron_mass
        else:
            e_params = +1 * charge * electron_mass

        for m, p in current_dist:
            ion_mass = m + e_params
            if ion_mass <= 0:
                continue
            mz = ion_mass / charge
            total_ion_mass_dist.append((mz, p))

        if not total_ion_mass_dist:
            return [], total_mw, neutral_exact_mass, 0.0

        max_intensity = max(p for m, p in total_ion_mass_dist)
        final_peaks = [(m, (p / max_intensity) * 100.0) for m, p in total_ion_mass_dist]
        final_peaks.sort(key=lambda x: x[0])

        if mode == "Positive":
            exact_mass_sum += -1 * charge * electron_mass
        else:
            exact_mass_sum += +1 * charge * electron_mass

        exact_mz = exact_mass_sum / charge if charge != 0 else 0

        return (
            [p for p in final_peaks if p[1] > 0.05],
            total_mw,
            neutral_exact_mass,
            exact_mz,
        )

    def create_report(self):
        filename, _ = QFileDialog.getSaveFileName(
            self, "Save PDF Report", "spectrum_report.pdf", "PDF Files (*.pdf)"
        )
        if not filename:
            return

        try:
            self._write_report(filename)
        except (
            ArithmeticError,
            AttributeError,
            OSError,
            RuntimeError,
            TypeError,
            ValueError,
        ) as exc:
            QMessageBox.critical(self, "Report Error", f"Failed to generate PDF: {exc}")

    def _write_report(self, filename):
        # Prepare images before printing.
        # Spectrum - High Resolution Render
        spec_w, spec_h = 2400, 1200  # 2x High Res
        spec_img = QImage(spec_w, spec_h, QImage.Format.Format_ARGB32)
        spec_img.fill(Qt.GlobalColor.white)

        spec_painter = QPainter(spec_img)
        # Use a localized rect for the painter
        try:
            self.plot_widget.draw_spectrum(spec_painter, QRectF(0, 0, spec_w, spec_h))
        finally:
            spec_painter.end()

        ba = QByteArray()
        buf = QBuffer(ba)
        buf.open(QIODevice.OpenModeFlag.WriteOnly)
        spec_img.save(buf, "PNG")
        spec_b64 = ba.toBase64().data().decode("utf-8")

        # Molecule Image Logic & Scaling
        mol_b64 = ""
        img_w, img_h = 0, 0

        # With sync off, a typed formula need not be the drawn molecule
        synced = self.sync_check.isChecked() or not self.sync_check.isEnabled()
        if self.mol and synced:
            # 1. Try to grabbing from Main Window Scene (User's View) via context.scene
            if self.context.scene:
                try:
                    scene = self.context.scene

                    # Calculate tight bounding box around atoms/bonds only
                    molecule_bounds = QRectF()
                    for item in scene.items():
                        item_type = type(item).__name__
                        if item_type in ["AtomItem", "BondItem"] and item.isVisible():
                            molecule_bounds = molecule_bounds.united(
                                item.sceneBoundingRect()
                            )

                    if molecule_bounds.isEmpty():
                        molecule_bounds = scene.itemsBoundingRect()

                    if not molecule_bounds.isEmpty():
                        padding = 20
                        source_rect = molecule_bounds.adjusted(
                            -padding, -padding, padding, padding
                        )

                        w = int(source_rect.width())
                        h = int(source_rect.height())

                        if w > 0 and h > 0:
                            scale = min(1.0, 1600 / max(w, h))
                            w, h = max(1, round(w * scale)), max(1, round(h * scale))
                            img = QImage(w, h, QImage.Format.Format_ARGB32)
                            img.fill(Qt.GlobalColor.white)

                            if not img.isNull():
                                painter = QPainter()
                                if painter.begin(img):
                                    try:
                                        painter.setRenderHint(
                                            QPainter.RenderHint.Antialiasing
                                        )
                                        scene.render(
                                            painter, QRectF(0, 0, w, h), source_rect
                                        )
                                    finally:
                                        painter.end()

                                    ba = QByteArray()
                                    buf = QBuffer(ba)
                                    buf.open(QIODevice.OpenModeFlag.WriteOnly)
                                    img.save(buf, "PNG")
                                    mol_b64 = ba.toBase64().data().decode("utf-8")
                                    img_w, img_h = w, h
                                else:
                                    logging.warning("QPainter failed to begin on image")
                except Exception as e:
                    logging.warning("Scene Capture Error: %s", e)

            # 2. Fallback to RDKit Draw
            if not mol_b64 and Draw:
                try:
                    img = Draw.MolToImage(self.mol, size=(300, 300))

                    buffered = BytesIO()
                    img.save(buffered, format="PNG")

                    mol_b64 = base64.b64encode(buffered.getvalue()).decode("utf-8")
                    img_w, img_h = 300, 300
                except (ImportError, RuntimeError, AttributeError, TypeError, ValueError) as e:
                    logging.warning("Mol Image Error: %s", e)

        # Calculate Scaled Dimensions for Report (Max 260x190 inside 270x200 frame)
        disp_w, disp_h = 0, 0
        if mol_b64 and img_w > 0 and img_h > 0:
            max_w, max_h = 260, 190  # Padding inside the 270x200 frame
            ratio = min(max_w / img_w, max_h / img_h)
            # Scale to fit (contain) inside the box
            final_ratio = ratio
            disp_w = int(img_w * final_ratio)
            disp_h = int(img_h * final_ratio)
        else:
            disp_w, disp_h = 0, 0

        # ... (Prepare Data section - reusing existing vars)
        formula = self.formula_input.text()
        adduct = self.adduct_combo.currentText()
        mz_text = self.lbl_ion.text().replace("<b>", "").replace("</b>", "")
        mw_text = self.lbl_mw.text().replace("<b>", "").replace("</b>", "")
        em_text = self.lbl_em.text().replace("<b>", "").replace("</b>", "")

        # 3. HTML Content
        # Split Label/Values for Table
        def split_lbl_val(text):
            parts = text.split(":", 1)
            if len(parts) == 2:
                return parts[0].strip(), parts[1].strip()
            return text, ""

        mz_lbl, mz_val = split_lbl_val(mz_text)
        em_lbl, em_val = split_lbl_val(em_text)
        mw_lbl, mw_val = split_lbl_val(mw_text)

        html = f"""
        <html>
        <body style="font-family: sans-serif;">
            <h1 style="color: #333; border-bottom: 2px solid #007bff; padding-bottom: 10px; text-align: center;">
                MS Spectrum Simulation Report
            </h1>
            <br>
            <table width="100%" cellpadding="0" cellspacing="0" border="0">
                <!-- ROW 1: HEADERS -->
                <tr>
                    <td width="50%" valign="top" style="padding-bottom: 5px; padding-right: 20px;">
                        <h3 style="margin: 0; color: #555; text-align: center;">Parameters</h3>
                    </td>
                    <td width="50%" valign="top" style="padding-bottom: 5px;">
                        <h3 style="margin: 0; color: #555; text-align: center;">Structure</h3>
                    </td>
                </tr>
                
                <!-- ROW 2: CONTENT -->
                <tr>
                    <!-- LEFT CONTENT: TEXT INFO -->
                    <td width="50%" valign="middle" style="padding-right: 20px;">
                        <table width="100%" cellpadding="5" cellspacing="0" style="border: 1px solid #ddd; border-collapse: collapse;">
                            <tr style="background-color: #f2f2f2;">
                                <td width="140" style="border-bottom: 1px solid #ddd; font-weight: bold;">Formula</td>
                                <td style="border-bottom: 1px solid #ddd;">{formula}</td>
                            </tr>
                            <tr>
                                <td style="border-bottom: 1px solid #ddd; font-weight: bold;">Adduct</td>
                                <td style="border-bottom: 1px solid #ddd;">{adduct}</td>
                            </tr>
                            <tr style="background-color: #f2f2f2;">
                                <td style="border-bottom: 1px solid #ddd; font-weight: bold;">{mz_lbl}</td>
                                <td style="border-bottom: 1px solid #ddd;">{mz_val}</td>
                            </tr>
                            <tr>
                                <td style="border-bottom: 1px solid #ddd; font-weight: bold;">{em_lbl}</td>
                                <td style="border-bottom: 1px solid #ddd;">{em_val}</td>
                            </tr>
                            <tr style="background-color: #f2f2f2;">
                                <td style="border-bottom: 1px solid #ddd; font-weight: bold;">{mw_lbl}</td>
                                <td style="border-bottom: 1px solid #ddd;">{mw_val}</td>
                            </tr>
                        </table>
                    </td>
                    
                    <!-- RIGHT CONTENT: MOLECULE -->
                    <td width="50%" valign="middle" align="center">
                        <table width="270" height="200" cellpadding="0" cellspacing="0" border="0" style="border-collapse: collapse; background-color: #ffffff; width: 270px; height: 200px;">
                            <tr>
                                <td align="center" valign="middle" width="270" height="200" style="width: 270px; height: 200px;">
                                    {f'<img src="data:image/png;base64,{mol_b64}" width="{disp_w}" height="{disp_h}" style="display: block; margin: 0 auto;">' if (mol_b64 and disp_w > 0) else '<p style="color:#888;">No Structure</p>'}
                                </td>
                            </tr>
                        </table>
                    </td>
                </tr>
            </table>

            <br>
            <h2>Simulated Spectrum</h2>
            <br>
            <div align="left">
                <img src="data:image/png;base64,{spec_b64}" width="560">
            </div>
            
            <br><br>
        </body>
        </html>
        """

        # 4. Print to PDF
        try:
            # Use default constructor + explicit resolution to ensure consistent sizing (approx 300 DPI)
            # HighResolution mode often defaults to system driver max (e.g. 600/1200 DPI) making content tiny
            printer = QPrinter()
            printer.setOutputFormat(QPrinter.OutputFormat.PdfFormat)
            printer.setOutputFileName(filename)
            printer.setResolution(
                300
            )  # High Resolution for quality, manually utilizing full width pixels

            # Page Layout
            margins = QMarginsF(30, 30, 30, 30)
            layout = QPageLayout(
                QPageSize(QPageSize.PageSizeId.A4),
                QPageLayout.Orientation.Portrait,
                margins,
            )
            layout.setUnits(QPageLayout.Unit.Millimeter)
            printer.setPageLayout(layout)

            doc = QTextDocument()
            doc.setHtml(html)

            # Use paintRectPixels at printer resolution
            paint_rect = layout.paintRectPixels(printer.resolution())

            # Coordinate scaling for High DPI standard sizing
            # Map logical screen pixels (96 DPI) to printer resolution (300 DPI)
            scale_factor = printer.resolution() / 96.0
            logical_w = paint_rect.width() / scale_factor
            logical_h = paint_rect.height() / scale_factor

            doc.setPageSize(QSizeF(logical_w, logical_h))

            # Manual Painting
            painter = QPainter(printer)
            if not painter.isActive():
                raise OSError("Could not open the PDF output for painting.")
            try:
                painter.setRenderHint(QPainter.RenderHint.Antialiasing)

                # Save state before scaling for HTML
                painter.save()

                # Apply scaling for HTML content
                painter.scale(scale_factor, scale_factor)

                doc.drawContents(painter)

                # Restore state (remove scaling) for Footer
                painter.restore()

                # Draw Footer at absolute bottom of printable area (in Native Printer Coordinates)
                footer_text = (
                    "Generated by MoleditPy MS Spectrum Simulation Neo Plugin (Ver. "
                    + PLUGIN_VERSION
                    + ")"
                )
                f_font = QFont(
                    "Arial", 9
                )  # Standard readable size (native 300 DPI points)
                painter.setFont(f_font)
                painter.setPen(QColor("#888888"))

                # Position: Bottom 100 pixels (in native 300 DPI pixels)
                # paint_rect.height() is native pixels
                footer_rect = QRectF(
                    0, paint_rect.height() - 100, paint_rect.width(), 100
                )
                painter.drawText(
                    footer_rect,
                    Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignBottom,
                    footer_text,
                )

            finally:
                painter.end()

            QMessageBox.information(
                self, "Report Saved", f"Report saved to:\n{filename}"
            )
        except Exception as e:
            QMessageBox.critical(
                self, "Report Logic Error", f"Failed to generate PDF content: {e}"
            )


class HistogramWidget(QWidget):
    def __init__(self, peaks):
        super().__init__()
        self.peaks = (
            peaks  # list of (mass, intensity) - used for drawing (stick or profile)
        )
        self.stick_peaks = []  # Always holds the theoretical stick peaks for labeling
        self.info_text = ""
        self.draw_mode = "stick"  # "stick" or "profile"
        self.setBackgroundRole(QPalette.ColorRole.Base)
        self.setAutoFillBackground(False)
        self.setAttribute(Qt.WidgetAttribute.WA_OpaquePaintEvent)

        # View State
        self.view_min = None
        self.view_max = None
        self.last_mouse_x = None

    def reset_view(self):
        # Auto-scale based on stick peaks (stable) or actual peaks
        if self.stick_peaks:
            masses = [p[0] for p in self.stick_peaks]
        elif self.peaks:
            masses = [p[0] for p in self.peaks]
        else:
            masses = []

        if masses:
            min_m, max_m = min(masses), max(masses)
            if max_m == min_m:
                min_m -= 5.0
                max_m += 5.0
            else:
                padding = 5.0
                min_m -= padding
                max_m += padding
            self.view_min = min_m
            self.view_max = max_m
        else:
            self.view_min = 0.0
            self.view_max = 100.0

        self.update()

    def _scaled_x_margins(self):
        scale = self.width() / 600.0
        return int(60 * scale), int(40 * scale)

    def _profile_local_maxima(self, threshold=0.05):
        """Real peaks of the broadened curve: its local maxima.

        The broadening grid contains the exact stick masses, so an
        isolated peak's maximum IS the theoretical m/z; overlapping
        peaks that merge yield the true apex of the merged curve.
        """
        pts = self.peaks
        maxima = []
        for i in range(1, len(pts) - 1):
            y = pts[i][1]
            if y >= threshold and y >= pts[i - 1][1] and y > pts[i + 1][1]:
                maxima.append(pts[i])
        return maxima

    def wheelEvent(self, event):
        if self.view_min is None or self.view_max is None:
            return

        # Current Range
        current_range = self.view_max - self.view_min
        if current_range <= 0:
            return

        # Zoom Factor
        angle = event.angleDelta().y()
        factor = 0.9 if angle > 0 else 1.1

        # Mouse Position Ratio (0.0 to 1.0) relative to plot area
        # (margins must scale like draw_spectrum's, or the zoom anchor
        # drifts away from the cursor on resized windows)
        w = self.width()
        ml, mr = self._scaled_x_margins()
        plot_w = w - ml - mr
        if plot_w <= 0:
            return

        mouse_x = event.position().x()
        ratio = (mouse_x - ml) / plot_w
        # Clamp ratio
        ratio = max(0.0, min(1.0, ratio))

        # Calculate new range
        new_range = current_range * factor

        # Limit zoom (e.g. max range 2000, min range 1.0)
        if new_range > 5000:
            new_range = 5000
        if new_range < 1.0:
            new_range = 1.0

        # Adjust min/max keeping ratio point fixed
        change = new_range - current_range

        self.view_min -= change * ratio
        self.view_max += change * (1.0 - ratio)

        self.update()

    def mousePressEvent(self, event):
        if event.button() == Qt.MouseButton.LeftButton:
            self.last_mouse_x = event.position().x()

    def mouseMoveEvent(self, event):
        if self.last_mouse_x is not None and self.view_min is not None:
            dx = event.position().x() - self.last_mouse_x

            w = self.width()
            ml, mr = self._scaled_x_margins()
            plot_w = w - ml - mr

            if plot_w > 0:
                current_range = self.view_max - self.view_min
                # Pixels to Mass Units
                mass_shift = (dx / plot_w) * current_range

                self.view_min -= mass_shift
                self.view_max -= mass_shift
                self.update()

            self.last_mouse_x = event.position().x()

    def mouseReleaseEvent(self, event):
        if event.button() == Qt.MouseButton.LeftButton:
            self.last_mouse_x = None

    def mouseDoubleClickEvent(self, event):
        if event.button() == Qt.MouseButton.LeftButton:
            self.reset_view()

    def paintEvent(self, event):
        painter = QPainter(self)
        try:
            self.draw_spectrum(painter, self.rect())
        finally:
            painter.end()

    def draw_spectrum(self, painter, rect):
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)

        # Use passed rect dimensions
        w = rect.width()
        h = rect.height()

        # 1. Background White
        painter.fillRect(rect, QColor("#ffffff"))

        # Scaled Margins (Base 60,60,40,50 on standard size, scale up for high res)
        # We can keep fixed margins, but for high res image (e.g. 2400 width),
        # fixed pixel margins might be too small/large.
        # Let's use proportional scaling or fixed reasonable margins.
        # Actually, let's keep them somewhat fixed or scaled relative to 'standard' ~600px width.
        scale = w / 600.0  # Pure proportional scaling
        ml = int(60 * scale)
        mt = int(60 * scale)
        mr = int(40 * scale)
        mb = int(50 * scale)

        if not self.peaks:
            painter.setPen(QColor("#999999"))
            font = painter.font()
            font.setPointSizeF(12 * scale)
            font.setBold(False)
            painter.setFont(font)
            painter.drawText(rect, Qt.AlignmentFlag.AlignCenter, "No Data")
            return

        plot_w = w - ml - mr
        plot_h = h - mt - mb

        if self.view_min is None or self.view_max is None:
            self.reset_view()

        min_mass = self.view_min
        max_mass = self.view_max

        mass_range = max_mass - min_mass
        max_intensity = 110.0

        # 2. Draw Grid & Y-Axis Labels
        painter.setPen(QPen(QColor("#eeeeee"), 1 * scale, Qt.PenStyle.SolidLine))
        font = painter.font()
        font.setPointSizeF(10 * scale)
        font.setBold(False)
        painter.setFont(font)

        # Grid lines and Y Labels
        for i in range(0, 6):  # 0 to 5 (0, 20, 40, 60, 80, 100)
            val = i * 20
            ratio = val / max_intensity
            y = (h - mb) - (ratio * plot_h)

            # Grid Line
            if i > 0:  # Don't draw over X axis
                painter.setPen(
                    QPen(QColor("#eeeeee"), 1 * scale, Qt.PenStyle.SolidLine)
                )
                painter.drawLine(QLineF(ml, y, w - mr, y))

            # Label
            painter.setPen(QColor("#000000"))
            painter.drawText(
                QRectF(0, y - (10 * scale), ml - (5 * scale), 20 * scale),
                Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter,
                str(val),
            )

        # 3. Draw Axes
        axis_pen = QPen(QColor("#000000"), 2 * scale)
        painter.setPen(axis_pen)
        # Y axis
        painter.drawLine(QLineF(ml, mt, ml, h - mb))
        # X axis
        painter.drawLine(QLineF(ml, h - mb, w - mr, h - mb))

        # X-Axis Ticks
        n_ticks = 5
        tick_step = mass_range / n_ticks
        mag = 10 ** math.floor(math.log10(tick_step)) if tick_step > 0 else 1
        nice_step = round(tick_step / mag) * mag
        if nice_step == 0:
            nice_step = tick_step

        start_tick = math.ceil(min_mass / nice_step) * nice_step

        painter.setPen(QColor("#000000"))
        curr_tick = start_tick
        while curr_tick <= max_mass:
            x_ratio = (curr_tick - min_mass) / mass_range if mass_range > 0 else 0.5
            x = ml + x_ratio * plot_w

            if ml <= x <= w - mr:
                painter.drawLine(QLineF(x, h - mb, x, h - mb + (5 * scale)))
                painter.drawText(
                    QRectF(
                        x - (30 * scale), h - mb + (5 * scale), 60 * scale, 20 * scale
                    ),
                    Qt.AlignmentFlag.AlignCenter,
                    f"{curr_tick:.1f}",
                )

            curr_tick += nice_step

        # 4. Draw Peaks

        font.setPointSizeF(11 * scale)
        painter.setFont(font)

        base_y = h - mb

        if self.draw_mode == "profile":
            # 1. Draw Profile Curve (CLIPPED)
            painter.save()
            painter.setClipRect(QRectF(ml, mt, plot_w, plot_h))

            path_points = []
            first_mass = self.peaks[0][0]
            first_x_ratio = (
                (first_mass - min_mass) / mass_range if mass_range > 0 else 0.5
            )
            first_x = ml + first_x_ratio * plot_w
            path_points.append(QPointF(first_x, base_y))

            # Use self.peaks (profile data) for Curve
            for mass, intensity in self.peaks:
                x_ratio = (mass - min_mass) / mass_range if mass_range > 0 else 0.5
                y_ratio = intensity / max_intensity

                x_pos = ml + x_ratio * plot_w
                y_pos = (h - mb) - (y_ratio * plot_h)
                path_points.append(QPointF(x_pos, y_pos))

            last_mass = self.peaks[-1][0]
            last_x_ratio = (
                (last_mass - min_mass) / mass_range if mass_range > 0 else 0.5
            )
            last_x = ml + last_x_ratio * plot_w
            path_points.append(QPointF(last_x, base_y))

            profile_pen = QPen(QColor("#007bff"), 2 * scale)
            painter.setPen(profile_pen)
            painter.drawPolyline(path_points)

            painter.restore()  # Unclip for labels

            # 2. Peak Labels — real maxima of the broadened curve, UNCLIPPED.
            # An isolated peak's maximum coincides exactly with its stick
            # m/z (the grid contains the stick masses); merged peaks get
            # one label at the true apex of the merged curve.
            painter.setPen(QPen(QColor("#007bff")))

            for p_mass, p_int in self._profile_local_maxima():
                if p_mass < min_mass or p_mass > max_mass:
                    continue

                x_ratio = (p_mass - min_mass) / mass_range if mass_range > 0 else 0.5
                y_ratio = p_int / max_intensity

                x_pos = ml + x_ratio * plot_w
                y_pos = (h - mb) - (y_ratio * plot_h)

                if not (ml <= x_pos <= w - mr):
                    continue

                # Mass Label (Line 1)
                label_rect = QRectF(
                    x_pos - (40 * scale), y_pos - (35 * scale), 80 * scale, 15 * scale
                )
                painter.setPen(QColor("#000000"))
                painter.drawText(
                    label_rect, Qt.AlignmentFlag.AlignCenter, f"{p_mass:.4f}"
                )

                # Intensity Label (Line 2)
                painter.setPen(QPen(QColor("#007bff")))
                int_rect = QRectF(
                    x_pos - (40 * scale), y_pos - (20 * scale), 80 * scale, 15 * scale
                )
                painter.drawText(
                    int_rect, Qt.AlignmentFlag.AlignCenter, f"{int(p_int)}%"
                )

        else:
            # STICK MODE

            # 1. Draw Sticks (CLIPPED)
            painter.save()
            painter.setClipRect(QRectF(ml, mt, plot_w, plot_h))

            stick_pen = QPen(QColor("#007bff"), 3 * scale)
            stick_pen.setCapStyle(Qt.PenCapStyle.RoundCap)
            painter.setPen(stick_pen)

            for mass, intensity in self.peaks:
                x_ratio = (mass - min_mass) / mass_range if mass_range > 0 else 0.5
                y_ratio = intensity / max_intensity

                x_pos = ml + x_ratio * plot_w
                y_pos = (h - mb) - (y_ratio * plot_h)

                painter.drawLine(QPointF(x_pos, base_y), QPointF(x_pos, y_pos))

            painter.restore()  # Unclip for labels

            # 2. Draw Labels (UNCLIPPED)
            for mass, intensity in self.peaks:
                x_ratio = (mass - min_mass) / mass_range if mass_range > 0 else 0.5
                y_ratio = intensity / max_intensity

                x_pos = ml + x_ratio * plot_w
                y_pos = (h - mb) - (y_ratio * plot_h)

                if x_pos < ml or x_pos > w - mr:
                    continue  # Simple visibility check

                painter.setPen(QPen(QColor("#000000")))

                # Mass Label (Line 1)
                label_rect = QRectF(
                    x_pos - (40 * scale), y_pos - (35 * scale), 80 * scale, 15 * scale
                )
                painter.drawText(
                    label_rect, Qt.AlignmentFlag.AlignCenter, f"{mass:.4f}"
                )

                # Intensity Label (Line 2)
                painter.setPen(QPen(QColor("#007bff")))
                int_rect = QRectF(
                    x_pos - (40 * scale), y_pos - (20 * scale), 80 * scale, 15 * scale
                )
                painter.drawText(
                    int_rect, Qt.AlignmentFlag.AlignCenter, f"{int(intensity)}%"
                )

        # Axis Labels
        painter.setPen(QColor("#000000"))
        font.setBold(True)
        painter.setFont(font)
        painter.drawText(
            QRectF(0, h - (30 * scale), w, 20 * scale),
            Qt.AlignmentFlag.AlignCenter,
            "m/z",
        )

        # Draw Info Text (Top Right) - Drawn Last to be on top of Grid
        if self.info_text:
            painter.setPen(QColor("#333333"))
            font = painter.font()
            font.setPointSizeF(14 * scale)
            font.setBold(True)
            painter.setFont(font)

            rect_info = QRectF(w - (250 * scale) - mr, mt, 250 * scale, 60 * scale)
            painter.drawText(
                rect_info,
                Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignTop,
                self.info_text,
            )

        painter.save()
        painter.translate(20 * scale, h / 2)
        painter.rotate(-90)
        painter.drawText(
            QRectF(-100 * scale, -100 * scale, 200 * scale, 20 * scale),
            Qt.AlignmentFlag.AlignCenter,
            "Relative Intensity (%)",
        )
        painter.restore()


def initialize(context):
    """
    Initialize the MS Spectrum Simulation Neo plugin.
    """

    def toggle_window():
        if Chem is None:
            context.show_status_message("RDKit is not available.", 5000)
            return

        win = context.get_window("main_panel")
        if win:
            win.show()
            win.raise_()
            win.activateWindow()
            win.check_update()
            if (
                hasattr(win, "sync_check")
                and win.sync_check.isChecked()
                and not win.timer.isActive()
            ):
                win.timer.start(1000)
            return

        new_win = MSSpectrumDialog(context)
        new_win.show()

    context.add_analysis_tool("MS Spectrum Neo", toggle_window)


if __name__ == "__main__":
    app = QApplication(sys.argv)

    # Mock Molecule (Empty)
    mol = None
    # if Chem:
    #     try:
    #         mol = Chem.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")
    #         if mol:
    #              print("Loaded Mock Molecule: Aspirin")
    #     except:
    #         print("Failed to create mock molecule")

    dialog = MSSpectrumDialog(mol)
    dialog.show()
    sys.exit(app.exec())
