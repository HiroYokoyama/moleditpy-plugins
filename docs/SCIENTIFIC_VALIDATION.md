# Scientific numerical validation

First record 2026-10-23, updated 2026-12-25.

This records bounded, independent numerical checks across the result-display
plugins. Passing these checks is not a proof for every method, basis, file
variant, or calculation. Tests use synthetic molecules or existing public
fixtures; no private calculation data are included.

## Comparison with the quantum chemistry programs (2026-12)

The values the result analyzers compute themselves, from the basis set and the
orbital coefficients in the output, are compared with files written by the
programs' own tools for the same job. The jobs were run for this purpose with
ORCA 6.1.1 and 7.0.0, Gaussian 16 and GAMESS 2024 R2. The outputs are part of
the test suites, and the comparisons run in CI.

### Molecular orbitals

Limits are those the tests enforce; measured differences are smaller.

| Plugin | Reference | Scope | Limit (relative L2) |
| --- | --- | --- | --- |
| ORCA Result Analyzer 6.5.6 | `orca_plot` cubes | Ni(CO)4 with f and g functions on Ni; triplet CH2 (UKS); HI with an effective core potential; water with h and i functions | 1.5e-5 for Ni(CO)4, 5e-6 for CH2 and HI, on the exact grid; 2e-4 for the others |
| Gaussian Result Analyzer 2.5.7 | `cubegen` cubes | def2-QZVP; Cartesian 6D/10F and mixed shells; triplet CH2; HI with an effective core potential; h and i functions; from the checkpoint and from the log | 5e-6 from a checkpoint and 5e-5 from a log, on the exact grid; 5e-4 with h and i functions |
| Molden Analyzer 1.2.4 | `orca_plot` and PySCF cubes | Molden files of `orca_2mkl` and PySCF, spherical and Cartesian, up to i functions | 2e-4 with h and i functions |
| GAMESS Result Analyzer 2.5.5 | PySCF orbitals of the same jobs, orbitals punched by GAMESS | cc-pVQZ, open shell, effective core potential; h and i functions by orthonormality only | see the test files |

In all four, the orbitals read from an output are orthonormal in the analytic
overlap of the rebuilt basis set. This check fails when a component has the
wrong sign, order or normalisation.

### Densities, potentials and spectra

| Plugin | Quantity | Reference | Largest difference |
| --- | --- | --- | --- |
| ORCA | Electron density | `%plots` cubes, 11 systems in both versions | 1.3e-4 relative, above 1e-3 e/Bohr³ |
| ORCA | Spin density | the same, 4 systems | 3.4e-5 e/Bohr³ |
| ORCA | Electrostatic potential | `orca_vpot`, 1,728 points, 5 systems | 8e-6 a.u.; median 1e-6 a.u. |
| ORCA | Absorption and VCD spectra | `orca_mapspc`, every point | 3e-4 of the highest band |
| Gaussian | Electron density | `cubegen FDensity`, 6 molecules | 1.5e-5 relative from a checkpoint, 4.4e-5 from a log |
| Gaussian | Spin density | `cubegen FSpin`, 3 molecules | 1.8e-6 a.u. from a checkpoint, 6.9e-6 from a log |
| Gaussian | Electrostatic potential | `cubegen Potential`, 6 molecules | 6.5e-5 a.u. from a checkpoint, 8.3e-5 from a log, both close to a nucleus |
| Gaussian | Natural transition orbitals | `cubegen MO`, `AMO` and `BMO` | 4.9e-7 a.u. |
| GAMESS | Electron density | `$ELDENS` grid, 6 molecules | 1.0e-5 relative |
| GAMESS | Spin density | orbital densities punched by GAMESS, 2 molecules | 6.9e-6 a.u. |
| GAMESS | Electrostatic potential | `$ELPOT` grid, 6 molecules | 1.5e-4 a.u. close to a nucleus; median below 3e-6 |

The systems include a transition metal, effective core potentials, open shells
and ROHF. The remaining differences come from the number of digits the programs
print. Absorption curves in physical units (ε) of all three, and the CD curves
(Δε) of ORCA and Gaussian, agree with curves computed from the physical
constants alone (CODATA 2018) within 0.03 % of the maximum.

### Errors these comparisons found

- ORCA Result Analyzer up to 5.5.2: f(±3), g(±3) and g(±4) had the wrong sign,
  because ORCA defines them with the opposite one. Fixed in 5.6.0. Up to 3.11.1
  the f and g functions also had the wrong shape. The checks of October used
  analytic functions, which cannot show a sign convention of the program.

The changelog of each plugin lists the other errors, with the versions affected.

## Independent references (2026-10)

| Plugin / test file | Reference and scope | Result |
| --- | --- | --- |
| Collection `tests/test_scientific_fchk_reference.py` | Signed absolute spherical d/f/g amplitudes against SciPy spherical harmonics and analytic Gaussian radial normalization; three exponents and displaced centers. Separate signed SP contractions. Unsupported mixed Cartesian/pure shells rejected even without a basis-count record. | 13 cases; amplitudes relative 2e-12, absolute 1e-13 |
| Collection `tests/test_scientific_cube_reference.py` | Five Cube readers, 2×3×4 skew grids, independently evaluated affine field at physical coordinates, scalar and interleaved two-dataset files. Bohr and supported legacy negative-count Angstrom convention. | 20 cases; checks coordinates, atom positions, scalar values and dataset ordering |
| Collection `tests_gui/test_gui_scientific_fchk_channel.py` | Synthetic unrestricted FCHK with distinct alpha/beta coefficients; actual dialog labels and worker argument checked. | 1 case; alpha-only limitation explicit |
| Python ORCA `tests/test_mo_scientific_reference.py`; Rust ORCA `tests/test_native_mo_scientific_reference.py` | All 25 S–G components, 900 signed amplitude samples per engine versus SciPy and analytic normalization; signed contractions versus primitive-overlap formula and independent 18³-point quadrature; actual UHF selection through worker and exported Cube; public ORCA output geometry/energy association. | 23 cases per engine; amplitude relative 8e-7, norm relative 1.1e-6, exported values relative 3e-5 / absolute 2e-8 |
| NMRShiftDB2 and CASCADE `tests/test_scientific_reference.py` | Explicit enumeration of spin-½ states, line positions and populations at 100/400/800 MHz; analytic Lorentzian peak, FWHM and finite-window integral; proton target count for CD3–CH3. | 19 cases each; Lorentzian integral relative 1e-7 |
| NICS `tests/test_scientific_reference.py` | Rotated uniaxial shielding tensors, isotropic values, projections, eigenvalues and anisotropy; antisymmetric contribution cancellation; tilted/translated ring probes. | 6 cases; absolute 1e-12 |
| PySCF `tests/test_scientific_cube_oracle.py` | Analytic affine field on skew grids, units and scalar/multiple-MO association through actual parser/grid assembly. | 4 cases; absolute 1e-12 |

These are 128 added cases. The references are independent of the production
helpers being checked; rendering doubles are used where a graphics context
is irrelevant to the numerical assertion.

## Findings and fixes

Gaussian FCHK rendering cannot represent Cartesian and spherical shells of the
same angular momentum together. Such input now fails explicitly, including
when the optional basis count is missing. It previously could proceed with a
shared shell definition and misleading values.

The Gaussian MO dialog renders alpha orbitals only. For unrestricted input its
title, rows and tooltip now say so, and the wiki no longer claims beta support.
This change does not implement beta rendering.

The ORCA test workflows now install SciPy explicitly so the independent
harmonic comparisons do not silently skip. Native tests also support the old
SciPy harmonic API used by Python 3.9 environments.

## Precision and remaining limits

- The d(+2) coefficient was `0.866025` instead of `sqrt(3)/2` in October. The
  result analyzers now use the exact value.
- Basis functions beyond i (l = 7 and higher) are refused, not drawn.
- The comparisons cover the listed programs, versions and jobs. Other versions
  may print their results differently.
- The density of states has no counterpart in ORCA. Its integral is compared
  with the number of levels and of electrons.
- After MP2 or coupled cluster, the densities and potentials are those of the
  reference orbitals.
- ORCA trajectory parsing retains the later nine-decimal `Current Energy`
  summary. It can differ from the twelve-decimal FINAL line by at most about
  5e-10 Eh; the public-fixture check allows 5.1e-10 Eh.
- Stored benzene Cubes were generated by MoleditPy. They are regression
  fixtures, not independent references. The cubes written by the programs, listed
  above, are.
- NMR checks validate the implemented first-order spectrum model, not empirical
  chemical-shift/J prediction accuracy or second-order spin effects.
- PySCF is unavailable in this Windows environment. Three real-calculation
  modules skipped and are not counted as validation here. Existing Linux real
  tests compare plugin outputs with direct PySCF energy, Hessian and Cube
  calculations; that checks the plugin boundary, not the correctness of PySCF
  itself against an independent electronic-structure implementation.
- Negative-count Angstrom Cube handling is a legacy compatibility convention,
  not a claim that every Gaussian Cube producer uses that convention. Standard
  Cube output uses atomic units. Some readers retain an older Bohr constant;
  coordinate tolerances allow its approximately 7.2e-8 relative difference.

## Full local checks (2026-10)

Collection unit and GUI suites ran separately with combined coverage:
**3,058 passed / 123 skipped** and **3,378 passed / 57 skipped** respectively.
These skip totals include existing optional/platform-dependent tests; they are
not counted as executed checks. NICS full suite: **517 passed, 94% coverage**;
Ruff check and format check passed. Other new numerical files passed targeted
tests; this record does not claim an additional full run of every repository.

## Primary references

- [SciPy normalized spherical harmonics and phase convention](https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.sph_harm_y.html)
- [VMD Cube plugin: grid/dataset ordering and atomic units](https://www.ks.uiuc.edu/Research/vmd/plugins/molfile/cubeplugin.html)
- [NIST CODATA 2022 constants](https://www.physics.nist.gov/cuu/pdf/wall_2022.pdf)
