# MathieuUndSchlagDGL

MATLAB code for the Floquet analysis of linear time-periodic systems, with the focus on determining the
**addition factor** of the characteristic exponents, i.e. the integer multiple of the excitation frequency that is
added to the basis frequency to obtain the imaginary part of a characteristic exponent.

The code generates the figures of the internal report *Modal Analysis, Floquet Theory and Hill's Method for
Determining Characteristic Exponents of Linear Time-Periodic Systems* and of a book chapter on Floquet theory in preparation. The repository started
from the student thesis (Studienarbeit) by Lehne, *Untersuchung einer vereinigten Schlagdifferentialgleichung eines
Rotorblattes im Vorwärtsflug*.

> **Status:** The figures of the internal report are being moved to `CodeForReport/`, where one function per figure
> uses a common calculation layer (`FloquetSystem`, `floquetSweep`). Figures 1 to 9 are done, see
> [Figures of the internal report](#figures-of-the-internal-report). The other folders still consist of stand-alone
> scripts that each repeat the core computations.

## Systems

| System | Equation | Main scripts |
|---|---|---|
| Undamped Mathieu equation (Peters) | `x'' + (w^2 + eps*sin(Omega*t)) x = 0` | `*_Peters.m`, `*_Hill.m`, `Comparison_Hill_ODE45*.m` |
| Damped Mathieu equation (Arnold) | `phi'' + 2D phi' + (nu0^2 + nuC^2*cos(psi)) phi = 0` | `MathieuStruttscheKarte*.m`, `Strutt_Hill_Mathieu_Arnold.m`, `compareImagCharExp*.m` |
| Rotor-blade flapping, Peters' coefficients | `beta'' + C(t) beta' + K(t) beta = 0` with `gamma`, `mu`, `p` | `Rotorbladeflapping_Peters.m`, `RotorbladeHarmonic_*.m`, `RotorFlappingFreq_Peters_Hill.m` |
| Flapwise equation of a single blade (rotating coordinates) | coefficients `d2, d3, d4, e_beta` | `SchlagDGL.m`, `BerechnungSchlagDGL.m`, `SchlagDGL_ArnoldPetersComparison.m`, `modal_participation_FlapwiseODE.m` |
| Four-bladed rotor in multiblade coordinates | periodic system after Coleman transformation | `MBC_periodic_linear.m`, `RealImagParts_FourBladeRotor.m`, `real_imagMBC.m`, `RecreateRotorSlide*.m` |

## Folder structure

```
Mathieusche Differentialgleichung/Programme/   Mathieu equation, Peters' rotor-blade flapping, Hill matrix
Mathieusche Differentialgleichung/Programme/Sandbox/   older versions and tests (not maintained)
Schlagdifferentialgleichung/Programme/          flapwise equation, multiblade rotor, Lehne's thesis plots
doc/                                            notes and control experiments
```

Most scripts write figures to `figureFolder*` and data (`.mat`, `.xlsx`) to `dataFolder*` relative to the current
working directory.

## Scripts by task

### A. Core Floquet computations

These steps are repeated in almost every script (41 scripts integrate their own ODE).

| Task | Where |
|---|---|
| System matrix `D(t)` | inline in the scripts; as functions in `MathieuDGL.m` and `SchlagDGL.m` (constant-coefficient version: `SchlagDGLkonstant.m`) |
| Transition matrix and monodromy matrix (ode45 over one period from the identity) | all `ode45` scripts; dense output via `deval` where the periodic part is needed |
| Characteristic multipliers and exponents (`eig`, `log(Lambda)/T`) | all Floquet scripts |
| Continuity of exponents over a parameter sweep | `correctImagValues.m` (also copied as local function into many scripts), `eigenshuffle3D.m`, `testSkriptSpiegeln.m` (mirroring of real parts) |
| Strutt chart / stability maps | `MathieuStruttscheKarte2D.m`, `MathieuStruttscheKarte_Peters.m`, `Strutt_Hill_Mathieu_Arnold.m`, `MathieuStabilitaetsgebirge3D.m` (3D surface), `BiggersFlapStruttscheKarte.m`, `reproduce_Biggers_Fig6.m` |
| Time histories of the transition matrix | `MathieuTransitionMatrix.m`, `MathieuTransition_matrixnew.m` |
| Multipliers and exponents as lines | `CharMultipliers_CharExponents_Lines.m` |

### B. Determining the addition factor

| Method | Description | Scripts |
|---|---|---|
| Peters' frequency branches | basis frequency folded to `[0, Omega/2]`, branches `[+m]`, `[-m]` | `Frequency_Peters.m`, `Rotorbladeflapping_Peters.m`, `FrequencyHarmonicParticipation_Peters.m` |
| Modal participation | periodic part `A(t)`/`Q(t)` via `deval`, FFT, normalised participation `phi_m` | `HarmonicParticipation_Peters.m`, `RotorbladeHarmonic_Peters.m`, `rotor_blade_harmonic_kessler.m`, `modal_participation_FlapwiseODE.m`, `FFT_amplitude.m`, `ModalWaveform_Peters.m` |
| Participation-weighted centroid frequency and gap criterion | detection of the switching points of the addition factor | `interp_FrqHarmonic.m`, `compareImagCharExpFreqParticipation.m`, `compareImagCharExpFreqParticipation_OnePlot.m`, `Mathieu_Floquet_Combined_Figure.m`, `SchlagDGL_ArnoldPetersComparison.m`, `RotorFloquet_Combined_Auswahl7.m`, `testParticipationDominantModeDetection.m` |
| Classical construction (bubble counting, Arnold) | addition factor increases by one half when the real parts split | `MathieuStruttscheKarte_Peters.m`, `Strutt_Hill_Mathieu_Arnold.m`, combined comparison scripts; `comparison_additionfactor_m.m` compares stored Arnold data with the Peters results |
| Rotation number (winding number) | phase advance of `Phi(t)*v` over several periods (`winding_m`) | `Strutt_Hill_Mathieu_Arnold.m`; visualisations in `CombinedWindingFigures.m`, `phase_planeWindingplots.m`, `MathieuTransition_matrixnew.m` |
| Hill matrix | companion form of the quadratic Hill eigenvalue problem in cos/sin layout; frequencies, participation and addition factor from the eigenvectors (`hill_m_factor_cs`) | `Frequency_Peters_Hill.m`, `HarmonicParticipation_Peters_Hill.m`, `Hill_Freq_and_Participation.m`, `RotorFlappingFreq_Peters_Hill.m`, `RotorbladeHarmonic_Hill.m`, `Strutt_Hill_Mathieu_Arnold.m` |

### C. Verification and comparison

| Task | Scripts |
|---|---|
| Reconstruction of `x(t)` from the periodic part with different addition factors (Arnold, `m = 0`, argmax) | `Mathieu_Arnold_Peters_Validation.m`, `Mathieu_Arnold_Peters_Validation_nomarkers.m`, `Mathieu_Arnold_Peters_Validation_noMarkers_velState1.m`, `calculation_x.m` |
| Accuracy and CPU-time benchmark ode45 + FFT vs. Hill matrix | `Comparison_Hill_ODE45.m`, `Comparison_Hill_ODE45_withFunctions.m` (same computation, refactored into local functions) |
| Control experiment with fixed mean stiffness | `doc/mathieu_fixed_mean_stiffness_check.m` |

### D. Rotor and related topics

| Task | Scripts |
|---|---|
| Four-bladed rotor in multiblade coordinates | `MBC_periodic_linear.m`, `RealImagParts_FourBladeRotor.m`, `real_imagMBC.m`, `RecreateRotorSlide.m`, `RecreateRotorSlide_2.m` |
| Constant-coefficient approximation (symbolic averaging) | `AMatrixKonst.m`, `SchlagDGLkonstant.m`, `myJacobian.m` |
| Flapping with dynamic inflow (constant coefficients) | `HelicopterConed_Flapping.m`, `HelicopterConed_Flapping_2007.m` |
| Reproduction of figures from Bassi | `plot_bassi_figure4.m`, `plot_bassi_figure4_validated_physics.m`, `plot_bassi_figure5.m` |
| Characteristic exponents and plots of Lehne's thesis | `BerechnungSchlagDGL.m`, `DiagrammePlotten.m` |

## Figures of the internal report

All report figures are generated by `CodeForReport/run_report_figures.m`. Each figure function takes the figure
number and the name of the output subfolder as the first two inputs; all inputs are optional (see the help of each
function). Figures are written to `figureFolder/<subfolder>` (`.png` and `.eps`, `.svg` with `printSVG = 1`), data
to `dataFolder/<subfolder>` (`.csv` and `.mat`). With `loadMat = 1` (default) the stored results are reused if the
parameters match.

| Figure | Content | Function (`CodeForReport/`) | Replaces |
|---|---|---|---|
| 1 | FFT amplitudes of the periodic part, Mathieu, `w = 0.3` | `fig01_FFT_amplitude.m` | `FFT_amplitude.m` |
| 2 | Frequency branches after Peters, Mathieu, `w = 0.3` | `fig02_frequency_peters.m` | `Frequency_Peters.m` |
| 3 | Modal participation after Peters, Mathieu, `w = 0.3` | `fig03_harmonic_participation_peters.m` | `HarmonicParticipation_Peters.m` |
| 4 | Frequency branches, rotor-blade flapping, `p = 1`, `gamma = 12` | `fig04_rotorblade_flapping_peters.m` | `Rotorbladeflapping_Peters.m` |
| 5 | Modal participation, rotor-blade flapping, `p = 1`, `gamma = 12` | `fig05_rotorblade_harmonic_peters.m` | `RotorbladeHarmonic_Peters.m` |
| 6, 7a, 7b, 8 | Damped Mathieu, `D = 0.15`: Peters vs. classical construction (6), real vs. imaginary part, Peters (7a) and Arnold (7b), branch tracking and addition factor (8) | `fig06_compare_char_exp_mathieu_damped.m` | `compareImagCharExpFreqParticipation.m` |
| 9 | Strutt chart, exponents and addition factor (bubble counting, rotation number, Hill matrix), `D = 0.01` | `fig09_StruttAdditionFactor_MathieuDamped.m` (script) | `Strutt_Hill_Mathieu_Arnold.m` |

Common options: `titleOff = 1` (default) hides titles and the legends outside the axes; in `fig06` `useLatex = 1`
(default) sets the LaTeX interpreter, `0` the TeX interpreter.

Not yet converted:

| Content | Script |
|---|---|
| 3D and 2D winding-number plots, `D = 0.15` | `CombinedWindingFigures.m`, `phase_planeWindingplots.m` |
| Hill-matrix frequency branches and participation | `Hill_Freq_and_Participation.m` (or `Frequency_Peters_Hill.m`, `HarmonicParticipation_Peters_Hill.m`) |
| Benchmark ode45 + FFT vs. Hill matrix | `Comparison_Hill_ODE45_withFunctions.m` |

## Known duplicates

| Function | Number of definitions (outside `Sandbox`) |
|---|---|
| `correctImagValues` (incl. `correctImagValuesLocal`) | 9 |
| `MathieuDGL` (incl. `MathieuDGL_task`, `MathieuDGLsubfun`) | 8 |
| `normalizeColumns` | 5 |
| `hill_m_factor_cs` | 3 |
| `printC` | 3 |
| `computeSplittingGap` | 2 |
| `minPairwiseDistance` | 2 |

## Calculation layer (`CodeForReport/`)

The figure functions above are built on:

| File | Content |
|---|---|
| `CodeForReport/FloquetSystem.m` | handle class for one periodic system at one parameter point: monodromy matrix, multipliers, exponents, bubble flag, periodic part, modal participation, rotation number (`windingM`), Hill matrix built from the Fourier coefficients of `A(t)` (`hillEig`, `hillM`, `hillRealParts`). Static constructors `mathieuDamped`, `mathieuUndamped`, `flapPeters`. Intermediate results are cached. |
| `CodeForReport/floquetSweep.m` | evaluates a `FloquetSystem` over a parameter vector and returns a struct of results, including the classical construction (bubble counting) |
| `CodeForReport/run_report_figures.m` | calls all figure functions in order of the report |

Usage:

```matlab
addpath('CodeForReport');
S = FloquetSystem.mathieuDamped(2, 2, 0.01);   % nu0^2, nuC^2, D
[s, mu] = S.exponents();
m = S.windingM();                               % addition factor from the rotation number
res = floquetSweep(@(nu) FloquetSystem.mathieuDamped(nu, nu, 0.01), 0:0.1:9, {'winding', 'hill'});
```

## Planned structure

All core computations are to be moved into this function layer, so that each figure script only calls functions and plots:

```
+floquet/
  systems/        mathieu_undamped, mathieu_damped, flap_peters, flap_full, rotor_mbc
                  -> system matrix A(t), period T, number of states
  monodromy       transition matrix (deval-capable) and monodromy matrix
  exponents       multipliers, eigenvectors, exponents, bubble flag
  periodic_part   A(t) / Q(t)
  participation   Fourier coefficients and participation factors
  centroid_switches   centroid frequency, gap criterion, switching points
  bubble_count    classical construction
  winding_m       rotation number
  hill/           Hill matrices, eigenvalues, addition factor, participation
  util/           continuity correction, plotting and export helpers
scripts/          one script per figure
```

## Requirements

MATLAB. The Floquet and Hill computations use only core MATLAB functions (`ode45`, `deval`, `eig`, `fft`). Figure 8
(`fig06_compare_char_exp_mathieu_damped.m`) uses `findpeaks` (Signal Processing Toolbox). `AMatrixKonst.m` requires the
Symbolic Math Toolbox.
