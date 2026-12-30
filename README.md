# Iris — Thin-Film Coating Designer

![Iris](docs/cover.png)

Design the coatings that go on camera lenses, telescope mirrors, laser
optics and dichroic filters — on your phone, on your desktop, offline.
Iris, goddess of the rainbow, is a transfer-matrix thin-film designer
with a Rust engine (std only, zero dependencies), a desktop GUI, an
Android app and a CLI, all sharing the same core.

**US$29 download** (desktop GUI + Android APK + Linux CLI in one ZIP,
available immediately after payment): https://payhip.com/b/zwnBH
No refunds. Support amexsimoes@gmail.com

## What it does
- 15 designs: needle-designed broadband AR, Bragg/apodized/laser-line
  mirrors, dichroic, notch, true 50/50 beamsplitter, Ag/Al/Au mirrors,
  ITO, hot mirror, triple-band seed, bare BK7 reference
- 69-material catalogue (28 substrates): glasses incl. SF10/SF11/BaK4/
  D263/soda-lime/ULE/Zerodur, fluorides, oxides, nitrides, semiconductors,
  metals, transparent conductors, polymers, liquids. Original Cauchy
  n_d/Abbe-anchored models + tabulated n,k; model class stated per entry
- R / T / A spectra at any angle, s and p separately; ellipsometry
  Psi/Delta, phase + group delay, reflected chromaticity,
  wavelength x angle maps, layer sensitivities, both-faces
  incoherent-substrate part model
- Target/operand merit editor (GUI), seven optimizers: Nelder-Mead,
  analytic-Jacobian DLS, differential evolution, simulated annealing,
  basin hopping, BFGS, conjugate gradient; needle synthesis, cleaner
- Roughness/inhomogeneity model, deposition-monitoring simulation
- Import Iris/JSON/CSV/generic layer listings/Zemax/AGF; AGF export
- Monte Carlo manufacturing yield (thickness-error sigma, spec factor)
- CSV / Iris-text / JSON / Zemax-table export; editable GUI layers
- Fully offline. Android app has no internet permission.

## Verified numbers (550 nm, normal incidence)
- Bare BK7: R = 4.24%
- Broadband AR (needle-designed by Iris): R = 0.253% at 550 nm,
  0.168% average 420-680 nm; both faces coated R = 0.504% at 550 nm
- Bragg high reflector (18 layers): R = 99.744%
- 50/50 beamsplitter: R = 49.989% at 550 nm
- Silver mirror R = 94.8%, A = 5.1% at 550 nm
- Needle synthesis from bare BK7: RMS merit 4.25% -> 0.219%
- Energy conserved R+T = 100% for lossless stacks (tested)
- 26/26 Rust engine tests pass. See BENCHMARKS.md for the honest
  TFStudio comparison (where it is still ahead, where Iris wins)

## CLI
```
iris presets
iris analyze 1 550 0
iris csv 2 550 0
iris refine 1
iris needle 7 420 680 10
iris evolve 4 520 580 1 50
iris ellips 2 550 70
iris materials
iris yield 1
iris catalogue fluoride
iris optimize 3 bfgs
iris monitor 2 0.2 0.5 0.3
iris import design.csv
```

## Honest limits
Sellmeier/tabulated published data for most materials; deposited-film
indices vary by process (Ta2O5/Nb2O5/HfO2/ZrO2/ZnS/ITO are film fits).
Design and
education tool — verify critical coatings against measured material
data from your deposition system before a production run.

Source-Available Licence 1.0 (see LICENSE). No Linux distribution may
package or redistribute Iris without prior written permission.
