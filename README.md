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
- 8 designs: MgF2 quarter-wave AR, broadband AR, Bragg high reflector,
  dichroic edge filter, 50/50 beamsplitter, protected silver and
  aluminium mirrors, bare BK7 reference
- Dispersive materials: BK7 and fused silica (Sellmeier), MgF2, SiO2,
  Al2O3, Ta2O5, TiO2, ZnS, silicon, silver, aluminium
- R / T / A spectra 350-900 nm at any angle, s/p averaged
- One-click Nelder-Mead refinement of layer thicknesses
- Monte Carlo manufacturing yield (thickness-error sigma, spec factor)
- Spectrum CSV export / share; editable layer thicknesses in the GUI
- Fully offline. Android app has no internet permission.

## Verified numbers (550 nm, normal incidence)
- Bare BK7: R = 4.24%
- Broadband AR: R = 0.23% at 550 nm, 0.95% average 420-680 nm
- Bragg high reflector (18 layers): R = 99.76%
- Energy conserved R+T = 100% for lossless stacks (tested)
- 9/9 Rust engine tests pass

## CLI
```
iris presets
iris analyze 1 550 0
iris csv 2 550 0
iris refine 1
iris yield 1
```

## Honest limits
Cauchy approximations for most materials (Sellmeier for BK7/fused
silica); metal indices are visible-band approximations. Design and
education tool — verify critical coatings against measured material
data from your deposition system before a production run.

Source-Available Licence 1.0 (see LICENSE). No Linux distribution may
package or redistribute Iris without prior written permission.
