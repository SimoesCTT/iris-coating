# Iris 2.0 vs TFStudio — honest comparison

Clean-room: TFStudio features assessed from its public README/HN post
only; no TFStudio code read or copied. Iris is an original Rust
implementation of standard published thin-film methods.

## Where TFStudio (free, MIT, desktop/web) is still ahead
- Nine optimizers incl. analytic-Jacobian DLS/Newton/SQP; Iris has
  multi-start Nelder-Mead, differential evolution, needle synthesis.
- Merit editor with CIE colour, ellipsometry, GD/GDD operands, drawn
  targets, multi-environment scoring; Iris target operands are
  spectral R/T at chosen wavelength/angle/polarization.
- Full material catalogs (refractiveindex.info explorer, AGF),
  measured-data fitting, deposition monitoring simulation,
  roughness/scattering, TFCalc/Macleod/OptiLayer import, CODE V,
  scripting/MCP, docked multi-window workspace.
- Iris does not claim parity there. Verify critical coatings against
  measured data from your deposition system either way.

## Where Iris is ahead
- Android app (no internet permission) + desktop GUI + CLI, one
  offline Rust core; TFStudio has no Android app.
- 373 KB-class CLI, instant start, scriptable text/JSON/Zemax export.
- US$29 one-time with support; no account, no cloud.

## Gaps closed in 2.0
- Materials 12 -> 19; Sellmeier MgF2/Al2O3/CaF2/SiO2/BK7/fused
  silica, TiO2 fit, tabulated n,k for Ag/Al/Au/Cr/Si (absorbing-layer
  sign bug fixed: silver mirror R was >100%, now 94.8% at 550 nm).
- Target-spectrum merit (R/T, angle, s/p), DE global optimization,
  needle synthesis from bare substrate, design cleaner, multi-start
  refinement.
- s/p spectra, ellipsometry Psi/Delta, phase + group delay,
  reflected chromaticity, wavelength x angle maps, layer
  sensitivities, both-faces incoherent-substrate part model.
- Design exchange: Iris text format (round-trip), JSON, Zemax table.
- Presets 8 -> 15. Broadband AR and 50/50 beamsplitter redesigned
  by Iris's own needle/DE synthesis. Tests 9 -> 16.

## Measured Iris numbers (this machine, release build)
- Needle synthesis from bare BK7, target R=0 over 420-680 nm:
  RMS merit 4.25% -> 0.219% in 4 layers, ~6 s. That design is the
  shipped Broadband AR preset: R = 0.253% at 550 nm, avg R 0.908%
  over 358-798 nm; both faces coated R = 0.504% at 550 nm.
- DE beamsplitter: R = 50% target RMS 24.76% -> 0.009% (520-580 nm).
  Shipped preset is that design (was 75/25 in 1.0 — fixed).
- Bragg 18-layer Ta2O5/SiO2: R > 99% at 550 nm (tested).
- Silver mirror: R = 94.8%, A = 5.1% at 550 nm. Gold: R > 90% at
  700 nm (tested). Bare BK7 R = 4.24% (Fresnel, tested).
- Spectrum CSV (111 points, 18 layers): ~17 ms end to end.
- Wideband needle 400-1100 nm only reached RMS 1.87% — stated
  plainly; published 13-layer TFCalc designs reach ~0.03% avg R
  over 420-680 nm, so deep synthesis remains TFStudio/TFCalc turf.

## Iris 2.1 increment
- Damped least squares (Levenberg-Marquardt, numeric Jacobian) + NM polish.
  Measured: dichroic-to-AR hard case 89.93% -> 12.67% RMS in ~1.1 s vs
  Nelder-Mead alone 9.16% in ~0.8 s — DLS does NOT win that global case;
  it wins near-optimum refinement and measured-data fitting speed.
- Merit operands: R/T, ellipsometry Psi/Delta, group delay, reflected
  chromaticity in one weighted merit.
- Measured-data fitting: CSV wavelength,R%[,T%] -> DLS thickness fit.
  Synthetic recovery test: +8% perturbed BBAR fitted back, RMS cut >5x.
- Deposition tolerance: Monte Carlo merit distribution, p95, yield vs
  spec, sensitivity-ranked layers. BBAR at 1% sigma: nominal 0.228%,
  mean 0.233%, p95 0.243%, yield 100% vs 0.5% spec (500 runs).
- Tests 16 -> 20/20. TFStudio still ahead: analytic Jacobians, nine
  optimizers, catalogs, deposition monitoring, roughness, imports.
