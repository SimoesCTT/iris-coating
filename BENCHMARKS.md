# Iris 3.0 vs TFStudio — honest comparison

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

## Iris 3.0 increment (one large catalogue + gaps increment)
- Material catalogue 19 -> 69, substrates 28. Licence-clean by
  construction: no third-party dataset copied; transparent entries are
  original Cauchy models anchored to nominal published n_d/Abbe
  constants, metals/semiconductors coarse original anchor tables.
  Model class stated per entry. TFStudio/refractiveindex.info still
  far deeper (thousands of measured datasets); Iris catalogue is
  breadth for design, not measured-data depth.
- Analytic Jacobian DLS: exact dR/dd, dT/dd through the characteristic
  matrix, validated against central differences in tests. Seven
  optimizers: NM, analytic DLS, DE, simulated annealing, basin
  hopping, BFGS, Polak-Ribiere CG (BFGS/CG use analytic gradients).
- Hard case (dichroic seed -> R=0, 420-680 nm, RMS from 89.93%):
  BFGS 0.30% in 1.40 s, CG 2.56% in 1.32 s, basin hopping 6.24% in
  0.84 s, NM 9.16% in 0.81 s, analytic DLS 12.67%-class in 0.04 s
  (fast, local). 2.1 numeric DLS+NM was 12.67% in ~1.1 s.
- Roughness/inhomogeneity: graded EMA interfaces + scalar-scattering
  TIS loss + index-gradient layers. BBAR sigma=3 nm, 2% inhomogeneity:
  R 0.268% at 550 nm, scatter/absorption 0.47%.
- Deposition monitoring simulation: chamber-order growth, monitor
  signal, turning points, drift/tooling/noise errors. Bragg example
  0.2%/layer drift + 0.5% tooling + 0.3% noise: merit 0.72% -> 2.32%.
- Import: Iris text/JSON, CSV/TSV layer tables, generic
  TFCalc/Macleod/OptiLayer-style layer listings, Zemax table, AGF
  glass entries, CODE V-style LAYER lines (generic parsers, not
  vendor-format certification). AGF-style catalogue export.
- GUI merit editor: band R/T operands, Psi operand, weight, optimizer
  picker, catalogue search.
- Tests 20 -> 26/26.
- Still trails TFStudio: measured material dataset depth, nine
  optimizers vs seven, SQP/Newton, drawn targets/multi-environment
  merit, CODE V native, scripting/MCP, docked workspace, deposition
  monitoring depth (Iris is a simulator, not chamber control).
- Beats/matches: Android+desktop+CLI offline (TFStudio no Android),
  analytic-gradient BFGS hard-case result above, catalogue breadth
  sufficient for common coating design, US$29 one-time.
