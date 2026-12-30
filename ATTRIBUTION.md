# Attribution

Iris is an original implementation by Americo Simoes (OLYSSIPO) of
standard published thin-film methods: characteristic-matrix optics,
needle synthesis (Sullivan & Dobrowolski; Tikhonravov et al.),
Nelder-Mead and differential-evolution optimization. No third-party
code is included in the Rust engine (std only). TFStudio was assessed
from public feature documentation only; no TFStudio code was read or
copied (clean room).

Material data: published Sellmeier coefficients (Schott BK7, Malitson
fused silica/sapphire, Dodge MgF2, Malitson CaF2; refractiveindex.info
CC0 datasets), a published TiO2 Sellmeier fit, deposited-film Cauchy
fits for Ta2O5/Nb2O5/HfO2/ZrO2/ZnS/ITO, and tabulated n,k in the
style of Johnson & Christy / Palik for Ag/Al/Au/Cr/Si. Desktop GUI
uses egui/eframe (MIT/Apache-2.0); Android JNI bridge uses the jni
crate (MIT/Apache-2.0).

Iris 3.0 catalogue: no third-party dataset copied. Transparent
entries are original Cauchy models anchored to nominal published
n_d/Abbe textbook constants; added metals/semiconductors use coarse
original anchor tables in the style of published values. Model class
is stated per catalogue entry; verify against measured data for
production. Import parsers are generic clean-room text parsers.

Iris 3.1 measured data: refractiveindex.info database of optical
constants (CC0 1.0 Universal Public Domain Dedication; commercial use
permitted, no permission required). Citation as requested by the
project: Polyanskiy, M. N. Refractiveindex.info database of optical
constants, Scientific Data 11, 94 (2024),
doi:10.1038/s41597-023-02898-2. One default dataset per material for
256 coating-relevant materials, resampled onto a geometric wavelength
grid by tools/build_measured.py; each entry in the app keeps its
source dataset, original literature reference and measured wavelength
range. Measured data is never extrapolated; outside its range the
modelled 3.0 catalogue is the stated fallback.
