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
