# Attribution

Iris is an original implementation by Americo Simoes (OLYSSIPO) of the
standard characteristic-matrix (transfer-matrix) method for thin-film
optics. No third-party code is included in the Rust engine (std only).
Material dispersion uses published Sellmeier coefficients for BK7
(Schott) and fused silica (Malitson) and Cauchy approximations for the
remaining materials. Desktop GUI uses egui/eframe (MIT/Apache-2.0);
Android JNI bridge uses the jni crate (MIT/Apache-2.0).
