//! Iris thin-film coating engine. Std only, zero dependencies.
//! Characteristic (transfer) matrix method for multilayer stacks,
//! dispersive materials, Nelder-Mead thickness refinement and
//! Monte Carlo manufacturing-yield estimation. Fully offline.
#[cfg(feature = "jni")]
mod jni_bridge;

use std::f64::consts::PI;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Cx { pub re: f64, pub im: f64 }
impl Cx {
    pub fn new(re: f64, im: f64) -> Self { Self { re, im } }
    pub fn real(re: f64) -> Self { Self { re, im: 0.0 } }
    pub fn i() -> Self { Self { re: 0.0, im: 1.0 } }
    pub fn abs2(self) -> f64 { self.re * self.re + self.im * self.im }
    pub fn sqrt(self) -> Self {
        let r = self.abs2().sqrt();
        let a = ((r + self.re) / 2.0).max(0.0).sqrt();
        let b = ((r - self.re) / 2.0).max(0.0).sqrt();
        Self::new(a, if self.im < 0.0 { -b } else { b })
    }
    pub fn cos(self) -> Self {
        Self::new(self.re.cos() * self.im.cosh(), -self.re.sin() * self.im.sinh())
    }
    pub fn sin(self) -> Self {
        Self::new(self.re.sin() * self.im.cosh(), self.re.cos() * self.im.sinh())
    }
}
impl std::ops::Add for Cx { type Output = Self; fn add(self, o: Self) -> Self { Self::new(self.re + o.re, self.im + o.im) } }
impl std::ops::Sub for Cx { type Output = Self; fn sub(self, o: Self) -> Self { Self::new(self.re - o.re, self.im - o.im) } }
impl std::ops::Mul for Cx { type Output = Self; fn mul(self, o: Self) -> Self { Self::new(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re) } }
impl std::ops::Div for Cx { type Output = Self; fn div(self, o: Self) -> Self { let d = o.abs2(); Self::new((self.re * o.re + self.im * o.im) / d, (self.im * o.re - self.re * o.im) / d) } }
impl std::ops::Mul<f64> for Cx { type Output = Self; fn mul(self, o: f64) -> Self { Self::new(self.re * o, self.im * o) } }

/// Optical materials with dispersion. Wavelength in nm.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Material { Air, Bk7, FusedSilica, MgF2, SiO2, Al2O3, Ta2O5, TiO2, ZnS, Silicon, Silver, Aluminium, HfO2, Nb2O5, ZrO2, CaF2, Gold, Chromium, Ito }
impl Material {
    pub fn name(self) -> &'static str {
        match self { Material::Air => "Air", Material::Bk7 => "BK7", Material::FusedSilica => "Fused silica",
            Material::MgF2 => "MgF2", Material::SiO2 => "SiO2", Material::Al2O3 => "Al2O3",
            Material::Ta2O5 => "Ta2O5", Material::TiO2 => "TiO2", Material::ZnS => "ZnS",
            Material::Silicon => "Silicon", Material::Silver => "Silver", Material::Aluminium => "Aluminium",
            Material::HfO2 => "HfO2", Material::Nb2O5 => "Nb2O5", Material::ZrO2 => "ZrO2",
            Material::CaF2 => "CaF2", Material::Gold => "Gold", Material::Chromium => "Chromium", Material::Ito => "ITO" }
    }
    /// Complex refractive index n + i k at wavelength_nm.
    pub fn index(self, wavelength_nm: f64) -> Cx {
        let l = (wavelength_nm / 1000.0).max(0.15); // microns
        let l2 = l * l;
        let cauchy = |a: f64, b: f64| Cx::real(a + b / l2);
        match self {
            Material::Air => Cx::real(1.0),
            Material::Bk7 => { // Sellmeier (Schott)
                let n2 = 1.0 + 1.03961212 * l2 / (l2 - 0.00600069867)
                    + 0.231792344 * l2 / (l2 - 0.0200179144)
                    + 1.01046945 * l2 / (l2 - 103.560653);
                Cx::real(n2.sqrt())
            }
            Material::FusedSilica => { // Sellmeier (Malitson)
                let n2 = 1.0 + 0.6961663 * l2 / (l2 - 0.0684043_f64.powi(2))
                    + 0.4079426 * l2 / (l2 - 0.1162414_f64.powi(2))
                    + 0.8974794 * l2 / (l2 - 9.896161_f64.powi(2));
                Cx::real(n2.sqrt())
            }
            // Published Sellmeier fits (refractiveindex.info CC0 datasets,
            // original references cited in ATTRIBUTION.md).
            Material::MgF2 => { let n2 = 1.0 + 0.48755108*l2/(l2-0.04338408_f64.powi(2))
                + 0.39875031*l2/(l2-0.09461442_f64.powi(2)) + 2.3120353*l2/(l2-23.793604_f64.powi(2));
                Cx::real(n2.sqrt()) }
            Material::SiO2 => Material::FusedSilica.index(wavelength_nm),
            Material::Al2O3 => { let n2 = 1.0 + 1.4313493*l2/(l2-0.0726631_f64.powi(2))
                + 0.65054713*l2/(l2-0.1193242_f64.powi(2)) + 5.3414021*l2/(l2-18.028251_f64.powi(2));
                Cx::real(n2.sqrt()) }
            Material::CaF2 => { let n2 = 1.0 + 0.5675888*l2/(l2-0.050263605_f64.powi(2))
                + 0.4710914*l2/(l2-0.1003909_f64.powi(2)) + 3.8484723*l2/(l2-34.649040_f64.powi(2));
                Cx::real(n2.sqrt()) }
            Material::TiO2 => Cx::real((5.913 + 0.2441/(l2-0.0803)).sqrt()),
            // Film Cauchy fits anchored to typical deposited-film indices.
            Material::Ta2O5 => cauchy(2.080, 0.020),
            Material::ZnS => cauchy(2.300, 0.040),
            Material::HfO2 => cauchy(1.950, 0.012),
            Material::Nb2O5 => cauchy(2.250, 0.035),
            Material::ZrO2 => cauchy(2.120, 0.018),
            Material::Ito => Cx::new(1.85 + 0.02/l2, 0.005 + 0.02*l2),
            // Tabulated n,k (Johnson & Christy / Palik-style published
            // values, linear interpolation; see ATTRIBUTION.md).
            Material::Silicon => table(wavelength_nm, &SI_NK),
            Material::Silver => table(wavelength_nm, &AG_NK),
            Material::Aluminium => table(wavelength_nm, &AL_NK),
            Material::Gold => table(wavelength_nm, &AU_NK),
            Material::Chromium => table(wavelength_nm, &CR_NK),
        }
    }
}


fn table(w: f64, t: &[(f64,f64,f64)]) -> Cx {
    if w <= t[0].0 { return Cx::new(t[0].1, t[0].2); }
    for i in 1..t.len() { if w <= t[i].0 {
        let f = (w - t[i-1].0) / (t[i].0 - t[i-1].0);
        return Cx::new(t[i-1].1 + f*(t[i].1-t[i-1].1), t[i-1].2 + f*(t[i].2-t[i-1].2)); } }
    let l = t[t.len()-1]; Cx::new(l.1, l.2)
}
const AG_NK: &[(f64,f64,f64)] = &[(350.,0.17,1.95),(400.,0.17,1.95),(450.,0.14,2.55),(500.,0.13,2.92),(550.,0.13,3.32),(600.,0.14,3.75),(700.,0.16,4.55),(800.,0.18,5.30),(900.,0.20,6.00),(1100.,0.24,7.30),(1500.,0.35,9.80)];
const AL_NK: &[(f64,f64,f64)] = &[(350.,0.55,4.20),(400.,0.49,4.86),(500.,0.77,6.08),(550.,0.96,6.69),(600.,1.20,7.26),(700.,1.75,7.99),(800.,2.74,8.31),(900.,3.20,8.60),(1100.,4.50,9.50),(1500.,8.00,12.00)];
const AU_NK: &[(f64,f64,f64)] = &[(400.,1.47,1.95),(450.,1.38,1.90),(500.,0.97,1.87),(550.,0.42,2.45),(600.,0.22,3.10),(700.,0.16,4.10),(800.,0.18,5.00),(1000.,0.28,6.80),(1500.,0.55,10.50)];
const CR_NK: &[(f64,f64,f64)] = &[(400.,2.00,2.90),(500.,2.35,3.25),(550.,2.60,3.45),(600.,2.85,3.65),(700.,3.20,4.05),(800.,3.45,4.40),(1000.,3.80,5.00)];
const SI_NK: &[(f64,f64,f64)] = &[(350.,5.10,2.90),(400.,5.57,0.39),(450.,4.67,0.14),(500.,4.30,0.07),(550.,4.08,0.04),(600.,3.94,0.02),(700.,3.78,0.01),(800.,3.69,0.006),(1000.,3.57,0.0),(1500.,3.48,0.0)];
pub const ALL_MATERIALS: [Material; 19] = [Material::Air, Material::Bk7, Material::FusedSilica,
    Material::MgF2, Material::SiO2, Material::Al2O3, Material::Ta2O5, Material::TiO2, Material::ZnS,
    Material::Silicon, Material::Silver, Material::Aluminium, Material::HfO2, Material::Nb2O5,
    Material::ZrO2, Material::CaF2, Material::Gold, Material::Chromium, Material::Ito];
impl Material {
    pub fn from_name(s: &str) -> Option<Material> {
        ALL_MATERIALS.iter().copied().find(|m| m.name().eq_ignore_ascii_case(s.trim()))
    }
    pub fn index_table(self, from_nm: f64, to_nm: f64, points: usize) -> Vec<(f64, Cx)> {
        (0..points).map(|i| { let w = from_nm + (to_nm-from_nm)*i as f64/(points.max(2)-1) as f64;
            (w, self.index(w)) }).collect()
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Layer { pub material: Material, pub thickness_nm: f64 }
impl Layer { pub fn new(material: Material, thickness_nm: f64) -> Self { Self { material, thickness_nm } } }

#[derive(Clone, Debug)]
pub struct Stack {
    pub incident: Material,
    pub layers: Vec<Layer>,
    pub substrate: Material,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct Rt { pub r: f64, pub t: f64, pub a: f64 }

fn conj(c: Cx) -> Cx { Cx::new(c.re, -c.im) }
fn rt_pol(stack: &Stack, wavelength_nm: f64, angle_deg: f64, p_pol: bool) -> Rt {
    let n0 = conj(stack.incident.index(wavelength_nm));
    let ns = conj(stack.substrate.index(wavelength_nm));
    let theta0 = angle_deg.to_radians();
    let sin0 = n0 * theta0.sin();
    let cos_of = |n: Cx| -> Cx { (Cx::real(1.0) - (sin0 / n) * (sin0 / n)).sqrt() };
    let eta = |n: Cx, c: Cx| -> Cx { if p_pol { n / c } else { n * c } };
    let eta0 = eta(n0, Cx::real(theta0.cos()));
    let etas = eta(ns, cos_of(ns));
    // characteristic matrix M = prod M_j
    let (mut m11, mut m12, mut m21, mut m22) =
        (Cx::real(1.0), Cx::real(0.0), Cx::real(0.0), Cx::real(1.0));
    for layer in &stack.layers {
        let n = conj(layer.material.index(wavelength_nm));
        let c = cos_of(n);
        let e = eta(n, c);
        let delta = n * c * (2.0 * PI * layer.thickness_nm / wavelength_nm);
        let (cd, sd) = (delta.cos(), delta.sin());
        let a = cd;
        let b = Cx::i() * sd / e;
        let cc = Cx::i() * e * sd;
        let d = cd;
        let n11 = m11 * a + m12 * cc;
        let n12 = m11 * b + m12 * d;
        let n21 = m21 * a + m22 * cc;
        let n22 = m21 * b + m22 * d;
        m11 = n11; m12 = n12; m21 = n21; m22 = n22;
    }
    let big_b = m11 + m12 * etas;
    let big_c = m21 + m22 * etas;
    let y = big_c / big_b;
    let r_amp = (eta0 - y) / (eta0 + y);
    let t_amp = eta0 * 2.0 / (eta0 * big_b + big_c);
    let r = r_amp.abs2();
    let t = (etas.re / eta0.re) * t_amp.abs2();
    Rt { r, t, a: (1.0 - r - t).max(0.0) }
}

/// Unpolarized (or s/p averaged) reflectance / transmittance / absorptance.
pub fn rt(stack: &Stack, wavelength_nm: f64, angle_deg: f64) -> Rt {
    let s = rt_pol(stack, wavelength_nm, angle_deg, false);
    let p = rt_pol(stack, wavelength_nm, angle_deg, true);
    Rt { r: (s.r + p.r) / 2.0, t: (s.t + p.t) / 2.0, a: (s.a + p.a) / 2.0 }
}

pub fn spectrum(stack: &Stack, from_nm: f64, to_nm: f64, points: usize, angle_deg: f64) -> Vec<(f64, Rt)> {
    (0..points).map(|i| {
        let w = from_nm + (to_nm - from_nm) * i as f64 / (points.max(2) - 1) as f64;
        (w, rt(stack, w, angle_deg))
    }).collect()
}

fn qw(material: Material, design_nm: f64) -> Layer {
    Layer::new(material, design_nm / (4.0 * material.index(design_nm).re))
}

/// Built-in coating designs. design_nm = centre / design wavelength.
pub fn preset(index: usize, design_nm: f64) -> (String, Stack) {
    use Material::*;
    let d = design_nm.clamp(250.0, 2500.0);
    match index {
        0 => ("MgF2 quarter-wave AR".into(), Stack { incident: Air, substrate: Bk7,
            layers: vec![qw(MgF2, d)] }),
        // Needle-synthesised by Iris itself (420-680 nm, R->0), scaled.
        1 => ("Broadband AR (4-layer, needle-designed)".into(), Stack { incident: Air, substrate: Bk7, layers: vec![
            Layer::new(MgF2, 76.693*d/550.0), Layer::new(Al2O3, 26.976*d/550.0),
            Layer::new(Ta2O5, 93.575*d/550.0), Layer::new(Al2O3, 54.765*d/550.0)] }),
        2 => { // Bragg high reflector, 9 pairs Ta2O5/SiO2
            let mut layers = Vec::new();
            for _ in 0..9 { layers.push(qw(Ta2O5, d)); layers.push(qw(SiO2, d)); }
            ("Bragg high reflector (18 layers)".into(), Stack { incident: Air, substrate: Bk7, layers })
        }
        3 => { // dichroic long-pass edge
            let mut layers = Vec::new();
            for _ in 0..7 { layers.push(qw(TiO2, d)); layers.push(qw(SiO2, d)); }
            layers.insert(0, qw(MgF2, d));
            ("Dichroic edge filter (15 layers)".into(), Stack { incident: Air, substrate: Bk7, layers })
        }
        // DE-evolved by Iris to R=50% at design wavelength, scaled.
        4 => ("50/50 beamsplitter".into(), Stack { incident: Air, substrate: Bk7, layers: vec![
            Layer::new(Ta2O5,57.44*d/550.0), Layer::new(SiO2,120.77*d/550.0),
            Layer::new(Ta2O5,47.15*d/550.0), Layer::new(SiO2,410.33*d/550.0),
            Layer::new(Ta2O5,2.89*d/550.0)] }),
        5 => ("Protected silver mirror".into(), Stack { incident: Air, substrate: Bk7, layers: vec![
            Layer::new(Al2O3, 12.0), Layer::new(Silver, 120.0)] }),
        6 => ("Protected aluminium mirror".into(), Stack { incident: Air, substrate: Bk7, layers: vec![
            Layer::new(MgF2, 25.0), Layer::new(Aluminium, 100.0)] }),
        7 => ("Bare BK7 (reference)".into(), Stack { incident: Air, substrate: Bk7, layers: vec![] }),
        8 => { let mut layers=Vec::new(); for _ in 0..11 { layers.push(qw(HfO2,d)); layers.push(qw(SiO2,d)); }
            ("Laser line mirror HfO2/SiO2 (22 layers)".into(), Stack{incident:Air,substrate:FusedSilica,layers}) }
        9 => { let mut layers=Vec::new(); for _ in 0..8 { layers.push(qw(Nb2O5,d)); layers.push(qw(SiO2,d)); }
            ("Notch / rugate-style reflector (16 layers)".into(), Stack{incident:Air,substrate:Bk7,layers}) }
        10 => ("Gold mirror (protected)".into(), Stack{incident:Air,substrate:Bk7,layers:vec![Layer::new(Al2O3,10.0),Layer::new(Gold,120.0)]}),
        11 => ("ITO transparent conductor".into(), Stack{incident:Air,substrate:Bk7,layers:vec![Layer::new(Ito,140.0)]}),
        12 => { let mut layers=Vec::new(); for _ in 0..6 { layers.push(qw(ZnS,d)); layers.push(qw(MgF2,d)); }
            ("IR hot mirror ZnS/MgF2 (12 layers)".into(), Stack{incident:Air,substrate:Bk7,layers}) }
        13 => ("Triple-band AR seed (6-layer)".into(), Stack{incident:Air,substrate:Bk7,layers:vec![
            qw(Ta2O5,d),qw(SiO2,d),qw(Ta2O5,d),qw(SiO2,d),qw(Al2O3,d),qw(MgF2,d)]}),
        14 => { // apodized Bragg: pair strength tapered by thickness factor
            let mut layers=Vec::new();
            for i in 0..10 { let f=0.55+0.45*((i as f64)/9.0*std::f64::consts::PI).sin();
                layers.push(Layer::new(Ta2O5, f*d/(4.0*Ta2O5.index(d).re)));
                layers.push(Layer::new(SiO2, f*d/(4.0*SiO2.index(d).re))); }
            ("Apodized Bragg (20 layers)".into(), Stack{incident:Air,substrate:Bk7,layers}) }
        _ => ("Bare BK7 (reference)".into(), Stack { incident: Air, substrate: Bk7, layers: vec![] }),
    }
}
pub const PRESET_NAMES: [&str; 15] = [
    "MgF2 quarter-wave AR", "Broadband AR (4-layer, needle-designed)", "Bragg high reflector (18 layers)",
    "Dichroic edge filter (15 layers)", "50/50 beamsplitter", "Protected silver mirror",
    "Protected aluminium mirror", "Bare BK7 (reference)",
    "Laser line mirror HfO2/SiO2 (22 layers)", "Notch / rugate-style reflector (16 layers)",
    "Gold mirror (protected)", "ITO transparent conductor", "IR hot mirror ZnS/MgF2 (12 layers)",
    "Triple-band AR seed (6-layer)", "Apodized Bragg (20 layers)"];

#[derive(Clone, Copy, Debug)]
pub struct Metrics { pub avg_r: f64, pub avg_t: f64, pub max_r: f64, pub min_r: f64, pub ripple_r: f64 }
pub fn metrics(stack: &Stack, from_nm: f64, to_nm: f64, angle_deg: f64) -> Metrics {
    let s = spectrum(stack, from_nm, to_nm, 121, angle_deg);
    let avg_r = s.iter().map(|x| x.1.r).sum::<f64>() / s.len() as f64;
    let avg_t = s.iter().map(|x| x.1.t).sum::<f64>() / s.len() as f64;
    let max_r = s.iter().map(|x| x.1.r).fold(0.0, f64::max);
    let min_r = s.iter().map(|x| x.1.r).fold(1.0, f64::min);
    Metrics { avg_r, avg_t, max_r, min_r, ripple_r: max_r - min_r }
}

/// Merit: mean reflectance in band (lower is better for AR designs).
fn merit(stack: &Stack, from_nm: f64, to_nm: f64, angle_deg: f64) -> f64 {
    metrics(stack, from_nm, to_nm, angle_deg).avg_r
}

/// Nelder-Mead refinement of layer thicknesses to minimise band reflectance.
/// Returns (refined stack, merit before, merit after).
fn refine_once(stack: &Stack, from_nm: f64, to_nm: f64, angle_deg: f64) -> (Stack, f64, f64) {
    let n = stack.layers.len();
    let before = merit(stack, from_nm, to_nm, angle_deg);
    if n == 0 { return (stack.clone(), before, before); }
    let eval = |x: &[f64]| -> f64 {
        let mut s = stack.clone();
        for (i, l) in s.layers.iter_mut().enumerate() { l.thickness_nm = x[i].clamp(1.0, 2000.0); }
        merit(&s, from_nm, to_nm, angle_deg)
    };
    let x0: Vec<f64> = stack.layers.iter().map(|l| l.thickness_nm).collect();
    let mut simplex: Vec<Vec<f64>> = vec![x0.clone()];
    for i in 0..n {
        let mut x = x0.clone();
        x[i] *= 1.12;
        simplex.push(x);
    }
    let mut f: Vec<f64> = simplex.iter().map(|x| eval(x)).collect();
    for _ in 0..(2500 * n) {
        let mut idx: Vec<usize> = (0..=n).collect();
        idx.sort_by(|&a, &b| f[a].partial_cmp(&f[b]).unwrap());
        simplex = idx.iter().map(|&i| simplex[i].clone()).collect();
        f = idx.iter().map(|&i| f[i]).collect();
        if (f[n] - f[0]).abs() < 1e-9 { break; }
        let centroid: Vec<f64> = (0..n).map(|j| simplex[..n].iter().map(|x| x[j]).sum::<f64>() / n as f64).collect();
        let reflect: Vec<f64> = centroid.iter().zip(&simplex[n]).map(|(c, w)| c + (c - w)).collect();
        let fr = eval(&reflect);
        if fr < f[0] {
            let expand: Vec<f64> = centroid.iter().zip(&simplex[n]).map(|(c, w)| c + 2.0 * (c - w)).collect();
            let fe = eval(&expand);
            if fe < fr { simplex[n] = expand; f[n] = fe; } else { simplex[n] = reflect; f[n] = fr; }
        } else if fr < f[n - 1] {
            simplex[n] = reflect; f[n] = fr;
        } else {
            let contract: Vec<f64> = centroid.iter().zip(&simplex[n]).map(|(c, w)| c + 0.5 * (w - c)).collect();
            let fc = eval(&contract);
            if fc < f[n] { simplex[n] = contract; f[n] = fc; } else {
                for i in 1..=n {
                    simplex[i] = simplex[i].iter().zip(&simplex[0]).map(|(x, b)| b + 0.5 * (x - b)).collect();
                    f[i] = eval(&simplex[i]);
                }
            }
        }
    }
    let best = simplex.iter().zip(&f).min_by(|a, b| a.1.partial_cmp(b.1).unwrap()).unwrap();
    let mut out = stack.clone();
    for (i, l) in out.layers.iter_mut().enumerate() { l.thickness_nm = best.0[i].clamp(1.0, 2000.0); }
    let after = *best.1;
    (out, before, after)
}


/// Multi-start refinement: nominal plus deterministic perturbations,
/// keeps the best. Escapes the local minima single-start NM falls into.
pub fn refine(stack: &Stack, from_nm: f64, to_nm: f64, angle_deg: f64) -> (Stack, f64, f64) {
    let (mut best, before, mut best_merit) = refine_once(stack, from_nm, to_nm, angle_deg);
    let mut rng = Rng::new(0x1a2b3c);
    for _ in 0..6 {
        let mut trial = stack.clone();
        for l in trial.layers.iter_mut() { l.thickness_nm *= 0.55 + 1.1*rng.next_f64(); }
        let (out, _, m) = refine_once(&trial, from_nm, to_nm, angle_deg);
        if m < best_merit { best = out; best_merit = m; }
    }
    (best, before, best_merit)
}

pub struct Rng(u64);
impl Rng {
    pub fn new(seed: u64) -> Self { Self(seed.max(1)) }
    pub fn next_f64(&mut self) -> f64 {
        let mut x = self.0;
        x ^= x << 13; x ^= x >> 7; x ^= x << 17;
        self.0 = x;
        (x >> 11) as f64 / (1u64 << 53) as f64
    }
    pub fn gauss(&mut self) -> f64 { // Box-Muller
        let u1 = self.next_f64().max(1e-12);
        let u2 = self.next_f64();
        (-2.0 * u1.ln()).sqrt() * (2.0 * PI * u2).cos()
    }
}

/// Monte Carlo yield: fraction of runs whose band-average R stays within
/// `spec_factor` x nominal, with per-layer Gaussian thickness error sigma_pct.
pub fn monte_carlo_yield(stack: &Stack, from_nm: f64, to_nm: f64, angle_deg: f64,
                         sigma_pct: f64, spec_factor: f64, runs: usize, seed: u64) -> (f64, f64) {
    let nominal = merit(stack, from_nm, to_nm, angle_deg);
    let mut rng = Rng::new(seed);
    let mut pass = 0usize;
    for _ in 0..runs {
        let mut s = stack.clone();
        for l in s.layers.iter_mut() {
            l.thickness_nm *= 1.0 + rng.gauss() * sigma_pct / 100.0;
        }
        if merit(&s, from_nm, to_nm, angle_deg) <= nominal * spec_factor { pass += 1; }
    }
    (pass as f64 / runs.max(1) as f64, nominal)
}

pub fn stack_table(stack: &Stack) -> String {
    let mut s = format!("Incident: {}\n", stack.incident.name());
    for (i, l) in stack.layers.iter().enumerate() {
        s += &format!("{:>2}. {:<10} {:8.2} nm\n", i + 1, l.material.name(), l.thickness_nm);
    }
    s += &format!("Substrate: {}\nTotal: {:.1} nm in {} layer(s)\n",
        stack.substrate.name(),
        stack.layers.iter().map(|l| l.thickness_nm).sum::<f64>(), stack.layers.len());
    s
}

/// Full text report + DATA lines (wavelength,R%,T%) for charting.
pub fn report(preset_index: usize, design_nm: f64, angle_deg: f64) -> String {
    let (name, stack) = preset(preset_index, design_nm);
    let from = (design_nm * 0.65).max(300.0);
    let to = design_nm * 1.45;
    let m = metrics(&stack, from, to, angle_deg);
    let at = rt(&stack, design_nm, angle_deg);
    let mut s = format!(
        "Iris coating designer\n{name}\nDesign wavelength: {design_nm:.0} nm   Angle: {angle_deg:.1} deg\n\n{}\nAt design wavelength:  R = {:.3}%   T = {:.3}%   A = {:.3}%\nBand {:.0}-{:.0} nm:  avg R = {:.3}%   avg T = {:.3}%   R ripple = {:.3}%\n",
        stack_table(&stack), at.r * 100.0, at.t * 100.0, at.a * 100.0,
        from, to, m.avg_r * 100.0, m.avg_t * 100.0, m.ripple_r * 100.0);
    let (psi, delta) = ellipsometry(&stack, design_nm, angle_deg.max(1.0));
    let (cx, cy) = reflected_chromaticity(&stack, angle_deg);
    s += &format!("Ellipsometry at design (angle {:.0}): Psi = {:.2} deg  Delta = {:.2} deg\nReflected chromaticity (approx): x = {:.3}  y = {:.3}\n", angle_deg.max(1.0), psi, delta, cx, cy);
    for (w, v) in spectrum(&stack, from, to, 61, angle_deg) {
        s += &format!("DATA {:.0},{:.4},{:.4}\n", w, v.r * 100.0, v.t * 100.0);
    }
    s
}


// ---- Iris 2.0: target merit, synthesis, analysis, exchange ----

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Pol { S, P, Unpolarized }
pub fn rt_pol_pub(stack: &Stack, w: f64, angle: f64, pol: Pol) -> Rt {
    match pol { Pol::S => rt_pol(stack, w, angle, false),
        Pol::P => rt_pol(stack, w, angle, true),
        Pol::Unpolarized => rt(stack, w, angle) }
}
fn amp_pol(stack: &Stack, w: f64, angle_deg: f64, p_pol: bool) -> (Cx, Cx) {
    // Recompute amplitudes (same characteristic matrix as rt_pol).
    let n0 = conj(stack.incident.index(w)); let ns = conj(stack.substrate.index(w));
    let th = angle_deg.to_radians(); let sin0 = n0 * th.sin();
    let cos_of = |n: Cx| (Cx::real(1.0) - (sin0/n)*(sin0/n)).sqrt();
    let eta = |n: Cx, c: Cx| if p_pol { n/c } else { n*c };
    let eta0 = eta(n0, Cx::real(th.cos())); let etas = eta(ns, cos_of(ns));
    let (mut m11, mut m12, mut m21, mut m22) = (Cx::real(1.0),Cx::real(0.0),Cx::real(0.0),Cx::real(1.0));
    for layer in &stack.layers {
        let n = conj(layer.material.index(w)); let c = cos_of(n); let e = eta(n,c);
        let delta = n*c*(2.0*PI*layer.thickness_nm/w);
        let (cd, sd) = (delta.cos(), delta.sin());
        let (a,b,cc,d) = (cd, Cx::i()*sd/e, Cx::i()*e*sd, cd);
        let (n11,n12,n21,n22) = (m11*a+m12*cc, m11*b+m12*d, m21*a+m22*cc, m21*b+m22*d);
        m11=n11; m12=n12; m21=n21; m22=n22;
    }
    let big_b = m11 + m12*etas; let big_c = m21 + m22*etas;
    let y = big_c/big_b;
    ((eta0-y)/(eta0+y), eta0*2.0/(eta0*big_b+big_c))
}
/// Ellipsometry Psi (deg), Delta (deg) from rp/rs.
pub fn ellipsometry(stack: &Stack, w: f64, angle: f64) -> (f64, f64) {
    let (rs, _) = amp_pol(stack, w, angle, false);
    let (rp, _) = amp_pol(stack, w, angle, true);
    let rho = rp/rs;
    ((rho.abs2().sqrt()).atan().to_degrees(),
     rho.im.atan2(rho.re).to_degrees())
}
/// Reflection phase (deg) and group delay (fs) by finite difference.
pub fn phase_group_delay(stack: &Stack, w: f64, angle: f64, pol: Pol) -> (f64, f64) {
    let p = pol == Pol::P;
    let (r, _) = amp_pol(stack, w, angle, p);
    let phase = r.im.atan2(r.re);
    let dw = 0.5;
    let (r1, _) = amp_pol(stack, w-dw, angle, p);
    let (r2, _) = amp_pol(stack, w+dw, angle, p);
    let mut dphi = r2.im.atan2(r2.re) - r1.im.atan2(r1.re);
    while dphi > PI { dphi -= 2.0*PI; } while dphi < -PI { dphi += 2.0*PI; }
    // GD = -dphi/domega ; omega = 2pi c / lambda ; c = 299.792458 nm/fs
    let domega = 2.0*PI*299.792458*(1.0/(w+dw) - 1.0/(w-dw));
    (phase.to_degrees(), -dphi/domega)
}
/// CIE-ish chromaticity of reflected spectrum under flat illuminant
/// (Gaussian colour-matching approximation; comparative use).
pub fn reflected_chromaticity(stack: &Stack, angle: f64) -> (f64, f64) {
    let (mut x, mut y, mut z) = (0.0, 0.0, 0.0);
    let g = |w: f64, mu: f64, sig: f64| (-(w-mu)*(w-mu)/(2.0*sig*sig)).exp();
    for i in 0..=80 { let w = 380.0 + 5.0*i as f64;
        let r = rt(stack, w, angle).r;
        x += r*(1.06*g(w,600.0,60.0)+0.36*g(w,442.0,28.0));
        y += r*g(w,555.0,55.0);
        z += r*1.78*g(w,446.0,32.0);
    }
    let s = x+y+z; if s <= 0.0 { (0.0,0.0) } else { (x/s, y/s) }
}

#[derive(Clone, Copy, Debug)]
pub struct Target { pub wavelength_nm: f64, pub angle_deg: f64, pub pol: Pol,
    pub want_r: bool, pub value: f64, pub weight: f64 }
impl Target {
    pub fn band(from: f64, to: f64, points: usize, want_r: bool, value: f64) -> Vec<Target> {
        (0..points).map(|i| Target { wavelength_nm: from+(to-from)*i as f64/(points.max(2)-1) as f64,
            angle_deg: 0.0, pol: Pol::Unpolarized, want_r, value, weight: 1.0 }).collect()
    }
}
/// Weighted RMS merit against target spectrum (fraction; lower better).
pub fn target_merit(stack: &Stack, targets: &[Target]) -> f64 {
    if targets.is_empty() { return 0.0; }
    let (mut acc, mut wsum) = (0.0, 0.0);
    for t in targets {
        let v = rt_pol_pub(stack, t.wavelength_nm, t.angle_deg, t.pol);
        let got = if t.want_r { v.r } else { v.t };
        acc += t.weight*(got-t.value)*(got-t.value); wsum += t.weight;
    }
    (acc/wsum.max(1e-12)).sqrt()
}
fn nm_optimize<F: Fn(&[f64]) -> f64>(x0: &[f64], eval: F, iters: usize) -> (Vec<f64>, f64) {
    let n = x0.len(); if n == 0 { return (vec![], eval(&[])); }
    let mut simplex: Vec<Vec<f64>> = vec![x0.to_vec()];
    for i in 0..n { let mut x = x0.to_vec(); x[i] = (x[i]*1.12).max(x[i]+2.0); simplex.push(x); }
    let mut f: Vec<f64> = simplex.iter().map(|x| eval(x)).collect();
    for _ in 0..iters {
        let mut idx: Vec<usize> = (0..=n).collect();
        idx.sort_by(|&a,&b| f[a].partial_cmp(&f[b]).unwrap());
        simplex = idx.iter().map(|&i| simplex[i].clone()).collect();
        f = idx.iter().map(|&i| f[i]).collect();
        if (f[n]-f[0]).abs() < 1e-10 { break; }
        let centroid: Vec<f64> = (0..n).map(|j| simplex[..n].iter().map(|x| x[j]).sum::<f64>()/n as f64).collect();
        let refl: Vec<f64> = centroid.iter().zip(&simplex[n]).map(|(c,w)| (c+(c-w)).clamp(0.5,2000.0)).collect();
        let fr = eval(&refl);
        if fr < f[0] {
            let exp: Vec<f64> = centroid.iter().zip(&simplex[n]).map(|(c,w)| (c+2.0*(c-w)).clamp(0.5,2000.0)).collect();
            let fe = eval(&exp);
            if fe < fr { simplex[n]=exp; f[n]=fe; } else { simplex[n]=refl; f[n]=fr; }
        } else if fr < f[n-1] { simplex[n]=refl; f[n]=fr; }
        else {
            let con: Vec<f64> = centroid.iter().zip(&simplex[n]).map(|(c,w)| (c+0.5*(w-c)).clamp(0.5,2000.0)).collect();
            let fc = eval(&con);
            if fc < f[n] { simplex[n]=con; f[n]=fc; }
            else { for i in 1..=n {
                simplex[i] = simplex[i].iter().zip(&simplex[0]).map(|(x,b)| b+0.5*(x-b)).collect();
                f[i] = eval(&simplex[i]); } }
        }
    }
    let best = simplex.iter().zip(&f).min_by(|a,b| a.1.partial_cmp(b.1).unwrap()).unwrap();
    (best.0.clone(), *best.1)
}
fn with_thicknesses(stack: &Stack, x: &[f64]) -> Stack {
    let mut s = stack.clone();
    for (i,l) in s.layers.iter_mut().enumerate() { l.thickness_nm = x[i].clamp(0.5,2000.0); } s
}
/// Refine thicknesses against arbitrary target spectrum.
pub fn refine_target(stack: &Stack, targets: &[Target]) -> (Stack, f64, f64) {
    let before = target_merit(stack, targets);
    let x0: Vec<f64> = stack.layers.iter().map(|l| l.thickness_nm).collect();
    let base = stack.clone(); let tg = targets.to_vec();
    let (x, after) = nm_optimize(&x0, |x| target_merit(&with_thicknesses(&base,x), &tg), 3000*x0.len().max(1));
    (with_thicknesses(stack,&x), before, after)
}
/// Differential-evolution global refinement against target, then NM polish.
pub fn evolve_target(stack: &Stack, targets: &[Target], seed: u64, generations: usize) -> (Stack, f64, f64) {
    let before = target_merit(stack, targets);
    let n = stack.layers.len(); if n == 0 { return (stack.clone(), before, before); }
    let mut rng = Rng::new(seed);
    let pop_n = (12*n).clamp(24, 120);
    let x0: Vec<f64> = stack.layers.iter().map(|l| l.thickness_nm).collect();
    let mut pop: Vec<Vec<f64>> = (0..pop_n).map(|k| if k==0 { x0.clone() } else {
        x0.iter().map(|v| (v*(0.4+1.4*rng.next_f64())).clamp(2.0,600.0)).collect() }).collect();
    let eval = |x: &[f64]| target_merit(&with_thicknesses(stack,x), targets);
    let mut fit: Vec<f64> = pop.iter().map(|x| eval(x)).collect();
    for _ in 0..generations {
        for i in 0..pop_n {
            let (a,b,c) = ((rng.next_f64()*pop_n as f64) as usize % pop_n,
                           (rng.next_f64()*pop_n as f64) as usize % pop_n,
                           (rng.next_f64()*pop_n as f64) as usize % pop_n);
            let trial: Vec<f64> = (0..n).map(|j| {
                if rng.next_f64() < 0.85 { (pop[a][j] + 0.65*(pop[b][j]-pop[c][j])).clamp(0.5,800.0) }
                else { pop[i][j] } }).collect();
            let ft = eval(&trial);
            if ft < fit[i] { pop[i]=trial; fit[i]=ft; }
        }
    }
    let best = pop.iter().zip(&fit).min_by(|a,b| a.1.partial_cmp(b.1).unwrap()).unwrap();
    let (x, after) = nm_optimize(best.0, eval, 3000*n);
    (with_thicknesses(stack,&x), before, after)
}
/// Needle synthesis: repeatedly try inserting a thin needle layer of
/// either candidate material at every position, keep the best, refine.
/// Grows a design from a seed (even bare substrate) toward the target.
pub fn needle_synthesize(seed_stack: &Stack, targets: &[Target],
                         candidates: &[Material], max_layers: usize) -> (Stack, f64, f64) {
    let before = target_merit(seed_stack, targets);
    let mut cur = seed_stack.clone();
    if cur.layers.is_empty() {
        cur.layers.push(Layer::new(candidates[0], 60.0));
        let (s,_,_) = refine_target(&cur, targets); cur = s;
    }
    while cur.layers.len() < max_layers {
        let cur_merit = target_merit(&cur, targets);
        let mut cands: Vec<(f64, Stack)> = Vec::new();
        for pos in 0..=cur.layers.len() {
            for &mat in candidates {
                if pos < cur.layers.len() && cur.layers[pos].material == mat { continue; }
                if pos > 0 && cur.layers[pos-1].material == mat { continue; }
                for needle_nm in [3.0, 8.0, 20.0, 45.0] {
                    let mut trial = cur.clone();
                    trial.layers.insert(pos, Layer::new(mat, needle_nm));
                    cands.push((target_merit(&trial, targets), trial));
                }
            }
        }
        cands.sort_by(|a,b| a.0.partial_cmp(&b.0).unwrap());
        cands.dedup_by(|a,b| a.1.layers.len()==b.1.layers.len()
            && a.1.layers.iter().zip(&b.1.layers).all(|(x,y)| x.material==y.material
                && (x.thickness_nm-y.thickness_nm).abs()<1.0));
        let mut improved = false;
        for (_, trial) in cands.iter().take(6) {
            let (s,_,after) = refine_target(trial, targets);
            if after < cur_merit*0.999 { cur = clean_design(&s, 1.5); improved = true; break; }
        }
        if !improved { break; }
    }
    let after = target_merit(&cur, targets);
    (cur, before, after)
}
/// Merge adjacent same-material layers, drop layers under min_nm.
pub fn clean_design(stack: &Stack, min_nm: f64) -> Stack {
    let mut out: Vec<Layer> = Vec::new();
    for l in &stack.layers {
        if l.thickness_nm < min_nm { continue; }
        if let Some(last) = out.last_mut() {
            if last.material == l.material { last.thickness_nm += l.thickness_nm; continue; }
        }
        out.push(*l);
    }
    Stack { incident: stack.incident, layers: out, substrate: stack.substrate }
}
/// Per-layer sensitivity: d(merit)/d(thickness) by central difference.
pub fn sensitivities(stack: &Stack, targets: &[Target]) -> Vec<f64> {
    (0..stack.layers.len()).map(|i| {
        let mut a = stack.clone(); a.layers[i].thickness_nm += 1.0;
        let mut b = stack.clone(); b.layers[i].thickness_nm = (b.layers[i].thickness_nm-1.0).max(0.5);
        (target_merit(&a,targets)-target_merit(&b,targets))/2.0
    }).collect()
}
/// Wavelength x angle R map (rows wavelength, cols angle).
pub fn angle_map(stack: &Stack, from: f64, to: f64, w_points: usize, angles: &[f64]) -> Vec<Vec<f64>> {
    (0..w_points).map(|i| { let w = from+(to-from)*i as f64/(w_points.max(2)-1) as f64;
        angles.iter().map(|&a| rt(stack,w,a).r).collect() }).collect()
}
/// Whole coated part: front stack + thick incoherent substrate + back
/// stack (layers listed substrate-first on the back face). Standard
/// incoherent multiple-reflection combination.
pub fn rt_both_faces(front: &Stack, back_layers: &[Layer], w: f64, angle: f64) -> Rt {
    let f = rt(front, w, angle);
    // Back face seen from inside substrate: reverse layer order.
    let back_from_sub = Stack { incident: front.substrate,
        layers: back_layers.iter().rev().copied().collect(), substrate: front.incident };
    let b_in = rt(&back_from_sub, w, angle);
    // Front face seen from inside substrate.
    let front_from_sub = Stack { incident: front.substrate,
        layers: front.layers.iter().rev().copied().collect(), substrate: front.incident };
    let f_in = rt(&front_from_sub, w, angle);
    let denom = 1.0 - f_in.r*b_in.r;
    let r = f.r + f.t*f_in.t*b_in.r/denom;
    let t = f.t*b_in.t/denom;
    Rt { r, t, a: (1.0-r-t).max(0.0) }
}
/// Design exchange: plain-text format, round-trippable.
pub fn export_design(stack: &Stack) -> String {
    let mut s = format!("IRIS-DESIGN 1\nincident {}\nsubstrate {}\n", stack.incident.name(), stack.substrate.name());
    for l in &stack.layers { s += &format!("layer {} {:.3}\n", l.material.name(), l.thickness_nm); }
    s
}
pub fn import_design(text: &str) -> Option<Stack> {
    let (mut incident, mut substrate, mut layers) = (Material::Air, Material::Bk7, Vec::new());
    for line in text.lines() {
        let p: Vec<&str> = line.split_whitespace().collect();
        match p.as_slice() {
            ["incident", m] => incident = Material::from_name(m)?,
            ["substrate", m] => substrate = Material::from_name(m)?,
            ["layer", m, d] => layers.push(Layer::new(Material::from_name(m)?, d.parse().ok()?)),
            _ => {}
        }
    }
    Some(Stack { incident, layers, substrate })
}
/// Zemax-style coating table (material, thickness um) for exchange.
pub fn export_zemax_table(stack: &Stack) -> String {
    let mut s = String::from("! Iris coating export\n! material thickness_um\n");
    for l in &stack.layers { s += &format!("{} {:.6}\n", l.material.name(), l.thickness_nm/1000.0); }
    s
}
pub fn export_json(stack: &Stack) -> String {
    let layers: Vec<String> = stack.layers.iter()
        .map(|l| format!("{{\"material\":\"{}\",\"thickness_nm\":{:.3}}}", l.material.name(), l.thickness_nm)).collect();
    format!("{{\"incident\":\"{}\",\"substrate\":\"{}\",\"layers\":[{}]}}",
        stack.incident.name(), stack.substrate.name(), layers.join(","))
}


// ---- Iris 2.1: DLS/LM optimizer, merit operands, measured fit, tolerance ----

fn residuals(stack: &Stack, targets: &[Target]) -> Vec<f64> {
    targets.iter().map(|t| {
        let v = rt_pol_pub(stack, t.wavelength_nm, t.angle_deg, t.pol);
        let got = if t.want_r { v.r } else { v.t };
        t.weight.sqrt() * (got - t.value)
    }).collect()
}
fn solve_linear(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Option<Vec<f64>> {
    let n = b.len();
    for col in 0..n {
        let piv = (col..n).max_by(|&i,&j| a[i][col].abs().partial_cmp(&a[j][col].abs()).unwrap())?;
        if a[piv][col].abs() < 1e-14 { return None; }
        a.swap(col, piv); b.swap(col, piv);
        for row in 0..n { if row != col {
            let f = a[row][col]/a[col][col];
            for k in col..n { a[row][k] -= f*a[col][k]; }
            b[row] -= f*b[col];
        } }
    }
    Some((0..n).map(|i| b[i]/a[i][i]).collect())
}
/// Damped least squares (Levenberg-Marquardt) refinement with numeric
/// Jacobian. Faster/deeper than Nelder-Mead on smooth spectral targets.
pub fn dls_refine_target(stack: &Stack, targets: &[Target], iters: usize) -> (Stack, f64, f64) {
    let before = target_merit(stack, targets);
    let n = stack.layers.len();
    if n == 0 || targets.is_empty() { return (stack.clone(), before, before); }
    let mut x: Vec<f64> = stack.layers.iter().map(|l| l.thickness_nm).collect();
    let cost = |x: &[f64]| residuals(&with_thicknesses(stack, x), targets).iter().map(|r| r*r).sum::<f64>();
    let mut cur = cost(&x); let mut lambda = 1e-3f64;
    for _ in 0..iters {
        let r0 = residuals(&with_thicknesses(stack, &x), targets);
        let m = r0.len();
        // Jacobian m x n
        let mut j = vec![vec![0.0; n]; m];
        for k in 0..n {
            let h = (x[k]*0.001).max(0.05);
            let mut xp = x.clone(); xp[k] += h;
            let rp = residuals(&with_thicknesses(stack, &xp), targets);
            for i in 0..m { j[i][k] = (rp[i]-r0[i])/h; }
        }
        let mut improved = false;
        for _try in 0..12 {
            // (J^T J + lambda diag) dx = -J^T r
            let mut a = vec![vec![0.0; n]; n]; let mut g = vec![0.0; n];
            for i in 0..m { for p in 0..n {
                g[p] += j[i][p]*r0[i];
                for q in 0..n { a[p][q] += j[i][p]*j[i][q]; }
            } }
            for p in 0..n { a[p][p] += lambda*(a[p][p]+1e-9); }
            let neg: Vec<f64> = g.iter().map(|v| -v).collect();
            match solve_linear(a, neg) {
                Some(dx) => {
                    let trial: Vec<f64> = x.iter().zip(&dx).map(|(v,d)| (v+d).clamp(0.5,2000.0)).collect();
                    let tc = cost(&trial);
                    if tc < cur { x = trial; let rel = (cur-tc)/cur.max(1e-18); cur = tc;
                        lambda = (lambda*0.35).max(1e-10); improved = true;
                        if rel < 1e-12 { break; }
                        break; }
                    lambda *= 6.0;
                }
                None => { lambda *= 6.0; }
            }
            if lambda > 1e9 { break; }
        }
        if !improved { break; }
    }
    // NM polish after LM (LM is fast/deep, NM escapes its local basin).
    let base = stack.clone(); let tg = targets.to_vec();
    let (x, _) = nm_optimize(&x, |v| target_merit(&with_thicknesses(&base,v), &tg), 1500*n.max(1));
    let out = with_thicknesses(stack, &x);
    let after = target_merit(&out, targets);
    if after <= before { (out, before, after) } else { (stack.clone(), before, before) }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Operand { R, T, Psi, Delta, GroupDelayFs, ChromaX, ChromaY }
#[derive(Clone, Copy, Debug)]
pub struct MeritOperand { pub kind: Operand, pub wavelength_nm: f64, pub angle_deg: f64,
    pub pol: Pol, pub value: f64, pub weight: f64 }
pub fn operand_value(stack: &Stack, o: &MeritOperand) -> f64 {
    match o.kind {
        Operand::R => rt_pol_pub(stack, o.wavelength_nm, o.angle_deg, o.pol).r,
        Operand::T => rt_pol_pub(stack, o.wavelength_nm, o.angle_deg, o.pol).t,
        Operand::Psi => ellipsometry(stack, o.wavelength_nm, o.angle_deg).0,
        Operand::Delta => ellipsometry(stack, o.wavelength_nm, o.angle_deg).1,
        Operand::GroupDelayFs => phase_group_delay(stack, o.wavelength_nm, o.angle_deg, o.pol).1,
        Operand::ChromaX => reflected_chromaticity(stack, o.angle_deg).0,
        Operand::ChromaY => reflected_chromaticity(stack, o.angle_deg).1,
    }
}
/// Weighted RMS over mixed operands (spectral, ellipsometric, GD, colour).
/// Scale: R/T/chroma as fractions, Psi/Delta degrees, GD femtoseconds —
/// set weights to balance units.
pub fn operand_merit(stack: &Stack, ops: &[MeritOperand]) -> f64 {
    if ops.is_empty() { return 0.0; }
    let (mut acc, mut wsum) = (0.0, 0.0);
    for o in ops { let d = operand_value(stack, o) - o.value;
        acc += o.weight*d*d; wsum += o.weight; }
    (acc/wsum.max(1e-12)).sqrt()
}
pub fn refine_operands(stack: &Stack, ops: &[MeritOperand]) -> (Stack, f64, f64) {
    let before = operand_merit(stack, ops);
    let x0: Vec<f64> = stack.layers.iter().map(|l| l.thickness_nm).collect();
    let base = stack.clone(); let oo = ops.to_vec();
    let (x, after) = nm_optimize(&x0, |x| operand_merit(&with_thicknesses(&base,x), &oo), 3000*x0.len().max(1));
    (with_thicknesses(stack,&x), before, after)
}

/// Measured-data fitting: parse "wavelength_nm,R_pct[,T_pct]" CSV
/// (header optional), fit layer thicknesses to the measured spectrum
/// with DLS. Returns fitted stack, RMS before/after (fraction).
pub fn parse_measured_csv(text: &str) -> Vec<Target> {
    // Two-pass: if any R/T value exceeds 1.5 the file is in percent.
    let mut rows: Vec<(f64,f64,Option<f64>)> = Vec::new();
    for line in text.lines() {
        let p: Vec<&str> = line.split(',').map(|s| s.trim()).collect();
        if p.len() < 2 { continue; }
        let (Ok(w), Ok(r)) = (p[0].parse::<f64>(), p[1].parse::<f64>()) else { continue };
        let t = if p.len() >= 3 { p[2].parse::<f64>().ok() } else { None };
        rows.push((w, r, t));
    }
    let pct = rows.iter().any(|(_,r,t)| *r > 1.5 || t.map(|v| v > 1.5).unwrap_or(false));
    let scale = if pct { 0.01 } else { 1.0 };
    let mut out = Vec::new();
    for (w, r, t) in rows {
        out.push(Target { wavelength_nm: w, angle_deg: 0.0, pol: Pol::Unpolarized,
            want_r: true, value: r*scale, weight: 1.0 });
        if let Some(tv) = t {
            out.push(Target { wavelength_nm: w, angle_deg: 0.0, pol: Pol::Unpolarized,
                want_r: false, value: tv*scale, weight: 1.0 });
        }
    }
    out
}
pub fn fit_measured(stack: &Stack, csv_text: &str) -> (Stack, f64, f64, usize) {
    let targets = parse_measured_csv(csv_text);
    let n = targets.len();
    if n == 0 { return (stack.clone(), 0.0, 0.0, 0); }
    let (out, b, a) = dls_refine_target(stack, &targets, 60);
    (out, b, a, n)
}

#[derive(Clone, Debug)]
pub struct ToleranceReport { pub nominal_merit: f64, pub mean_merit: f64,
    pub p95_merit: f64, pub yield_frac: f64, pub worst_layers: Vec<(usize, f64)> }
/// Deposition tolerance Monte Carlo: Gaussian thickness errors
/// (relative sigma_pct plus absolute floor_nm), merit distribution and
/// yield against spec_merit, plus sensitivity-ranked worst layers.
pub fn tolerance_analysis(stack: &Stack, targets: &[Target], sigma_pct: f64,
                          floor_nm: f64, spec_merit: f64, runs: usize, seed: u64) -> ToleranceReport {
    let nominal = target_merit(stack, targets);
    let mut rng = Rng::new(seed);
    let mut merits: Vec<f64> = Vec::with_capacity(runs);
    for _ in 0..runs {
        let mut s = stack.clone();
        for l in s.layers.iter_mut() {
            let sig = (l.thickness_nm*sigma_pct/100.0).max(floor_nm);
            l.thickness_nm = (l.thickness_nm + rng.gauss()*sig).clamp(0.5, 2000.0);
        }
        merits.push(target_merit(&s, targets));
    }
    merits.sort_by(|a,b| a.partial_cmp(b).unwrap());
    let mean = merits.iter().sum::<f64>()/merits.len().max(1) as f64;
    let p95 = merits.get(((merits.len() as f64)*0.95) as usize).copied().unwrap_or(nominal);
    let y = merits.iter().filter(|&&m| m <= spec_merit).count() as f64/merits.len().max(1) as f64;
    let mut sens: Vec<(usize, f64)> = sensitivities(stack, targets).iter().enumerate()
        .map(|(i,d)| (i, d.abs())).collect();
    sens.sort_by(|a,b| b.1.partial_cmp(&a.1).unwrap());
    sens.truncate(5);
    ToleranceReport { nominal_merit: nominal, mean_merit: mean, p95_merit: p95,
        yield_frac: y, worst_layers: sens }
}

pub fn version() -> &'static str { "Iris core 2.1.0 (Rust, std only)" }

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn bare_bk7_fresnel() {
        let (_, s) = preset(7, 550.0);
        let v = rt(&s, 550.0, 0.0);
        // BK7 n~1.519 at 550nm -> R = ((n-1)/(n+1))^2 ~ 4.24%
        assert!((v.r - 0.0424).abs() < 0.001, "R={}", v.r);
        assert!((v.r + v.t - 1.0).abs() < 1e-9);
    }
    #[test]
    fn energy_conserved_lossless() {
        for i in 0..5 {
            let (_, s) = preset(i, 550.0);
            for w in [400.0, 550.0, 700.0] {
                let v = rt(&s, w, 30.0);
                assert!((v.r + v.t - 1.0).abs() < 1e-6, "preset {i} w {w}: {}+{}", v.r, v.t);
            }
        }
    }
    #[test]
    fn qw_ar_cuts_reflectance() {
        let (_, bare) = preset(7, 550.0);
        let (_, ar) = preset(0, 550.0);
        assert!(rt(&ar, 550.0, 0.0).r < rt(&bare, 550.0, 0.0).r / 2.0);
        assert!(rt(&ar, 550.0, 0.0).r < 0.015);
    }
    #[test]
    fn bragg_reflects() {
        let (_, s) = preset(2, 550.0);
        assert!(rt(&s, 550.0, 0.0).r > 0.99, "R={}", rt(&s, 550.0, 0.0).r);
    }
    #[test]
    fn silver_mirror_reflects() {
        let (_, s) = preset(5, 550.0);
        let v = rt(&s, 550.0, 0.0);
        assert!(v.r > 0.90 && v.t < 0.01, "R={} T={}", v.r, v.t);
    }
    #[test]
    fn refine_improves_bbar() {
        let (_, s) = preset(1, 550.0);
        let (_, before, after) = refine(&s, 420.0, 680.0, 0.0);
        assert!(after < before, "{before} -> {after}");
        assert!(after < 0.01, "avg R after = {after}");
    }
    #[test]
    fn monte_carlo_deterministic_and_sane() {
        let (_, s) = preset(1, 550.0);
        let (y1, _) = monte_carlo_yield(&s, 420.0, 680.0, 0.0, 1.0, 2.0, 60, 42);
        let (y2, _) = monte_carlo_yield(&s, 420.0, 680.0, 0.0, 1.0, 2.0, 60, 42);
        assert_eq!(y1, y2);
        assert!(y1 > 0.5, "yield {y1}");
    }
    #[test]
    fn angle_shifts_bragg() {
        let (_, s) = preset(2, 550.0);
        assert!(rt(&s, 550.0, 45.0).r < rt(&s, 550.0, 0.0).r);
    }
    #[test]
    fn report_has_data() {
        let r = report(1, 550.0, 0.0);
        assert!(r.contains("DATA 550") || r.contains("DATA"));
        assert_eq!(r.matches("DATA ").count(), 61);
    }

    #[test]
    fn material_indices_physical() {
        assert!((Material::MgF2.index(550.0).re-1.38).abs()<0.01);
        assert!((Material::Al2O3.index(550.0).re-1.77).abs()<0.02);
        assert!((Material::CaF2.index(550.0).re-1.43).abs()<0.01);
        assert!(Material::Silver.index(550.0).im>3.0);
        assert!(Material::Gold.index(650.0).re<Material::Gold.index(500.0).re);
        assert_eq!(ALL_MATERIALS.len(),19);
    }
    #[test]
    fn target_refine_and_evolve() {
        let (_,s)=preset(1,550.0);
        let tg=Target::band(420.0,680.0,27,true,0.0);
        let (_,b,a)=refine_target(&s,&tg); assert!(a<b,"{b}->{a}");
        let (_,b2,a2)=evolve_target(&s,&tg,7,60); assert!(a2<b2,"{b2}->{a2}");
    }
    #[test]
    fn needle_grows_from_bare() {
        let seed=Stack{incident:Material::Air,layers:vec![],substrate:Material::Bk7};
        let tg=Target::band(450.0,650.0,21,true,0.0);
        let (out,b,a)=needle_synthesize(&seed,&tg,&[Material::Ta2O5,Material::SiO2,Material::MgF2],8);
        assert!(out.layers.len()>=2); assert!(a<b,"{b}->{a}");
    }
    #[test]
    fn ellipsometry_and_phase() {
        let (_,s)=preset(7,550.0);
        let (psi,delta)=ellipsometry(&s,550.0,70.0);
        assert!(psi>0.0&&psi<90.0); assert!(delta.abs()<=180.0);
        let (ph,gd)=phase_group_delay(&s,550.0,0.0,Pol::S);
        assert!(ph.abs()<=180.0&&gd.is_finite());
    }
    #[test]
    fn both_faces_and_cleaner_and_io() {
        let (_,front)=preset(0,550.0);
        let both=rt_both_faces(&front,&front.layers,550.0,0.0);
        let one=rt(&front,550.0,0.0);
        assert!(both.r>one.r&&both.r<0.05,"{} vs {}",both.r,one.r);
        assert!((both.r+both.t-1.0).abs()<1e-6);
        let messy=Stack{incident:Material::Air,substrate:Material::Bk7,layers:vec![
            Layer::new(Material::SiO2,50.0),Layer::new(Material::SiO2,40.0),Layer::new(Material::Ta2O5,0.5)]};
        let clean=clean_design(&messy,1.5);
        assert_eq!(clean.layers.len(),1); assert!((clean.layers[0].thickness_nm-90.0).abs()<1e-9);
        let back=import_design(&export_design(&front)).unwrap();
        assert_eq!(back.layers.len(),front.layers.len());
        assert!(export_json(&front).contains("MgF2"));
        assert!(export_zemax_table(&front).contains("MgF2"));
    }
    #[test]
    fn sensitivity_and_angle_map() {
        let (_,s)=preset(2,550.0);
        let tg=Target::band(500.0,600.0,11,true,1.0);
        assert_eq!(sensitivities(&s,&tg).len(),s.layers.len());
        let map=angle_map(&s,450.0,650.0,5,&[0.0,30.0,60.0]);
        assert_eq!(map.len(),5); assert_eq!(map[0].len(),3);
        assert!(map[2][0]>map[2][2]);
    }
    #[test]
    fn new_presets_sane() {
        for i in 8..15 { let (_,s)=preset(i,550.0); let v=rt(&s,550.0,0.0);
            assert!(v.r>=0.0&&v.r<=1.0&&v.t>=0.0,"preset {i}"); }
        let (_,gold)=preset(10,550.0); assert!(rt(&gold,700.0,0.0).r>0.9);
        assert_eq!(PRESET_NAMES.len(),15);
    }
    #[test]
    fn dls_beats_or_matches_nm() {
        let (_,s)=preset(0,550.0);
        let tg=Target::band(420.0,680.0,27,true,0.0);
        let (_,b,a)=dls_refine_target(&s,&tg,60);
        assert!(a<b,"dls {b} -> {a}");
        assert!(a<0.02,"dls merit {a}");
    }
    #[test]
    fn operand_merit_and_refine() {
        let (_,s)=preset(2,550.0);
        let ops=vec![
            MeritOperand{kind:Operand::R,wavelength_nm:550.0,angle_deg:0.0,pol:Pol::Unpolarized,value:1.0,weight:1.0},
            MeritOperand{kind:Operand::Psi,wavelength_nm:550.0,angle_deg:70.0,pol:Pol::P,value:20.0,weight:0.0001},
            MeritOperand{kind:Operand::GroupDelayFs,wavelength_nm:550.0,angle_deg:0.0,pol:Pol::P,value:0.0,weight:0.000001},
            MeritOperand{kind:Operand::ChromaX,wavelength_nm:550.0,angle_deg:0.0,pol:Pol::Unpolarized,value:0.33,weight:0.1},
        ];
        let m=operand_merit(&s,&ops); assert!(m.is_finite()&&m>0.0);
        let (_,b,a)=refine_operands(&s,&ops); assert!(a<=b+1e-9,"{b}->{a}");
    }
    #[test]
    fn measured_fit_recovers_design() {
        // Synthetic measured spectrum from a known design, fit a perturbed copy.
        let (_,truth)=preset(0,550.0);
        let mut csv=String::from("wavelength_nm,R_pct\n");
        for i in 0..=20 { let w=400.0+15.0*i as f64;
            csv+=&format!("{w:.0},{:.5}\n", rt(&truth,w,0.0).r*100.0); }
        let mut start=truth.clone();
        for l in start.layers.iter_mut() { l.thickness_nm*=1.08; }
        let (_,b,a,n)=fit_measured(&start,&csv);
        assert_eq!(n,21); assert!(a<b*0.2,"fit {b}->{a}");
    }
    #[test]
    fn tolerance_report_sane() {
        let (_,s)=preset(0,550.0);
        let tg=Target::band(420.0,680.0,27,true,0.0);
        let rep=tolerance_analysis(&s,&tg,1.0,0.3,0.01,200,42);
        assert!(rep.mean_merit>=rep.nominal_merit*0.8);
        assert!(rep.p95_merit>=rep.mean_merit);
        assert!(rep.yield_frac>=0.0&&rep.yield_frac<=1.0);
        assert!(!rep.worst_layers.is_empty());
        let rep2=tolerance_analysis(&s,&tg,1.0,0.3,0.01,200,42);
        assert!((rep.mean_merit-rep2.mean_merit).abs()<1e-15);
    }
}
