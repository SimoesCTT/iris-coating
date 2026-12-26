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
pub enum Material { Air, Bk7, FusedSilica, MgF2, SiO2, Al2O3, Ta2O5, TiO2, ZnS, Silicon, Silver, Aluminium }
impl Material {
    pub fn name(self) -> &'static str {
        match self { Material::Air => "Air", Material::Bk7 => "BK7", Material::FusedSilica => "Fused silica",
            Material::MgF2 => "MgF2", Material::SiO2 => "SiO2", Material::Al2O3 => "Al2O3",
            Material::Ta2O5 => "Ta2O5", Material::TiO2 => "TiO2", Material::ZnS => "ZnS",
            Material::Silicon => "Silicon", Material::Silver => "Silver", Material::Aluminium => "Aluminium" }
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
            Material::MgF2 => cauchy(1.369, 0.0035),
            Material::SiO2 => cauchy(1.444, 0.0035),
            Material::Al2O3 => cauchy(1.740, 0.008),
            Material::Ta2O5 => cauchy(2.080, 0.020),
            Material::TiO2 => cauchy(2.280, 0.045),
            Material::ZnS => cauchy(2.300, 0.040),
            Material::Silicon => Cx::new(3.45 + 0.10 / l2, if wavelength_nm < 500.0 { 0.08 } else { 0.001 }),
            Material::Silver => Cx::new(0.13, 3.9 - 0.4 / l),
            Material::Aluminium => Cx::new(0.90, 6.0),
        }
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

fn rt_pol(stack: &Stack, wavelength_nm: f64, angle_deg: f64, p_pol: bool) -> Rt {
    let n0 = stack.incident.index(wavelength_nm);
    let ns = stack.substrate.index(wavelength_nm);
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
        let n = layer.material.index(wavelength_nm);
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
        1 => ("Broadband AR (4-layer)".into(), Stack { incident: Air, substrate: Bk7, layers: vec![
            Layer::new(MgF2, 0.232 * d / MgF2.index(d).re),
            Layer::new(TiO2, 0.468 * d / TiO2.index(d).re),
            Layer::new(SiO2, 0.55 * d / SiO2.index(d).re),
            Layer::new(TiO2, 0.037 * d / TiO2.index(d).re)] }),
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
        4 => ("50/50 beamsplitter".into(), Stack { incident: Air, substrate: Bk7, layers: vec![
            qw(Ta2O5, d), qw(SiO2, d), qw(Ta2O5, d), qw(SiO2, d), qw(Ta2O5, d)] }),
        5 => ("Protected silver mirror".into(), Stack { incident: Air, substrate: Bk7, layers: vec![
            Layer::new(Al2O3, 12.0), Layer::new(Silver, 120.0)] }),
        6 => ("Protected aluminium mirror".into(), Stack { incident: Air, substrate: Bk7, layers: vec![
            Layer::new(MgF2, 25.0), Layer::new(Aluminium, 100.0)] }),
        _ => ("Bare BK7 (reference)".into(), Stack { incident: Air, substrate: Bk7, layers: vec![] }),
    }
}
pub const PRESET_NAMES: [&str; 8] = [
    "MgF2 quarter-wave AR", "Broadband AR (4-layer)", "Bragg high reflector (18 layers)",
    "Dichroic edge filter (15 layers)", "50/50 beamsplitter", "Protected silver mirror",
    "Protected aluminium mirror", "Bare BK7 (reference)"];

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
pub fn refine(stack: &Stack, from_nm: f64, to_nm: f64, angle_deg: f64) -> (Stack, f64, f64) {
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
    for (w, v) in spectrum(&stack, from, to, 61, angle_deg) {
        s += &format!("DATA {:.0},{:.4},{:.4}\n", w, v.r * 100.0, v.t * 100.0);
    }
    s
}

pub fn version() -> &'static str { "Iris core 1.0.0 (Rust, std only)" }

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
}
