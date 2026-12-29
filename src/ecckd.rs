//! Fast gas optics: the ECMWF correlated k-distribution (ecCKD, Hogan & Matricardi 2022, doi:10.1029/2022MS003033), a port of
//! `calc_optical_depth_ckd_model` in `radiation_ecckd.F90` of ecRad (Apache-2.0).
//!
//! 32 g-points for solar and 32 for thermal radiation. The optical depth of a gas is its amount times a molar absorption
//! coefficient, linear in ln p and T, and for water vapour in the logarithm of its mole fraction.

use crate::gas_optics::GRAVITY;
use crate::simd::dispatch;
use crate::tables::Tables;

const M_AIR: f64 = 28.970e-3;

#[derive(Clone, Copy, PartialEq)]
enum Dependence {
    /// Background gases with fixed amounts.
    Fixed,
    Linear,
    /// Linear in the difference from a reference amount, already part of the background.
    Relative(f64),
    /// Table in ln(mole fraction): first value, step, count.
    Table(f64, f64, usize),
}

struct Gas {
    name: String,
    dependence: Dependence,
    k: Vec<f64>, // [mole fraction][T][p][g], m2 mol-1
}

/// A k-distribution with its source function and its relation to the spectrum.
pub struct EcCkd {
    pub ng: usize,
    np: usize,
    nt: usize,
    log_p: (f64, f64),
    t_first: Vec<f64>,
    dt: f64,
    gases: Vec<Gas>,
    rayleigh: Vec<f64>,
    /// Solar irradiance per g-point at 1 AU, W m-2; empty for thermal radiation.
    pub solar: Vec<f64>,
    planck: Vec<f64>, // [T][g], W m-2
    planck_t: (f64, f64, usize),
    /// Share of the RRTMGP bands in each g-point, `[g * bands + band]`.
    pub band_share: Vec<f64>,
    /// Share of each g-point beyond 0.7 µm, in 0.4-0.7 µm and below 0.4 µm.
    pub nir: Vec<f64>,
    pub par: Vec<f64>,
    pub uv: Vec<f64>,
}

#[inline(always)]
fn add_body(out: &mut [f64], k: [&[f64]; 4], w: [f64; 4]) {
    let n = out.len();
    let [a, b, c, d] = k.map(|s| &s[..n]);
    for i in 0..n {
        out[i] += w[0] * a[i] + w[1] * b[i] + w[2] * c[i] + w[3] * d[i];
    }
}
dispatch! { fn add(out: &mut [f64], k: [&[f64]; 4], w: [f64; 4]) = add_body; }

/// Cell and fraction of a point on a regular axis, held inside it.
fn locate(x: f64, n: usize) -> (usize, f64) {
    let x = x.clamp(0.0, n as f64 - 1.0001);
    (x as usize, x - x.floor())
}

impl EcCkd {
    pub fn shortwave() -> Self {
        Self::from_bytes(include_bytes!("../data/ecckd-sw-32.bin")).expect("embedded coefficients")
    }

    pub fn longwave() -> Self {
        Self::from_bytes(include_bytes!("../data/ecckd-lw-32.bin")).expect("embedded coefficients")
    }

    pub fn from_bytes(bytes: &[u8]) -> Result<Self, String> {
        let t = Tables::parse(bytes)?;
        let (p, temp) = (t.f64("pressure")?, t.f64("temperature")?);
        let (nt, np) = (t.dims("temperature")?[0], p.len());
        let (code, reference, x) = (t.i32("dependence")?, t.f64("reference")?, t.f64("h2o_mole_fraction")?);
        let mut gases = vec![];
        for (i, name) in t.text("gases")?.into_iter().enumerate() {
            let dependence = match code[i] {
                0 => Dependence::Fixed,
                1 => Dependence::Linear,
                2 => Dependence::Table(x[0].ln(), (x[1] / x[0]).ln(), x.len()),
                3 => Dependence::Relative(reference[i]),
                c => return Err(format!("unknown concentration dependence {c}")),
            };
            gases.push(Gas { k: t.f64(&format!("k_{name}"))?, name, dependence });
        }
        let ng = *t.dims("k_composite")?.last().unwrap();
        let or_none = |n: &str| t.f64(n).unwrap_or_default();
        let pt = or_none("planck_t");
        Ok(Self {
            ng, np, nt,
            log_p: (p[0].ln(), (p[1] / p[0]).ln()),
            t_first: temp[..np].to_vec(),
            dt: temp[np] - temp[0],
            gases,
            rayleigh: or_none("rayleigh"),
            solar: or_none("solar"),
            planck: or_none("planck"),
            planck_t: if pt.is_empty() { (0.0, 1.0, 0) } else { (pt[0], pt[1] - pt[0], pt.len()) },
            band_share: t.f64("band_share")?,
            nir: or_none("nir"),
            par: or_none("par"),
            uv: or_none("uv"),
        })
    }

    pub fn gas_names(&self) -> impl Iterator<Item = &str> {
        self.gases.iter().map(|g| g.name.as_str())
    }

    /// Absorption and Rayleigh optical depth, `[layer * ng + g]`, top first. `vmr(gas, layer)` is relative to dry air.
    pub fn optical_depth(&self, p_lev: &[f64], p_lay: &[f64], t_lay: &[f64], h2o: &[f64], vmr: impl Fn(&str, usize) -> f64, absorption: &mut Vec<f64>, rayleigh: &mut Vec<f64>) {
        let (ng, nlay) = (self.ng, t_lay.len());
        absorption.clear();
        absorption.resize(nlay * ng, 0.0);
        rayleigh.clear();
        for l in 0..nlay {
            let (ip, fp) = locate((p_lay[l].ln() - self.log_p.0) / self.log_p.1, self.np);
            let first = (1.0 - fp) * self.t_first[ip] + fp * self.t_first[ip + 1];
            let (it, ft) = locate((t_lay[l] - first) / self.dt, self.nt);
            let moles = (p_lev[l + 1] - p_lev[l]) / (GRAVITY * M_AIR);
            let w = [(1.0 - ft) * (1.0 - fp), (1.0 - ft) * fp, ft * (1.0 - fp), ft * fp];
            // Mole fractions in the tables are relative to moist air.
            let moist = 1.0 / (1.0 + h2o[l]);
            let out = &mut absorption[l * ng..(l + 1) * ng];
            let mut apply = |k: &[f64], x: usize, a: f64| {
                let at = |t: usize, p: usize| &k[(((x * self.nt + t) * self.np + p) * ng)..][..ng];
                add(out, [at(it, ip), at(it, ip + 1), at(it + 1, ip), at(it + 1, ip + 1)], w.map(|w| w * a));
            };
            for g in &self.gases {
                match g.dependence {
                    Dependence::Fixed => apply(&g.k, 0, moles),
                    Dependence::Linear => apply(&g.k, 0, moles * vmr(&g.name, l) * moist),
                    Dependence::Relative(r) => apply(&g.k, 0, moles * (vmr(&g.name, l) * moist - r)),
                    Dependence::Table(x0, dx, n) => {
                        let x = vmr(&g.name, l) * moist;
                        let (i, f) = locate((x.max(x0.exp()).ln() - x0) / dx, n);
                        apply(&g.k, i, moles * x * (1.0 - f));
                        apply(&g.k, i + 1, moles * x * f);
                    }
                }
            }
            for a in out.iter_mut() {
                *a = a.max(0.0);
            }
            rayleigh.extend(self.rayleigh.iter().map(|k| k * moles));
        }
    }

    /// Emission of a black body per g-point, W m-2 (hemispheric).
    pub fn planck(&self, t: f64, out: &mut [f64]) {
        let (t0, d, n) = self.planck_t;
        let (i, f) = locate((t - t0) / d, n);
        for (g, o) in out.iter_mut().enumerate() {
            let (a, b) = (self.planck[i * self.ng + g], self.planck[(i + 1) * self.ng + g]);
            *o = a + f * (b - a);
        }
    }
}
