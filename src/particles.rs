//! Cloud and aerosol optical properties.
//!
//! Lookup tables and their interpolation are ports of `mo_cloud_optics_rrtmgp_kernels.F90`
//! and `mo_aerosol_optics_rrtmgp_merra.F90` of RTE+RRTMGP (BSD-3-Clause). Ice tables: Yang et al.
//! (2013) / Fu habits with three surface roughnesses; aerosol tables: MERRA-2/GOCART.

use crate::gas_optics::{GasOptics, N_BAND, N_BAND_LW};
use crate::tables::Tables;

/// Extinction optical depth, scattering optical depth and scattering × asymmetry.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Optics {
    pub t: f64,
    pub ts: f64,
    pub tsg: f64,
}

impl Optics {
    /// Delta scaling with forward fraction f = g² (Joseph et al. 1976).
    pub fn delta_scaled(self) -> Self {
        if self.ts <= 0.0 {
            return self;
        }
        let (w, g) = (self.ts / self.t, self.tsg / self.ts);
        let f = g * g;
        let wf = w * f;
        let t = (1.0 - wf) * self.t;
        let ts = t * ((w - wf) / (1.0 - wf));
        Self { t, ts, tsg: ts * ((g - f) / (1.0 - f)) }
    }
}

impl std::ops::AddAssign for Optics {
    fn add_assign(&mut self, o: Self) {
        self.t += o.t;
        self.ts += o.ts;
        self.tsg += o.tsg;
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Phase {
    Liquid,
    Ice,
}

struct SizeTable {
    n: usize,
    lo: f64,
    hi: f64,
    ext: Vec<f64>, // [spectral][size], m2 g-1
    ssa: Vec<f64>,
    asy: Vec<f64>,
}

impl SizeTable {
    fn at(&self, i: usize, re: f64) -> (f64, f64, f64) {
        let step = (self.hi - self.lo) / (self.n - 1) as f64;
        let x = (re - self.lo) / step;
        let j = (x.floor() as usize).min(self.n - 2);
        let f = x - j as f64;
        let get = |t: &[f64]| t[i * self.n + j] + f * (t[i * self.n + j + 1] - t[i * self.n + j]);
        (get(&self.ext), get(&self.ssa), get(&self.asy))
    }
}

/// Spectral resolution of the cloud tables.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CloudSpectral {
    Band,
    GPoint,
}

/// MERRA-2 / GOCART aerosol species.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Species {
    Dust,
    SeaSalt,
    Sulfate,
    BlackCarbonPhilic,
    BlackCarbonPhobic,
    OrganicCarbonPhilic,
    OrganicCarbonPhobic,
}

/// Cloud and aerosol tables for the 14 shortwave or the 16 longwave bands.
pub struct ParticleOptics<const B: usize = N_BAND> {
    cloud: [[SizeTable; 2]; 2], // [band, g-point][liquid, ice]
    aerosol: [Vec<f64>; 7],     // indexed by Species
    rh: Vec<f64>,
    bins: Vec<f64>,
}

/// Band that contains 0.6 µm, where satellite cloud optical depths are defined.
pub const VISIBLE_BAND: usize = 10;

impl ParticleOptics<N_BAND_LW> {
    /// Clouds on the g-points of [`crate::ecckd::EcCkd::longwave`].
    pub fn ecckd() -> Self {
        Self::from_bytes(include_bytes!("../data/particles-lw-ecckd.bin")).expect("embedded coefficients")
    }

    pub fn longwave() -> Self {
        Self::from_bytes(include_bytes!("../data/particles-lw-g128.bin")).expect("embedded coefficients")
    }
}

impl ParticleOptics {
    /// Clouds on the g-points of [`crate::ecckd::EcCkd::shortwave`].
    pub fn ecckd() -> Self {
        Self::from_bytes(include_bytes!("../data/particles-sw-ecckd.bin")).expect("embedded coefficients")
    }

    pub fn builtin() -> Self {
        Self::from_bytes(include_bytes!("../data/particles-sw-g112.bin")).expect("embedded coefficients")
    }

    /// Water path (g m-2) that gives a visible (0.6 µm) optical depth `tau`.
    pub fn water_path(&self, phase: Phase, tau: f64, re: f64) -> f64 {
        tau / self.cloud(CloudSpectral::Band, VISIBLE_BAND, phase, 1.0, re).t
    }
}

impl<const B: usize> ParticleOptics<B> {
    pub fn from_bytes(bytes: &[u8]) -> Result<Self, String> {
        let t = Tables::parse(bytes)?;
        let cloud = |tag: &str| -> Result<[SizeTable; 2], String> {
            let dl = t.dims(&format!("{tag}_extliq"))?.to_vec();
            let di = t.dims(&format!("{tag}_extice"))?.to_vec();
            // Medium surface roughness (index 2 of 3), the choice made in the RRTMGP examples.
            let ice = |v: &str| -> Result<Vec<f64>, String> {
                let n = di[1] * di[2];
                Ok(t.f64(&format!("{tag}_{v}ice"))?[n..2 * n].to_vec())
            };
            Ok([
                SizeTable {
                    n: dl[1],
                    lo: t.scalar(&format!("{tag}_radliq_lwr"))?,
                    hi: t.scalar(&format!("{tag}_radliq_upr"))?,
                    ext: t.f64(&format!("{tag}_extliq"))?,
                    ssa: t.f64(&format!("{tag}_ssaliq"))?,
                    asy: t.f64(&format!("{tag}_asyliq"))?,
                },
                SizeTable {
                    n: di[2],
                    lo: t.scalar(&format!("{tag}_diamice_lwr"))?,
                    hi: t.scalar(&format!("{tag}_diamice_upr"))?,
                    ext: ice("ext")?,
                    ssa: ice("ssa")?,
                    asy: ice("asy")?,
                },
            ])
        };
        let aer = |n: &str| t.f64(&format!("aero_{n}_tbl"));
        Ok(Self {
            cloud: [cloud("bnd")?, cloud("gpt")?],
            rh: t.f64("aero_rh")?,
            bins: t.f64("merra_aero_bin_lims")?,
            aerosol: [aer("dust")?, aer("salt")?, aer("sulf")?, aer("bcar_rh")?, aer("bcar")?, aer("ocar_rh")?, aer("ocar")?],
        })
    }

    /// Allowed effective radius (µm). Ice tables are in effective *diameter* = 2 × radius.
    pub fn radius_limits(&self, phase: Phase) -> (f64, f64) {
        let s = &self.cloud[0][phase as usize];
        let f = if phase == Phase::Ice { 0.5 } else { 1.0 };
        (s.lo * f, s.hi * f)
    }

    /// Cloud optics for a condensed water path in g m-2.
    pub fn cloud(&self, res: CloudSpectral, i: usize, phase: Phase, path: f64, re: f64) -> Optics {
        let d = if phase == Phase::Ice { 2.0 * re } else { re };
        let (e, w, g) = self.cloud[res as usize][phase as usize].at(i, d);
        let t = path * e;
        Optics { t, ts: t * w, tsg: t * w * g }
    }

    /// Aerosol optics per band for a species mass path (kg m-2), dry radius (µm; dust and
    /// sea salt only) and relative humidity (0-1).
    pub fn merra(&self, sp: Species, mass: f64, radius: f64, rh: f64) -> Result<[Optics; B], String> {
        let nbin = self.bins.len() / 2;
        let bin = (0..nbin).rev().find(|&i| radius >= self.bins[2 * i] && radius <= self.bins[2 * i + 1]);
        let bin = if matches!(sp, Species::Dust | Species::SeaSalt) {
            bin.ok_or("aerosol radius outside the MERRA-2 size bins")?
        } else {
            0
        };
        Ok(self.merra_bin(sp, bin, mass, rh))
    }

    /// The same for a size bin number (0-4), as in the MERRA-2 variables DU001-DU005 and SS001-SS005.
    pub fn merra_bin(&self, sp: Species, bin: usize, mass: f64, rh: f64) -> [Optics; B] {
        use Species::*;
        let (nbin, nrh, tbl) = (self.bins.len() / 2, self.rh.len(), &self.aerosol[sp as usize]);
        let i2 = self.rh.iter().position(|&x| rh <= x).unwrap_or(nrh);
        let (i1, i2) = (i2.saturating_sub(1), i2.min(nrh - 1));
        let f = if i1 == i2 { 0.0 } else { (rh - self.rh[i1]) / (self.rh[i2] - self.rh[i1]) };
        std::array::from_fn(|b| {
            let v = |k: usize| match sp {
                Dust => tbl[(b * nbin + bin) * 3 + k],
                BlackCarbonPhobic | OrganicCarbonPhobic => tbl[b * 3 + k],
                _ => {
                    let row = if sp == SeaSalt { (b * nbin + bin) * nrh } else { b * nrh };
                    let (a, c) = (tbl[(row + i1) * 3 + k], tbl[(row + i2) * 3 + k]);
                    a + f * (c - a)
                }
            };
            let t = mass * v(0);
            Optics { t, ts: t * v(1), tsg: t * v(1) * v(2) }
        })
    }
}

/// Column aerosol properties at one wavelength.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AerosolAnchor {
    /// µm
    pub wavelength: f64,
    pub aod: f64,
    pub ssa: f64,
    pub g: f64,
}

/// Spectral column aerosol: one anchor plus an Ångström exponent, or several anchors.
///
/// Optical depth is interpolated in log-log space (and extrapolated with the end slopes);
/// single-scattering albedo and asymmetry are interpolated in log wavelength and held constant
/// outside the anchors.
#[derive(Debug, Clone, PartialEq)]
pub struct Aerosol {
    pub anchors: Vec<AerosolAnchor>,
    /// Used only when there is a single anchor.
    pub angstrom: f64,
}

impl Aerosol {
    pub fn single(wavelength: f64, aod: f64, ssa: f64, g: f64, angstrom: f64) -> Self {
        Self { anchors: vec![AerosolAnchor { wavelength, aod, ssa, g }], angstrom }
    }

    pub fn validate(&self) -> Result<(), String> {
        if self.anchors.is_empty() {
            return Err("aerosol needs at least one wavelength".into());
        }
        for a in &self.anchors {
            if !(a.wavelength > 0.1 && a.wavelength < 20.0) {
                return Err(format!("aerosol wavelength {} µm is not plausible", a.wavelength));
            }
            if !(a.aod >= 0.0 && a.aod < 20.0) {
                return Err(format!("aerosol optical depth {} outside 0-20", a.aod));
            }
            if !(0.0..=1.0).contains(&a.ssa) {
                return Err(format!("aerosol single-scattering albedo {} outside 0-1", a.ssa));
            }
            if !(-1.0..1.0).contains(&a.g) {
                return Err(format!("aerosol asymmetry parameter {} outside -1..1", a.g));
            }
        }
        if self.anchors.windows(2).any(|w| w[1].wavelength <= w[0].wavelength) {
            return Err("aerosol wavelengths must increase".into());
        }
        if !self.angstrom.is_finite() {
            return Err("Ångström exponent is not finite".into());
        }
        Ok(())
    }

    fn at(&self, wl: f64) -> Optics {
        let a = &self.anchors;
        let (t, w, g) = if a.len() == 1 {
            (a[0].aod * (wl / a[0].wavelength).powf(-self.angstrom), a[0].ssa, a[0].g)
        } else {
            let j = a.partition_point(|x| x.wavelength < wl).clamp(1, a.len() - 1);
            let (p, q) = (&a[j - 1], &a[j]);
            let x = (wl / p.wavelength).ln() / (q.wavelength / p.wavelength).ln();
            let c = x.clamp(0.0, 1.0);
            let t = if p.aod > 0.0 && q.aod > 0.0 {
                p.aod * (q.aod / p.aod).powf(x)
            } else {
                p.aod + c * (q.aod - p.aod)
            };
            (t, p.ssa + c * (q.ssa - p.ssa), p.g + c * (q.g - p.g))
        };
        Optics { t, ts: t * w, tsg: t * w * g }
    }

    /// Band averages weighted by a 5777 K Planck spectrum.
    pub fn bands(&self, gas: &GasOptics) -> [Optics; N_BAND] {
        const N: usize = 12;
        std::array::from_fn(|b| {
            let (lo, hi) = gas.band_wavenumber[b];
            let (mut sum, mut norm) = (Optics::default(), 0.0);
            for i in 0..N {
                let nu = lo + (hi - lo) * (i as f64 + 0.5) / N as f64;
                let w = nu.powi(3) / ((1.438777 * nu / 5777.0).exp() - 1.0);
                let o = self.at(1e4 / nu);
                sum += Optics { t: w * o.t, ts: w * o.ts, tsg: w * o.tsg };
                norm += w;
            }
            Optics { t: sum.t / norm, ts: sum.ts / norm, tsg: sum.tsg / norm }
        })
    }
}
