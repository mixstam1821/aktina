//! Clouds given as vertical profiles: overlap, horizontal inhomogeneity and particle size.
//!
//! The treatment follows the Tripleclouds option of ecRad (Shonk & Hogan 2008; Hogan & Bozzo 2018).
//! `region_split` and `overlap_matrix` are ports of `calc_region_properties` and
//! `calc_alpha_overlap_matrix` of ecRad 1.x ((C) Copyright 2014- ECMWF, Apache License 2.0).

use crate::atmosphere::Atmosphere;
use crate::solver::{Regions, N_REGION};

/// Cloud profile, top layer first.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct CloudProfile {
    /// Cloud fraction, 0-1.
    pub fraction: Vec<f64>,
    /// Grid-box mean cloud liquid water, kg per kg moist air.
    pub liquid: Vec<f64>,
    /// Grid-box mean cloud ice, kg per kg moist air.
    pub ice: Vec<f64>,
    /// Effective radius, µm. Values outside the optical tables are moved to their limits.
    pub liquid_radius: Vec<f64>,
    pub ice_radius: Vec<f64>,
    /// Fractional standard deviation of in-cloud water (0 = horizontally uniform).
    pub inhomogeneity: Vec<f64>,
    /// Decorrelation length of cloud boundaries, m. Zero gives random overlap; infinity maximum-random.
    pub decorrelation_length: f64,
    /// Use this overlap parameter for each of the `n - 1` interfaces instead.
    pub overlap_parameter: Option<Vec<f64>>,
}

/// Clouds thinner than this fraction are ignored, as in ecRad.
const MIN_FRACTION: f64 = 1e-6;

/// Areas (relative to the cloud) and optical-depth factors of the thin and thick cloudy regions, for a
/// gamma distribution of optical depth with fractional standard deviation `fsd`.
pub fn region_split(fsd: f64) -> ([f64; 2], [f64; 2]) {
    const MIN_SCALING: f64 = 0.025;
    let slope = (0.9 - 0.5) / (3.725 - 1.5);
    let thin = (0.5 + (fsd - 1.5) * slope).clamp(0.5, 0.9);
    let f = MIN_SCALING + (1.0 - MIN_SCALING) * (-fsd * (1.0 + 0.5 * fsd * (1.0 + 0.5 * fsd))).exp();
    ([thin, 1.0 - thin], [f, (1.0 - thin * f) / (1.0 - thin)])
}

/// `m[upper][lower]`: fraction of the grid box in region `upper` above and `lower` below.
fn overlap_matrix(op: f64, op_in: f64, up: [f64; N_REGION], lo: [f64; N_REGION]) -> [[f64; N_REGION]; N_REGION] {
    let cover = |a: f64, b: f64, op: f64| op * a.max(b) + (1.0 - op) * (a + b - a * b);
    let (cu, cl) = (up[1] + up[2], lo[1] + lo[2]);
    let pair = cover(cu, cl, op);
    let mut m = [[0.0; N_REGION]; N_REGION];
    m[0][0] = 1.0 - pair;
    for k in 1..N_REGION {
        m[0][k] = (pair - cu) * lo[k] / cl.max(1e-6);
        m[k][0] = (pair - cl) * up[k] / cu.max(1e-6);
    }
    let both = cu + cl - pair;
    let (tu, tl) = (up[2] / cu.max(1e-6), lo[2] / cl.max(1e-6));
    let thick = cover(tu, tl, op_in);
    m[1][1] = both * (1.0 - thick);
    m[1][2] = both * (thick - tu);
    m[2][1] = both * (thick - tl);
    m[2][2] = both * (tu + tl - thick);
    m
}

impl CloudProfile {
    pub fn validate(&self, nlay: usize) -> Result<(), String> {
        for (n, v) in [
            ("cloud fraction", &self.fraction),
            ("cloud liquid", &self.liquid),
            ("cloud ice", &self.ice),
            ("liquid effective radius", &self.liquid_radius),
            ("ice effective radius", &self.ice_radius),
            ("cloud inhomogeneity", &self.inhomogeneity),
        ] {
            if v.len() != nlay {
                return Err(format!("{n} has {} layers, the atmosphere {nlay}", v.len()));
            }
            if let Some(x) = v.iter().find(|x| !(**x >= 0.0 && x.is_finite())) {
                return Err(format!("{n} {x} must not be negative"));
            }
        }
        if let Some(x) = self.fraction.iter().find(|x| **x > 1.0 + 1e-6) {
            return Err(format!("cloud fraction {x} outside 0-1 (is it in percent?)"));
        }
        if let Some(x) = self.liquid.iter().chain(&self.ice).find(|x| **x > 0.05) {
            return Err(format!("cloud water {x} kg/kg is not plausible (is it in g/kg?)"));
        }
        if self.decorrelation_length < 0.0 {
            return Err("decorrelation length must not be negative".into());
        }
        if self.overlap_parameter.as_ref().is_some_and(|p| p.len() + 1 != nlay) {
            return Err("overlap parameter needs one value per interface between layers".into());
        }
        Ok(())
    }

    pub fn is_cloudy(&self, l: usize) -> bool {
        self.fraction[l] > MIN_FRACTION && self.liquid[l] + self.ice[l] > 0.0
    }

    /// Region areas and overlap, and the optical-depth factors of the two cloudy regions.
    pub fn regions(&self, atm: &Atmosphere) -> (Regions, Vec<[f64; 2]>) {
        let n = self.fraction.len();
        let z = atm.heights();
        let mut out = Regions::default();
        let mut scaling = vec![];
        let mut count = 0;
        for l in 0..n {
            if self.is_cloudy(l) {
                let c = self.fraction[l].min(1.0);
                let (area, f) = region_split(self.inhomogeneity[l]);
                out.fraction.push([1.0 - c, c * area[0], c * area[1]]);
                scaling.push(f);
                out.cloudy.push(Some(count));
                count += 1;
            } else {
                out.fraction.push([1.0, 0.0, 0.0]);
                scaling.push([1.0; 2]);
                out.cloudy.push(None);
            }
        }
        let mut upper = [1.0, 0.0, 0.0];
        for l in 0..n {
            let lower = out.fraction[l];
            let op = if l == 0 {
                1.0
            } else if let Some(p) = &self.overlap_parameter {
                p[l - 1].clamp(0.0, 1.0)
            } else if self.decorrelation_length == 0.0 {
                0.0
            } else {
                let dz = 0.5 * (z[l - 1] - z[l + 1]);
                (-dz / self.decorrelation_length).exp()
            };
            // In-cloud structure decorrelates twice as fast as cloud boundaries (Shonk et al. 2010).
            let m = overlap_matrix(op, op * op, upper, lower);
            let mut t = [[0.0; N_REGION]; N_REGION];
            for (hi, row) in m.iter().enumerate() {
                if upper[hi] > 0.0 {
                    for lo in 0..N_REGION {
                        t[lo][hi] = row[lo] / upper[hi];
                    }
                }
            }
            out.transfer.push(t);
            upper = lower;
        }
        (out, scaling)
    }
}

/// Total cloud cover implied by the overlap.
pub fn total_cover(r: &Regions) -> f64 {
    1.0 - r.transfer.iter().map(|t| t[0][0]).product::<f64>()
}

/// Decorrelation length (m) as a function of latitude, Shonk et al. (2010).
pub fn decorrelation_length(lat: f64) -> f64 {
    (2899.0 - 27.59 * lat.abs()).max(0.0)
}

/// Liquid effective radius (µm), Martin et al. (1994): in-cloud water content in g m-3 and droplet
/// number per cm³ (typically 300 over land and 100 over ocean).
pub fn liquid_radius(content: f64, number: f64, land: bool) -> f64 {
    let k = if land { 0.69 } else { 0.77 };
    (100.0 * (3.0 * content / (4.0 * std::f64::consts::PI * number * k)).cbrt()).clamp(4.0, 21.5)
}

/// Ice effective radius (µm), Sun & Rikus (1999) revised by Sun (2001): in-cloud ice content in g m-3
/// and temperature in K. The minimum size depends on latitude as in the ECMWF model.
pub fn ice_radius(content: f64, t: f64, lat: f64) -> f64 {
    let c = t - 273.15;
    let d = (1.2351 + 0.0105 * c) * (45.8966 * content.powf(0.2214) + 0.7957 * content.powf(0.2535) * (t - 83.15));
    let min = 20.0 + 40.0 * lat.to_radians().cos();
    d.clamp(min, 155.0) * 0.64952
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn splitting_keeps_mean_water() {
        for fsd in [0.0, 0.3, 0.75, 1.0, 2.0, 4.0] {
            let (a, f) = region_split(fsd);
            assert!((a[0] * f[0] + a[1] * f[1] - 1.0).abs() < 1e-12);
            assert!(f[0] <= f[1] + 1e-12);
        }
    }

    #[test]
    fn overlap_preserves_areas() {
        let (u, l) = ([0.6, 0.25, 0.15], [0.3, 0.35, 0.35]);
        for op in [0.0, 0.4, 1.0] {
            let m = overlap_matrix(op, op * op, u, l);
            for k in 0..3 {
                assert!((m[k].iter().sum::<f64>() - u[k]).abs() < 1e-12);
                assert!((m.iter().map(|r| r[k]).sum::<f64>() - l[k]).abs() < 1e-12);
            }
        }
        assert!((overlap_matrix(1.0, 1.0, u, l)[0][0] - 0.3).abs() < 1e-12);
        assert!((overlap_matrix(0.0, 0.0, u, l)[0][0] - 0.18).abs() < 1e-12);
    }
}
