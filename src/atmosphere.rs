//! Atmospheric columns: from reanalysis profiles, or built from surface pressure, water vapour
//! path and total ozone on top of the AFGL standard atmospheres.

use crate::gas_optics::GRAVITY;
use crate::tables::Tables;
use std::sync::OnceLock;

const M_DRY: f64 = 0.028964;
const M_H2O: f64 = 0.018016;
const M_O3: f64 = 0.047998;
/// Molecules per m² in one Dobson unit.
const DOBSON: f64 = 2.6867e20;
const AVOGADRO: f64 = 6.02214076e23;

/// Layer profile, top of atmosphere first.
#[derive(Debug, Clone, PartialEq)]
pub struct Atmosphere {
    /// Interface pressures, Pa (`n + 1`).
    pub p_lev: Vec<f64>,
    /// Layer temperatures, K.
    pub t: Vec<f64>,
    /// Volume mixing ratios relative to dry air.
    pub h2o: Vec<f64>,
    pub o3: Vec<f64>,
    pub co2: f64,
    pub ch4: f64,
    pub n2o: f64,
    pub o2: f64,
    pub n2: f64,
}

struct Standard {
    p: Vec<f64>,
    t: Vec<f64>,
    h2o: Vec<f64>,
    o3: Vec<f64>,
}

fn standards() -> &'static [Standard; 4] {
    static S: OnceLock<[Standard; 4]> = OnceLock::new();
    S.get_or_init(|| {
        let t = Tables::parse(include_bytes!("../data/standard-atmospheres.bin")).expect("embedded profiles");
        ["trop", "mls", "mlw", "saw"].map(|n| {
            let v = |s: &str| t.f64(&format!("{n}_{s}")).expect("embedded profiles");
            Standard { p: v("play"), t: v("tlay"), h2o: v("h2o"), o3: v("o3") }
        })
    })
}

/// Linear interpolation in ln p, constant outside.
fn interp(p: &[f64], v: &[f64], at: f64) -> f64 {
    let j = p.partition_point(|&x| x < at);
    if j == 0 {
        return v[0];
    }
    if j == p.len() {
        return v[p.len() - 1];
    }
    let f = (at / p[j - 1]).ln() / (p[j] / p[j - 1]).ln();
    v[j - 1] + f * (v[j] - v[j - 1])
}

/// Interface pressures (hPa) of the built-in grid; 440 and 680 hPa are the ISCCP cloud limits.
const GRID: [f64; 32] = [
    0.02, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 30.0, 50.0, 70.0, 100.0, 140.0, 180.0, 230.0, 280.0, 330.0, 380.0, 440.0,
    500.0, 560.0, 620.0, 680.0, 720.0, 760.0, 800.0, 840.0, 880.0, 910.0, 940.0, 970.0, 1000.0, 1030.0,
];

impl Atmosphere {
    /// From a layer profile, in either vertical order.
    ///
    /// `p_lev` in Pa, `t` in K, `q` specific humidity (kg/kg moist air), `o3` ozone mass mixing
    /// ratio (kg/kg), as provided by MERRA-2 and ERA5.
    pub fn from_layers(p_lev: &[f64], t: &[f64], q: &[f64], o3: &[f64]) -> Result<Self, String> {
        let n = t.len();
        if n == 0 || p_lev.len() != n + 1 || q.len() != n || o3.len() != n {
            return Err(format!(
                "profile sizes do not match: {} interfaces, {n} temperatures, {} humidities, {} ozone values",
                p_lev.len(), q.len(), o3.len()
            ));
        }
        let flip = p_lev[0] > p_lev[n];
        let order = |v: &[f64]| if flip { v.iter().rev().copied().collect() } else { v.to_vec() };
        let q: Vec<f64> = order(q);
        let mut a = Self {
            p_lev: order(p_lev),
            t: order(t),
            h2o: q.iter().map(|q| q / (1.0 - q) * M_DRY / M_H2O).collect(),
            o3: order(o3).iter().zip(&q).map(|(o, q): (&f64, &f64)| o / (1.0 - q) * M_DRY / M_O3).collect(),
            ..Self::empty()
        };
        // Reanalyses contain tiny negative values.
        for v in a.h2o.iter_mut().chain(a.o3.iter_mut()) {
            if *v < 0.0 && *v > -1e-5 {
                *v = 0.0;
            }
        }
        a.validate()?;
        Ok(a)
    }

    fn empty() -> Self {
        Self { p_lev: vec![], t: vec![], h2o: vec![], o3: vec![], co2: 420e-6, ch4: 1.92e-6, n2o: 0.336e-6, o2: 0.2095, n2: 0.7808 }
    }

    /// Standard atmosphere for a latitude (degrees) and day of year, cut at `p_sfc` (Pa).
    ///
    /// Tropical within 15° of the equator, mid-latitude at 45°, sub-arctic beyond 60°, linear in
    /// between; summer and winter are blended with a cosine that peaks on 16 July (north). There is
    /// no sub-arctic summer profile in the source data, so mid-latitude summer is used there.
    pub fn standard(lat: f64, day_of_year: f64, p_sfc: f64) -> Result<Self, String> {
        if !(-90.0..=90.0).contains(&lat) {
            return Err(format!("latitude {lat} outside -90..90"));
        }
        if !(40_000.0..=109_000.0).contains(&p_sfc) {
            return Err(format!("surface pressure {p_sfc} Pa outside 400-1090 hPa"));
        }
        let s = standards();
        let north = 0.5 * (1.0 + (std::f64::consts::TAU * (day_of_year - 197.0) / 365.25).cos());
        let summer = if lat >= 0.0 { north } else { 1.0 - north };
        let a = lat.abs();
        let trop = ((45.0 - a) / 30.0).clamp(0.0, 1.0);
        let arctic = ((a - 45.0) / 15.0).clamp(0.0, 1.0);
        let w = [
            trop,
            (1.0 - trop) * summer,
            (1.0 - trop) * (1.0 - summer) * (1.0 - arctic),
            (1.0 - trop) * (1.0 - summer) * arctic,
        ];
        let mut p_lev: Vec<f64> = GRID.iter().map(|p| p * 100.0).filter(|&p| p < p_sfc - 500.0).collect();
        p_lev.push(p_sfc);
        let mut out = Self { p_lev, ..Self::empty() };
        for l in 0..out.p_lev.len() - 1 {
            let p = 0.5 * (out.p_lev[l] + out.p_lev[l + 1]);
            let mix = |f: &dyn Fn(&Standard) -> f64| s.iter().zip(w).map(|(s, w)| w * f(s)).sum::<f64>();
            out.t.push(mix(&|s| interp(&s.p, &s.t, p)));
            out.h2o.push(mix(&|s| interp(&s.p, &s.h2o, p)));
            out.o3.push(mix(&|s| interp(&s.p, &s.o3, p)));
        }
        Ok(out)
    }

    /// Replace the ozone profile by the standard one for a latitude and day of year.
    pub fn use_standard_ozone(&mut self, lat: f64, day_of_year: f64) -> Result<(), String> {
        let s = Self::standard(lat, day_of_year, self.p_lev.last().unwrap().clamp(40_000.0, 109_000.0))?;
        let p: Vec<f64> = (0..s.t.len()).map(|l| s.p_lay(l)).collect();
        self.o3 = (0..self.t.len()).map(|l| interp(&p, &s.o3, self.p_lay(l))).collect();
        Ok(())
    }

    /// Shift temperatures to a near-surface value (K), fading to zero at 40 % of surface pressure.
    pub fn set_surface_temperature(&mut self, t2m: f64) -> Result<(), String> {
        if !(170.0..=335.0).contains(&t2m) {
            return Err(format!("2 m temperature {t2m} K is not plausible"));
        }
        let ps = *self.p_lev.last().unwrap();
        let d = t2m - self.t.last().unwrap();
        for l in 0..self.t.len() {
            let s = self.p_lay(l) / ps;
            self.t[l] += d * ((s - 0.4) / 0.6).max(0.0);
        }
        Ok(())
    }

    /// Bend the profile through known values at a few pressures: `(Pa, temperature K, specific humidity kg/kg)`, either of
    /// the two possibly missing. The correction is linear in ln p between them, constant below the lowest one, and
    /// fades to zero at 100 hPa above the highest one. Levels under the ground are ignored; an infinite pressure stands
    /// for the ground itself. Use it after
    /// [`Self::set_surface_temperature`] and before [`Self::set_water_path`].
    pub fn pass_through(&mut self, known: &[(f64, Option<f64>, Option<f64>)]) -> Result<(), String> {
        let n = self.t.len();
        let ps = self.p_lev[n];
        let p: Vec<f64> = (0..n).map(|l| self.p_lay(l)).collect();
        for humidity in [false, true] {
            let mut c: Vec<(f64, f64)> = vec![(10_000.0, 0.0)];
            for &(at, t, q) in known {
                let ground = at.is_infinite();
                if !ground && !(at > 0.0 && at < 110_000.0) {
                    return Err(format!("level pressure {at} Pa is not plausible"));
                }
                if at <= 10_000.0 || !ground && at > ps - 1000.0 {
                    continue;
                }
                let at = if ground { p[n - 1] } else { at };
                if humidity {
                    if let Some(q) = q {
                        if !(-1e-6..0.1).contains(&q) {
                            return Err(format!("specific humidity {q} kg/kg is not plausible"));
                        }
                        let q = q.max(1e-7);
                        c.push((at, (q / (1.0 - q) * M_DRY / M_H2O / interp(&p, &self.h2o, at).max(1e-9)).ln()));
                    }
                } else if let (Some(t), false) = (t, ground) {
                    if !(150.0..=340.0).contains(&t) {
                        return Err(format!("temperature {t} K is not plausible"));
                    }
                    c.push((at, t - interp(&p, &self.t, at)));
                }
            }
            if c.len() == 1 {
                continue;
            }
            // The temperature at the ground is already right.
            if !humidity {
                c.push((p[n - 1], 0.0));
            }
            c.sort_by(|a, b| a.0.total_cmp(&b.0));
            let (x, y): (Vec<f64>, Vec<f64>) = c.into_iter().unzip();
            for l in 0..n {
                let d = interp(&x, &y, p[l]);
                if humidity {
                    self.h2o[l] = (self.h2o[l] * d.exp()).min(0.1);
                } else {
                    self.t[l] += d;
                }
            }
            // Over hot ground only the lowest metres are hotter than well-mixed air: between the ground and the lowest
            // known level the temperature does not fall faster than the dry adiabat.
            if !humidity && x.len() > 2 {
                let base = x[x.len() - 2];
                let t = interp(&p, &self.t, base);
                for l in (0..n).filter(|&l| p[l] > base) {
                    self.t[l] = self.t[l].min(t * (p[l] / base).powf(0.2857));
                }
            }
        }
        Ok(())
    }

    /// Volume mixing ratio of a gas by name, relative to dry air. Halocarbons beyond CFC-12 are part of an equivalent amount of CFC-11
    /// (Hogan & Matricardi 2020).
    pub fn mole_ratio(&self, gas: &str, l: usize) -> f64 {
        match gas {
            "h2o" => self.h2o[l],
            "o3" => self.o3[l],
            "co2" => self.co2,
            "ch4" => self.ch4,
            "n2o" => self.n2o,
            "o2" => self.o2,
            "n2" => self.n2,
            "cfc11" => 861e-12,
            "cfc12" => 495e-12,
            _ => 0.0,
        }
    }

    #[inline]
    pub fn p_lay(&self, l: usize) -> f64 {
        0.5 * (self.p_lev[l] + self.p_lev[l + 1])
    }

    /// Relative humidity of a layer over liquid water, 0-0.99 (saturation pressure: Bolton 1980).
    pub fn relative_humidity(&self, l: usize) -> f64 {
        let e = self.p_lay(l) * self.h2o[l] / (1.0 + self.h2o[l]);
        let c = self.t[l] - 273.15;
        (e / (611.2 * (17.67 * c / (c + 243.5)).exp())).clamp(0.0, 0.99)
    }

    /// Dry-air amount of a layer, mol m-2.
    fn dry_moles(&self, l: usize) -> f64 {
        (self.p_lev[l + 1] - self.p_lev[l]) / GRAVITY / (M_DRY + M_H2O * self.h2o[l])
    }

    /// Precipitable water, kg m-2 (= mm).
    pub fn water_path(&self) -> f64 {
        (0..self.t.len()).map(|l| self.dry_moles(l) * self.h2o[l] * M_H2O).sum()
    }

    /// Total ozone, Dobson units.
    pub fn ozone_column(&self) -> f64 {
        (0..self.t.len()).map(|l| self.dry_moles(l) * self.o3[l]).sum::<f64>() * AVOGADRO / DOBSON
    }

    /// Rescale the humidity profile to a precipitable water in kg m-2.
    pub fn set_water_path(&mut self, pwv: f64) -> Result<(), String> {
        if !(0.0..=120.0).contains(&pwv) {
            return Err(format!("precipitable water {pwv} kg m-2 outside 0-120"));
        }
        for _ in 0..4 {
            let f = pwv / self.water_path().max(1e-12);
            self.h2o.iter_mut().for_each(|h| *h *= f);
        }
        Ok(())
    }

    /// Rescale the ozone profile to a total column in Dobson units.
    pub fn set_ozone_column(&mut self, du: f64) -> Result<(), String> {
        if !(0.0..=800.0).contains(&du) {
            return Err(format!("ozone column {du} DU outside 0-800 (is it in kg m-2 or cm-atm?)"));
        }
        let f = du / self.ozone_column().max(1e-12);
        self.o3.iter_mut().for_each(|o| *o *= f);
        Ok(())
    }

    pub fn validate(&self) -> Result<(), String> {
        let n = self.t.len();
        if n == 0 || self.p_lev.len() != n + 1 || self.h2o.len() != n || self.o3.len() != n {
            return Err("profile arrays have inconsistent lengths".into());
        }
        if self.p_lev[0] < 0.0 || self.p_lev.windows(2).any(|w| !(w[1] > w[0])) {
            return Err("interface pressures must be positive and strictly monotonic".into());
        }
        let ps = self.p_lev[n];
        if !(30_000.0..=109_600.0).contains(&ps) {
            return Err(format!("surface pressure {ps} Pa outside 300-1096 hPa (pressures must be in Pa)"));
        }
        if let Some(t) = self.t.iter().find(|t| !(120.0..=355.0).contains(*t)) {
            return Err(format!("temperature {t} K outside 120-355 K"));
        }
        if let Some(q) = self.h2o.iter().find(|q| !(0.0..=0.2).contains(*q)) {
            return Err(format!("water vapour mixing ratio {q} is not plausible"));
        }
        if let Some(o) = self.o3.iter().find(|o| !(0.0..=1e-4).contains(*o)) {
            return Err(format!("ozone mixing ratio {o} is not plausible"));
        }
        if [self.co2, self.ch4, self.n2o, self.o2, self.n2].iter().any(|v| !(0.0..=1.0).contains(v)) {
            return Err("trace gas mixing ratios must be mole fractions between 0 and 1".into());
        }
        Ok(())
    }

    /// Temperatures at the layer interfaces, K: interpolated between layer means, extrapolated at both ends
    /// (`interp_tlev_from_tlay` of RRTMGP).
    pub fn level_temperatures(&self) -> Vec<f64> {
        let n = self.t.len();
        if n == 1 {
            return vec![self.t[0]; 2];
        }
        let p: Vec<f64> = (0..n).map(|l| self.p_lay(l)).collect();
        let line = |a: usize, b: usize, at: f64| self.t[a] + (at - p[a]) * (self.t[b] - self.t[a]) / (p[b] - p[a]);
        (0..=n)
            .map(|i| {
                let at = self.p_lev[i];
                match i {
                    0 => line(0, 1, at),
                    i if i == n => line(n - 1, n - 2, at),
                    i => (p[i - 1] * self.t[i - 1] * (at - p[i]) + p[i] * self.t[i] * (p[i - 1] - at)) / (at * (p[i - 1] - p[i])),
                }
            })
            .collect()
    }

    /// Interface heights above the surface, m (hydrostatic).
    pub fn heights(&self) -> Vec<f64> {
        let n = self.t.len();
        let mut z = vec![0.0; n + 1];
        for l in (0..n).rev() {
            let q = self.h2o[l] * M_H2O / (M_DRY + self.h2o[l] * M_H2O);
            let tv = self.t[l] * (1.0 + 0.608 * q);
            z[l] = z[l + 1] + 287.05 * tv / GRAVITY * (self.p_lev[l + 1] / self.p_lev[l].max(1.0)).ln();
        }
        z
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn standard_columns_are_realistic_and_scalable() {
        let mut a = Atmosphere::standard(45.0, 197.0, 101_300.0).unwrap();
        assert!((a.water_path() - 28.8).abs() < 1.5, "{}", a.water_path());
        assert!((a.ozone_column() - 331.0).abs() < 12.0, "{}", a.ozone_column());
        a.set_water_path(12.5).unwrap();
        a.set_ozone_column(290.0).unwrap();
        assert!((a.water_path() - 12.5).abs() < 1e-6);
        assert!((a.ozone_column() - 290.0).abs() < 0.2);
        let z = a.heights();
        assert!((z[z.len() - 1]).abs() < 1e-9 && z[0] > 60_000.0 && z[0] < 90_000.0);
    }

    #[test]
    fn vertical_order_does_not_matter() {
        let p = [100.0, 30_000.0, 70_000.0, 100_000.0];
        let (t, q, o) = ([220.0, 260.0, 290.0], [1e-6, 1e-3, 1e-2], [5e-6, 1e-7, 5e-8]);
        let rev = |v: &[f64]| v.iter().rev().copied().collect::<Vec<_>>();
        assert_eq!(
            Atmosphere::from_layers(&p, &t, &q, &o).unwrap(),
            Atmosphere::from_layers(&rev(&p), &rev(&t), &rev(&q), &rev(&o)).unwrap()
        );
        assert!(Atmosphere::from_layers(&[1.0, 300.0, 700.0, 1000.0], &t, &q, &o).unwrap_err().contains("Pa"));
    }
}
