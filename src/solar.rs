//! Solar geometry and exact time averaging over an interval (one hour, one month, ...).
//!
//! For fixed atmospheric inputs the flux depends on time only through the cosine of the solar
//! zenith angle, μ₀. The mean flux over an interval is therefore an integral over the
//! *distribution* of μ₀ in that interval. We build that distribution from the true solar path,
//! weight it by insolation, and integrate with the Gauss quadrature that belongs to it (discrete
//! Stieltjes procedure + Golub-Welsch). With n angles every polynomial in μ₀ up to degree 2n-1 is
//! integrated exactly, and the top-of-atmosphere insolation is always exact. With n = 1 the method
//! reduces to the insolation-weighted mean zenith angle recommended by Cronin (2014).

use std::f64::consts::{PI, TAU};

/// Sun position at one instant (Astronomical Almanac formulae, Michalsky 1988; ~0.01° accuracy).
#[derive(Debug, Clone, Copy)]
pub struct Sun {
    pub sin_dec: f64,
    pub cos_dec: f64,
    /// Longitude where the sun is overhead, radians east.
    pub subsolar_lon: f64,
    /// (mean distance / distance)².
    pub distance_factor: f64,
}

impl Sun {
    /// `unix` is seconds since 1970-01-01 00:00 UTC.
    pub fn at(unix: f64) -> Self {
        let n = unix / 86400.0 + 2440587.5 - 2451545.0; // days since J2000
        let l = (280.460 + 0.9856474 * n).to_radians();
        let g = (357.528 + 0.9856003 * n).to_radians();
        let lambda = l + (1.915 * g.sin() + 0.020 * (2.0 * g).sin()).to_radians();
        let eps = (23.439 - 4e-7 * n).to_radians();
        let sin_dec = eps.sin() * lambda.sin();
        let ra = (eps.cos() * lambda.sin()).atan2(lambda.cos());
        let gmst = (280.46062 + 360.985647366 * n).rem_euclid(360.0).to_radians();
        let r = 1.00014 - 0.01671 * g.cos() - 0.00014 * (2.0 * g).cos();
        Self {
            sin_dec,
            cos_dec: (1.0 - sin_dec * sin_dec).sqrt(),
            subsolar_lon: (ra - gmst + PI).rem_euclid(TAU) - PI,
            distance_factor: 1.0 / (r * r),
        }
    }

    /// The same sun, but overhead at Greenwich at exactly 12:00 UTC every day: no equation of time.
    pub fn at_mean_time(unix: f64) -> Self {
        Self { subsolar_lon: PI - (unix / 86400.0).rem_euclid(1.0) * TAU, ..Self::at(unix) }
    }

    /// Cosine of the solar zenith angle (negative at night). Degrees north and east.
    pub fn cos_zenith(&self, lat: f64, lon: f64) -> f64 {
        let lat = lat.to_radians();
        lat.sin() * self.sin_dec + lat.cos() * self.cos_dec * (lon.to_radians() - self.subsolar_lon).cos()
    }
}

/// The sun's path through an averaging interval, shared by all columns.
#[derive(Debug, Clone)]
pub struct SolarInterval {
    samples: Vec<[f64; 4]>, // a = sin_dec, b = cos_dec cos(lon_s), c = cos_dec sin(lon_s), distance factor
    pub start: f64,
    pub end: f64,
    /// Prescribed cosine of the zenith angle, the same everywhere.
    fixed: Option<f64>,
}

/// Solar angles for one column and interval.
#[derive(Debug, Clone, Default)]
pub struct Angles {
    pub mu: Vec<f64>,
    /// Multiply a flux computed for angle i with unit distance by this to get its share of the
    /// interval mean.
    pub weight: Vec<f64>,
    /// Interval-mean insolation divided by the total solar irradiance.
    pub insolation: f64,
    pub daylight_fraction: f64,
}

impl SolarInterval {
    /// Average over `[start, end)` (Unix seconds).
    pub fn new(start: f64, end: f64) -> Result<Self, String> {
        Self::with_slot(start, end, None)
    }

    /// Like `new`, with a sun that ignores the equation of time (up to 16 minutes). Some reanalyses, MERRA-2 among
    /// them, appear to do so; this makes hour-by-hour comparisons with them possible. It is wrong for real use.
    pub fn mean_time(start: f64, end: f64) -> Result<Self, String> {
        Self::build(start, end, None, Sun::at_mean_time)
    }

    /// Average over `[start, end)`, counting only UTC hours `slot = [h0, h1)` of each day. Use this
    /// for a monthly-mean diurnal cycle: one call per slot, each with its own mean cloud.
    pub fn with_slot(start: f64, end: f64, slot: Option<(f64, f64)>) -> Result<Self, String> {
        Self::build(start, end, slot, Sun::at)
    }

    fn build(start: f64, end: f64, slot: Option<(f64, f64)>, sun_at: fn(f64) -> Sun) -> Result<Self, String> {
        if !(start.is_finite() && end > start) {
            return Err("interval must have a positive length".into());
        }
        if end - start > 370.0 * 86400.0 {
            return Err("interval is longer than one year".into());
        }
        if let Some((a, b)) = slot {
            if !(0.0..24.0).contains(&a) || !(b > a && b <= 24.0) {
                return Err("UTC slot must satisfy 0 <= h0 < h1 <= 24".into());
            }
        }
        // Collect the active pieces, then sample each at interval midpoints.
        let mut pieces = vec![];
        match slot {
            None => pieces.push((start, end)),
            Some((a, b)) => {
                let mut day = (start / 86400.0).floor() * 86400.0;
                while day < end {
                    let (s, e) = ((day + a * 3600.0).max(start), (day + b * 3600.0).min(end));
                    if e > s {
                        pieces.push((s, e));
                    }
                    day += 86400.0;
                }
            }
        }
        let active: f64 = pieces.iter().map(|p| p.1 - p.0).sum();
        if active <= 0.0 {
            return Err("the UTC slot does not occur inside the interval".into());
        }
        let step = if active <= 3.0 * 3600.0 { 30.0 } else if active <= 86400.0 { 120.0 } else { 600.0 };
        let mut samples = vec![];
        for (s, e) in pieces {
            let n = ((e - s) / step).ceil().max(1.0);
            let dt = (e - s) / n;
            for i in 0..n as usize {
                let sun = sun_at(s + (i as f64 + 0.5) * dt);
                let w = dt / active;
                samples.push([
                    sun.sin_dec,
                    sun.cos_dec * sun.subsolar_lon.cos(),
                    sun.cos_dec * sun.subsolar_lon.sin(),
                    sun.distance_factor * w,
                ]);
            }
        }
        Ok(Self { samples, start, end, fixed: None })
    }

    /// A single instant.
    pub fn instant(unix: f64) -> Self {
        let sun = Sun::at(unix);
        Self {
            samples: vec![[sun.sin_dec, sun.cos_dec * sun.subsolar_lon.cos(), sun.cos_dec * sun.subsolar_lon.sin(), sun.distance_factor]],
            start: unix,
            end: unix,
            fixed: None,
        }
    }

    /// A prescribed cosine of the solar zenith angle at the mean Earth-Sun distance.
    pub fn fixed_angle(mu: f64) -> Self {
        Self { samples: vec![], start: 0.0, end: 0.0, fixed: Some(mu.clamp(0.0, 1.0)) }
    }

    /// Gauss quadrature with at most `n` angles for a location (degrees north, east).
    pub fn angles(&self, lat: f64, lon: f64, n: usize) -> Angles {
        if let Some(m) = self.fixed {
            return if m > 1e-6 { Angles { mu: vec![m], weight: vec![1.0], insolation: m, daylight_fraction: 1.0 } } else { Angles::default() };
        }
        let (sl, cl) = lat.to_radians().sin_cos();
        let (so, co) = lon.to_radians().sin_cos();
        let (mut x, mut w) = (Vec::with_capacity(self.samples.len()), Vec::with_capacity(self.samples.len()));
        for s in &self.samples {
            let mu = sl * s[0] + cl * (co * s[1] + so * s[2]);
            if mu > 1e-6 {
                x.push(mu);
                w.push(mu * s[3]);
            }
        }
        let total: f64 = w.iter().sum();
        if x.is_empty() || total <= 0.0 {
            return Angles::default();
        }
        let daylight_fraction = x.len() as f64 / self.samples.len() as f64;
        let (mu, share) = gauss(&x, &w, total, n.clamp(1, MAX_ANGLES));
        let weight = mu.iter().zip(&share).map(|(m, s)| s / m).collect();
        Angles { mu, weight, insolation: total, daylight_fraction }
    }
}

pub const MAX_ANGLES: usize = 12;

/// Gauss quadrature for a discrete positive measure. Weights sum to `total`.
fn gauss(x: &[f64], w: &[f64], total: f64, n: usize) -> (Vec<f64>, Vec<f64>) {
    // Stieltjes: recurrence coefficients of the polynomials orthogonal under (x, w).
    let (mut a, mut b) = (vec![], vec![]);
    let mut prev = vec![0.0; x.len()];
    let mut cur = vec![1.0; x.len()];
    let mut norm = total;
    let mut beta = 0.0;
    for k in 0..n {
        let mut s = 0.0;
        for i in 0..x.len() {
            s += w[i] * x[i] * cur[i] * cur[i];
        }
        let alpha = s / norm;
        a.push(alpha);
        if k + 1 == n {
            break;
        }
        let mut next_norm = 0.0;
        for i in 0..x.len() {
            let v = (x[i] - alpha) * cur[i] - beta * prev[i];
            prev[i] = cur[i];
            cur[i] = v;
            next_norm += w[i] * v * v;
        }
        beta = next_norm / norm;
        // The sun barely moves (short interval, pole): fewer angles are already exact.
        if beta < 1e-10 {
            break;
        }
        b.push(beta.sqrt());
        norm = next_norm;
    }
    // Golub-Welsch: nodes and weights from the symmetric tridiagonal Jacobi matrix.
    let m = a.len();
    let mut j = vec![vec![0.0; m]; m];
    let mut v = vec![vec![0.0; m]; m];
    for i in 0..m {
        j[i][i] = a[i];
        v[i][i] = 1.0;
        if i + 1 < m {
            j[i][i + 1] = b[i];
            j[i + 1][i] = b[i];
        }
    }
    for _ in 0..60 {
        let off: f64 = (0..m).flat_map(|p| (p + 1..m).map(move |q| (p, q))).map(|(p, q)| j[p][q] * j[p][q]).sum();
        if off < 1e-30 {
            break;
        }
        for p in 0..m {
            for q in p + 1..m {
                if j[p][q].abs() < 1e-300 {
                    continue;
                }
                let th = (j[q][q] - j[p][p]) / (2.0 * j[p][q]);
                let t = th.signum() / (th.abs() + (th * th + 1.0).sqrt());
                let t = if th == 0.0 { 1.0 } else { t };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for r in j.iter_mut() {
                    (r[p], r[q]) = (c * r[p] - s * r[q], s * r[p] + c * r[q]);
                }
                for k in 0..m {
                    (j[p][k], j[q][k]) = (c * j[p][k] - s * j[q][k], s * j[p][k] + c * j[q][k]);
                }
                for r in v.iter_mut() {
                    (r[p], r[q]) = (c * r[p] - s * r[q], s * r[p] + c * r[q]);
                }
            }
        }
    }
    let nodes = (0..m).map(|i| j[i][i]).collect();
    let weights = (0..m).map(|i| total * v[0][i] * v[0][i]).collect();
    (nodes, weights)
}

/// Days since 1970-01-01 of a Gregorian date.
pub fn days_from_civil(y: i64, m: u32, d: u32) -> i64 {
    let y = if m <= 2 { y - 1 } else { y };
    let era = y.div_euclid(400);
    let yoe = y - era * 400;
    let mp = (m as i64 + 9) % 12;
    let doy = (153 * mp + 2) / 5 + d as i64 - 1;
    era * 146097 + yoe * 365 + yoe / 4 - yoe / 100 + doy - 719468
}

/// Day of year (1-366) of a Unix time.
pub fn day_of_year(unix: f64) -> f64 {
    let days = (unix / 86400.0).floor() as i64;
    let mut y = 1970 + days.div_euclid(366);
    while days_from_civil(y + 1, 1, 1) <= days {
        y += 1;
    }
    (days - days_from_civil(y, 1, 1) + 1) as f64
}

#[cfg(test)]
mod tests {
    use super::*;
    fn t(y: i64, m: u32, d: u32, h: f64) -> f64 {
        days_from_civil(y, m, d) as f64 * 86400.0 + h * 3600.0
    }

    #[test]
    fn calendar() {
        assert_eq!(days_from_civil(1970, 1, 1), 0);
        assert_eq!(days_from_civil(2000, 3, 1), 11017);
        assert_eq!(day_of_year(t(2020, 12, 31, 5.0)), 366.0);
        assert_eq!(day_of_year(t(2019, 1, 1, 0.0)), 1.0);
        assert_eq!(day_of_year(t(1950, 2, 1, 0.0)), 32.0);
    }

    #[test]
    fn solstice_and_perihelion() {
        let s = Sun::at(t(2020, 6, 20, 21.73));
        assert!((s.sin_dec.asin().to_degrees() - 23.4367).abs() < 0.01);
        let max = Sun::at(t(2020, 1, 5, 8.0)).distance_factor;
        assert!((max - 1.0 / (0.98324f64 * 0.98324)).abs() < 2e-4, "{max}");
    }

    /// Daily insolation against the closed-form expression.
    #[test]
    fn daily_insolation() {
        let day = SolarInterval::new(t(2021, 3, 20, 0.0), t(2021, 3, 21, 0.0)).unwrap();
        let s = Sun::at(t(2021, 3, 20, 12.0));
        for lat in [-60.0f64, -23.0, 0.0, 38.0, 70.0] {
            let p = lat.to_radians();
            let h0 = (-p.tan() * s.sin_dec / s.cos_dec).acos();
            let q = s.distance_factor / PI * (h0 * p.sin() * s.sin_dec + p.cos() * s.cos_dec * h0.sin());
            let a = day.angles(lat, 23.7, 4);
            assert!((a.insolation / q - 1.0).abs() < 2e-3, "{lat}: {} {q}", a.insolation);
            let sum: f64 = a.mu.iter().zip(&a.weight).map(|(m, w)| m * w).sum();
            assert!((sum / a.insolation - 1.0).abs() < 1e-12);
        }
    }

    #[test]
    fn quadrature_converges() {
        let month = SolarInterval::new(t(2021, 7, 1, 0.0), t(2021, 8, 1, 0.0)).unwrap();
        let f = |m: f64| (-0.3 / m).exp();
        let mean = |n| {
            let a = month.angles(38.0, 23.7, n);
            a.mu.iter().zip(&a.weight).map(|(m, w)| m * w * f(*m)).sum::<f64>()
        };
        assert!((mean(4) / mean(12) - 1.0).abs() < 2e-3);
        assert!((mean(6) / mean(12) - 1.0).abs() < 3e-4);
    }

    #[test]
    fn polar_night_is_dark() {
        let d = SolarInterval::new(t(2021, 12, 21, 0.0), t(2021, 12, 22, 0.0)).unwrap();
        assert!(d.angles(85.0, 0.0, 4).mu.is_empty());
    }

    #[test]
    fn equation_of_time() {
        // 5 February: the sun is about 14 minutes late, 3.5 degrees of longitude. 1 September: on time.
        let late = |y, m, d| {
            let x = t(y, m, d, 12.0);
            (Sun::at(x).subsolar_lon - Sun::at_mean_time(x).subsolar_lon).to_degrees() * 4.0
        };
        assert!((late(2026, 2, 5) - 14.0).abs() < 0.3, "{}", late(2026, 2, 5));
        assert!(late(2026, 9, 1).abs() < 0.5);
        assert!((late(2026, 11, 3) + 16.4).abs() < 0.3);
    }
}
