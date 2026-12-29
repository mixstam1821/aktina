//! Correlated-k gas optics: a port of the RRTMGP scheme for solar and thermal radiation.
//!
//! Source: `mo_gas_optics_rrtmgp_kernels.F90` and `mo_gas_optics_rrtmgp.F90` of RTE+RRTMGP
//! (Pincus, Mlawer & Delamere 2019, doi:10.1029/2019MS001621), BSD-3-Clause, (c) AER, Regents of
//! the University of Colorado, Trustees of Columbia University.
//!
//! The Fortran works on blocks of columns; here one column is processed at a time and the inner
//! loops run over g-points, which is the fastest-varying dimension of the coefficient tables.

use crate::simd::dispatch;
use crate::tables::Tables;

/// Shortwave bands.
pub const N_BAND: usize = 14;
/// Longwave bands.
pub const N_BAND_LW: usize = 16;
const AVOGADRO: f64 = 6.02214076e23;
const M_DRY: f64 = 0.028964;
const M_H2O: f64 = 0.018016;
pub const GRAVITY: f64 = 9.80665;

struct Minor {
    g0: usize,
    g1: usize,
    start: usize,
    gas: usize,
    scaling_gas: Option<usize>,
    with_density: bool,
    complement: bool,
}

/// The k-distribution with its source function: the solar spectrum (14 bands) or the Planck function (16 bands).
pub struct GasOptics<const B: usize = N_BAND> {
    pub ng: usize,
    neta: usize,
    ntemp: usize,
    npres: usize,
    ngas: usize,
    pub gas_names: Vec<String>,
    /// First and one-past-last g-point of each band.
    pub band_g: [(usize, usize); B],
    pub band_of_g: Vec<usize>,
    /// Band limits, cm-1.
    pub band_wavenumber: [(f64, f64); B],
    kmajor: Vec<f64>,        // [temp][pres][eta][g]
    krayl: [Vec<f64>; 2],    // [temp][eta][g]
    kminor: [Vec<f64>; 2],   // [temp][eta][contributor]
    ncontrib: [usize; 2],
    minor: [Vec<Minor>; 2],
    vmr_ref: Vec<f64>,       // [temp][gas+1][atm]
    flavors: Vec<[usize; 2]>,
    band_flavor: [[usize; 2]; B],
    press_ref_log0: f64,
    press_ref_log_delta: f64,
    press_trop: f64,
    pub press_min: f64,
    pub press_max: f64,
    temp_ref: Vec<f64>,
    solar_quiet: Vec<f64>,
    solar_facular: Vec<f64>,
    solar_sunspot: Vec<f64>,
    /// Solar irradiance per g-point at 1 AU, W m-2.
    pub solar: Vec<f64>,
    i_h2o: usize,
    planck_fraction: Vec<f64>, // [temp][pres][eta][g], longwave only
    planck: Vec<f64>,          // [band][temperature], W m-2 sr-1
}

#[derive(Clone, Copy, Default)]
struct Interp {
    jeta: [usize; 2],
    col_mix: [f64; 2],
    fminor: [[f64; 2]; 2],
    fmajor: [[[f64; 2]; 2]; 2],
}

/// Absorption and Rayleigh optical depths of one column, `[layer * ng + g]`, top of atmosphere first.
#[derive(Default, Clone)]
pub struct GasOpticalDepth {
    pub absorption: Vec<f64>,
    pub rayleigh: Vec<f64>,
    /// Longwave only: share of each g-point in the Planck emission of its band.
    pub planck_fraction: Vec<f64>,
}

#[inline(always)]
fn major_body(out: &mut [f64], k: [&[f64]; 8], w: [f64; 8]) {
    let n = out.len();
    let [a, b, c, d, e, f, g, h] = k.map(|s| &s[..n]);
    for i in 0..n {
        out[i] += (w[0] * a[i] + w[1] * b[i] + w[2] * c[i] + w[3] * d[i])
            + (w[4] * e[i] + w[5] * f[i] + w[6] * g[i] + w[7] * h[i]);
    }
}
#[inline(always)]
fn minor_body(out: &mut [f64], k: [&[f64]; 4], w: [f64; 4]) {
    let n = out.len();
    let [a, b, c, d] = k.map(|s| &s[..n]);
    for i in 0..n {
        out[i] += w[0] * a[i] + w[1] * b[i] + w[2] * c[i] + w[3] * d[i];
    }
}
dispatch! { fn add_major(out: &mut [f64], k: [&[f64]; 8], w: [f64; 8]) = major_body; }
dispatch! { fn add_minor(out: &mut [f64], k: [&[f64]; 4], w: [f64; 4]) = minor_body; }

impl GasOptics {
    /// The 112-g-point shortwave k-distribution shipped inside the crate.
    pub fn builtin() -> Self {
        Self::from_bytes(include_bytes!("../data/gas-sw-g112.bin")).expect("embedded coefficients")
    }
}

impl GasOptics<N_BAND_LW> {
    /// The 128-g-point longwave k-distribution shipped inside the crate.
    pub fn longwave() -> Self {
        Self::from_bytes(include_bytes!("../data/gas-lw-g128.bin")).expect("embedded coefficients")
    }

    /// Planck function of every band at a temperature, W m-2 sr-1.
    pub fn planck(&self, t: f64) -> [f64; N_BAND_LW] {
        let n = self.planck.len() / N_BAND_LW;
        let (lo, hi) = self.temp_limits();
        let x = (t - lo) * (n - 1) as f64 / (hi - lo);
        let j = (x as isize).clamp(0, n as isize - 2) as usize;
        let f = x - j as f64;
        std::array::from_fn(|b| self.planck[b * n + j] + f * (self.planck[b * n + j + 1] - self.planck[b * n + j]))
    }
}

impl<const B: usize> GasOptics<B> {
    pub fn from_bytes(bytes: &[u8]) -> Result<Self, String> {
        let t = Tables::parse(bytes)?;
        let d = t.dims("kmajor")?.to_vec();
        let (ntemp, npres, neta, ng) = (d[0], d[1] - 1, d[2], d[3]);
        let gas_names = t.text("gas_names")?;
        let ngas = gas_names.len();
        let find = |s: &str| gas_names.iter().position(|g| g == s);

        let lim = t.i32("bnd_limits_gpt")?;
        let wn = t.f64("bnd_limits_wavenumber")?;
        if lim.len() != 2 * B {
            return Err(format!("expected {B} bands, found {}", lim.len() / 2));
        }
        let longwave = B == N_BAND_LW;
        let solar = |n: &str| if longwave { Ok(vec![]) } else { t.f64(n) };
        let band_g: [(usize, usize); B] =
            std::array::from_fn(|b| (lim[2 * b] as usize - 1, lim[2 * b + 1] as usize));
        let mut band_of_g = vec![0; ng];
        for (b, &(s, e)) in band_g.iter().enumerate() {
            band_of_g[s..e].fill(b);
        }

        // Unique pairs of key species ("flavors"); a pair (0,0) is stored as (2,2) as in RRTMGP.
        let key = t.i32("key_species")?;
        let mut flavors: Vec<[usize; 2]> = vec![];
        let mut band_flavor = [[0; 2]; B];
        for (b, bf) in band_flavor.iter_mut().enumerate() {
            for (atm, slot) in bf.iter_mut().enumerate() {
                let i = 2 * (2 * b + atm);
                let mut p = [key[i] as usize, key[i + 1] as usize];
                if p == [0, 0] {
                    p = [2, 2];
                }
                *slot = flavors.iter().position(|f| *f == p).unwrap_or_else(|| {
                    flavors.push(p);
                    flavors.len() - 1
                });
            }
        }

        let (gas_minor, ident) = (t.text("gas_minor")?, t.text("identifier_minor")?);
        let minors = |s: &str| -> Result<Vec<Minor>, String> {
            let names = t.text(&format!("minor_gases_{s}"))?;
            let lims = t.i32(&format!("minor_limits_gpt_{s}"))?;
            let dens = t.i32(&format!("minor_scales_with_density_{s}"))?;
            let scal = t.text(&format!("scaling_gas_{s}"))?;
            let comp = t.i32(&format!("scale_by_complement_{s}"))?;
            let start = t.i32(&format!("kminor_start_{s}"))?;
            (0..names.len())
                .map(|i| {
                    let id = ident.iter().position(|x| *x == names[i]).ok_or("unknown minor gas")?;
                    Ok(Minor {
                        g0: lims[2 * i] as usize - 1,
                        g1: lims[2 * i + 1] as usize,
                        start: start[i] as usize - 1,
                        gas: find(&gas_minor[id]).ok_or("unknown minor gas")?,
                        scaling_gas: find(&scal[i]),
                        with_density: dens[i] != 0,
                        complement: comp[i] != 0,
                    })
                })
                .collect()
        };

        let press_ref = t.f64("press_ref")?;
        let (pmax, pmin) = (press_ref[0], press_ref[npres - 1]);
        let mut me = Self {
            ng,
            neta,
            ntemp,
            npres,
            ngas,
            i_h2o: find("h2o").ok_or("h2o missing")?,
            band_g,
            band_of_g,
            band_wavenumber: std::array::from_fn(|b| (wn[2 * b], wn[2 * b + 1])),
            kmajor: t.f64("kmajor")?,
            krayl: [solar("rayl_lower")?, solar("rayl_upper")?],
            kminor: [t.f64("kminor_lower")?, t.f64("kminor_upper")?],
            ncontrib: [t.dims("kminor_lower")?[2], t.dims("kminor_upper")?[2]],
            minor: [minors("lower")?, minors("upper")?],
            vmr_ref: t.f64("vmr_ref")?,
            flavors,
            band_flavor,
            press_ref_log0: pmax.ln(),
            press_ref_log_delta: (pmin.ln() - pmax.ln()) / (npres - 1) as f64,
            press_trop: t.scalar("press_ref_trop")?.ln().exp(),
            press_min: pmin,
            press_max: pmax,
            temp_ref: t.f64("temp_ref")?,
            solar_quiet: solar("solar_source_quiet")?,
            solar_facular: solar("solar_source_facular")?,
            solar_sunspot: solar("solar_source_sunspot")?,
            solar: vec![],
            planck_fraction: if longwave { t.f64("plank_fraction")? } else { vec![] },
            planck: if longwave { t.f64("totplnk")? } else { vec![] },
            gas_names,
        };
        if !longwave {
            me.set_solar_variability(t.scalar("mg_default")?, t.scalar("sb_default")?);
        }
        Ok(me)
    }

    /// Spectral solar irradiance from the NRLSSI2 facular (Mg) and sunspot (SB) indices.
    pub fn set_solar_variability(&mut self, mg: f64, sb: f64) {
        self.solar = (0..self.ng)
            .map(|g| {
                self.solar_quiet[g]
                    + (mg - 0.1495954) * self.solar_facular[g]
                    + (sb - 0.00066696) * self.solar_sunspot[g]
            })
            .collect();
    }

    /// Scale the solar spectrum to a total irradiance (W m-2 at 1 AU), keeping its shape.
    pub fn set_tsi(&mut self, tsi: f64) {
        let f = tsi / self.solar.iter().sum::<f64>();
        self.solar.iter_mut().for_each(|s| *s *= f);
    }

    pub fn temp_limits(&self) -> (f64, f64) {
        (self.temp_ref[0], self.temp_ref[self.ntemp - 1])
    }

    /// Gas optical depths of one column.
    ///
    /// * `p_lev` interface pressures (Pa), `nlay + 1`, top first; `p_lay`, `t_lay` layer means
    /// * `vmr` volume mixing ratio of every gas in [`Self::gas_names`], relative to dry air,
    ///   `[gas * nlay + layer]`
    pub fn optical_depth(
        &self,
        p_lev: &[f64],
        p_lay: &[f64],
        t_lay: &[f64],
        vmr: &[f64],
        out: &mut GasOpticalDepth,
    ) {
        let (nlay, ng, neta) = (p_lay.len(), self.ng, self.neta);
        assert!(p_lev.len() == nlay + 1 && t_lay.len() == nlay && vmr.len() == nlay * self.ngas);
        let longwave = !self.planck_fraction.is_empty();
        out.rayleigh.clear();
        out.planck_fraction.clear();
        out.absorption.clear();
        out.absorption.resize(nlay * ng, 0.0);
        if longwave { &mut out.planck_fraction } else { &mut out.rayleigh }.resize(nlay * ng, 0.0);
        let dt_inv = 1.0 / (self.temp_ref[1] - self.temp_ref[0]);
        let mut col = vec![0.0; self.ngas + 1];
        let mut interp = vec![Interp::default(); self.flavors.len()];

        for l in 0..nlay {
            // Column amounts, molecules cm-2 (index 0: dry air).
            let h2o = vmr[self.i_h2o * nlay + l];
            let fact = 1.0 / (1.0 + h2o);
            let m_air = (M_DRY + M_H2O * h2o) * fact;
            let dp = (p_lev[l + 1] - p_lev[l]).abs();
            col[0] = dp / GRAVITY * AVOGADRO * fact / m_air * 1e-4;
            for g in 0..self.ngas {
                col[g + 1] = vmr[g * nlay + l] * col[0];
            }

            // Position in the temperature and log-pressure grids.
            let (p, t) = (p_lay[l], t_lay[l]);
            let jt = (((t - self.temp_ref[0]) * dt_inv) as isize).clamp(0, self.ntemp as isize - 2) as usize;
            let ft = (t - self.temp_ref[jt]) * dt_inv;
            let loc = (p.ln() - self.press_ref_log0) / self.press_ref_log_delta;
            let jp = (loc as isize).clamp(0, self.npres as isize - 2) as usize;
            let fp = loc - jp as f64;
            let atm = usize::from(p <= self.press_trop); // 0 lower, 1 upper atmosphere

            // Binary species parameter for each pair of key species.
            for (f, it) in self.flavors.iter().zip(interp.iter_mut()) {
                for i in 0..2 {
                    let r = |g: usize| self.vmr_ref[((jt + i) * (self.ngas + 1) + g) * 2 + atm];
                    let mix = col[f[0]] + r(f[0]) / r(f[1]) * col[f[1]];
                    let eta = if mix > 2.0 * f64::MIN_POSITIVE { col[f[0]] / mix } else { 0.5 };
                    let loc = eta * (neta - 1) as f64;
                    let j = (loc as usize).min(neta - 2);
                    let fe = loc - j as f64;
                    let w = if i == 0 { 1.0 - ft } else { ft };
                    it.jeta[i] = j;
                    it.col_mix[i] = mix;
                    it.fminor[i] = [(1.0 - fe) * w, fe * w];
                    it.fmajor[i] = [
                        [(1.0 - fp) * it.fminor[i][0], (1.0 - fp) * it.fminor[i][1]],
                        [fp * it.fminor[i][0], fp * it.fminor[i][1]],
                    ];
                }
            }

            let tau = &mut out.absorption[l * ng..(l + 1) * ng];
            let col_ray = col[self.i_h2o + 1] + col[0];
            for (b, &(s, e)) in self.band_g.iter().enumerate() {
                let it = &interp[self.band_flavor[b][atm]];
                // Major species; the lower and upper tables are offset by one pressure level.
                let at = |i: usize, ip: usize, ie: usize| (((jt + i) * (self.npres + 1) + jp + atm + ip) * neta + it.jeta[i] + ie) * ng;
                let k = |i: usize, ip: usize, ie: usize| {
                    let o = at(i, ip, ie);
                    &self.kmajor[o + s..o + e]
                };
                let w = |i: usize, ip: usize, ie: usize| it.col_mix[i] * it.fmajor[i][ip][ie];
                add_major(
                    &mut tau[s..e],
                    [k(0, 0, 0), k(0, 0, 1), k(0, 1, 0), k(0, 1, 1), k(1, 0, 0), k(1, 0, 1), k(1, 1, 0), k(1, 1, 1)],
                    [w(0, 0, 0), w(0, 0, 1), w(0, 1, 0), w(0, 1, 1), w(1, 0, 0), w(1, 0, 1), w(1, 1, 0), w(1, 1, 1)],
                );
                if longwave {
                    let k = |i: usize, ip: usize, ie: usize| {
                        let o = at(i, ip, ie);
                        &self.planck_fraction[o + s..o + e]
                    };
                    let w = |i: usize, ip: usize, ie: usize| it.fmajor[i][ip][ie];
                    add_major(
                        &mut out.planck_fraction[l * ng..][s..e],
                        [k(0, 0, 0), k(0, 0, 1), k(0, 1, 0), k(0, 1, 1), k(1, 0, 0), k(1, 0, 1), k(1, 1, 0), k(1, 1, 1)],
                        [w(0, 0, 0), w(0, 0, 1), w(0, 1, 0), w(0, 1, 1), w(1, 0, 0), w(1, 0, 1), w(1, 1, 0), w(1, 1, 1)],
                    );
                    continue;
                }
                let ray = &mut out.rayleigh[l * ng..(l + 1) * ng];
                let kr = |i: usize, ie: usize| {
                    let o = ((jt + i) * neta + it.jeta[i] + ie) * ng;
                    &self.krayl[atm][o + s..o + e]
                };
                let wr = |i: usize, ie: usize| it.fminor[i][ie] * col_ray;
                add_minor(&mut ray[s..e], [kr(0, 0), kr(0, 1), kr(1, 0), kr(1, 1)], [wr(0, 0), wr(0, 1), wr(1, 0), wr(1, 1)]);
            }

            // Minor species and continua.
            let (nc, km) = (self.ncontrib[atm], &self.kminor[atm]);
            for m in &self.minor[atm] {
                let mut scale = col[m.gas + 1];
                if scale == 0.0 {
                    continue;
                }
                if m.with_density {
                    scale *= 0.01 * p / t;
                    if let Some(sg) = m.scaling_gas {
                        let vf = 1.0 / col[0];
                        let dry = 1.0 / (1.0 + col[self.i_h2o + 1] * vf);
                        let x = col[sg + 1] * vf * dry;
                        scale *= if m.complement { 1.0 - x } else { x };
                    }
                }
                let it = &interp[self.band_flavor[self.band_of_g[m.g0]][atm]];
                let n = m.g1 - m.g0;
                let k = |i: usize, ie: usize| {
                    let o = ((jt + i) * neta + it.jeta[i] + ie) * nc + m.start;
                    &km[o..o + n]
                };
                let w = |i: usize, ie: usize| it.fminor[i][ie] * scale;
                add_minor(&mut tau[m.g0..m.g1], [k(0, 0), k(0, 1), k(1, 0), k(1, 1)], [w(0, 0), w(0, 1), w(1, 0), w(1, 1)]);
            }
        }
    }
}
