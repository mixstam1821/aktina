//! Thermal (longwave) radiation: Planck sources, a multi-angle solver with cloud scattering, cloud overlap.
//!
//! `layer_body` is a port of `lw_source_noscat` (linear-in-optical-depth source, Clough et al. 1992), and
//! `up_scatter_body` and `down_scatter_body` of `lw_transport_1rescl` (Tang et al. 2018), from
//! `mo_rte_solver_kernels.F90` of RTE+RRTMGP (BSD-3-Clause). Planck sources follow `compute_Planck_source`. The angles are
//! the Gauss-Jacobi quadrature of Hogan (2024).
//!
//! Radiances are W m-2 sr-1; a flux is `pi * weight * radiance` summed over the angles. Arrays are
//! `[layer * ng + g]`, layer 0 at the top of the atmosphere.

use crate::atmosphere::Atmosphere;
use crate::ecckd::EcCkd;
use crate::gas_optics::{GasOpticalDepth, GasOptics, N_BAND_LW};
use crate::particles::{CloudSpectral, Optics, ParticleOptics};
use crate::simd::{dispatch, exp_neg};
use crate::solver::{LayerRef, Regions, N_REGION};
use std::f64::consts::PI;

/// Longwave boundary fluxes, W m-2.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct LwFluxes {
    /// Outgoing longwave radiation (OLR) at the top of the atmosphere.
    pub toa_up: f64,
    /// Downwelling at the surface.
    pub sfc_down: f64,
    /// Upwelling at the surface: emitted and reflected.
    pub sfc_up: f64,
}

impl LwFluxes {
    /// Net downward flux at the surface (usually negative: the surface loses heat).
    pub fn sfc_net(&self) -> f64 {
        self.sfc_down - self.sfc_up
    }
    /// Net downward flux into the atmosphere; negative means that the air cools.
    pub fn atmosphere_absorbed(&self) -> f64 {
        self.sfc_up - self.sfc_down - self.toa_up
    }
    fn add(&mut self, w: f64, o: &LwFluxes) {
        self.toa_up += w * o.toa_up;
        self.sfc_down += w * o.sfc_down;
        self.sfc_up += w * o.sfc_up;
    }
}

#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct LwOutput {
    pub all: LwFluxes,
    /// Same without clouds.
    pub clear: LwFluxes,
}

/// Secants and weights of 1 to 4 angles (Hogan 2024, doi:10.1002/qj.4598, table 1).
pub fn quadrature(n: usize) -> &'static [(f64, f64)] {
    const A: [&[(f64, f64)]; 4] = [
        &[(1.0 / 0.6096748751, 1.0)],
        &[(1.0 / 0.2509907356, 0.2300253764), (1.0 / 0.7908473988, 0.7699746236)],
        &[(1.0 / 0.1024922169, 0.0437820218), (1.0 / 0.4417960320, 0.3875796738), (1.0 / 0.8633751621, 0.5686383044)],
        &[
            (1.0 / 0.0454586727, 0.0092068785),
            (1.0 / 0.2322334416, 0.1285704278),
            (1.0 / 0.5740198775, 0.4323381850),
            (1.0 / 0.9030775973, 0.4298845087),
        ],
    ];
    A[n - 1]
}

/// Transmission and emission of layers along a slant path.
#[inline(always)]
fn layer_body(tau: &[f64], sec: f64, lay: &[f64], top: &[f64], bot: &[f64], trans: &mut [f64], sdn: &mut [f64], sup: &mut [f64]) {
    let n = trans.len();
    let (tau, lay, top, bot) = (&tau[..n], &lay[..n], &top[..n], &bot[..n]);
    let (sdn, sup) = (&mut sdn[..n], &mut sup[..n]);
    const THIN: f64 = 1.220703125e-4; // fourth root of the machine precision
    for i in 0..n {
        let x = tau[i] * sec;
        let t = exp_neg(-x);
        let thick = (1.0 - t) / if x > THIN { x } else { THIN } - t;
        let thin = x * (0.5 + x * (-1.0 / 3.0 + x * 0.125));
        let f = if x > THIN { thick } else { thin };
        let e = 1.0 - t;
        trans[i] = t;
        sdn[i] = e * bot[i] + 2.0 * f * (lay[i] - bot[i]);
        sup[i] = e * top[i] + 2.0 * f * (lay[i] - top[i]);
    }
}

/// `out = trans * out + src`
#[inline(always)]
fn step_body(trans: &[f64], src: &[f64], out: &mut [f64]) {
    let n = out.len();
    let (trans, src) = (&trans[..n], &src[..n]);
    for i in 0..n {
        out[i] = trans[i] * out[i] + src[i];
    }
}

/// The same with light scattered into the path from the opposite direction. `other` is the opposite radiance at
/// the top of the layer; `own` and `opp` are the emission in and against the direction of travel.
#[inline(always)]
fn scatter_body(trans: &[f64], own: &[f64], opp: &[f64], cn: &[f64], other: &[f64], out: &mut [f64]) {
    let n = out.len();
    let (trans, own, opp, cn, other) = (&trans[..n], &own[..n], &opp[..n], &cn[..n], &other[..n]);
    for i in 0..n {
        let t = trans[i];
        out[i] = t * out[i] + own[i] + cn[i] * ((1.0 - t * t) * other[i] - t * opp[i] - own[i]);
    }
}

#[inline(always)]
fn axpy_body(w: f64, x: &[f64], out: &mut [f64]) {
    let x = &x[..out.len()];
    for i in 0..out.len() {
        out[i] += w * x[i];
    }
}

dispatch! { fn layer(tau: &[f64], sec: f64, lay: &[f64], top: &[f64], bot: &[f64], trans: &mut [f64], sdn: &mut [f64], sup: &mut [f64]) = layer_body; }
dispatch! { fn step(trans: &[f64], src: &[f64], out: &mut [f64]) = step_body; }
dispatch! { fn scatter(trans: &[f64], own: &[f64], opp: &[f64], cn: &[f64], other: &[f64], out: &mut [f64]) = scatter_body; }
dispatch! { fn axpy(w: f64, x: &[f64], out: &mut [f64]) = axpy_body; }

/// Planck emission of a column, W m-2 sr-1 per g-point.
#[derive(Default, Clone)]
pub struct Sources {
    pub lay: Vec<f64>,
    /// `nlay + 1` levels.
    pub lev: Vec<f64>,
    pub sfc: Vec<f64>,
}

/// A stack of layers: optical properties and, for every angle, transmission and emission.
#[derive(Default, Clone)]
pub struct LwSlab {
    nlay: usize,
    /// Optical depth after rescaling for scattering.
    tau: Vec<f64>,
    /// Scattering coefficient, 0 without scattering.
    cn: Vec<f64>,
    scatters: bool,
    trans: Vec<f64>,
    sdn: Vec<f64>,
    sup: Vec<f64>,
}

impl LwSlab {
    fn resize(&mut self, nlay: usize, ng: usize, angles: usize) {
        self.nlay = nlay;
        self.scatters = false;
        for (v, n) in [(&mut self.tau, 1), (&mut self.cn, 1), (&mut self.trans, angles), (&mut self.sdn, angles), (&mut self.sup, angles)] {
            v.resize(nlay * ng * n, 0.0); // every value is set before use
        }
    }

    /// Set one value from the absorption optical depth of the gases, and the optics of cloud and aerosol.
    #[inline]
    fn set(&mut self, i: usize, absorption: f64, cloud: Optics, scattering: bool) {
        if scattering && cloud.ts > 0.0 {
            // Tang et al. (2018): light scattered backward leaves the beam, the rest stays in it.
            let back = 0.5 * (cloud.ts - cloud.tsg);
            let t = absorption + cloud.t - cloud.ts + back;
            self.tau[i] = t;
            self.cn[i] = 0.4 * back / t;
            self.scatters = true;
        } else {
            self.tau[i] = absorption + cloud.t - cloud.ts;
            self.cn[i] = 0.0;
        }
    }

    /// `first(j)` is the layer of the whole column that slab layer `j` belongs to.
    fn emit(&mut self, ng: usize, angles: &[(f64, f64)], src: &Sources, column_layer: impl Fn(usize) -> usize) {
        for (a, &(sec, _)) in angles.iter().enumerate() {
            for j in 0..self.nlay {
                let l = column_layer(j);
                let r = j * ng..(j + 1) * ng;
                let ra = (a * self.nlay + j) * ng..(a * self.nlay + j + 1) * ng;
                layer(&self.tau[r], sec, &src.lay[l * ng..(l + 1) * ng], &src.lev[l * ng..(l + 1) * ng], &src.lev[(l + 1) * ng..(l + 2) * ng],
                    &mut self.trans[ra.clone()], &mut self.sdn[ra.clone()], &mut self.sup[ra]);
            }
        }
    }

    fn at(&self, a: usize, j: usize, ng: usize) -> std::ops::Range<usize> {
        (a * self.nlay + j) * ng..(a * self.nlay + j + 1) * ng
    }
}

/// Radiance profiles of one angle.
#[derive(Default, Clone)]
struct Radiance {
    /// Downward and upward, `[level][region][g]`.
    down: Vec<f64>,
    up: Vec<f64>,
}

fn sum(v: &[f64]) -> f64 {
    v.iter().sum()
}

/// Two consecutive levels of an array: (upper, lower).
fn pair(v: &mut [f64], l: usize, row: usize) -> (&mut [f64], &mut [f64]) {
    let (a, b) = v.split_at_mut((l + 1) * row);
    (&mut a[l * row..], &mut b[..row])
}

/// Solve one independent column. `keep` receives the profiles `(pi * weight, down, up)` of every angle.
fn solve_scene(ng: usize, slabs: &[LwSlab], layers: &[LayerRef], emissivity: f64, sfc: &[f64], angles: &[(f64, f64)], r: &mut Radiance, mut keep: impl FnMut(f64, &[f64], &[f64])) -> LwFluxes {
    let n = layers.len();
    for v in [&mut r.down, &mut r.up] {
        v.clear();
        v.resize((n + 1) * ng, 0.0);
    }
    let any = layers.iter().any(|&(s, _)| slabs[s].scatters);
    let mut out = LwFluxes::default();
    for (a, &(_, w)) in angles.iter().enumerate() {
        r.down[..ng].fill(0.0);
        for (l, &(s, j)) in layers.iter().enumerate() {
            let (s, q) = (&slabs[s], slabs[s].at(a, j, ng));
            let (hi, lo) = pair(&mut r.down, l, ng);
            lo.copy_from_slice(hi);
            step(&s.trans[q.clone()], &s.sdn[q], lo);
        }
        for i in 0..ng {
            r.up[n * ng + i] = emissivity * sfc[i] + (1.0 - emissivity) * r.down[n * ng + i];
        }
        for (l, &(s, j)) in layers.iter().enumerate().rev() {
            let (s, q) = (&slabs[s], slabs[s].at(a, j, ng));
            let (hi, lo) = pair(&mut r.up, l, ng);
            hi.copy_from_slice(lo);
            if s.scatters {
                scatter(&s.trans[q.clone()], &s.sup[q.clone()], &s.sdn[q], &s.cn[j * ng..], &r.down[l * ng..], hi);
            } else {
                step(&s.trans[q.clone()], &s.sup[q], hi);
            }
        }
        if any {
            for (l, &(s, j)) in layers.iter().enumerate() {
                let (s, q) = (&slabs[s], slabs[s].at(a, j, ng));
                let (hi, lo) = pair(&mut r.down, l, ng);
                lo.copy_from_slice(hi);
                if s.scatters {
                    scatter(&s.trans[q.clone()], &s.sdn[q.clone()], &s.sup[q], &s.cn[j * ng..], &r.up[l * ng..], lo);
                } else {
                    step(&s.trans[q.clone()], &s.sdn[q], lo);
                }
            }
        }
        let f = PI * w;
        let down = sum(&r.down[n * ng..]);
        out.add(f, &LwFluxes { toa_up: sum(&r.up[..ng]), sfc_down: down, sfc_up: emissivity * sum(sfc) + (1.0 - emissivity) * down });
        keep(f, &r.down, &r.up);
    }
    out
}

/// Partly cloudy column with the three regions of Tripleclouds: slab 0 holds all layers without cloud, slabs 1 and 2
/// the thin and thick cloudy regions. Radiances are area-weighted on the way down and region means on the way up.
fn solve_regions(ng: usize, slabs: &[LwSlab], g: &Regions, emissivity: f64, sfc: &[f64], angles: &[(f64, f64)], r: &mut Radiance) -> LwFluxes {
    const N: usize = N_REGION;
    let n = g.fraction.len();
    let row = N * ng;
    for v in [&mut r.down, &mut r.up] {
        v.clear();
        v.resize((n + 1) * row, 0.0);
    }
    let find = |l: usize, k: usize| match (k, g.cloudy[l]) {
        (0, _) | (_, None) => (0, l),
        (k, Some(c)) => (k, c),
    };
    let regions = |l: usize| (0..N).filter(move |&k| g.fraction[l][k] > 0.0);
    let mut out = LwFluxes::default();
    // Region means entering each layer from above, and leaving it upward.
    let mut enter = vec![0.0; n * row];
    let mut leave = vec![0.0; n * row];
    for (a, &(_, w)) in angles.iter().enumerate() {
        let any = slabs[..3].iter().any(|s| s.scatters);
        let mut toa = 0.0;
        for pass in 0..if any { 2 } else { 1 } {
            // Down. `r.down[level]` holds region means just above the interface.
            r.down[..row].fill(0.0);
            for l in 0..n {
                let upper = if l == 0 { [1.0, 0.0, 0.0] } else { g.fraction[l - 1] };
                let inn = &mut enter[l * row..(l + 1) * row];
                inn.fill(0.0);
                for lo in regions(l) {
                    for hi in 0..N {
                        let t = g.transfer[l][lo][hi] * upper[hi] / g.fraction[l][lo];
                        if t != 0.0 {
                            axpy(t, &r.down[l * row + hi * ng..l * row + (hi + 1) * ng], &mut inn[lo * ng..(lo + 1) * ng]);
                        }
                    }
                }
                let to = &mut r.down[(l + 1) * row..(l + 2) * row];
                to.copy_from_slice(inn);
                for k in regions(l) {
                    let (s, j) = find(l, k);
                    let (s, q, z) = (&slabs[s], slabs[s].at(a, j, ng), k * ng..(k + 1) * ng);
                    if pass == 1 && s.scatters {
                        scatter(&s.trans[q.clone()], &s.sdn[q.clone()], &s.sup[q], &s.cn[j * ng..], &leave[l * row + k * ng..], &mut to[z]);
                    } else {
                        step(&s.trans[q.clone()], &s.sdn[q], &mut to[z]);
                    }
                }
            }
            if pass == 1 {
                break;
            }
            // Up. `r.up[level]` holds region means just above the interface, i.e. in the regions of the layer above.
            for i in 0..row {
                r.up[n * row + i] = emissivity * sfc[i % ng] + (1.0 - emissivity) * r.down[n * row + i];
            }
            for l in (0..n).rev() {
                let to = &mut leave[l * row..(l + 1) * row];
                to.copy_from_slice(&r.up[(l + 1) * row..(l + 2) * row]);
                for k in regions(l) {
                    let (s, j) = find(l, k);
                    let (s, q, z) = (&slabs[s], slabs[s].at(a, j, ng), k * ng..(k + 1) * ng);
                    if s.scatters {
                        scatter(&s.trans[q.clone()], &s.sup[q.clone()], &s.sdn[q], &s.cn[j * ng..], &enter[l * row + k * ng..], &mut to[z]);
                    } else {
                        step(&s.trans[q.clone()], &s.sup[q], &mut to[z]);
                    }
                }
                let above = &mut r.up[l * row..(l + 1) * row];
                above.fill(0.0);
                for hi in 0..N {
                    for lo in regions(l) {
                        let t = g.transfer[l][lo][hi];
                        if t != 0.0 {
                            axpy(t, &to[lo * ng..(lo + 1) * ng], &mut above[hi * ng..(hi + 1) * ng]);
                        }
                    }
                }
            }
            toa = sum(&r.up[..ng]);
        }
        let last = g.fraction[n - 1];
        let down: f64 = (0..N).map(|k| last[k] * sum(&r.down[n * row + k * ng..n * row + (k + 1) * ng])).sum();
        out.add(PI * w, &LwFluxes { toa_up: toa, sfc_down: down, sfc_up: emissivity * sum(sfc) + (1.0 - emissivity) * down });
    }
    out
}

/// Scratch memory, reused between columns.
#[derive(Default)]
pub struct LwWorkspace {
    gas: GasOpticalDepth,
    src: Sources,
    slabs: Vec<LwSlab>,
    r: Radiance,
}

/// Longwave optics tables and settings.
pub struct Longwave {
    pub gas: GasOptics<N_BAND_LW>,
    pub particles: ParticleOptics<N_BAND_LW>,
    /// Used instead of `gas` when present.
    pub ckd: Option<EcCkd>,
    /// Angles of the quadrature, 1-4.
    pub angles: usize,
    /// Scattering by clouds and aerosol.
    pub scattering: bool,
}

/// One cloud for [`Longwave::run`]: optical depth per layer and g-point.
pub(crate) struct LwCloud<'a> {
    pub layers: std::ops::Range<usize>,
    pub share: &'a [f64],
    /// Optics of the whole cloud per g-point.
    pub optics: Vec<Optics>,
}

/// How clouds fill the column.
pub(crate) enum LwSky<'a> {
    /// Cloud combinations with the area of each; the rest is `clear`.
    Scenes { clear: f64, clouds: Vec<LwCloud<'a>>, cloudy: &'a [(f64, Vec<usize>)] },
    /// Tripleclouds; `optics(layer, g)` of the mean cloud and the factors of the two regions.
    Regions { regions: &'a Regions, scaling: &'a [[f64; 2]], optics: &'a dyn Fn(usize, usize) -> Optics },
}

/// Present-day mole fractions of the halocarbons, which absorb in the atmospheric window.
const HALOCARBONS: [(&str, f64); 6] =
    [("cfc11", 218e-12), ("cfc12", 490e-12), ("cfc22", 248e-12), ("ccl4", 75e-12), ("cf4", 88e-12), ("hfc134a", 125e-12)];

impl Longwave {
    pub fn builtin() -> Self {
        Self { gas: GasOptics::longwave(), particles: ParticleOptics::longwave(), ckd: None, angles: 2, scattering: true }
    }

    /// With the 32-g-point tables of ECMWF.
    pub fn ecckd() -> Self {
        Self { ckd: Some(EcCkd::longwave()), particles: ParticleOptics::<N_BAND_LW>::ecckd(), ..Self::builtin() }
    }

    pub fn ng(&self) -> usize {
        self.ckd.as_ref().map_or(self.gas.ng, |c| c.ng)
    }

    /// Mean of band values at a g-point.
    fn at_g(&self, b: &[Optics; N_BAND_LW], g: usize) -> Optics {
        match &self.ckd {
            None => b[self.gas.band_of_g[g]],
            Some(c) => c.band_share[g * N_BAND_LW..(g + 1) * N_BAND_LW].iter().zip(b).fold(Optics::default(), |mut s, (w, o)| {
                s += Optics { t: w * o.t, ts: w * o.ts, tsg: w * o.tsg };
                s
            }),
        }
    }

    /// Gas optical depth and Planck sources of an atmosphere.
    fn prepare_atmosphere(&self, atm: &Atmosphere, skin: f64, ws: &mut LwWorkspace) {
        let nlay = atm.t.len();
        let p_lay: Vec<f64> = (0..nlay).map(|l| atm.p_lay(l)).collect();
        let t_lev = atm.level_temperatures();
        let Some(c) = &self.ckd else {
            return self.prepare(&atm.p_lev, &p_lay, &atm.t, &t_lev, skin, &self.mixing_ratios(atm), ws);
        };
        c.optical_depth(&atm.p_lev, &p_lay, &atm.t, &atm.h2o, |n, l| atm.mole_ratio(n, l), &mut ws.gas.absorption, &mut ws.gas.rayleigh);
        let s = &mut ws.src;
        for (v, t) in [(&mut s.lay, atm.t.as_slice()), (&mut s.lev, &t_lev), (&mut s.sfc, &[skin])] {
            v.resize(t.len() * c.ng, 0.0);
            for (row, t) in v.chunks_exact_mut(c.ng).zip(t) {
                c.planck(*t, row);
                row.iter_mut().for_each(|x| *x /= PI);
            }
        }
    }

    /// Volume mixing ratios in the order of the gas tables, `[gas * nlay + layer]`.
    pub fn mixing_ratios(&self, atm: &Atmosphere) -> Vec<f64> {
        let nlay = atm.t.len();
        let mut vmr = vec![0.0; nlay * self.gas.gas_names.len()];
        for (g, name) in self.gas.gas_names.iter().enumerate() {
            let row = &mut vmr[g * nlay..(g + 1) * nlay];
            match name.as_str() {
                "h2o" => row.copy_from_slice(&atm.h2o),
                "o3" => row.copy_from_slice(&atm.o3),
                "co2" => row.fill(atm.co2),
                "ch4" => row.fill(atm.ch4),
                "n2o" => row.fill(atm.n2o),
                "o2" => row.fill(atm.o2),
                "n2" => row.fill(atm.n2),
                n => row.fill(HALOCARBONS.iter().find(|h| h.0 == n).map_or(0.0, |h| h.1)),
            }
        }
        vmr
    }

    /// Gas optical depth and Planck sources of a column.
    fn prepare(&self, p_lev: &[f64], p_lay: &[f64], t_lay: &[f64], t_lev: &[f64], skin: f64, vmr: &[f64], ws: &mut LwWorkspace) {
        let (ng, nlay) = (self.gas.ng, t_lay.len());
        let (lo, hi) = self.gas.temp_limits();
        let p: Vec<f64> = p_lay.iter().map(|p| p.clamp(self.gas.press_min, self.gas.press_max)).collect();
        let t: Vec<f64> = t_lay.iter().map(|t| t.clamp(lo, hi)).collect();
        self.gas.optical_depth(p_lev, &p, &t, vmr, &mut ws.gas);
        let f = &ws.gas.planck_fraction;
        let s = &mut ws.src;
        for (v, n) in [(&mut s.lay, nlay), (&mut s.lev, nlay + 1), (&mut s.sfc, 1)] {
            v.clear();
            v.resize(n * ng, 0.0);
        }
        let fill = |out: &mut [f64], t: f64, share: &dyn Fn(usize) -> f64| {
            let b = self.gas.planck(t.clamp(lo, hi));
            for g in 0..ng {
                out[g] = share(g) * b[self.gas.band_of_g[g]];
            }
        };
        for l in 0..nlay {
            fill(&mut s.lay[l * ng..(l + 1) * ng], t[l], &|g| f[l * ng + g]);
        }
        for l in 0..=nlay {
            // Between two layers: the geometric mean of their g-point shares.
            let share = |g: usize| match l {
                0 => f[g],
                l if l == nlay => f[(nlay - 1) * ng + g],
                l => (f[(l - 1) * ng + g] * f[l * ng + g]).sqrt(),
            };
            fill(&mut s.lev[l * ng..(l + 1) * ng], t_lev[l], &share);
        }
        fill(&mut s.sfc, skin, &|g| f[(nlay - 1) * ng + g]);
    }

    /// Gas absorption and Planck sources of a column, to check the solver with other codes.
    pub fn gas_and_sources(&self, atm: &Atmosphere, skin: f64) -> (Vec<f64>, Sources) {
        let mut ws = LwWorkspace::default();
        self.prepare_atmosphere(atm, skin, &mut ws);
        (ws.gas.absorption, ws.src)
    }

    /// Fluxes at every level of one homogeneous column: (up, down), top first. `particle(layer, g)` gives cloud optics
    /// and the absorption optical depth of aerosol.
    pub fn flux_profile(&self, p_lev: &[f64], p_lay: &[f64], t_lay: &[f64], t_lev: &[f64], skin: f64, emissivity: f64, vmr: &[f64], particle: impl Fn(usize, usize) -> (Optics, f64)) -> (Vec<f64>, Vec<f64>) {
        let mut ws = LwWorkspace::default();
        self.prepare(p_lev, p_lay, t_lay, t_lev, skin, vmr, &mut ws);
        let (ng, nlay, angles) = (self.gas.ng, t_lay.len(), quadrature(self.angles));
        let mut s = LwSlab::default();
        s.resize(nlay, ng, angles.len());
        for l in 0..nlay {
            for g in 0..ng {
                let (c, a) = particle(l, g);
                s.set(l * ng + g, ws.gas.absorption[l * ng + g] + a, c, self.scattering);
            }
        }
        s.emit(ng, angles, &ws.src, |j| j);
        let layers: Vec<LayerRef> = (0..nlay).map(|l| (0, l)).collect();
        let (mut up, mut down) = (vec![0.0; nlay + 1], vec![0.0; nlay + 1]);
        solve_scene(ng, &[s], &layers, emissivity, &ws.src.sfc, angles, &mut ws.r, |w, d, u| {
            for l in 0..=nlay {
                down[l] += w * sum(&d[l * ng..(l + 1) * ng]);
                up[l] += w * sum(&u[l * ng..(l + 1) * ng]);
            }
        });
        (up, down)
    }

    /// Boundary fluxes of a column. `aerosol[layer][band]` may be empty for none.
    pub(crate) fn run(&self, atm: &Atmosphere, skin: f64, emissivity: f64, aerosol: &[[Optics; N_BAND_LW]], sky: &LwSky, ws: &mut LwWorkspace) -> LwOutput {
        let (ng, nlay, angles) = (self.ng(), atm.t.len(), quadrature(self.angles));
        self.prepare_atmosphere(atm, skin, ws);
        let count = match sky {
            LwSky::Scenes { clouds, .. } => 1 + clouds.len(),
            LwSky::Regions { .. } => 3,
        };
        if ws.slabs.len() < count {
            ws.slabs.resize_with(count, LwSlab::default);
        }
        let slabs = &mut ws.slabs;
        let abs = &ws.gas.absorption;
        slabs[0].resize(nlay, ng, angles.len());
        // Aerosol is part of every slab, and scatters like cloud.
        let hazes: Vec<Optics> = aerosol.iter().flat_map(|a| (0..ng).map(|g| self.at_g(a, g))).collect();
        let haze = |l: usize, g: usize| if hazes.is_empty() { Optics::default() } else { hazes[l * ng + g] };
        if aerosol.is_empty() {
            slabs[0].tau.copy_from_slice(abs);
        } else {
            for l in 0..nlay {
                for g in 0..ng {
                    slabs[0].set(l * ng + g, abs[l * ng + g], haze(l, g), self.scattering);
                }
            }
        }
        slabs[0].emit(ng, angles, &ws.src, |j| j);
        let layers: Vec<LayerRef> = (0..nlay).map(|l| (0, l)).collect();
        let sfc = &ws.src.sfc;
        let mut out = LwOutput { clear: solve_scene(ng, slabs, &layers, emissivity, sfc, angles, &mut ws.r, |_, _, _| {}), ..Default::default() };
        match sky {
            LwSky::Scenes { clear, clouds, cloudy } => {
                for (s, c) in slabs[1..].iter_mut().zip(clouds) {
                    s.resize(c.layers.len(), ng, angles.len());
                    for (j, l) in c.layers.clone().enumerate() {
                        for g in 0..ng {
                            let (o, f) = (c.optics[g], c.share[j]);
                            let mut p = haze(l, g);
                            p += Optics { t: f * o.t, ts: f * o.ts, tsg: f * o.tsg };
                            s.set(j * ng + g, abs[l * ng + g], p, self.scattering);
                        }
                    }
                    s.emit(ng, angles, &ws.src, |j| c.layers.start + j);
                }
                out.all.add(*clear, &out.clear);
                for (area, members) in *cloudy {
                    let mut layers = layers.clone();
                    for &c in members {
                        for (j, l) in clouds[c].layers.clone().enumerate() {
                            layers[l] = (c + 1, j);
                        }
                    }
                    let f = solve_scene(ng, slabs, &layers, emissivity, sfc, angles, &mut ws.r, |_, _, _| {});
                    out.all.add(*area, &f);
                }
            }
            LwSky::Regions { regions, scaling, optics } => {
                let at: Vec<usize> = (0..nlay).filter(|&l| regions.cloudy[l].is_some()).collect();
                for k in 0..2 {
                    let s = &mut slabs[k + 1];
                    s.resize(at.len(), ng, angles.len());
                }
                for (j, &l) in at.iter().enumerate() {
                    for g in 0..ng {
                        let o = optics(l, g);
                        for k in 0..2 {
                            let f = scaling[l][k];
                            let mut p = haze(l, g);
                            p += Optics { t: f * o.t, ts: f * o.ts, tsg: f * o.tsg };
                            slabs[k + 1].set(j * ng + g, abs[l * ng + g], p, self.scattering);
                        }
                    }
                }
                for k in 0..2 {
                    slabs[k + 1].emit(ng, angles, &ws.src, |j| at[j]);
                }
                out.all = solve_regions(ng, slabs, regions, emissivity, sfc, angles, &mut ws.r);
            }
        }
        out
    }

    /// Cloud optics at a g-point; `path` in g m-2, radius in µm (moved into the range of the tables).
    pub(crate) fn cloud(&self, res: CloudSpectral, g: usize, phase: crate::particles::Phase, path: f64, radius: f64) -> Optics {
        let (lo, hi) = self.particles.radius_limits(phase);
        let band = res == CloudSpectral::Band && self.ckd.is_none();
        let (res, i) = if band { (res, self.gas.band_of_g[g]) } else { (CloudSpectral::GPoint, g) };
        self.particles.cloud(res, i, phase, path, radius.clamp(lo, hi))
    }
}
