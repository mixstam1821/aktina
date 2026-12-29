//! Two-stream + adding shortwave solver: a port of the RTE kernels.
//!
//! Source: `sw_dif_and_source` and `adding` in `mo_rte_solver_kernels.F90` of RTE+RRTMGP
//! (BSD-3-Clause). Layer solution: Meador & Weaver (1980) with the PIFM closure of Zdunkowski
//! et al. (1980). Vertical transport: adding method of Shonk & Hogan (2008), eqs 9-13.
//!
//! Two algebraic rearrangements, which leave the equations unchanged, make time averaging and
//! partial cloud cover cheap:
//! * the diffuse layer properties do not depend on the sun, so they are computed once and shared
//!   by all solar angles;
//! * upward sources are carried *per unit direct beam entering the level*, so everything below the
//!   lowest cloud layer of a scene can be copied from the cloud-free scene.
//!
//! All arrays are `[layer * ng + g]`, layer 0 at the top of the atmosphere.

use crate::simd::{dispatch, exp_neg};

/// Optical and radiative properties of a stack of layers.
#[derive(Default, Clone)]
pub struct Slab {
    pub nlay: usize,
    pub tau: Vec<f64>,
    pub ssa: Vec<f64>,
    pub g: Vec<f64>,
    /// Extinction without delta scaling, for the true direct beam.
    pub tau_true: Vec<f64>,
    k: Vec<f64>,
    emk: Vec<f64>,
    rdif: Vec<f64>,
    tdif: Vec<f64>,
    // One block of `nlay * ng` per solar angle:
    rdir: Vec<f64>,
    tdir: Vec<f64>,
    tnos: Vec<f64>,
}

const EPS: f64 = f64::EPSILON;
const TINY: f64 = 3.0 * f64::MIN_POSITIVE;

#[inline(always)]
fn combine_body(
    abs: &[f64], ray: &[f64], pt: &[f64], pts: &[f64], ptsg: &[f64],
    tau: &mut [f64], ssa: &mut [f64], g: &mut [f64],
) {
    let n = tau.len();
    let (abs, ray, pt, pts, ptsg) = (&abs[..n], &ray[..n], &pt[..n], &pts[..n], &ptsg[..n]);
    let (ssa, g) = (&mut ssa[..n], &mut g[..n]);
    for i in 0..n {
        let t = abs[i] + ray[i] + pt[i];
        let ts = ray[i] + pts[i];
        tau[i] = t;
        ssa[i] = ts / if t > TINY { t } else { TINY };
        g[i] = ptsg[i] / if ts > TINY { ts } else { TINY };
    }
}

/// Diffuse reflectance and transmittance (Meador & Weaver eqs 18, 25, 26).
#[inline(always)]
fn diffuse_body(
    tau: &[f64], ssa: &[f64], g: &[f64],
    kk: &mut [f64], emk: &mut [f64], rdif: &mut [f64], tdif: &mut [f64],
) {
    let n = tau.len();
    let (ssa, g) = (&ssa[..n], &g[..n]);
    let (kk, emk, rdif, tdif) = (&mut kk[..n], &mut emk[..n], &mut rdif[..n], &mut tdif[..n]);
    for i in 0..n {
        let g1 = (8.0 - ssa[i] * (5.0 + 3.0 * g[i])) * 0.25;
        let g2 = 3.0 * (ssa[i] * (1.0 - g[i])) * 0.25;
        let k2 = (g1 - g2) * (g1 + g2);
        let k = (if k2 > 1e4 * EPS { k2 } else { 1e4 * EPS }).sqrt();
        let e = exp_neg(-tau[i] * k);
        let e2 = e * e;
        let rt = 1.0 / (k * (1.0 + e2) + g1 * (1.0 - e2));
        rdif[i] = rt * g2 * (1.0 - e2);
        tdif[i] = rt * 2.0 * k * e;
        kk[i] = k;
        emk[i] = e;
    }
}

/// Reflectance and transmittance of the direct beam into diffuse light (eqs 14, 15).
#[inline(always)]
fn direct_body(
    mu0: f64, tau: &[f64], ssa: &[f64], g: &[f64], kk: &[f64], emk: &[f64],
    rdir: &mut [f64], tdir: &mut [f64], tnos: &mut [f64],
) {
    let n = tau.len();
    let (ssa, g, kk, emk) = (&ssa[..n], &g[..n], &kk[..n], &emk[..n]);
    let (rdir, tdir, tnos) = (&mut rdir[..n], &mut tdir[..n], &mut tnos[..n]);
    let mu = mu0.max(EPS.sqrt());
    let inv_mu = 1.0 / mu;
    for i in 0..n {
        let (w, k, e) = (ssa[i], kk[i], emk[i]);
        let g1 = (8.0 - w * (5.0 + 3.0 * g[i])) * 0.25;
        let g2 = 3.0 * (w * (1.0 - g[i])) * 0.25;
        let e2 = e * e;
        let kmu = k * mu;
        let d = 1.0 - kmu * kmu;
        let d = if d.abs() >= EPS { d } else { EPS };
        let rt = w / ((k * (1.0 + e2) + g1 * (1.0 - e2)) * d);
        let g3 = (2.0 - 3.0 * mu * g[i]) * 0.25;
        let g4 = 1.0 - g3;
        let a1 = g1 * g4 + g2 * g3;
        let a2 = g1 * g3 + g2 * g4;
        let (kg3, kg4) = (k * g3, k * g4);
        let t0 = exp_neg(-tau[i] * inv_mu);
        let r = rt * ((1.0 - kmu) * (a2 + kg3) - (1.0 + kmu) * (a2 - kg3) * e2
            - 2.0 * (kg3 - a2 * kmu) * e * t0);
        let t = -rt * ((1.0 + kmu) * (a1 + kg4) * t0 - (1.0 - kmu) * (a1 - kg4) * e2 * t0
            - 2.0 * (kg4 + a1 * kmu) * e);
        // The beam is reflected, transmitted, scattered downward or absorbed; never amplified.
        let rmax = 1.0 - t0;
        let r = if r < rmax { r } else { rmax };
        let r = if r > 0.0 { r } else { 0.0 };
        let tmax = 1.0 - t0 - r;
        let t = if t < tmax { t } else { tmax };
        rdir[i] = r;
        tdir[i] = if t > 0.0 { t } else { 0.0 };
        tnos[i] = t0;
    }
}

/// Albedo of everything below a level (eqs 9, 10).
#[inline(always)]
fn albedo_body(rdif: &[f64], tdif: &[f64], below: &[f64], albedo: &mut [f64], denom: &mut [f64]) {
    let n = albedo.len();
    let (rdif, tdif, below, denom) = (&rdif[..n], &tdif[..n], &below[..n], &mut denom[..n]);
    for i in 0..n {
        let d = 1.0 / (1.0 - rdif[i] * below[i]);
        denom[i] = d;
        albedo[i] = rdif[i] + tdif[i] * tdif[i] * below[i] * d;
    }
}

/// Upward diffuse source at a level per unit direct beam entering it (eq 11).
#[inline(always)]
fn source_body(
    tdif: &[f64], rdir: &[f64], tdir: &[f64], tnos: &[f64],
    denom: &[f64], albedo_below: &[f64], src_below: &[f64], src: &mut [f64],
) {
    let n = src.len();
    let (tdif, rdir, tdir, tnos) = (&tdif[..n], &rdir[..n], &tdir[..n], &tnos[..n]);
    let (denom, ab, sb) = (&denom[..n], &albedo_below[..n], &src_below[..n]);
    for i in 0..n {
        src[i] = rdir[i] + tdif[i] * denom[i] * (tnos[i] * sb[i] + ab[i] * tdir[i]);
    }
}

/// One downward step of the diffuse and direct fluxes (eq 13).
#[inline(always)]
fn down_body(
    rdif: &[f64], tdif: &[f64], tdir: &[f64], tnos: &[f64],
    denom: &[f64], src_below: &[f64], dif: &mut [f64], dir: &mut [f64],
) {
    let n = dif.len();
    let (rdif, tdif, tdir, tnos) = (&rdif[..n], &tdif[..n], &tdir[..n], &tnos[..n]);
    let (denom, sb, dir) = (&denom[..n], &src_below[..n], &mut dir[..n]);
    for i in 0..n {
        let t = dir[i] * tnos[i];
        dif[i] = (tdif[i] * dif[i] + rdif[i] * (sb[i] * t) + tdir[i] * dir[i]) * denom[i];
        dir[i] = t;
    }
}

/// `out += w * x`
#[inline(always)]
fn axpy_body(w: f64, x: &[f64], out: &mut [f64]) {
    let x = &x[..out.len()];
    for i in 0..out.len() {
        out[i] += w * x[i];
    }
}

/// `y *= exp(-tau / mu)`
#[inline(always)]
fn attenuate_body(tau: &[f64], mu: f64, y: &mut [f64]) {
    let (tau, m) = (&tau[..y.len()], 1.0 / mu);
    for i in 0..y.len() {
        y[i] *= exp_neg(-tau[i] * m);
    }
}

#[inline(always)]
fn beam_body(tau: &[f64], mu: f64, inc: &[f64], out: &mut [f64]) {
    let n = out.len();
    let (tau, inc, m) = (&tau[..n], &inc[..n], 1.0 / mu);
    for i in 0..n {
        out[i] = inc[i] * mu * exp_neg(-tau[i] * m);
    }
}

dispatch! {
    /// Add gas absorption, Rayleigh scattering and (delta-scaled) particles.
    pub fn combine(abs: &[f64], ray: &[f64], pt: &[f64], pts: &[f64], ptsg: &[f64],
        tau: &mut [f64], ssa: &mut [f64], g: &mut [f64]) = combine_body;
}
dispatch! { fn diffuse(tau: &[f64], ssa: &[f64], g: &[f64], kk: &mut [f64], emk: &mut [f64],
    rdif: &mut [f64], tdif: &mut [f64]) = diffuse_body; }
dispatch! { fn direct(mu0: f64, tau: &[f64], ssa: &[f64], g: &[f64], kk: &[f64], emk: &[f64],
    rdir: &mut [f64], tdir: &mut [f64], tnos: &mut [f64]) = direct_body; }
dispatch! { fn albedo_step(rdif: &[f64], tdif: &[f64], below: &[f64], albedo: &mut [f64],
    denom: &mut [f64]) = albedo_body; }
dispatch! { fn source_step(tdif: &[f64], rdir: &[f64], tdir: &[f64], tnos: &[f64], denom: &[f64],
    albedo_below: &[f64], src_below: &[f64], src: &mut [f64]) = source_body; }
dispatch! { fn down_step(rdif: &[f64], tdif: &[f64], tdir: &[f64], tnos: &[f64], denom: &[f64],
    src_below: &[f64], dif: &mut [f64], dir: &mut [f64]) = down_body; }
dispatch! { fn axpy(w: f64, x: &[f64], out: &mut [f64]) = axpy_body; }
dispatch! { fn attenuate(tau: &[f64], mu: f64, y: &mut [f64]) = attenuate_body; }
dispatch! { fn beam(tau: &[f64], mu: f64, inc: &[f64], out: &mut [f64]) = beam_body; }

fn grow(v: &mut Vec<f64>, n: usize) {
    if v.len() < n {
        v.resize(n, 0.0);
    }
}

impl Slab {
    pub fn resize(&mut self, nlay: usize, ng: usize) {
        self.nlay = nlay;
        for v in [&mut self.tau, &mut self.ssa, &mut self.g, &mut self.tau_true] {
            grow(v, nlay * ng);
        }
    }

    /// Solve the single-layer problem for every layer and solar angle.
    pub fn two_stream(&mut self, ng: usize, mu: &[f64]) {
        let n = self.nlay * ng;
        for v in [&mut self.k, &mut self.emk, &mut self.rdif, &mut self.tdif] {
            grow(v, n);
        }
        for v in [&mut self.rdir, &mut self.tdir, &mut self.tnos] {
            grow(v, n * mu.len());
        }
        let (tau, ssa, g) = (&self.tau[..n], &self.ssa[..n], &self.g[..n]);
        diffuse(tau, ssa, g, &mut self.k, &mut self.emk, &mut self.rdif, &mut self.tdif);
        for (m, &mu0) in mu.iter().enumerate() {
            let r = m * n..(m + 1) * n;
            direct(mu0, tau, ssa, g, &self.k, &self.emk, &mut self.rdir[r.clone()],
                &mut self.tdir[r.clone()], &mut self.tnos[r]);
        }
    }
}

/// Surface albedo and the solar source, per g-point.
pub struct Boundary<'a> {
    /// `[angle * ng + g]`: the ocean reflects differently at each solar angle.
    pub albedo_direct: &'a [f64],
    pub albedo_diffuse: &'a [f64],
    /// Irradiance normal to the beam, W m-2.
    pub solar: &'a [f64],
}

/// Where the layers of a scene come from: `(slab, layer within that slab)`.
pub type LayerRef = (usize, usize);

/// Results per g-point for one scene and one solar angle.
#[derive(Default, Clone)]
pub struct Work {
    /// `[level][g]`, level 0 at the top.
    albedo: Vec<f64>,
    denom: Vec<f64>,
    src: Vec<f64>, // [angle][level][g]
    clear: Option<Box<(Vec<f64>, Vec<f64>, Vec<f64>)>>,
    dif: Vec<f64>,
    dir: Vec<f64>,
    beam: Vec<f64>,
    tau_sum: Vec<f64>,
}


impl Work {
    /// Fluxes for one scene and all solar angles. Call the cloud-free scene first with
    /// `is_clear = true`; other scenes then reuse its solution below `lowest_cloud + 1`.
    #[allow(clippy::too_many_arguments)]
    pub fn solve_scene(
        &mut self,
        ng: usize,
        slabs: &[Slab],
        layers: &[LayerRef],
        mu: &[f64],
        bc: &Boundary,
        is_clear: bool,
        lowest_cloud: usize,
        mut sink: impl FnMut(usize, &[f64], &[f64], &[f64], &[f64]),
    ) {
        let nlay = layers.len();
        let nlev = (nlay + 1) * ng;
        for (v, n) in [
            (&mut self.albedo, nlev),
            (&mut self.denom, nlev),
            (&mut self.src, nlev * mu.len()),
            (&mut self.dif, ng),
            (&mut self.dir, ng),
            (&mut self.beam, ng),
        ] {
            grow(v, n);
        }
        let start = match (&self.clear, is_clear) {
            (Some(c), false) => {
                let at = (lowest_cloud + 1) * ng..nlev;
                self.albedo[at.clone()].copy_from_slice(&c.0[at.clone()]);
                self.denom[at.clone()].copy_from_slice(&c.1[at.clone()]);
                for m in 0..mu.len() {
                    let r = m * nlev + at.start..(m + 1) * nlev;
                    self.src[r.clone()].copy_from_slice(&c.2[r]);
                }
                lowest_cloud + 1
            }
            _ => {
                self.albedo[nlay * ng..nlev].copy_from_slice(bc.albedo_diffuse);
                for m in 0..mu.len() {
                    self.src[m * nlev + nlay * ng..(m + 1) * nlev].copy_from_slice(&bc.albedo_direct[m * ng..(m + 1) * ng]);
                }
                nlay
            }
        };
        for l in (0..start).rev() {
            let (s, j) = layers[l];
            let (s, r) = (&slabs[s], j * ng..(j + 1) * ng);
            let (up, down) = self.albedo.split_at_mut((l + 1) * ng);
            albedo_step(&s.rdif[r.clone()], &s.tdif[r], &down[..ng], &mut up[l * ng..], &mut self.denom[l * ng..(l + 1) * ng]);
        }
        self.tau_sum.clear();
        self.tau_sum.resize(ng, 0.0);
        for &(s, j) in layers {
            for (t, x) in self.tau_sum.iter_mut().zip(&slabs[s].tau_true[j * ng..(j + 1) * ng]) {
                *t += x;
            }
        }
        for (m, &mu0) in mu.iter().enumerate() {
            let src = &mut self.src[m * nlev..(m + 1) * nlev];
            for l in (0..start).rev() {
                let (s, j) = layers[l];
                let s = &slabs[s];
                let r = j * ng..(j + 1) * ng;
                let rm = m * s.nlay * ng + r.start..m * s.nlay * ng + r.end;
                let (up, down) = src.split_at_mut((l + 1) * ng);
                source_step(&s.tdif[r], &s.rdir[rm.clone()], &s.tdir[rm.clone()], &s.tnos[rm],
                    &self.denom[l * ng..(l + 1) * ng], &self.albedo[(l + 1) * ng..(l + 2) * ng], &down[..ng], &mut up[l * ng..]);
            }
            for i in 0..ng {
                self.dir[i] = bc.solar[i] * mu0;
                self.dif[i] = 0.0;
                self.beam[i] = src[i] * self.dir[i]; // upward flux at the top
            }
            let toa_up = std::mem::take(&mut self.beam);
            for (l, &(s, j)) in layers.iter().enumerate() {
                let s = &slabs[s];
                let r = j * ng..(j + 1) * ng;
                let rm = m * s.nlay * ng + r.start..m * s.nlay * ng + r.end;
                down_step(&s.rdif[r.clone()], &s.tdif[r], &s.tdir[rm.clone()], &s.tnos[rm],
                    &self.denom[l * ng..(l + 1) * ng], &src[(l + 1) * ng..(l + 2) * ng], &mut self.dif[..ng], &mut self.dir[..ng]);
            }
            let mut direct = std::mem::take(&mut self.tau_sum);
            let tau = direct.clone();
            beam(&tau, mu0, bc.solar, &mut direct);
            let mut up = std::mem::take(&mut self.dif);
            for i in 0..ng {
                let (dif, dir) = (up[i], self.dir[i]);
                self.dir[i] = dif + dir;
                up[i] = dif * bc.albedo_diffuse[i] + dir * bc.albedo_direct[m * ng + i];
            }
            sink(m, &toa_up[..ng], &self.dir[..ng], &direct, &up[..ng]);
            self.beam = toa_up;
            self.dif = up;
            self.tau_sum = tau;
        }
        if is_clear {
            self.clear = Some(Box::new((self.albedo[..nlev].to_vec(), self.denom[..nlev].to_vec(), self.src[..nlev * mu.len()].to_vec())));
        }
    }
}

/// Regions of a Tripleclouds layer: clear, optically thin cloud, optically thick cloud.
pub const N_REGION: usize = 3;

/// Geometry of a partly cloudy column for [`Work::solve_tripleclouds`].
#[derive(Debug, Clone, Default)]
pub struct Regions {
    /// Area fraction of each region in each layer.
    pub fraction: Vec<[f64; N_REGION]>,
    /// `transfer[l][lower][upper]`: share of the light leaving region `upper` of layer `l - 1` that
    /// enters region `lower` of layer `l`. For `l = 0` the space above is one clear region.
    pub transfer: Vec<[[f64; N_REGION]; N_REGION]>,
    /// Index of the layer in the cloudy slabs, `None` when the layer is clear.
    pub cloudy: Vec<Option<usize>>,
}

impl Work {
    /// Tripleclouds (Shonk & Hogan 2008) without anomalous horizontal transport, for all solar angles.
    ///
    /// `slabs[0]` holds every layer without cloud; `slabs[1]` and `slabs[2]` hold the thin and thick
    /// cloudy regions of the cloudy layers only.
    pub fn solve_tripleclouds(
        &mut self,
        ng: usize,
        slabs: &[Slab],
        r: &Regions,
        mu: &[f64],
        bc: &Boundary,
        mut sink: impl FnMut(usize, &[f64], &[f64], &[f64], &[f64]),
    ) {
        const N: usize = N_REGION;
        let nlay = r.fraction.len();
        let row = N * ng; // one level
        let nlev = (nlay + 1) * row;
        for (v, n) in [(&mut self.albedo, nlev), (&mut self.denom, nlay * row), (&mut self.src, nlev)] {
            grow(v, n);
        }
        let find = |l: usize, k: usize| -> LayerRef {
            match (k, r.cloudy[l]) {
                (0, _) | (_, None) => (0, l),
                (k, Some(c)) => (k, c),
            }
        };
        let used = |l: usize, k: usize| r.fraction[l][k] > 0.0;
        for k in 0..N {
            self.albedo[nlay * row + k * ng..nlay * row + (k + 1) * ng].copy_from_slice(bc.albedo_diffuse);
        }
        let mut top = vec![0.0; row];
        // Albedo of everything below, seen from each region just above every interface.
        for l in (0..nlay).rev() {
            let (up, down) = self.albedo.split_at_mut((l + 1) * row);
            top.fill(0.0);
            for k in (0..N).filter(|&k| used(l, k)) {
                let (s, j) = find(l, k);
                let q = j * ng..(j + 1) * ng;
                let g = k * ng..(k + 1) * ng;
                albedo_step(&slabs[s].rdif[q.clone()], &slabs[s].tdif[q], &down[g.clone()], &mut top[g.clone()], &mut self.denom[l * row..][g]);
            }
            let up = &mut up[l * row..];
            up.fill(0.0);
            for hi in 0..N {
                for lo in 0..N {
                    let t = r.transfer[l][lo][hi];
                    if t != 0.0 {
                        axpy(t, &top[lo * ng..(lo + 1) * ng], &mut up[hi * ng..(hi + 1) * ng]);
                    }
                }
            }
        }
        let zero = || vec![0.0; row];
        let (mut dif, mut dir, mut tru) = (zero(), zero(), zero());
        for (m, &mu0) in mu.iter().enumerate() {
            for k in 0..N {
                self.src[nlay * row + k * ng..nlay * row + (k + 1) * ng].copy_from_slice(&bc.albedo_direct[m * ng..(m + 1) * ng]);
            }
            for l in (0..nlay).rev() {
                let (up, down) = self.src.split_at_mut((l + 1) * row);
                top.fill(0.0);
                for k in (0..N).filter(|&k| used(l, k)) {
                    let (s, j) = find(l, k);
                    let s = &slabs[s];
                    let (q, g) = (j * ng..(j + 1) * ng, k * ng..(k + 1) * ng);
                    let qm = (m * s.nlay + j) * ng..(m * s.nlay + j + 1) * ng;
                    source_step(&s.tdif[q], &s.rdir[qm.clone()], &s.tdir[qm.clone()], &s.tnos[qm], &self.denom[l * row..][g.clone()],
                        &self.albedo[(l + 1) * row..][g.clone()], &down[g.clone()], &mut top[g]);
                }
                let up = &mut up[l * row..];
                up.fill(0.0);
                for hi in 0..N {
                    for lo in 0..N {
                        let t = r.transfer[l][lo][hi];
                        if t != 0.0 {
                            axpy(t, &top[lo * ng..(lo + 1) * ng], &mut up[hi * ng..(hi + 1) * ng]);
                        }
                    }
                }
            }
            // Fluxes are grid-box means: each region carries its share of the area.
            for v in [&mut dif, &mut dir, &mut tru] {
                v.fill(0.0);
            }
            for i in 0..ng {
                dir[i] = bc.solar[i] * mu0;
                tru[i] = dir[i];
            }
            let toa_up: Vec<f64> = (0..ng).map(|i| dir[i] * self.src[i]).collect();
            for l in 0..nlay {
                for v in [&mut dif, &mut dir, &mut tru] {
                    let above = v.clone();
                    v.fill(0.0);
                    for lo in 0..N {
                        for hi in 0..N {
                            let t = r.transfer[l][lo][hi];
                            if t != 0.0 {
                                axpy(t, &above[hi * ng..(hi + 1) * ng], &mut v[lo * ng..(lo + 1) * ng]);
                            }
                        }
                    }
                }
                for k in (0..N).filter(|&k| used(l, k)) {
                    let (s, j) = find(l, k);
                    let s = &slabs[s];
                    let (q, g) = (j * ng..(j + 1) * ng, k * ng..(k + 1) * ng);
                    let qm = (m * s.nlay + j) * ng..(m * s.nlay + j + 1) * ng;
                    down_step(&s.rdif[q.clone()], &s.tdif[q.clone()], &s.tdir[qm.clone()], &s.tnos[qm], &self.denom[l * row..][g.clone()],
                        &self.src[(l + 1) * row..][g.clone()], &mut dif[g.clone()], &mut dir[g.clone()]);
                    attenuate(&s.tau_true[q], mu0, &mut tru[g]);
                }
            }
            let sum = |v: &[f64]| (0..ng).map(|i| (0..N).map(|k| v[k * ng + i]).sum::<f64>()).collect::<Vec<f64>>();
            let (d, b, t) = (sum(&dif), sum(&dir), sum(&tru));
            let down: Vec<f64> = d.iter().zip(&b).map(|(x, y)| x + y).collect();
            let up: Vec<f64> = (0..ng).map(|i| d[i] * bc.albedo_diffuse[i] + b[i] * bc.albedo_direct[m * ng + i]).collect();
            sink(m, &toa_up, &down, &t, &up);
        }
    }
}

/// Broadband flux profile (`nlay + 1` levels, top first) for a single solar angle.
/// `down` includes the direct beam; `direct` is the delta-scaled beam, as in RTE.
#[derive(Debug, Clone, Default)]
pub struct FluxProfile {
    pub up: Vec<f64>,
    pub down: Vec<f64>,
    pub direct: Vec<f64>,
}

/// Solve one homogeneous column and return fluxes at every level.
pub fn flux_profile(ng: usize, slab: &mut Slab, mu0: f64, bc: &Boundary) -> FluxProfile {
    slab.two_stream(ng, &[mu0]);
    let n = slab.nlay;
    let mut albedo = vec![0.0; (n + 1) * ng];
    let mut src = albedo.clone();
    let mut denom = albedo.clone();
    albedo[n * ng..].copy_from_slice(bc.albedo_diffuse);
    src[n * ng..].copy_from_slice(&bc.albedo_direct[..ng]);
    for l in (0..n).rev() {
        let r = l * ng..(l + 1) * ng;
        let (up, below) = albedo.split_at_mut((l + 1) * ng);
        albedo_step(&slab.rdif[r.clone()], &slab.tdif[r.clone()], &below[..ng], &mut up[l * ng..], &mut denom[r.clone()]);
        let (sup, sbelow) = src.split_at_mut((l + 1) * ng);
        source_step(&slab.tdif[r.clone()], &slab.rdir[r.clone()], &slab.tdir[r.clone()], &slab.tnos[r.clone()],
            &denom[r.clone()], &below[..ng], &sbelow[..ng], &mut sup[l * ng..]);
    }
    let mut dif = vec![0.0; ng];
    let mut dir: Vec<f64> = bc.solar.iter().map(|s| s * mu0).collect();
    let mut out = FluxProfile::default();
    for l in 0..=n {
        let (mut u, mut d, mut b) = (0.0, 0.0, 0.0);
        for i in 0..ng {
            u += dif[i] * albedo[l * ng + i] + dir[i] * src[l * ng + i];
            d += dif[i] + dir[i];
            b += dir[i];
        }
        out.up.push(u);
        out.down.push(d);
        out.direct.push(b);
        if l < n {
            let r = l * ng..(l + 1) * ng;
            down_step(&slab.rdif[r.clone()], &slab.tdif[r.clone()], &slab.tdir[r.clone()], &slab.tnos[r.clone()],
                &denom[r], &src[(l + 1) * ng..(l + 2) * ng], &mut dif, &mut dir);
        }
    }
    out
}
