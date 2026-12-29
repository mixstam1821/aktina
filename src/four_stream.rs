//! Delta-four-stream solar solver with the adding method.
//!
//! The method is the four-stream discrete ordinate adding (Liou, Fu & Ackerman 1988; Zhang, Shen, Li, Zhou & Ma 2013): radiance is
//! followed along two directions in each hemisphere instead of one, so the phase function enters with four moments
//! instead of two. The formulation below was written for aktina.
//!
//! **One layer.** With directions μ₁, μ₂ and weights w, the scaled radiances v = 2π √(wμ) I of the upward (u) and downward (d) beams obey
//! du/dτ = a u − b d − q⁺,  dd/dτ = −a d + b u + q⁻, where a and b are symmetric 2×2 matrices. Let X = a − b (even Legendre terms),
//! Y = a + b (odd terms). The even and odd solutions about the middle of the layer give the reflection and transmission matrices
//!
//!   R + T = 2 (1 + X h(YX))⁻¹ − 1,    R − T = 1 − 2 (1 + Y h(XY))⁻¹,    h(k²) = tanh(kτ/2) / k.
//!
//! h of a 2×2 matrix is α + β M, with α and β from the two eigenvalues. No eigenvectors, no growing exponentials, and no special
//! case for thick or conservative layers.
//!
//! **Many layers.** Albedo becomes a symmetric 2×2 matrix and the diffuse flux a vector of two; otherwise the adding equations and
//! the reuse of work between cloud scenes are those of `solver.rs`. All rows are `[component][g]`.

use crate::particles::Optics;
use crate::simd::{dispatch, exp_neg};
use crate::solver::{Boundary, LayerRef, Regions, N_REGION};

/// Two-point Gauss quadrature on 0-1.
const MU: [f64; 2] = [0.211_324_865_405_187_1, 0.788_675_134_594_812_9];
const W: f64 = 0.5;

/// Optical depth, scattering optical depth, and scattering times the moments χ₁, χ₂, χ₃ of the phase function.
pub type Moments = [f64; 5];
const RAYLEIGH_2: f64 = 0.1;

/// Henyey-Greenstein moments gˡ, with the fraction g⁴ moved into the forward beam (delta-M, Wiscombe 1977).
#[inline]
pub fn moments(o: Optics) -> Moments {
    if o.ts <= 0.0 {
        return [o.t, 0.0, 0.0, 0.0, 0.0];
    }
    let g = o.tsg / o.ts;
    let f = g * g * g * g;
    [o.t - o.ts * f, o.ts * (1.0 - f), o.ts * (g - f), o.ts * (g * g - f), o.ts * (g * g * g - f)]
}

const RT: usize = 6; // R11 R12 R22 T11 T12 T22
const SRC: usize = 5; // up1 up2 down1 down2 beam
const ALB: usize = 3; // A11 A12 A22
const INT: usize = 4; // (1 - R A)⁻¹, row by row

fn split<const C: usize>(v: &[f64], n: usize) -> [&[f64]; C] {
    std::array::from_fn(|c| &v[c * n..(c + 1) * n])
}
fn split_mut<const C: usize>(v: &mut [f64], n: usize) -> [&mut [f64]; C] {
    let mut it = v.chunks_exact_mut(n);
    std::array::from_fn(|_| it.next().unwrap())
}

/// Matrices X and Y of a layer, multiplied by nothing yet: (x11, x12, x22, y11, y12, y22).
#[inline(always)]
fn matrices(w: f64, c1: f64, c2: f64, c3: f64) -> [f64; 6] {
    const M1: f64 = MU[0];
    const M2: f64 = MU[1];
    const P2: [f64; 2] = [1.5 * M1 * M1 - 0.5, 1.5 * M2 * M2 - 0.5];
    const P3: [f64; 2] = [(2.5 * M1 * M1 - 1.5) * M1, (2.5 * M2 * M2 - 1.5) * M2];
    let s12 = W * 2.449_489_742_783_178; // w / sqrt(mu1 mu2), mu1 mu2 = 1/6
    let e = |i: usize, j: usize| w * (1.0 + 5.0 * c2 * P2[i] * P2[j]);
    let o = |i: usize, j: usize| w * (3.0 * c1 * MU[i] * MU[j] + 7.0 * c3 * P3[i] * P3[j]);
    [
        1.0 / M1 - W / M1 * e(0, 0), -s12 * e(0, 1), 1.0 / M2 - W / M2 * e(1, 1),
        1.0 / M1 - W / M1 * o(0, 0), -s12 * o(0, 1), 1.0 / M2 - W / M2 * o(1, 1),
    ]
}

/// Squares of the two eigenvalues of Y X, large and small.
#[inline(always)]
fn eigen(m: &[f64; 6]) -> (f64, f64) {
    let [a, b, d, p, q, s] = *m;
    let half = 0.5 * (p * a + 2.0 * q * b + s * d);
    let det = (a * d - b * b) * (p * s - q * q);
    let r = half * half - det;
    let large = half + (if r > 0.0 { r } else { 0.0 }).sqrt();
    let small = det / large;
    (large, if small > 1e-12 { small } else { 1e-12 })
}

/// (1 + M h(N M))⁻¹ for symmetric M and N, h = α + β·.
#[inline(always)]
fn resolvent(m: [f64; 3], n: [f64; 3], alpha: f64, beta: f64) -> [f64; 3] {
    let [a, b, d] = m;
    let [p, q, s] = n;
    // M N M is symmetric.
    let (n1, n2, n3, n4) = (p * a + q * b, p * b + q * d, q * a + s * b, q * b + s * d);
    let z11 = 1.0 + alpha * a + beta * (a * n1 + b * n3);
    let z12 = alpha * b + beta * (a * n2 + b * n4);
    let z22 = 1.0 + alpha * d + beta * (b * n2 + d * n4);
    let i = 1.0 / (z11 * z22 - z12 * z12);
    [z22 * i, -z12 * i, z11 * i]
}

#[inline(always)]
fn layer_body(o: [&[f64]; 5], out: [&mut [f64]; RT]) {
    let n = o[0].len();
    let [t, ts, x1, x2, x3] = o.map(|s| &s[..n]);
    let [r11, r12, r22, t11, t12, t22] = out.map(|s| &mut s[..n]);
    for i in 0..n {
        let inv = 1.0 / (if ts[i] > 1e-290 { ts[i] } else { 1e-290 });
        let w = ts[i] / (if t[i] > 1e-290 { t[i] } else { 1e-290 });
        let w = if w < 1.0 - 1e-12 { w } else { 1.0 - 1e-12 };
        let m = matrices(w, x1[i] * inv, x2[i] * inv, x3[i] * inv);
        let (l1, l2) = eigen(&m);
        let (k1, k2) = (l1.sqrt(), l2.sqrt());
        let (e1, e2) = (exp_neg(-t[i] * k1), exp_neg(-t[i] * k2));
        let (h1, h2) = ((1.0 - e1) / ((1.0 + e1) * k1), (1.0 - e2) / ((1.0 + e2) * k2));
        let beta = (h1 - h2) / (l1 - l2);
        let alpha = h1 - beta * l1;
        let (x, y) = ([m[0], m[1], m[2]], [m[3], m[4], m[5]]);
        let (p, q) = (resolvent(x, y, alpha, beta), resolvent(y, x, alpha, beta));
        r11[i] = p[0] - q[0];
        r12[i] = p[1] - q[1];
        r22[i] = p[2] - q[2];
        t11[i] = p[0] + q[0] - 1.0;
        t12[i] = p[1] + q[1];
        t22[i] = p[2] + q[2] - 1.0;
    }
}

/// Light scattered out of a direct beam of unit flux through a horizontal surface.
#[inline(always)]
fn beam_body(mu0: f64, o: [&[f64]; 5], rt: [&[f64]; RT], out: [&mut [f64]; SRC]) {
    let n = o[0].len();
    let [t, ts, x1, x2, x3] = o.map(|s| &s[..n]);
    let [r11, r12, r22, t11, t12, t22] = rt.map(|s| &s[..n]);
    let [u1, u2, d1, d2, beam] = out.map(|s| &mut s[..n]);
    let inv0 = 1.0 / mu0;
    let (p2, p3) = (1.5 * mu0 * mu0 - 0.5, (2.5 * mu0 * mu0 - 1.5) * mu0);
    let c = [(W / MU[0]).sqrt() * inv0, (W / MU[1]).sqrt() * inv0];
    let q2 = [1.5 * MU[0] * MU[0] - 0.5, 1.5 * MU[1] * MU[1] - 0.5];
    let q3 = [(2.5 * MU[0] * MU[0] - 1.5) * MU[0], (2.5 * MU[1] * MU[1] - 1.5) * MU[1]];
    for i in 0..n {
        let inv = 1.0 / (if ts[i] > 1e-290 { ts[i] } else { 1e-290 });
        let w = ts[i] / (if t[i] > 1e-290 { t[i] } else { 1e-290 });
        let w = if w < 1.0 - 1e-12 { w } else { 1.0 - 1e-12 };
        let (c1, c2, c3) = (x1[i] * inv, x2[i] * inv, x3[i] * inv);
        let m = matrices(w, c1, c2, c3);
        let (l1, l2) = eigen(&m);
        // Move the beam a little where it coincides with a solution of the homogeneous equation.
        let l = inv0 * inv0;
        let near = |k: f64| (l - k).abs() < 1e-6 * l;
        let shift = if near(l1) || near(l2) { 1.0 + 3e-6 } else { 1.0 };
        let (l, lam) = (l * shift * shift, inv0 * shift);
        let even = |j: usize| w * c[j] * (1.0 + 5.0 * c2 * q2[j] * p2);
        let odd = |j: usize| -w * c[j] * (3.0 * c1 * MU[j] * mu0 + 7.0 * c3 * q3[j] * p3);
        let (s1, s2, a1, a2) = (even(0), even(1), odd(0), odd(1));
        let [xa, xb, xd, ya, yb, yd] = m;
        // (Y X − λ²) p = Y s − λ a
        let (b1, b2) = (ya * s1 + yb * s2 - lam * a1, yb * s1 + yd * s2 - lam * a2);
        let (e11, e12) = (ya * xa + yb * xb - l, ya * xb + yb * xd);
        let (e21, e22) = (yb * xa + yd * xb, yb * xb + yd * xd - l);
        let det = 1.0 / ((l - l1) * (l - l2));
        let (p_1, p_2) = ((e22 * b1 - e12 * b2) * det, (e11 * b2 - e21 * b1) * det);
        let (m_1, m_2) = ((s1 - xa * p_1 - xb * p_2) * mu0 / shift, (s2 - xb * p_1 - xd * p_2) * mu0 / shift);
        let (zu1, zu2, zd1, zd2) = (0.5 * (p_1 + m_1), 0.5 * (p_2 + m_2), 0.5 * (p_1 - m_1), 0.5 * (p_2 - m_2));
        let e = exp_neg(-t[i] * lam);
        let (f1, f2) = (zu1 * e, zu2 * e);
        u1[i] = zu1 - (r11[i] * zd1 + r12[i] * zd2) - (t11[i] * f1 + t12[i] * f2);
        u2[i] = zu2 - (r12[i] * zd1 + r22[i] * zd2) - (t12[i] * f1 + t22[i] * f2);
        d1[i] = zd1 * e - (t11[i] * zd1 + t12[i] * zd2) - (r11[i] * f1 + r12[i] * f2);
        d2[i] = zd2 * e - (t12[i] * zd1 + t22[i] * zd2) - (r12[i] * f1 + r22[i] * f2);
        beam[i] = exp_neg(-t[i] * inv0);
    }
}

/// Albedo matrix above a layer, from the one below; keeps `(1 − R A)⁻¹`.
#[inline(always)]
fn albedo_body(rt: [&[f64]; RT], below: [&[f64]; ALB], out: [&mut [f64]; ALB], inter: [&mut [f64]; INT]) {
    let n = rt[0].len();
    let [r11, r12, r22, t11, t12, t22] = rt.map(|s| &s[..n]);
    let [b11, b12, b22] = below.map(|s| &s[..n]);
    let [o11, o12, o22] = out.map(|s| &mut s[..n]);
    let [w11, w12, w21, w22] = inter.map(|s| &mut s[..n]);
    for i in 0..n {
        let (m11, m12) = (1.0 - (r11[i] * b11[i] + r12[i] * b12[i]), -(r11[i] * b12[i] + r12[i] * b22[i]));
        let (m21, m22) = (-(r12[i] * b11[i] + r22[i] * b12[i]), 1.0 - (r12[i] * b12[i] + r22[i] * b22[i]));
        let d = 1.0 / (m11 * m22 - m12 * m21);
        let (v11, v12, v21, v22) = (m22 * d, -m12 * d, -m21 * d, m11 * d);
        (w11[i], w12[i], w21[i], w22[i]) = (v11, v12, v21, v22);
        // N = A (1 − R A)⁻¹ is symmetric; A' = R + T N T.
        let (n11, n12, n22) = (b11[i] * v11 + b12[i] * v21, b11[i] * v12 + b12[i] * v22, b12[i] * v12 + b22[i] * v22);
        let (h11, h12) = (n11 * t11[i] + n12 * t12[i], n11 * t12[i] + n12 * t22[i]);
        let (h21, h22) = (n12 * t11[i] + n22 * t12[i], n12 * t12[i] + n22 * t22[i]);
        o11[i] = r11[i] + t11[i] * h11 + t12[i] * h21;
        o12[i] = r12[i] + t11[i] * h12 + t12[i] * h22;
        o22[i] = r22[i] + t12[i] * h12 + t22[i] * h22;
    }
}

/// Upward diffuse light at a level per unit direct beam entering it.
#[inline(always)]
fn source_body(rt: [&[f64]; RT], s: [&[f64]; SRC], inter: [&[f64]; INT], albedo: [&[f64]; ALB], below: [&[f64]; 2], out: [&mut [f64]; 2]) {
    let n = rt[0].len();
    let [_, _, _, t11, t12, t22] = rt.map(|s| &s[..n]);
    let [u1, u2, d1, d2, t] = s.map(|s| &s[..n]);
    let [w11, w12, w21, w22] = inter.map(|s| &s[..n]);
    let [a11, a12, a22] = albedo.map(|s| &s[..n]);
    let [b1, b2] = below.map(|s| &s[..n]);
    let [o1, o2] = out.map(|s| &mut s[..n]);
    for i in 0..n {
        let (x1, x2) = (a11[i] * d1[i] + a12[i] * d2[i] + t[i] * b1[i], a12[i] * d1[i] + a22[i] * d2[i] + t[i] * b2[i]);
        // (1 − A R)⁻¹ is the transpose of (1 − R A)⁻¹.
        let (y1, y2) = (w11[i] * x1 + w21[i] * x2, w12[i] * x1 + w22[i] * x2);
        o1[i] = u1[i] + t11[i] * y1 + t12[i] * y2;
        o2[i] = u2[i] + t12[i] * y1 + t22[i] * y2;
    }
}

/// One downward step of the diffuse light and the direct beam.
#[inline(always)]
fn down_body(rt: [&[f64]; RT], s: [&[f64]; SRC], inter: [&[f64]; INT], below: [&[f64]; 2], dif: [&mut [f64]; 2], dir: &mut [f64]) {
    let n = dir.len();
    let [r11, r12, r22, t11, t12, t22] = rt.map(|s| &s[..n]);
    let [_, _, d1, d2, t] = s.map(|s| &s[..n]);
    let [w11, w12, w21, w22] = inter.map(|s| &s[..n]);
    let [b1, b2] = below.map(|s| &s[..n]);
    let [v1, v2] = dif.map(|s| &mut s[..n]);
    for i in 0..n {
        let after = dir[i] * t[i];
        let x1 = t11[i] * v1[i] + t12[i] * v2[i] + dir[i] * d1[i] + after * (r11[i] * b1[i] + r12[i] * b2[i]);
        let x2 = t12[i] * v1[i] + t22[i] * v2[i] + dir[i] * d2[i] + after * (r12[i] * b1[i] + r22[i] * b2[i]);
        v1[i] = w11[i] * x1 + w12[i] * x2;
        v2[i] = w21[i] * x1 + w22[i] * x2;
        dir[i] = after;
    }
}

#[inline(always)]
fn axpy_body(w: f64, x: &[f64], out: &mut [f64]) {
    let x = &x[..out.len()];
    for i in 0..out.len() {
        out[i] += w * x[i];
    }
}
#[inline(always)]
fn attenuate_body(tau: &[f64], mu: f64, y: &mut [f64]) {
    let (tau, m) = (&tau[..y.len()], 1.0 / mu);
    for i in 0..y.len() {
        y[i] *= exp_neg(-tau[i] * m);
    }
}

dispatch! { fn layer(o: [&[f64]; 5], out: [&mut [f64]; RT]) = layer_body; }
dispatch! { fn beam(mu0: f64, o: [&[f64]; 5], rt: [&[f64]; RT], out: [&mut [f64]; SRC]) = beam_body; }
dispatch! { fn albedo_step(rt: [&[f64]; RT], below: [&[f64]; ALB], out: [&mut [f64]; ALB], inter: [&mut [f64]; INT]) = albedo_body; }
dispatch! { fn source_step(rt: [&[f64]; RT], s: [&[f64]; SRC], inter: [&[f64]; INT], albedo: [&[f64]; ALB], below: [&[f64]; 2], out: [&mut [f64]; 2]) = source_body; }
dispatch! { fn down_step(rt: [&[f64]; RT], s: [&[f64]; SRC], inter: [&[f64]; INT], below: [&[f64]; 2], dif: [&mut [f64]; 2], dir: &mut [f64]) = down_body; }
dispatch! { fn axpy(w: f64, x: &[f64], out: &mut [f64]) = axpy_body; }
dispatch! { fn attenuate(tau: &[f64], mu: f64, y: &mut [f64]) = attenuate_body; }

/// A stack of layers. Fill it with [`Slab4::set`], then call [`Slab4::solve`].
#[derive(Default, Clone)]
pub struct Slab4 {
    pub nlay: usize,
    optics: Vec<f64>, // [layer][5][g]
    /// Extinction without delta scaling, for the true direct beam.
    pub tau_true: Vec<f64>,
    rt: Vec<f64>,  // [layer][6][g]
    src: Vec<f64>, // [angle][layer][5][g]
}

impl Slab4 {
    pub fn resize(&mut self, nlay: usize, ng: usize) {
        self.nlay = nlay;
        for (v, n) in [(&mut self.optics, 5), (&mut self.tau_true, 1)] {
            v.resize(nlay * ng * n, 0.0);
        }
    }

    /// Gas absorption, Rayleigh scattering, and the sum of the moments of all particles.
    #[inline]
    pub fn set(&mut self, ng: usize, l: usize, g: usize, absorption: f64, rayleigh: f64, p: Moments, tau_true: f64) {
        let at = l * 5 * ng + g;
        for (c, x) in [absorption + rayleigh + p[0], rayleigh + p[1], p[2], RAYLEIGH_2 * rayleigh + p[3], p[4]].into_iter().enumerate() {
            self.optics[at + c * ng] = x;
        }
        self.tau_true[l * ng + g] = tau_true;
    }

    /// Reflection, transmission and sources of every layer.
    pub fn solve(&mut self, ng: usize, mu: &[f64]) {
        let n = self.nlay;
        self.rt.resize(n * RT * ng, 0.0);
        self.src.resize(mu.len() * n * SRC * ng, 0.0);
        for l in 0..n {
            let o = split(&self.optics[l * 5 * ng..], ng);
            layer(o, split_mut(&mut self.rt[l * RT * ng..(l + 1) * RT * ng], ng));
            for (m, &mu0) in mu.iter().enumerate() {
                let at = (m * n + l) * SRC * ng;
                beam(mu0, o, split(&self.rt[l * RT * ng..], ng), split_mut(&mut self.src[at..at + SRC * ng], ng));
            }
        }
    }

    fn rt(&self, l: usize, ng: usize) -> [&[f64]; RT] {
        split(&self.rt[l * RT * ng..], ng)
    }
    fn src(&self, m: usize, l: usize, ng: usize) -> [&[f64]; SRC] {
        split(&self.src[(m * self.nlay + l) * SRC * ng..], ng)
    }
}

/// √(wμ): turns a scaled radiance into a flux, and an isotropic flux into scaled radiances (times 2).
fn unit() -> [f64; 2] {
    MU.map(|m| (W * m).sqrt())
}

/// Lambertian surface: the matrix 2α e eᵀ and the vector 2α e.
fn surface(ng: usize, diffuse: &[f64], albedo: &mut [f64]) {
    let [a, b] = unit();
    for (c, f) in [a * a, a * b, b * b].into_iter().enumerate() {
        for g in 0..ng {
            albedo[c * ng + g] = 2.0 * f * diffuse[g];
        }
    }
}
fn surface_source(ng: usize, direct: &[f64], src: &mut [f64]) {
    for (c, f) in unit().into_iter().enumerate() {
        for g in 0..ng {
            src[c * ng + g] = 2.0 * f * direct[g];
        }
    }
}

/// Scratch memory and the solution of the cloud-free scene.
#[derive(Default, Clone)]
pub struct Work4 {
    albedo: Vec<f64>,
    inter: Vec<f64>,
    src: Vec<f64>,
    /// Layers of the scene that the arrays above belong to.
    last: Vec<LayerRef>,
}

/// Two consecutive rows of an array: (upper, lower).
fn rows(v: &mut [f64], l: usize, row: usize) -> (&mut [f64], &[f64]) {
    let (a, b) = v.split_at_mut((l + 1) * row);
    (&mut a[l * row..], &b[..row])
}

impl Work4 {
    /// Fluxes of one scene for all solar angles. Start a column with the cloud-free scene and `is_clear = true`; every other scene reuses
    /// what it has in common with the scene before it, seen from the ground. The other arguments and `sink(angle, up at top, down, direct, up at surface)` are those of
    /// [`crate::solver::Work::solve_scene`].
    pub fn solve_scene(&mut self, ng: usize, slabs: &[Slab4], layers: &[LayerRef], mu: &[f64], bc: &Boundary, is_clear: bool, mut sink: impl FnMut(usize, &[f64], &[f64], &[f64], &[f64])) {
        let n = layers.len();
        let (ra, rw, rs) = (ALB * ng, INT * ng, 2 * ng);
        self.albedo.resize((n + 1) * ra, 0.0);
        self.inter.resize(n * rw, 0.0);
        self.src.resize(mu.len() * (n + 1) * rs, 0.0);
        // Everything below the lowest layer that differs from the scene before is still valid.
        let start = if is_clear || self.last.len() != n {
            surface(ng, bc.albedo_diffuse, &mut self.albedo[n * ra..]);
            for m in 0..mu.len() {
                surface_source(ng, &bc.albedo_direct[m * ng..], &mut self.src[(m * (n + 1) + n) * rs..]);
            }
            n
        } else {
            (0..n).rev().find(|&l| self.last[l] != layers[l]).map_or(0, |l| l + 1)
        };
        self.last.clear();
        self.last.extend_from_slice(layers);
        for l in (0..start).rev() {
            let (s, j) = layers[l];
            let (up, down) = rows(&mut self.albedo, l, ra);
            albedo_step(slabs[s].rt(j, ng), split(down, ng), split_mut(up, ng), split_mut(&mut self.inter[l * rw..(l + 1) * rw], ng));
        }
        let mut depth = vec![0.0; ng];
        for &(s, j) in layers {
            axpy(1.0, &slabs[s].tau_true[j * ng..(j + 1) * ng], &mut depth);
        }
        let e = unit();
        let (mut dif, mut dir, mut top, mut tru, mut up) = (vec![0.0; rs], vec![0.0; ng], vec![0.0; ng], vec![0.0; ng], vec![0.0; ng]);
        for (m, &mu0) in mu.iter().enumerate() {
            let src = &mut self.src[m * (n + 1) * rs..(m + 1) * (n + 1) * rs];
            for l in (0..start).rev() {
                let (s, j) = layers[l];
                let (above, below) = rows(src, l, rs);
                source_step(slabs[s].rt(j, ng), slabs[s].src(m, j, ng), split(&self.inter[l * rw..], ng), split(&self.albedo[(l + 1) * ra..], ng), split(below, ng), split_mut(above, ng));
            }
            dif.fill(0.0);
            for g in 0..ng {
                dir[g] = bc.solar[g] * mu0;
                tru[g] = dir[g];
                top[g] = dir[g] * (e[0] * src[g] + e[1] * src[ng + g]);
            }
            for (l, &(s, j)) in layers.iter().enumerate() {
                down_step(slabs[s].rt(j, ng), slabs[s].src(m, j, ng), split(&self.inter[l * rw..], ng), split(&src[(l + 1) * rs..], ng), split_mut(&mut dif, ng), &mut dir);
            }
            attenuate(&depth, mu0, &mut tru);
            for g in 0..ng {
                let d = e[0] * dif[g] + e[1] * dif[ng + g];
                up[g] = d * bc.albedo_diffuse[g] + dir[g] * bc.albedo_direct[m * ng + g];
                dir[g] += d;
            }
            sink(m, &top, &dir, &tru, &up);
        }
    }

    /// Tripleclouds with four streams; see [`crate::solver::Work::solve_tripleclouds`].
    pub fn solve_tripleclouds(&mut self, ng: usize, slabs: &[Slab4], r: &Regions, mu: &[f64], bc: &Boundary, mut sink: impl FnMut(usize, &[f64], &[f64], &[f64], &[f64])) {
        const N: usize = N_REGION;
        let n = r.fraction.len();
        let (ra, rw, rs) = (ALB * ng, INT * ng, 2 * ng);
        self.albedo.resize((n + 1) * N * ra, 0.0);
        self.inter.resize(n * N * rw, 0.0);
        self.src.resize((n + 1) * N * rs, 0.0);
        let find = |l: usize, k: usize| -> LayerRef {
            match (k, r.cloudy[l]) {
                (0, _) | (_, None) => (0, l),
                (k, Some(c)) => (k, c),
            }
        };
        let used = |l: usize| (0..N).filter(move |&k| r.fraction[l][k] > 0.0);
        // What the regions above an interface see of the regions below it.
        let mix_up = |l: usize, below: &[f64], above: &mut [f64], row: usize| {
            above.fill(0.0);
            for hi in 0..N {
                for lo in 0..N {
                    let t = r.transfer[l][lo][hi];
                    if t != 0.0 {
                        axpy(t, &below[lo * row..(lo + 1) * row], &mut above[hi * row..(hi + 1) * row]);
                    }
                }
            }
        };
        for k in 0..N {
            surface(ng, bc.albedo_diffuse, &mut self.albedo[(n * N + k) * ra..]);
        }
        let (mut a, mut b) = (vec![0.0; N * ra], vec![0.0; N * rs]);
        for l in (0..n).rev() {
            let (up, down) = rows(&mut self.albedo, l, N * ra);
            a.fill(0.0);
            for k in used(l) {
                let (s, j) = find(l, k);
                let w = (l * N + k) * rw;
                albedo_step(slabs[s].rt(j, ng), split(&down[k * ra..], ng), split_mut(&mut a[k * ra..(k + 1) * ra], ng), split_mut(&mut self.inter[w..w + rw], ng));
            }
            mix_up(l, &a, up, ra);
        }
        let e = unit();
        let (mut dif, mut dir, mut tru) = (vec![0.0; N * rs], vec![0.0; N * ng], vec![0.0; N * ng]);
        for (m, &mu0) in mu.iter().enumerate() {
            for k in 0..N {
                surface_source(ng, &bc.albedo_direct[m * ng..], &mut self.src[(n * N + k) * rs..]);
            }
            for l in (0..n).rev() {
                let (up, down) = rows(&mut self.src, l, N * rs);
                b.fill(0.0);
                for k in used(l) {
                    let (s, j) = find(l, k);
                    source_step(slabs[s].rt(j, ng), slabs[s].src(m, j, ng), split(&self.inter[(l * N + k) * rw..], ng),
                        split(&self.albedo[((l + 1) * N + k) * ra..], ng), split(&down[k * rs..], ng), split_mut(&mut b[k * rs..(k + 1) * rs], ng));
                }
                mix_up(l, &b, up, rs);
            }
            // Fluxes are grid-box means: each region carries its share of the area.
            for v in [&mut dif, &mut dir, &mut tru] {
                v.fill(0.0);
            }
            let mut top = vec![0.0; ng];
            for g in 0..ng {
                dir[g] = bc.solar[g] * mu0;
                tru[g] = dir[g];
                top[g] = dir[g] * (e[0] * self.src[g] + e[1] * self.src[ng + g]);
            }
            for l in 0..n {
                for (v, row) in [(&mut dif, rs), (&mut dir, ng), (&mut tru, ng)] {
                    let above = v.clone();
                    v.fill(0.0);
                    for lo in 0..N {
                        for hi in 0..N {
                            let t = r.transfer[l][lo][hi];
                            if t != 0.0 {
                                axpy(t, &above[hi * row..(hi + 1) * row], &mut v[lo * row..(lo + 1) * row]);
                            }
                        }
                    }
                }
                for k in used(l) {
                    let (s, j) = find(l, k);
                    down_step(slabs[s].rt(j, ng), slabs[s].src(m, j, ng), split(&self.inter[(l * N + k) * rw..], ng), split(&self.src[((l + 1) * N + k) * rs..], ng),
                        split_mut(&mut dif[k * rs..(k + 1) * rs], ng), &mut dir[k * ng..(k + 1) * ng]);
                    attenuate(&slabs[s].tau_true[j * ng..(j + 1) * ng], mu0, &mut tru[k * ng..(k + 1) * ng]);
                }
            }
            let (mut down, mut direct, mut up) = (vec![0.0; ng], vec![0.0; ng], vec![0.0; ng]);
            for g in 0..ng {
                let d: f64 = (0..N).map(|k| e[0] * dif[k * rs + g] + e[1] * dif[k * rs + ng + g]).sum();
                let s: f64 = (0..N).map(|k| dir[k * ng + g]).sum();
                direct[g] = (0..N).map(|k| tru[k * ng + g]).sum();
                down[g] = d + s;
                up[g] = d * bc.albedo_diffuse[g] + s * bc.albedo_direct[m * ng + g];
            }
            sink(m, &top, &down, &direct, &up);
        }
    }
}

/// Fluxes at the top (up) and at the surface (total down, direct) of one homogeneous column with one solar angle, per g-point.
pub fn boundary_fluxes(ng: usize, slab: &mut Slab4, mu0: f64, bc: &Boundary) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    slab.solve(ng, &[mu0]);
    let layers: Vec<LayerRef> = (0..slab.nlay).map(|l| (0, l)).collect();
    let mut out = (vec![], vec![], vec![]);
    Work4::default().solve_scene(ng, std::slice::from_ref(slab), &layers, &[mu0], bc, true, |_, u, d, b, _| out = (u.to_vec(), d.to_vec(), b.to_vec()));
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn column(tau: f64, w: f64, g: f64, layers: usize, mu0: f64, albedo: f64) -> (f64, f64) {
        let mut s = Slab4::default();
        s.resize(layers, 1);
        for l in 0..layers {
            let t = tau / layers as f64;
            s.set(1, l, 0, t * (1.0 - w), 0.0, moments(Optics { t: t * w, ts: t * w, tsg: t * w * g }), t);
        }
        let (u, d, _) = boundary_fluxes(1, &mut s, mu0, &Boundary { albedo_direct: &[albedo], albedo_diffuse: &[albedo], solar: &[1.0 / mu0] });
        (u[0], d[0])
    }

    #[test]
    fn conserves_energy() {
        for tau in [1e-6, 0.01, 1.0, 30.0, 1000.0] {
            for g in [0.0, 0.7, 0.86] {
                for mu0 in [0.05, 0.3, 1.0] {
                    for a in [0.0, 0.5, 1.0] {
                        let (u, d) = column(tau, 1.0, g, 1, mu0, a);
                        assert!((1.0 - u - (1.0 - a) * d).abs() < 1e-5, "{tau} {g} {mu0} {a}: {u} {d}");
                    }
                }
            }
        }
    }

    #[test]
    fn layers_can_be_split() {
        for (w, g) in [(0.0, 0.0), (0.5, 0.3), (0.99, 0.85), (1.0, 0.85)] {
            for mu0 in [0.1, 0.5, 0.9] {
                let (a, b) = (column(8.0, w, g, 1, mu0, 0.3), column(8.0, w, g, 13, mu0, 0.3));
                assert!((a.0 - b.0).abs() < 1e-7 && (a.1 - b.1).abs() < 1e-7, "{w} {g} {mu0}: {a:?} {b:?}");
            }
        }
    }

    /// Limits; the accuracy is tested against 16 streams in `validation/compare_disort.py`.
    #[test]
    fn limits() {
        // Pure absorption: Beer's law, with no diffuse light over a black surface.
        let (u, d) = column(1.0, 0.0, 0.0, 3, 0.5, 0.0);
        assert!(u.abs() < 1e-14 && (d - (-2.0f64).exp()).abs() < 1e-14);
        // The beam angle where the source solution is singular (1/k of the layer) does not matter.
        let f = |mu0: f64| column(2.0, 0.9, 0.8, 1, mu0, 0.2).1;
        let mut last = f(0.05);
        for i in 1..=9500 {
            let x = f(0.05 + i as f64 * 1e-4);
            assert!((x - last).abs() < 2e-3, "{i} {x} {last}");
            last = x;
        }
    }
}
