//! Compare the port with published reference solutions.
//!
//! `cargo run --release --example validate -- <reference dir> [<224-g-point tables dir>]`
//! (reference files are written by `validation/make_reference.py`).

#![allow(dead_code)] // also included by tests/reference.rs

use aktina::gas_optics::{GasOpticalDepth, GasOptics, N_BAND};
use aktina::particles::{CloudSpectral, Optics, ParticleOptics, Phase, Species};
use aktina::solver::{combine, flux_profile, Boundary, FluxProfile, Slab};
use aktina::tables::Tables;
use std::fs;

struct Problem<'a> {
    p_lev: &'a [f64],
    p_lay: &'a [f64],
    t_lay: &'a [f64],
    vmr: Vec<f64>,
    mu0: f64,
    tsi: Option<f64>,
    albedo: f64,
}

fn solve(gas: &GasOptics, p: &Problem, particles: impl Fn(usize, usize) -> Optics) -> FluxProfile {
    let (ng, nlay) = (gas.ng, p.p_lay.len());
    let mut tau = GasOpticalDepth::default();
    gas.optical_depth(p.p_lev, p.p_lay, p.t_lay, &p.vmr, &mut tau);
    let mut slab = Slab::default();
    slab.resize(nlay, ng);
    for l in 0..nlay {
        let o: Vec<Optics> = (0..ng).map(|g| particles(l, g)).collect();
        let part = |f: fn(&Optics) -> f64| o.iter().map(f).collect::<Vec<_>>();
        let r = l * ng..(l + 1) * ng;
        combine(&tau.absorption[r.clone()], &tau.rayleigh[r.clone()], &part(|o| o.t), &part(|o| o.ts), &part(|o| o.tsg),
            &mut slab.tau[r.clone()], &mut slab.ssa[r.clone()], &mut slab.g[r]);
    }
    let sum: f64 = gas.solar.iter().sum();
    let solar: Vec<f64> = gas.solar.iter().map(|s| s * p.tsi.map_or(1.0, |t| t / sum)).collect();
    let a = vec![p.albedo; ng];
    flux_profile(ng, &mut slab, p.mu0, &Boundary { albedo_direct: &a, albedo_diffuse: &a, solar: &solar })
}

#[derive(Default)]
struct Stats {
    n: usize,
    bias: f64,
    sq: f64,
    max: f64,
}
impl Stats {
    fn add(&mut self, d: f64) {
        self.n += 1;
        self.bias += d;
        self.sq += d * d;
        self.max = self.max.max(d.abs());
    }
    fn show(&self, name: &str) {
        println!("  {name:<34} bias {:+10.2e}  rms {:9.2e}  max {:9.2e} W m-2  (n = {})",
            self.bias / self.n as f64, (self.sq / self.n as f64).sqrt(), self.max, self.n);
    }
}

fn read(dir: &str, f: &str) -> Result<Tables, String> {
    Tables::parse(&fs::read(format!("{dir}/{f}")).map_err(|e| format!("{f}: {e}"))?)
}

fn rfmip(gas: &GasOptics, dir: &str) -> Result<(), String> {
    let t = read(dir, "rfmip.bin")?;
    let v = |n: &str| t.f64(n).unwrap();
    let (plev, play, tlay, h2o, o3) = (v("p_lev"), v("p_lay"), v("t_lay"), v("h2o"), v("o3"));
    let (alb, tsi, sza, gm, rsd, rsu) = (v("albedo"), v("tsi"), v("sza"), v("gm"), v("rsd"), v("rsu"));
    let names = t.text("gas")?;
    let (mut dn, mut up) = (Stats::default(), Stats::default());
    for e in 0..18 {
        for s in (0..100).filter(|&s| sza[s] < 90.0 - 1e-9) {
            let mut p_lev = plev[s * 61..(s + 1) * 61].to_vec();
            let top = if p_lev[0] < p_lev[60] { 0 } else { 60 };
            assert_eq!(top, 0);
            p_lev[0] = gas.press_min;
            let mut vmr = vec![0.0; 60 * gas.gas_names.len()];
            for (g, n) in gas.gas_names.iter().enumerate() {
                let row = &mut vmr[g * 60..(g + 1) * 60];
                let at = (e * 100 + s) * 60;
                match n.as_str() {
                    "h2o" => row.copy_from_slice(&h2o[at..at + 60]),
                    "o3" => row.copy_from_slice(&o3[at..at + 60]),
                    _ => if let Some(i) = names.iter().position(|x| x == n) { row.fill(gm[e * names.len() + i]) },
                }
            }
            let at = (e * 100 + s) * 60;
            let p = Problem { p_lev: &p_lev, p_lay: &play[s * 60..(s + 1) * 60], t_lay: &tlay[at..at + 60], vmr,
                mu0: sza[s].to_radians().cos(), tsi: Some(tsi[s]), albedo: alb[s] };
            let f = solve(gas, &p, |_, _| Optics::default());
            for l in 0..61 {
                let i = (e * 100 + s) * 61 + l;
                dn.add(f.down[l] - rsd[i]);
                up.add(f.up[l] - rsu[i]);
            }
        }
    }
    println!("RFMIP clear sky, {} g-points, vs RTE+RRTMGP Fortran reference (every level)", gas.ng);
    dn.show("downwelling");
    up.show("upwelling");
    Ok(())
}

/// Largest difference at any level, W m-2.
pub fn allsky(gas: &GasOptics, part: &ParticleOptics, dir: &str, file: &str, res: CloudSpectral) -> Result<f64, String> {
    let t = read(dir, file)?;
    let v = |n: &str| t.f64(n).unwrap();
    let d = t.dims("p_lay")?.to_vec();
    let (nlay, ncol) = (d[0], d[1]);
    let col = |a: &[f64], c: usize, n: usize| (0..n).map(|l| a[l * ncol + c]).collect::<Vec<_>>();
    let atype = t.i32("aero_type").unwrap_or(vec![0; nlay * ncol]);
    let zero = vec![0.0; nlay * ncol];
    let (asize, amass) = (t.f64("aero_size").unwrap_or(zero.clone()), t.f64("aero_mass").unwrap_or(zero));
    let (mut dn, mut up, mut dir_) = (Stats::default(), Stats::default(), Stats::default());
    for c in 0..ncol {
        let (plev, play, tlay) = (col(&v("p_lev"), c, nlay + 1), col(&v("p_lay"), c, nlay), col(&v("t_lay"), c, nlay));
        let flip = plev[0] > plev[nlay];
        let ord = |mut x: Vec<f64>| { if flip { x.reverse() } x };
        let (plev, play, tlay) = (ord(plev), ord(play), ord(tlay));
        let (h2o, o3) = (ord(col(&v("h2o"), c, nlay)), ord(col(&v("o3"), c, nlay)));
        let (lwp, iwp) = (ord(col(&v("lwp"), c, nlay)), ord(col(&v("iwp"), c, nlay)));
        let (rel, dei) = (ord(col(&v("rel"), c, nlay)), ord(col(&t.f64("dei").or_else(|_| t.f64("rei")).unwrap(), c, nlay)));
        let (asize, amass) = (ord(col(&asize, c, nlay)), ord(col(&amass, c, nlay)));
        let aty = ord((0..nlay).map(|l| atype[l * ncol + c] as f64).collect());
        let mut vmr = vec![0.0; nlay * gas.gas_names.len()];
        for (g, n) in gas.gas_names.iter().enumerate() {
            let row = &mut vmr[g * nlay..(g + 1) * nlay];
            match n.as_str() {
                "h2o" => row.copy_from_slice(&h2o),
                "o3" => row.copy_from_slice(&o3),
                "co2" => row.fill(348e-6),
                "ch4" => row.fill(1650e-9),
                "n2o" => row.fill(306e-9),
                "n2" => row.fill(0.7808),
                "o2" => row.fill(0.2095),
                _ => {}
            }
        }
        let aer: Vec<[Optics; N_BAND]> = (0..nlay).map(|l| {
            let sp = match aty[l] as i32 { 1 => Species::Dust, 3 => Species::Sulfate, _ => return [Optics::default(); N_BAND] };
            // Relative humidity exactly as in rrtmgp_allsky.F90.
            let mmr = h2o[l] * (0.018016 / 0.028964);
            let q = (mmr / (1.0 + mmr)).max(1e-7);
            let es = (17.67 * (tlay[l] - 273.16) / (tlay[l] - 29.65)).exp();
            part.merra(sp, amass[l], asize[l], 0.01 * 0.263 * play[l] * q / es).unwrap().map(|o| o.delta_scaled())
        }).collect();
        let p = Problem { p_lev: &plev, p_lay: &play, t_lay: &tlay, vmr, mu0: 0.86, tsi: None, albedo: 0.06 };
        let f = solve(gas, &p, |l, g| {
            let b = gas.band_of_g[g];
            let i = if res == CloudSpectral::Band { b } else { g };
            let mut o = Optics::default();
            if lwp[l] > 0.0 { o += part.cloud(res, i, Phase::Liquid, lwp[l], rel[l]) }
            if iwp[l] > 0.0 { o += part.cloud(res, i, Phase::Ice, iwp[l], 0.5 * dei[l]) }
            let mut o = o.delta_scaled();
            o += aer[l][b];
            o
        });
        let (rd, ru, rb) = (ord(col(&v("sw_flux_dn"), c, nlay + 1)), ord(col(&v("sw_flux_up"), c, nlay + 1)), ord(col(&v("sw_flux_dir"), c, nlay + 1)));
        for l in 0..=nlay {
            dn.add(f.down[l] - rd[l]);
            up.add(f.up[l] - ru[l]);
            dir_.add(f.direct[l] - rb[l]);
        }
    }
    println!("{file} ({:?} clouds) vs RTE+RRTMGP Fortran reference (every level)", res);
    dn.show("downwelling");
    up.show("upwelling");
    dir_.show("direct");
    Ok(dn.max.max(up.max).max(dir_.max))
}

/// Mean SSR bias over all angles, W m-2.
pub fn ckdmip(gas: &GasOptics, dir: &str) -> Result<f64, String> {
    let t = read(dir, "ckdmip.bin")?;
    let v = |n: &str| t.f64(n).unwrap();
    let (plev, play, tlay, x, mu) = (v("p_lev"), v("p_lay"), v("t_lay"), v("vmr"), v("mu0"));
    let (up, dn, di) = (v("up"), v("dn"), v("direct"));
    let names = t.text("gas")?;
    println!("CKDMIP present-day, {} g-points, vs line-by-line (50 profiles)", gas.ng);
    println!("  {:>5} {:>9} | {:>16} | {:>16} | {:>16} | {:>16}", "mu0", "TOA down", "SSR bias / rms", "direct bias/rms", "TOA up bias/rms", "absorbed bias/rms");
    let mut every = [0.0; 4];
    for (m, &mu0) in mu.iter().enumerate() {
        let mut s: [Stats; 4] = Default::default();
        let mut inc = 0.0;
        for c in 0..50 {
            let at = |l: usize| (c * 5 + m) * 55 + l;
            let mut vmr = vec![0.0; 54 * gas.gas_names.len()];
            for (g, n) in gas.gas_names.iter().enumerate() {
                if let Some(i) = names.iter().position(|x| x == n) {
                    for l in 0..54 {
                        // CKDMIP mole fractions are relative to moist air.
                        let w = x[c * names.len() * 54 + l];
                        vmr[g * 54 + l] = x[(c * names.len() + i) * 54 + l] / if n == "h2o" { 1.0 - w } else { 1.0 };
                    }
                }
            }
            let p_lay: Vec<f64> = play[c * 54..(c + 1) * 54].iter().map(|p| p.max(gas.press_min)).collect();
            let p = Problem { p_lev: &plev[c * 55..(c + 1) * 55], p_lay: &p_lay, t_lay: &tlay[c * 54..(c + 1) * 54], vmr,
                mu0, tsi: Some(dn[at(0)] / mu0), albedo: up[at(54)] / dn[at(54)] };
            let f = solve(gas, &p, |_, _| Optics::default());
            inc += dn[at(0)] / 50.0;
            let abs = |u0: f64, dn: f64, un: f64, d0: f64| d0 - u0 - dn + un;
            s[0].add(f.down[54] - dn[at(54)]);
            s[1].add(f.direct[54] - di[at(54)]);
            s[2].add(f.up[0] - up[at(0)]);
            s[3].add(abs(f.up[0], f.down[54], f.up[54], f.down[0]) - abs(up[at(0)], dn[at(54)], up[at(54)], dn[at(0)]));
        }
        print!("  {mu0:5.2} {inc:9.1}");
        for (i, x) in s.iter().enumerate() {
            print!(" | {:+7.2} {:8.2}", x.bias / 50.0, (x.sq / 50.0).sqrt());
            every[i] += x.bias / 250.0;
        }
        println!();
    }
    println!("  mean over angles: SSR {:+.2}, direct {:+.2}, TOA up {:+.2}, absorbed {:+.2} W m-2", every[0], every[1], every[2], every[3]);
    Ok(every[0])
}

fn main() -> Result<(), String> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let dir = args.first().ok_or("usage: validate <reference dir> [<224-g-point tables dir>]")?;
    let small = GasOptics::builtin();
    allsky(&small, &ParticleOptics::builtin(), dir, "allsky-aerosol-g112.bin", CloudSpectral::Band)?;
    ckdmip(&small, dir)?;
    if let Some(d) = args.get(1) {
        let b = |f: &str| fs::read(format!("{d}/{f}")).map_err(|e| format!("{f}: {e}"));
        let big = GasOptics::from_bytes(&b("gas-sw-g224.bin")?)?;
        let part = ParticleOptics::from_bytes(&b("particles-sw-g224.bin")?)?;
        rfmip(&big, dir)?;
        allsky(&big, &part, dir, "allsky-aerosol-g224.bin", CloudSpectral::Band)?;
        allsky(&big, &part, dir, "allsky-cloud-gpt-g224.bin", CloudSpectral::GPoint)?;
        ckdmip(&big, dir)?;
    }
    Ok(())
}
