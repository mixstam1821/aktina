//! Write spectral optical properties and aktina's fluxes for `validation/compare_disort.py`.
use aktina::gas_optics::{GasOpticalDepth, GasOptics};
use aktina::particles::{Aerosol, CloudSpectral, Optics, ParticleOptics, Phase};
use aktina::four_stream::{boundary_fluxes, moments, Slab4};
use aktina::solver::{combine, flux_profile, Boundary, Slab};
use aktina::solar::{days_from_civil, SolarInterval};
use aktina::Atmosphere;
use std::io::Write;

fn main() {
    let (gas, part) = (GasOptics::builtin(), ParticleOptics::builtin());
    let atm = Atmosphere::standard(45.0, 197.0, 101_300.0).unwrap();
    let (n, ng) = (atm.t.len(), gas.ng);
    let p: Vec<f64> = (0..n).map(|l| atm.p_lay(l)).collect();
    let mut vmr = vec![0.0; n * gas.gas_names.len()];
    for (g, name) in gas.gas_names.iter().enumerate() {
        let r = &mut vmr[g * n..(g + 1) * n];
        match name.as_str() { "h2o" => r.copy_from_slice(&atm.h2o), "o3" => r.copy_from_slice(&atm.o3), "co2" => r.fill(atm.co2), "o2" => r.fill(atm.o2), "ch4" => r.fill(atm.ch4), "n2o" => r.fill(atm.n2o), "n2" => r.fill(atm.n2), _ => {} }
    }
    let mut tau = GasOpticalDepth::default();
    gas.optical_depth(&atm.p_lev, &p, &atm.t, &vmr, &mut tau);
    let z = atm.heights();
    let mut f = std::fs::File::create(std::env::args().nth(1).expect("output file")).unwrap();
    let mut put = |v: &[f64]| v.iter().for_each(|x| f.write_all(&x.to_le_bytes()).unwrap());
    // (aerosol optical depth, liquid cloud optical depth, ice cloud optical depth)
    let cases = [(0.0, 0.0, 0.0), (0.2, 0.0, 0.0), (0.8, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 4.0, 0.0), (0.0, 10.0, 0.0), (0.0, 30.0, 0.0), (0.0, 0.0, 0.5), (0.0, 0.0, 2.0), (0.0, 0.0, 8.0)];
    // Three fixed angles, then the quadrature for a July monthly mean at 38 N.
    let day = days_from_civil(2020, 7, 1) as f64 * 86400.0;
    let july = SolarInterval::new(day, day + 31.0 * 86400.0).unwrap().angles(38.0, 23.7, 5);
    let mus: Vec<f64> = [0.2, 0.5, 0.9].into_iter().chain(july.mu.iter().copied()).collect();
    put(&[cases.len() as f64, mus.len() as f64, n as f64, ng as f64]);
    put(&mus);
    put(&july.weight);
    put(&gas.solar);
    for (aod, liq, ice) in cases {
        let aer = Aerosol::single(0.55, aod, 0.93, 0.70, 1.3).bands(&gas);
        let (lo, hi) = (|l: usize| (80_000.0..90_000.0).contains(&p[l]), |l: usize| (25_000.0..35_000.0).contains(&p[l]));
        let (nlo, nhi) = ((0..n).filter(|&l| lo(l)).count() as f64, (0..n).filter(|&l| hi(l)).count() as f64);
        let (wl, wi) = (part.water_path(Phase::Liquid, liq, 10.0) / nlo, part.water_path(Phase::Ice, ice, 30.0) / nhi);
        let (mut slab, mut four) = (Slab::default(), Slab4::default());
        slab.resize(n, ng);
        four.resize(n, ng);
        let mut raw = vec![vec![]; 3];
        for l in 0..n {
            let share = (-z[l + 1] / 2000.0).exp() - (-z[l] / 2000.0).exp();
            let (mut t, mut ts, mut tsg) = (vec![], vec![], vec![]);
            for g in 0..ng {
                let a = aer[gas.band_of_g[g]];
                let a = Optics { t: a.t * share, ts: a.ts * share, tsg: a.tsg * share };
                let c = if lo(l) && liq > 0.0 { part.cloud(CloudSpectral::GPoint, g, Phase::Liquid, wl, 10.0) }
                    else if hi(l) && ice > 0.0 { part.cloud(CloudSpectral::GPoint, g, Phase::Ice, wi, 30.0) } else { Optics::default() };
                let mut s = a.delta_scaled();
                s += c.delta_scaled();
                t.push(s.t); ts.push(s.ts); tsg.push(s.tsg);
                let mut u = a;
                u += c;
                let i = l * ng + g;
                let (x, y) = (moments(a), moments(c));
                four.set(ng, l, g, tau.absorption[i], tau.rayleigh[i], std::array::from_fn(|k| x[k] + y[k]), 0.0);
                raw[0].push(tau.absorption[i] + (u.t - u.ts));
                raw[1].push(tau.rayleigh[i]);
                raw[2].extend([a.ts, c.ts, if c.ts > 0.0 { c.tsg / c.ts } else { 0.0 }]);
            }
            let r = l * ng..(l + 1) * ng;
            combine(&tau.absorption[r.clone()], &tau.rayleigh[r.clone()], &t, &ts, &tsg, &mut slab.tau[r.clone()], &mut slab.ssa[r.clone()], &mut slab.g[r]);
        }
        raw.iter().for_each(|v| put(v));
        let a = vec![0.2; ng];
        for &mu in &mus {
            let o = flux_profile(ng, &mut slab, mu, &Boundary { albedo_direct: &a, albedo_diffuse: &a, solar: &gas.solar });
            let (u, d, _) = boundary_fluxes(ng, &mut four, mu, &Boundary { albedo_direct: &a, albedo_diffuse: &a, solar: &gas.solar });
            put(&[o.up[0], o.down[n], u.iter().sum(), d.iter().sum()]);
        }
    }
}
