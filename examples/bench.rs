//! Timing. `RAYON_NUM_THREADS=1 cargo run --release --example bench`

use aktina::gas_optics::{GasOpticalDepth, GasOptics};
use aktina::particles::{CloudSpectral, Optics, ParticleOptics};
use aktina::solar::days_from_civil;
use aktina::solver::{combine, flux_profile, Boundary, Slab};
use aktina::*;
use std::time::Instant;

fn main() -> Result<(), String> {
    // 1. The RTE+RRTMGP all-sky benchmark: 60 layers, clouds, one angle, all levels.
    let (gas, part) = (GasOptics::builtin(), ParticleOptics::builtin());
    let (n, ng) = (60, gas.ng);
    let p_lev: Vec<f64> = (0..=n).map(|l| 101_000.0 * ((l as f64 + 0.3) / (n as f64 + 0.3)).powi(2)).collect();
    let p_lay: Vec<f64> = p_lev.windows(2).map(|w| 0.5 * (w[0] + w[1])).collect();
    let t_lay: Vec<f64> = p_lay.iter().map(|p| 210.0 + 90.0 * p / 101_000.0).collect();
    let mut vmr = vec![0.0; n * gas.gas_names.len()];
    for (g, name) in gas.gas_names.iter().enumerate() {
        let x = match name.as_str() { "h2o" => 5e-3, "o3" => 1e-6, "co2" => 4e-4, "ch4" => 2e-6, "n2o" => 3e-7, "o2" => 0.21, "n2" => 0.78, _ => 0.0 };
        vmr[g * n..(g + 1) * n].fill(x);
    }
    let a = vec![0.06; ng];
    let (mut tau, mut slab, mut sum) = (GasOpticalDepth::default(), Slab::default(), 0.0);
    let reps = 3000;
    let t0 = Instant::now();
    for _ in 0..reps {
        gas.optical_depth(&p_lev, &p_lay, &t_lay, &vmr, &mut tau);
        slab.resize(n, ng);
        let (mut t, mut ts, mut tsg) = (vec![0.0; ng], vec![0.0; ng], vec![0.0; ng]);
        for l in 0..n {
            let cloudy = (10_000.0..90_000.0).contains(&p_lay[l]);
            for b in 0..14 {
                let o = if cloudy { part.cloud(CloudSpectral::Band, b, Phase::Liquid, 10.0, 12.0).delta_scaled() } else { Optics::default() };
                let (s, e) = gas.band_g[b];
                t[s..e].fill(o.t); ts[s..e].fill(o.ts); tsg[s..e].fill(o.tsg);
            }
            let r = l * ng..(l + 1) * ng;
            combine(&tau.absorption[r.clone()], &tau.rayleigh[r.clone()], &t, &ts, &tsg, &mut slab.tau[r.clone()], &mut slab.ssa[r.clone()], &mut slab.g[r]);
        }
        sum += flux_profile(ng, &mut slab, 0.86, &Boundary { albedo_direct: &a, albedo_diffuse: &a, solar: &gas.solar }).up[0];
    }
    println!("RTE+RRTMGP benchmark (60 layers, clouds, 1 angle): {:.3} ms per column on one core  [{:.1}]", t0.elapsed().as_secs_f64() * 1e3 / reps as f64, sum / reps as f64);

    // 2. Production use through the high-level API.
    let model = Model::new(Options::default())?;
    let day = days_from_civil(2020, 7, 1) as f64 * 86400.0;
    let hour = [SolarInterval::new(day + 10.0 * 3600.0, day + 11.0 * 3600.0)?];
    let month = [SolarInterval::new(day, day + 31.0 * 86400.0)?];
    for (name, iv, clouds) in [
        ("hourly, clear", &hour, 0), ("hourly, 3 cloud types", &hour, 3), ("monthly, 3 cloud types", &month, 3), ("monthly, 9 cloud types", &month, 9),
    ] {
        let n = 20_000;
        let t0 = Instant::now();
        let out = model.run_many(n, iv, |i| {
            let lat = -60.0 + 120.0 * i as f64 / n as f64;
            let c = [Cloud::low(0.1, 8.0), Cloud::mid(0.1, 5.0), Cloud::high(0.1, 2.0)];
            Ok((Column {
                lat, lon: 20.0, atmosphere: Atmosphere::standard(lat, 183.0, 101_300.0)?,
                aerosol: AerosolInput::Column { optics: Aerosol::single(0.55, 0.15, 0.94, 0.7, 1.3), profile: AerosolProfile::ScaleHeight(2000.0), types: AerosolTypes::default() },
                clouds: Clouds::Types((0..clouds).map(|k| c[k % 3]).collect()), ocean_fraction: 0.0, thermal: Thermal::default(), surface: Surface::Broadband(0.15),
            }, 0))
        });
        let dt = t0.elapsed().as_secs_f64();
        let mean = out.iter().map(|o| o.as_ref().unwrap().all.sfc_down).sum::<f64>() / n as f64;
        println!("{name:<24} {:>8.0} columns/s on {} threads   (mean SSR {mean:.1})", n as f64 / dt, rayon::current_num_threads());
    }
    // 3. Full profiles: 72 layers with cloud in 20 of them (Tripleclouds).
    let p_lev: Vec<f64> = (0..=72).map(|l| 1.0 + 101_300.0 * (l as f64 / 72.0).powi(2)).collect();
    let mid: Vec<f64> = p_lev.windows(2).map(|w| 0.5 * (w[0] + w[1])).collect();
    let on = |p: f64, a: f64, b: f64| if (a..b).contains(&p) { 1.0 } else { 0.0 };
    let each = |f: &dyn Fn(f64) -> f64| mid.iter().map(|p| f(*p)).collect::<Vec<f64>>();
    let atmosphere = Atmosphere::from_layers(&p_lev, &each(&|p| 215.0 + 75.0 * p / 1e5), &each(&|p| 1e-2 * (p / 1e5).powi(3)), &each(&|p| if p < 1e4 { 5e-6 } else { 1e-7 }))?;
    let cloud = CloudProfile {
        fraction: each(&|p| 0.3 * on(p, 25_000.0, 40_000.0) + 0.4 * on(p, 70_000.0, 92_000.0)), liquid: each(&|p| 4e-5 * on(p, 70_000.0, 92_000.0)),
        ice: each(&|p| 8e-6 * on(p, 25_000.0, 40_000.0)), liquid_radius: vec![10.0; 72], ice_radius: vec![30.0; 72], inhomogeneity: vec![0.75; 72],
        decorrelation_length: 2000.0, overlap_parameter: None,
    };
    for (name, iv) in [("hourly, 72-layer profile", &hour), ("monthly, 72-layer profile", &month)] {
        let n = 6000;
        let t0 = Instant::now();
        let out = model.run_many(n, iv, |i| Ok((Column {
            lat: -60.0 + 120.0 * i as f64 / n as f64, lon: 20.0, atmosphere: atmosphere.clone(), aerosol: AerosolInput::None,
            clouds: Clouds::Profile(cloud.clone()), ocean_fraction: 0.0, thermal: Thermal::default(), surface: Surface::Broadband(0.15),
        }, 0)));
        println!("{name:<26} {:>6.0} columns/s on {} threads   (cloud cover {:.2})", n as f64 / t0.elapsed().as_secs_f64(), rayon::current_num_threads(), out[0].as_ref().unwrap().cloud_cover);
    }
    Ok(())
}
