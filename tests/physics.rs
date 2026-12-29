//! Properties the high-level model must have whatever the coefficients.
use aktina::solar::days_from_civil;
use aktina::*;
use std::sync::OnceLock;

fn model() -> &'static Model {
    static M: OnceLock<Model> = OnceLock::new();
    M.get_or_init(|| Model::new(Options { aerosol_free: true, ..Default::default() }).unwrap())
}
fn july() -> SolarInterval {
    let d = days_from_civil(2020, 7, 1) as f64 * 86400.0;
    SolarInterval::new(d, d + 31.0 * 86400.0).unwrap()
}
fn athens() -> Column {
    let mut atmosphere = Atmosphere::standard(38.0, 197.0, 101_300.0).unwrap();
    atmosphere.set_water_path(22.0).unwrap();
    atmosphere.set_ozone_column(320.0).unwrap();
    Column { lat: 38.0, lon: 23.7, atmosphere, aerosol: aerosol(0.2, 0.93), clouds: Clouds::Types(vec![]), ocean_fraction: 0.0, thermal: Thermal::default(), surface: Surface::Broadband(0.2) }
}
fn aerosol(aod: f64, ssa: f64) -> AerosolInput {
    AerosolInput::Column { optics: Aerosol::single(0.55, aod, ssa, 0.7, 1.3), profile: AerosolProfile::ScaleHeight(2000.0), types: AerosolTypes::default() }
}
fn go(m: &Model, c: &Column) -> Output {
    m.run(c, &july(), &mut Workspace::default()).unwrap()
}
fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a} vs {b}");
}

#[test]
fn budget_closes_and_is_ordered() {
    let c = Column { clouds: Clouds::Types(vec![Cloud::low(0.3, 10.0), Cloud::high(0.2, 2.0)]), ..athens() };
    let o = go(model(), &c);
    for f in [o.all, o.clear, o.all_no_aerosol.unwrap(), o.clear_no_aerosol.unwrap()] {
        assert!(f.sfc_down > 0.0 && f.sfc_down < f.toa_down);
        assert!(f.sfc_direct >= 0.0 && f.sfc_direct < f.sfc_down);
        assert!(f.atmosphere_absorbed() > 0.0);
        close(f.sfc_up, 0.2 * f.sfc_down, 1e-9);
        close(f.toa_down, o.all.toa_down, 0.0);
    }
    assert!(o.all.sfc_down < o.clear.sfc_down && o.all.toa_up > o.clear.toa_up);
    assert!(o.clear.sfc_down < o.clear_no_aerosol.unwrap().sfc_down);
    close(o.sfc_down_band.iter().sum::<f64>(), o.all.sfc_down, 1e-9);
}

/// Without absorption all energy must come back out at the top above a white surface.
#[test]
fn conservative_scattering_conserves_energy() {
    use aktina::solver::{flux_profile, Boundary, Slab};
    let mut s = Slab::default();
    s.resize(3, 1);
    s.tau.copy_from_slice(&[0.1, 5.0, 0.5]);
    s.ssa.copy_from_slice(&[1.0; 3]);
    s.g.copy_from_slice(&[0.0, 0.46, 0.4]);
    for mu in [0.05, 0.3, 0.577, 0.9, 1.0] {
        let f = flux_profile(1, &mut s, mu, &Boundary { albedo_direct: &[1.0], albedo_diffuse: &[1.0], solar: &[1361.0] });
        close(f.up[0], 1361.0 * mu, 1361.0 * mu * 2e-3);
        for l in 0..4 {
            close(f.up[l], f.down[l], 3.0);
        }
    }
}

/// Partial cover must equal the area-weighted overcast solutions, which also proves that reusing the
/// cloud-free solution below the cloud base changes nothing.
#[test]
fn exclusive_cover_is_an_area_average() {
    let one = |c: Cloud| go(model(), &Column { clouds: Clouds::Types(vec![Cloud { fraction: 1.0, ..c }]), ..athens() }).all;
    let (a, b, clear) = (one(Cloud::low(1.0, 12.0)), one(Cloud::high(1.0, 3.0)), go(model(), &athens()).all);
    let mix = go(model(), &Column { clouds: Clouds::Types(vec![Cloud::low(0.3, 12.0), Cloud::high(0.25, 3.0)]), ..athens() }).all;
    let avg = |f: fn(&Fluxes) -> f64| 0.3 * f(&a) + 0.25 * f(&b) + 0.45 * f(&clear);
    close(mix.sfc_down, avg(|f| f.sfc_down), 1e-9);
    close(mix.sfc_direct, avg(|f| f.sfc_direct), 1e-9);
    close(mix.toa_up, avg(|f| f.toa_up), 1e-9);
    close(mix.sfc_up, avg(|f| f.sfc_up), 1e-9);
}

#[test]
fn overlap_rules() {
    let run = |overlap, f: [f64; 2]| {
        let m = Model::new(Options { overlap, ..Default::default() }).unwrap();
        m.run(&Column { clouds: Clouds::Types(vec![Cloud::low(f[0], 12.0), Cloud::high(f[1], 3.0)]), ..athens() }, &july(), &mut Workspace::default())
    };
    let ssr = |o| run(o, [0.4, 0.4]).unwrap().all.sfc_down;
    let (e, r, m) = (ssr(Overlap::Exclusive), ssr(Overlap::Random), ssr(Overlap::Maximum));
    assert!(e < r && r < m, "{e} {r} {m}"); // less total cover, more light
    // Both overcast: random and maximum agree, exclusive is impossible.
    close(run(Overlap::Random, [1.0, 1.0]).unwrap().all.sfc_down, run(Overlap::Maximum, [1.0, 1.0]).unwrap().all.sfc_down, 1e-9);
    assert!(run(Overlap::Exclusive, [0.7, 0.7]).unwrap_err().contains("overlap"));
}

#[test]
fn full_and_scaled_optics_agree() {
    // The same column as explicit layers and through the band interface.
    let c = athens();
    let m = model();
    let bands = Aerosol::single(0.55, 0.2, 0.93, 0.7, 1.3).bands(&m.gas);
    let z = c.atmosphere.heights();
    let w: Vec<f64> = z.windows(2).map(|w| (-w[1] / 2000.0).exp() - (-w[0] / 2000.0).exp()).collect();
    let s: f64 = w.iter().sum();
    let layers = w.iter().map(|w| bands.map(|o| aktina::particles::Optics { t: o.t * w / s, ts: o.ts * w / s, tsg: o.tsg * w / s })).collect();
    let a = go(m, &c).all;
    let b = go(m, &Column { aerosol: AerosolInput::Layers(layers), ..c }).all;
    close(a.sfc_down, b.sfc_down, 1e-9);
}

#[test]
fn night_and_bad_input() {
    let m = model();
    let day = days_from_civil(2020, 12, 21) as f64 * 86400.0;
    let night = SolarInterval::new(day, day + 3600.0).unwrap();
    let o = m.run(&athens(), &night, &mut Workspace::default()).unwrap();
    assert_eq!(o.all, Fluxes::default());
    let bad = |c: Column| m.run(&c, &july(), &mut Workspace::default()).unwrap_err();
    assert!(bad(Column { clouds: Clouds::Types(vec![Cloud::low(35.0, 5.0)]), ..athens() }).contains("percent"));
    assert!(bad(Column { aerosol: aerosol(0.2, 1.4), ..athens() }).contains("single-scattering"));
    assert!(bad(Column { surface: Surface::Broadband(-0.1), ..athens() }).contains("albedo"));
    assert!(bad(Column { clouds: Clouds::Types(vec![Cloud { effective_radius: 200.0, ..Cloud::low(0.3, 5.0) }]), ..athens() }).contains("radius"));
}

#[test]
fn parallel_batches_match_single_runs() {
    let m = model();
    let iv = [july()];
    let col = |i: usize| Column { lat: i as f64 - 20.0, clouds: Clouds::Types(if i % 2 == 0 { vec![Cloud::mid(0.4, i as f64 + 1.0)] } else { vec![] }), ..athens() };
    let many = m.run_many(40, &iv, |i| Ok((col(i), 0)));
    for (i, o) in many.into_iter().enumerate() {
        assert_eq!(o.unwrap(), go(m, &col(i)));
    }
}

fn profile(f: impl Fn(f64) -> (f64, f64, f64)) -> (Column, CloudProfile) {
    let c = athens();
    let n = c.atmosphere.t.len();
    let mut p = CloudProfile { liquid_radius: vec![10.0; n], ice_radius: vec![30.0; n], inhomogeneity: vec![0.0; n], decorrelation_length: 2000.0, ..Default::default() };
    for l in 0..n {
        let (a, q, i) = f(c.atmosphere.p_lay(l));
        p.fraction.push(a);
        p.liquid.push(q);
        p.ice.push(i);
    }
    (c, p)
}

/// One overcast, uniform cloud: the Tripleclouds path must equal the cloud-type path.
#[test]
fn profile_and_type_agree_when_overcast() {
    let m = model();
    let (c, p) = profile(|x| if (80_000.0..90_000.0).contains(&x) { (1.0, 1e-4, 0.0) } else { (0.0, 0.0, 0.0) });
    let a = go(m, &Column { clouds: Clouds::Profile(p), ..c.clone() });
    // Same water as an optical depth.
    let path: f64 = (0..c.atmosphere.t.len()).filter(|&l| (80_000.0..90_000.0).contains(&c.atmosphere.p_lay(l))).map(|l| 1e-4 * (c.atmosphere.p_lev[l + 1] - c.atmosphere.p_lev[l]) / 9.80665 * 1000.0).sum();
    let tau = path / m.particles.water_path(Phase::Liquid, 1.0, 10.0);
    let b = go(m, &Column { clouds: Clouds::Types(vec![Cloud::low(1.0, tau)]), ..c });
    close(a.all.sfc_down, b.all.sfc_down, 1e-7);
    close(a.all.sfc_direct, b.all.sfc_direct, 1e-7);
    close(a.all.toa_up, b.all.toa_up, 1e-7);
    close(a.cloud_cover, 1.0, 1e-12);
    close(a.cloud_optical_depth, tau, 1e-9);
}

/// Partly cloudy profile against an explicit average over many independent subcolumns.
#[test]
fn tripleclouds_is_close_to_independent_columns() {
    let m = model();
    let cloud = |x: f64| {
        if (30_000.0..45_000.0).contains(&x) { (0.4, 0.0, 1.5e-5) } else if (75_000.0..92_000.0).contains(&x) { (0.5, 6e-5, 0.0) } else { (0.0, 0.0, 0.0) }
    };
    let (c, mut p) = profile(cloud);
    p.decorrelation_length = f64::INFINITY; // maximum-random: the two decks are independent
    let tc = go(m, &Column { clouds: Clouds::Profile(p.clone()), ..c.clone() });
    close(tc.cloud_cover, 1.0 - 0.6 * 0.5, 1e-9);
    // Exact: four combinations of overcast decks.
    let mut sum = 0.0;
    for (low, high, w) in [(0, 0, 0.3), (1, 0, 0.3), (0, 1, 0.2), (1, 1, 0.2)] {
        let mut q = p.clone();
        for l in 0..q.fraction.len() {
            let on = if q.ice[l] > 0.0 { high } else { low };
            let f = q.fraction[l].max(1e-9);
            q.liquid[l] /= f;
            q.ice[l] /= f;
            q.fraction[l] = if q.fraction[l] > 0.0 && on == 1 { 1.0 } else { 0.0 };
        }
        sum += w * go(m, &Column { clouds: Clouds::Profile(q), ..c.clone() }).all.sfc_down;
    }
    println!("Tripleclouds {:.2}, separate columns {sum:.2} W m-2", tc.all.sfc_down);
    // Tripleclouds mixes the light reflected between the decks sideways; separate columns trap it. The
    // surface therefore receives slightly more, never less.
    assert!(tc.all.sfc_down >= sum && tc.all.sfc_down < 1.03 * sum, "{} vs {sum}", tc.all.sfc_down);
}

#[test]
fn inhomogeneous_clouds_let_more_light_through() {
    let run = |f| go(model(), &Column { clouds: Clouds::Types(vec![Cloud { inhomogeneity: f, ..Cloud::low(0.8, 12.0) }]), ..athens() });
    let (a, b) = (run(0.0), run(1.0));
    assert!(b.all.sfc_down > a.all.sfc_down + 3.0);
    close(a.cloud_optical_depth, b.cloud_optical_depth, 1e-9);
}

#[test]
fn ocean_and_curvature() {
    let c = Column { ocean_fraction: 1.0, ..athens() };
    let o = go(model(), &c).clear;
    let a = o.sfc_up / o.sfc_down;
    assert!((0.03..0.08).contains(&a), "{a}");
    let flat = Model::new(Options { curvature: false, ..Default::default() }).unwrap();
    let low = |m: &Model| m.run(&athens(), &SolarInterval::fixed_angle(0.05), &mut Workspace::default()).unwrap().all;
    let (x, y) = (low(model()), low(&flat));
    close(x.toa_down, y.toa_down, 1e-9);
    assert!(x.sfc_down > y.sfc_down);
}

#[test]
fn species_aerosol() {
    let c = athens();
    let n = c.atmosphere.t.len();
    let mut v = vec![[0.0; 15]; n];
    for (l, x) in v.iter_mut().enumerate() {
        if c.atmosphere.p_lay(l) > 70_000.0 {
            x[1] = 5e-9; // dust
            x[10] = 3e-9; // sulfate
            x[11] = 2e-10; // black carbon
        }
    }
    let o = go(model(), &Column { aerosol: AerosolInput::Species(v), ..c });
    assert!((0.02..0.3).contains(&o.aerosol_optical_depth), "{}", o.aerosol_optical_depth);
    assert!(o.clear.sfc_down < o.clear_no_aerosol.unwrap().sfc_down);
}

/// Types add spectral detail to column aerosol, but the given optical depth, Ångström exponent and absorption hold.
#[test]
fn aerosol_types_respect_the_given_optics() {
    let model = Model::new(Options::default()).unwrap();
    let ssr = |ssa: f64, alpha: f64, types: AerosolTypes| {
        let mut atmosphere = Atmosphere::standard(40.0, 197.0, 101_300.0).unwrap();
        atmosphere.set_water_path(25.0).unwrap();
        let aerosol = AerosolInput::Column { optics: Aerosol::single(0.55, 0.3, ssa, 0.7, alpha), profile: AerosolProfile::ScaleHeight(2000.0), types };
        let c = Column { lat: 40.0, lon: 0.0, atmosphere, aerosol, clouds: Clouds::Types(vec![]), surface: Surface::Broadband(0.2), ocean_fraction: 0.0, thermal: Thermal::default() };
        let o = model.run(&c, &SolarInterval::fixed_angle(0.6), &mut Workspace::default()).unwrap();
        (o.all.sfc_down, o.all.sfc_direct, o.aerosol_optical_depth)
    };
    let sulfate = AerosolTypes { sulfate: 0.3, ..Default::default() };
    let dust = AerosolTypes { dust: 0.3, ..Default::default() };
    for (ssa, alpha, types) in [(0.99, 1.4, sulfate), (0.90, 1.4, sulfate), (0.92, 0.3, dust), (0.97, 0.6, dust)] {
        let (plain, typed) = (ssr(ssa, alpha, AerosolTypes::default()), ssr(ssa, alpha, types));
        assert!((plain.0 - typed.0).abs() < 0.015 * plain.0 && (plain.1 - typed.1).abs() < 0.02 * plain.1 && (plain.2 - typed.2).abs() < 1e-9, "{ssa} {alpha}: {plain:?} {typed:?}");
    }
    // More absorption still darkens the ground.
    assert!(ssr(0.85, 1.4, sulfate).0 < ssr(0.95, 1.4, sulfate).0 - 10.0);
}
