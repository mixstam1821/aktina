//! Physical behaviour of the thermal part.
use aktina::*;
use std::sync::OnceLock;

fn model(overlap: Overlap) -> &'static Model {
    static M: [OnceLock<Model>; 3] = [const { OnceLock::new() }; 3];
    M[overlap as usize].get_or_init(|| Model::new(Options { overlap, longwave: true, ..Default::default() }).unwrap())
}

fn column(clouds: Clouds) -> Column {
    let mut atmosphere = Atmosphere::standard(38.0, 197.0, 101_300.0).unwrap();
    atmosphere.set_water_path(25.0).unwrap();
    Column { lat: 38.0, lon: 23.7, atmosphere, aerosol: AerosolInput::None, clouds, surface: Surface::Broadband(0.2), ocean_fraction: 0.0, thermal: Thermal { skin_temperature: Some(300.0), emissivity: 0.98 } }
}

fn run(m: &Model, c: &Column) -> LwOutput {
    m.run(c, &SolarInterval::instant(1_593_561_600.0), &mut Workspace::default()).unwrap().longwave.unwrap()
}

const SIGMA: f64 = 5.670374e-8;

#[test]
fn isothermal_column_is_a_black_body() {
    let mut c = column(Clouds::Types(vec![Cloud { fraction: 1.0, optical_depth: 20.0, ..Cloud::low(0.0, 0.0) }]));
    c.atmosphere.t.fill(280.0);
    c.thermal = Thermal { skin_temperature: Some(280.0), emissivity: 1.0 };
    let o = run(model(Overlap::Exclusive), &c);
    let black = SIGMA * 280f64.powi(4);
    // The 16 bands (10-3250 cm-1) leave out 0.2 % of the emission; clouds also reflect a little.
    for (x, tolerance) in [(o.clear.toa_up, 1.0), (o.clear.sfc_up, 1.0), (o.all.toa_up, 3.0), (o.all.sfc_down, 3.0)] {
        assert!((x - black).abs() < tolerance, "{x} {black}");
    }
    assert!(o.clear.sfc_down < 0.95 * black);
}

#[test]
fn clouds_warm_the_surface_and_trap_heat() {
    let m = model(Overlap::Exclusive);
    let low = run(m, &column(Clouds::Types(vec![Cloud::low(1.0, 10.0)])));
    let high = run(m, &column(Clouds::Types(vec![Cloud::high(1.0, 5.0)])));
    let warm = |o: &LwOutput| o.all.sfc_down - o.clear.sfc_down;
    let trap = |o: &LwOutput| o.clear.toa_up - o.all.toa_up;
    assert!(warm(&low) > 30.0 && warm(&high) > 0.0 && warm(&low) > 3.0 * warm(&high), "{} {}", warm(&low), warm(&high));
    assert!(trap(&high) > 80.0 && trap(&low) > 2.0 && trap(&high) > 4.0 * trap(&low), "{} {}", trap(&high), trap(&low));
    // Realistic clear sky: about 290 W m-2 leave, about 340 arrive at the ground.
    assert!((270.0..300.0).contains(&low.clear.toa_up) && (320.0..365.0).contains(&low.clear.sfc_down), "{:?}", low.clear);
    // Partial cover is a weighted mean.
    let half = run(m, &column(Clouds::Types(vec![Cloud::low(0.5, 10.0)])));
    assert!((half.all.sfc_down - 0.5 * (low.all.sfc_down + low.clear.sfc_down)).abs() < 1e-9);
}

#[test]
fn works_at_night_and_answers_to_greenhouse_gases() {
    let m = model(Overlap::Exclusive);
    let c = column(Clouds::Types(vec![]));
    let night = m.run(&c, &SolarInterval::instant(1_593_640_800.0), &mut Workspace::default()).unwrap();
    assert!(night.all.sfc_down == 0.0 && night.longwave.unwrap().all.toa_up > 200.0);
    // Doubling CO2 traps heat (instantaneous change at the top, cloud-free: a few W m-2).
    let mut d = c.clone();
    d.atmosphere.co2 *= 2.0;
    let f = run(m, &c).clear.toa_up - run(m, &d).clear.toa_up;
    assert!((1.5..4.5).contains(&f), "{f}");
}

/// Two decks with random overlap: Tripleclouds must agree with the exact sum over independent columns.
#[test]
fn regions_agree_with_separate_columns() {
    let c = column(Clouds::Types(vec![]));
    let n = c.atmosphere.t.len();
    let deck = |lo: f64, hi: f64| (0..n).filter(|&l| (lo..hi).contains(&c.atmosphere.p_lay(l))).collect::<Vec<_>>();
    let (high, low) = (deck(24_000.0, 34_000.0), deck(79_000.0, 91_000.0));
    let zero = vec![0.0; n];
    let mut p = CloudProfile { fraction: zero.clone(), liquid: zero.clone(), ice: zero.clone(), liquid_radius: vec![10.0; n], ice_radius: vec![30.0; n], inhomogeneity: zero, decorrelation_length: f64::INFINITY, overlap_parameter: None };
    let make = |p: &mut CloudProfile, a: f64, b: f64| {
        for &l in &high { p.fraction[l] = a; p.ice[l] = a * 5e-5; }
        for &l in &low { p.fraction[l] = b; p.liquid[l] = b * 2e-4; }
    };
    let m = model(Overlap::Exclusive);
    let mut exact = [0.0; 2];
    for (w, a, b) in [(0.4 * 0.6, 1.0, 1.0), (0.4 * 0.4, 1.0, 0.0), (0.6 * 0.6, 0.0, 1.0), (0.6 * 0.4, 0.0, 0.0)] {
        make(&mut p, a, b);
        let o = run(m, &Column { clouds: Clouds::Profile(p.clone()), ..c.clone() });
        exact[0] += w * o.all.toa_up;
        exact[1] += w * o.all.sfc_down;
    }
    make(&mut p, 0.4, 0.6);
    let o = run(m, &Column { clouds: Clouds::Profile(p), ..c.clone() });
    // Only light scattered between the decks makes a difference.
    assert!((o.all.toa_up - exact[0]).abs() < 0.3 && (o.all.sfc_down - exact[1]).abs() < 0.1, "{:?} {exact:?}", o.all);
}

#[test]
fn known_levels_shape_the_profile() {
    let mut a = Atmosphere::standard(38.0, 197.0, 95_000.0).unwrap();
    a.set_surface_temperature(300.0).unwrap();
    a.pass_through(&[(85_000.0, Some(295.0), Some(0.010)), (50_000.0, Some(262.0), Some(0.002)), (f64::INFINITY, None, Some(0.013)), (97_000.0, Some(200.0), None)]).unwrap();
    let near = |p: f64| (0..a.t.len()).min_by(|x, y| (a.p_lay(*x) - p).abs().total_cmp(&(a.p_lay(*y) - p).abs())).unwrap();
    assert!((a.t[near(85_000.0)] - 295.0).abs() < 2.0 && (a.t[near(50_000.0)] - 262.0).abs() < 4.0);
    assert!((a.h2o[a.h2o.len() - 1] - 0.013 / 0.987 * 28.964 / 18.016).abs() < 1e-4);
    assert!(a.pass_through(&[(850.0 * 1e5, Some(280.0), None)]).is_err());
}

fn dusty(aod: f64, mass: Option<f64>, height: f64) -> Column {
    let mut c = column(Clouds::Types(vec![]));
    c.aerosol = AerosolInput::Column {
        optics: Aerosol::single(0.55, aod, 0.92, 0.74, 0.2),
        profile: AerosolProfile::ScaleHeight(height),
        types: AerosolTypes { dust: aod, dust_mass: mass, ..Default::default() },
    };
    c
}

#[test]
fn dust_acts_on_longwave() {
    let m = Model::new(Options { longwave: true, aerosol_free: true, ..Default::default() }).unwrap();
    let effect = |c: &Column| {
        let o = m.run(c, &SolarInterval::instant(1_593_561_600.0), &mut Workspace::default()).unwrap();
        let (a, b) = (o.longwave.unwrap().clear, o.longwave_no_aerosol.unwrap().clear);
        (b.toa_up - a.toa_up, a.sfc_down - b.sfc_down)
    };
    let (toa, sfc) = effect(&dusty(1.0, None, 2000.0));
    assert!((5.0..30.0).contains(&toa) && (8.0..45.0).contains(&sfc), "{toa} {sfc}");
    // Larger particles (more mass at the same optical depth) and higher dust trap more heat.
    let coarse = effect(&dusty(1.0, Some(1.0 / 400.0), 2000.0));
    let fine = effect(&dusty(1.0, Some(1.0 / 1200.0), 2000.0));
    assert!(coarse.0 > toa && fine.0 < toa && coarse.1 > fine.1, "{coarse:?} {fine:?}");
    assert!(effect(&dusty(1.0, None, 4000.0)).0 > toa);
    // Smoke hardly matters.
    let mut c = dusty(1.0, None, 2000.0);
    if let AerosolInput::Column { types, .. } = &mut c.aerosol {
        *types = AerosolTypes { organic_carbon: 1.0, ..Default::default() };
    }
    let smoke = effect(&c);
    assert!(smoke.0 < 0.4 * toa && smoke.0 > 0.0, "{smoke:?}");
    // No types: transparent.
    if let AerosolInput::Column { types, .. } = &mut c.aerosol {
        *types = AerosolTypes::default();
    }
    assert_eq!(effect(&c), (0.0, 0.0));
    // Dust under and over cloud also works in both cloud schemes.
    let mut c = dusty(1.0, None, 2000.0);
    c.clouds = Clouds::Types(vec![Cloud::high(0.5, 2.0)]);
    let o = m.run(&c, &SolarInterval::instant(1_593_561_600.0), &mut Workspace::default()).unwrap();
    let all = o.longwave_no_aerosol.unwrap().all.toa_up - o.longwave.unwrap().all.toa_up;
    assert!(all > 0.3 * toa && all < toa, "{all} {toa}");
}
