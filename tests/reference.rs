//! Regression against published reference solutions.
#[path = "../examples/validate.rs"]
mod validate;

use aktina::gas_optics::GasOptics;
use aktina::particles::{CloudSpectral, ParticleOptics};

const DIR: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data");

/// Fluxes written by the original Fortran `rrtmgp_allsky` (clouds + aerosols, 73 levels).
#[test]
fn matches_rte_rrtmgp_fortran() {
    let e = validate::allsky(&GasOptics::builtin(), &ParticleOptics::builtin(), DIR, "allsky-aerosol-g112.bin", CloudSpectral::Band).unwrap();
    assert!(e < 1e-7, "largest difference {e} W m-2");
}

/// CKDMIP line-by-line benchmark: 50 profiles, 5 solar angles.
#[test]
fn close_to_line_by_line() {
    let bias = validate::ckdmip(&GasOptics::builtin(), DIR).unwrap();
    assert!(bias.abs() < 0.8, "SSR bias {bias} W m-2");
}

#[path = "../examples/validate_lw.rs"]
mod validate_lw;

/// Longwave fluxes written by the original Fortran (clouds + aerosols, 73 levels).
#[test]
fn longwave_matches_rte_rrtmgp_fortran() {
    let e = validate_lw::allsky(DIR).unwrap();
    assert!(e < 1e-7, "largest difference {e} W m-2");
}

#[test]
fn longwave_close_to_line_by_line() {
    let (olr, down) = validate_lw::ckdmip(DIR, 2).unwrap();
    assert!(olr.abs() < 0.5 && down.abs() < 0.5, "bias of OLR {olr}, of surface flux {down} W m-2");
}

fn table(name: &str) -> aktina::tables::Tables {
    aktina::tables::Tables::parse(&std::fs::read(format!("{DIR}/{name}")).unwrap()).unwrap()
}

/// The default model against line-by-line calculations (two streams, which the reference also uses).
#[test]
fn ecckd_close_to_line_by_line() {
    use aktina::*;
    let t = table("ckdmip.bin");
    let v = |n: &str| t.f64(n).unwrap();
    let (p, lay, vmr, dn, up, mu, gas) = (v("p_lev"), v("t_lay"), v("vmr"), v("dn"), v("up"), v("mu0"), t.text("gas").unwrap());
    let n = lay.len() / 50;
    let (mut sum, mut square) = (0.0, 0.0);
    for c in (0..50).step_by(5) {
        let x = |g: &str| &vmr[(c * gas.len() + gas.iter().position(|n| n == g).unwrap()) * n..][..n];
        let dry = |g: &str| x(g).iter().zip(x("h2o")).map(|(v, h)| v / (1.0 - h)).collect::<Vec<_>>();
        let zero = vec![0.0; n];
        let mut a = Atmosphere::from_layers(&p[c * (n + 1)..(c + 1) * (n + 1)], &lay[c * n..(c + 1) * n], &zero, &zero).unwrap();
        (a.h2o, a.o3, a.co2, a.ch4, a.n2o) = (dry("h2o"), dry("o3"), x("co2")[n - 1], x("ch4")[n - 1], x("n2o")[n - 1]);
        for (m, &mu0) in mu.iter().enumerate() {
            let at = |l: usize| (c * mu.len() + m) * (n + 1) + l;
            let model = Model::new(Options { streams: 2, tsi: dn[at(0)] / mu0, curvature: false, ..Default::default() }).unwrap();
            let col = Column { lat: 0.0, lon: 0.0, atmosphere: a.clone(), aerosol: AerosolInput::None, clouds: Clouds::Types(vec![]), surface: Surface::Broadband(up[at(n)] / dn[at(n)]), ocean_fraction: 0.0, thermal: Thermal::default() };
            let d = model.run(&col, &SolarInterval::fixed_angle(mu0), &mut Workspace::default()).unwrap().clear.sfc_down - dn[at(n)];
            sum += d;
            square += d * d;
        }
    }
    assert!((sum / 50.0f64).abs() < 0.2 && (square / 50.0).sqrt() < 0.35, "bias {} rms {}", sum / 50.0, (square / 50.0).sqrt());
}

/// Four streams against 16-stream discrete ordinates (PythonicDISORT, delta-M): transmitted flux of single layers with
/// Henyey-Greenstein scattering over a surface of albedo 0.2, per unit incoming flux.
#[test]
fn four_streams_match_sixteen() {
    use aktina::four_stream::{boundary_fluxes, moments, Slab4};
    use aktina::particles::Optics;
    use aktina::solver::Boundary;
    // tau, single-scattering albedo, asymmetry, mu0, transmitted, reflected
    for (tau, w, g, mu0, t, r) in SIXTEEN {
        let mut s = Slab4::default();
        s.resize(1, 1);
        s.set(1, 0, 0, tau * (1.0 - w), 0.0, moments(Optics { t: tau * w, ts: tau * w, tsg: tau * w * g }), tau);
        let (u, d, _) = boundary_fluxes(1, &mut s, mu0, &Boundary { albedo_direct: &[0.2], albedo_diffuse: &[0.2], solar: &[1.0 / mu0] });
        assert!((d[0] - t).abs() < 0.03 && (u[0] - r).abs() < 0.03, "{tau} {w} {g} {mu0}: {} {t}, {} {r}", d[0], u[0]);
    }
}

const SIXTEEN: [(f64, f64, f64, f64, f64, f64); 27] = [
    (0.3, 0.999999, 0.85, 0.2, 0.78163, 0.37469),
    (0.3, 0.999999, 0.85, 0.6, 0.97421, 0.22063),
    (0.3, 0.999999, 0.85, 1.0, 0.99893, 0.20085),
    (0.3, 0.9, 0.70, 0.2, 0.63351, 0.35987),
    (0.3, 0.9, 0.70, 0.6, 0.89715, 0.21686),
    (0.3, 0.9, 0.70, 1.0, 0.95866, 0.18945),
    (0.3, 0.999999, 0.00, 0.2, 0.61168, 0.51065),
    (0.3, 0.999999, 0.00, 0.6, 0.83329, 0.33337),
    (0.3, 0.999999, 0.00, 1.0, 0.90608, 0.27513),
    (3.0, 0.999999, 0.85, 0.2, 0.45818, 0.63345),
    (3.0, 0.999999, 0.85, 0.6, 0.74150, 0.40679),
    (3.0, 0.999999, 0.85, 1.0, 0.91057, 0.27154),
    (3.0, 0.9, 0.70, 0.2, 0.17744, 0.44847),
    (3.0, 0.9, 0.70, 0.6, 0.32937, 0.27643),
    (3.0, 0.9, 0.70, 1.0, 0.50356, 0.18568),
    (3.0, 0.999999, 0.00, 0.2, 0.22033, 0.82373),
    (3.0, 0.999999, 0.00, 0.6, 0.33387, 0.73290),
    (3.0, 0.999999, 0.00, 1.0, 0.43885, 0.64892),
    (20.0, 0.999999, 0.85, 0.2, 0.20543, 0.83563),
    (20.0, 0.999999, 0.85, 0.6, 0.33346, 0.73319),
    (20.0, 0.999999, 0.85, 1.0, 0.44500, 0.64395),
    (20.0, 0.9, 0.70, 0.2, 0.00088, 0.45181),
    (20.0, 0.9, 0.70, 0.6, 0.00162, 0.28282),
    (20.0, 0.9, 0.70, 1.0, 0.00275, 0.19210),
    (20.0, 0.999999, 0.00, 0.2, 0.04810, 0.96149),
    (20.0, 0.999999, 0.00, 0.6, 0.07277, 0.94174),
    (20.0, 0.999999, 0.00, 1.0, 0.09644, 0.92280),
];
