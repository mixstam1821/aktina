//! The numbers in docs/images/atmosphere.svg: a day in March in northern Greece, with three cloud types and dust.
//! `cargo run --release -p aktina --example illustration`
use aktina::*;

fn main() -> Result<(), String> {
    let day = solar::days_from_civil(2026, 3, 21) as f64 * 86_400.0;
    let mut a = Atmosphere::standard(40.6, 80.0, 101_000.0)?;
    a.set_surface_temperature(286.0)?;
    a.set_water_path(14.0)?;
    let model = Model::new(Options { longwave: true, aerosol_free: true, overlap: Overlap::Random, ..Default::default() })?;
    let types = AerosolTypes { dust: 0.2, sulfate: 0.06, organic_carbon: 0.03, black_carbon: 0.01, ..Default::default() };
    let cloud = |fraction, optical_depth, effective_radius, phase, top_pressure, base_pressure| Cloud { fraction, optical_depth, effective_radius, phase, top_pressure, base_pressure, inhomogeneity: 0.0 };
    let c = Column {
        lat: 40.6, lon: 23.0, atmosphere: a,
        aerosol: AerosolInput::Column { optics: Aerosol::single(0.55, 0.3, 0.93, 0.7, 0.6), profile: AerosolProfile::ScaleHeight(2000.0), types },
        clouds: Clouds::Types(vec![cloud(0.25, 10.0, 10.0, Phase::Liquid, 8.0e4, 9.0e4), cloud(0.15, 6.0, 10.0, Phase::Liquid, 5.4e4, 6.2e4), cloud(0.25, 1.0, 30.0, Phase::Ice, 2.4e4, 3.2e4)]),
        surface: Surface::Broadband(0.18), ocean_fraction: 0.0, thermal: Thermal { skin_temperature: Some(287.0), emissivity: 0.97 },
    };
    let o = model.run(&c, &SolarInterval::new(day, day + 86_400.0)?, &mut Workspace::default())?;
    let (s, l) = (o.all, o.longwave.unwrap());
    println!("solar: in {:.1}, back to space {:.1}, absorbed in the air {:.1}, ground {:.1} (direct {:.1}, diffuse {:.1}), reflected by the ground {:.1}", s.toa_down, s.toa_up, s.atmosphere_absorbed(), s.sfc_down, s.sfc_direct, s.sfc_diffuse(), s.sfc_up);
    println!("thermal: to space {:.1}, down to the ground {:.1}, up from the ground {:.1}", l.all.toa_up, l.all.sfc_down, l.all.sfc_up);
    println!("without clouds: ground {:.1}, back {:.1}, thermal to space {:.1}, down {:.1}", o.clear.sfc_down, o.clear.toa_up, l.clear.toa_up, l.clear.sfc_down);
    let (n, m) = (o.all_no_aerosol.unwrap(), o.longwave_no_aerosol.unwrap());
    println!("aerosol: solar at the ground {:+.1}, thermal at the ground {:+.1}, to space {:+.1}", s.sfc_down - n.sfc_down, l.all.sfc_down - m.all.sfc_down, l.all.toa_up - m.all.toa_up);
    println!("temperature by height:");
    let z = c.atmosphere.heights();
    for (i, t) in c.atmosphere.t.iter().enumerate() {
        print!(" {:.1}:{:.0}", 0.5 * (z[i] + z[i + 1]) / 1000.0, t);
    }
    println!();
    Ok(())
}
