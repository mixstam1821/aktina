//! Optics, sources and aktina's fluxes for `validation/compare_disort_lw.py`. Usage: dump_longwave OUT.bin
use aktina::particles::{CloudSpectral, Optics, Phase};
use aktina::*;

fn main() -> Result<(), String> {
    let path = std::env::args().nth(1).ok_or("usage: dump_longwave OUT.bin")?;
    let model = Model::new(Options { gases: Gases::Rrtmgp, longwave: true, ..Default::default() })?;
    let lw = model.longwave.as_ref().unwrap();
    let mut atm = Atmosphere::standard(20.0, 197.0, 98_000.0)?;
    atm.set_surface_temperature(308.0)?;
    atm.set_water_path(25.0)?;
    let (skin, eps, n, ng) = (315.0, 0.95, atm.t.len(), lw.gas.ng);
    let (gas, src) = lw.gas_and_sources(&atm, skin);
    // aod, dust mass extinction (m2/kg), scale height (m), cloud (visible optical depth, ice, Pa)
    let cases = [(0.0, 700.0, 2000.0, None), (0.5, 700.0, 2000.0, None), (1.0, 700.0, 2000.0, None), (1.0, 400.0, 2000.0, None), (1.0, 700.0, 4000.0, None), (3.0, 700.0, 2000.0, None), (0.0, 700.0, 2000.0, Some((10.0, false, 80_000.0))), (0.0, 700.0, 2000.0, Some((1.0, true, 30_000.0))), (1.0, 700.0, 2000.0, Some((1.0, true, 30_000.0)))];
    let mut out = vec![cases.len() as f64, n as f64, ng as f64, eps];
    for v in [&gas, &src.lay, &src.lev, &src.sfc] {
        out.extend(v);
    }
    for (aod, k, height, cloud) in cases {
        let types = AerosolTypes { dust: aod, dust_mass: Some(aod / k), ..Default::default() };
        let aerosol = AerosolInput::Column { optics: Aerosol::single(0.55, aod, 0.92, 0.74, 0.2), profile: AerosolProfile::ScaleHeight(height), types };
        let c = Column { lat: 20.0, lon: 0.0, atmosphere: atm.clone(), aerosol, clouds: Clouds::Types(vec![]), surface: Surface::Broadband(0.3), ocean_fraction: 0.0, thermal: Thermal { skin_temperature: Some(skin), emissivity: eps } };
        let dust = model.aerosol_infrared(lw, &c)?;
        let optics = |l: usize, g: usize| {
            let mut o = if dust.is_empty() { Optics::default() } else { dust[l][lw.gas.band_of_g[g]] };
            if let Some((tau, ice, p)) = cloud {
                if atm.p_lev[l] <= p && p < atm.p_lev[l + 1] {
                    let (phase, r) = if ice { (Phase::Ice, 30.0) } else { (Phase::Liquid, 10.0) };
                    o += lw.particles.cloud(CloudSpectral::GPoint, g, phase, model.particles.water_path(phase, tau, r), r);
                }
            }
            o
        };
        let p_lay: Vec<f64> = (0..n).map(|l| atm.p_lay(l)).collect();
        let mut fluxes = vec![];
        for (angles, scattering) in [(2, true), (4, true), (2, false)] {
            let lw = longwave::Longwave { angles, scattering, ..longwave::Longwave::builtin() };
            let (up, down) = lw.flux_profile(&atm.p_lev, &p_lay, &atm.t, &atm.level_temperatures(), skin, eps, &lw.mixing_ratios(&atm), |l, g| (optics(l, g), 0.0));
            fluxes.extend([up[0], down[n]]);
        }
        for l in 0..n {
            for g in 0..ng {
                let o = optics(l, g);
                out.extend([o.t, o.ts, o.tsg]);
            }
        }
        out.extend(fluxes);
    }
    std::fs::write(&path, out.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<_>>()).map_err(|e| e.to_string())
}
