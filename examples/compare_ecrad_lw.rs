//! Longwave of aktina against ECMWF's ecRad (Tripleclouds, cloud scattering) on ecRad's pole-to-pole test section.
//! `cargo run --release -p aktina --example compare_ecrad_lw -- ref/ecrad-lw.bin`

use aktina::tables::Tables;
use aktina::*;

fn main() -> Result<(), String> {
    let t = Tables::parse(&std::fs::read(std::env::args().nth(1).ok_or("usage: compare_ecrad_lw ecrad-lw.bin")?).map_err(|e| e.to_string())?)?;
    let v = |n: &str| t.f64(n);
    let (lat, skin, em) = (v("lat")?, v("skin_temperature")?, v("lw_emissivity")?);
    let (p, tt, q, o3) = (v("pressure_hl")?, v("temperature_hl")?, v("q")?, v("o3_mmr")?);
    let (cf, ql, qi, rl, ri, op, fsd) = (v("cloud_fraction")?, v("q_liquid")?, v("q_ice")?, v("re_liquid")?, v("re_ice")?, v("overlap_param")?, v("fractional_std")?);
    let (co2, ch4, n2o) = (v("co2_vmr")?, v("ch4_vmr")?, v("n2o_vmr")?);
    let nc = lat.len();
    let n = q.len() / nc;
    for (tag, gases, angles) in [("rrtmg", Gases::Rrtmgp, 1), ("rrtmg", Gases::Rrtmgp, 2), ("ecckd", Gases::EcCkd, 1), ("ecckd", Gases::EcCkd, 2)] {
        let model = Model::new(Options { gases, longwave: true, shortwave: false, longwave_angles: angles, ..Default::default() })?;
        let get = |n: &str| v(&format!("{tag}_{n}"));
        let refs = [get("flux_up_lw")?, get("flux_dn_lw")?, get("flux_up_lw_clear")?, get("flux_dn_lw_clear")?];
        let mut st = [[0.0f64; 3]; 6]; // bias, square, reference
        for c in 0..nc {
            let (l, h) = (c * n..(c + 1) * n, c * (n + 1)..(c + 1) * (n + 1));
            let (ph, th) = (&p[h.clone()], &tt[h.clone()]);
            let tl: Vec<f64> = (0..n).map(|i| (th[i] * ph[i] + th[i + 1] * ph[i + 1]) / (ph[i] + ph[i + 1])).collect();
            let mut atmosphere = Atmosphere::from_layers(ph, &tl, &q[l.clone()], &o3[l.clone()])?;
            (atmosphere.co2, atmosphere.ch4, atmosphere.n2o) = (co2[l.end - 1], ch4[l.end - 1], n2o[l.end - 1]); // well mixed: values at the ground
            let col = Column {
                lat: lat[c], lon: 0.0, atmosphere, aerosol: AerosolInput::None, ocean_fraction: 0.0, surface: Surface::Broadband(0.1),
                thermal: Thermal { skin_temperature: Some(skin[c]), emissivity: 0.6 * em[2 * c] + 0.4 * em[2 * c + 1] },
                clouds: Clouds::Profile(CloudProfile {
                    fraction: cf[l.clone()].to_vec(), liquid: ql[l.clone()].to_vec(), ice: qi[l.clone()].to_vec(),
                    liquid_radius: rl[l.clone()].iter().map(|x| x * 1e6).collect(), ice_radius: ri[l.clone()].iter().map(|x| x * 1e6).collect(),
                    inhomogeneity: fsd[l.clone()].to_vec(), decorrelation_length: 0.0, overlap_parameter: Some(op[c * (n - 1)..(c + 1) * (n - 1)].to_vec()),
                }),
            };
            let o = model.run(&col, &SolarInterval::instant(0.0), &mut Workspace::default())?.longwave.unwrap();
            let (top, sfc) = (h.start, h.end - 1);
            let r = [refs[2][top], refs[3][sfc], refs[0][top], refs[1][sfc]];
            let a = [o.clear.toa_up, o.clear.sfc_down, o.all.toa_up, o.all.sfc_down];
            let r = [r[0], r[1], r[2], r[3], r[0] - r[2], r[3] - r[1]];
            let a = [a[0], a[1], a[2], a[3], a[0] - a[2], a[3] - a[1]];
            for k in 0..6 {
                let d = a[k] - r[k];
                st[k][0] += d / nc as f64;
                st[k][1] += d * d / nc as f64;
                st[k][2] += r[k] / nc as f64;
            }
        }
        println!("aktina with {gases:?}, {angles} emission angle(s), against ecRad with {tag} gases (1 angle), {nc} columns:");
        for (n, s) in ["OLR clear", "surface down clear", "OLR", "surface down", "cloud effect on OLR", "cloud effect on surface down"].iter().zip(st) {
            println!("  {n:<30} ecRad {:7.2}  bias {:+6.2}  rms {:5.2} W m-2", s[2], s[0], s[1].sqrt());
        }
    }
    Ok(())
}
