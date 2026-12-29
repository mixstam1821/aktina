//! Clear-sky fluxes of the complete model against line-by-line calculations: 50 profiles of CKDMIP (Hogan & Matricardi 2020), for both
//! sets of gas tables. `cargo run --release -p aktina --example accuracy -- REFERENCE_DIR`
use aktina::tables::Tables;
use aktina::*;

fn main() -> Result<(), String> {
    let dir = std::env::args().nth(1).ok_or("usage: accuracy REFERENCE_DIR")?;
    let read = |n: &str| Tables::parse(&std::fs::read(format!("{dir}/{n}")).map_err(|e| format!("{dir}/{n}: {e}"))?);
    let (sw, lw) = (read("ckdmip.bin")?, read("ckdmip-lw.bin")?);
    for (name, gases, streams) in [("RRTMGP, 112 + 128 g-points, 2 streams", Gases::Rrtmgp, 2), ("ecCKD, 32 + 32 g-points, 2 streams", Gases::EcCkd, 2), ("ecCKD, 32 + 32 g-points, 4 streams", Gases::EcCkd, 4)] {
        println!("{name}: bias / rms / largest, W m-2");
        for (t, solar) in [(&sw, true), (&lw, false)] {
            let v = |n: &str| t.f64(n);
            let (p, lay, vmr, up, dn, gas) = (v("p_lev")?, v("t_lay")?, v("vmr")?, v("up")?, v("dn")?, t.text("gas")?);
            let (np, n) = (50, lay.len() / 50);
            let mu = if solar { v("mu0")? } else { vec![1.0] };
            for angles in if solar { 1..2 } else { 1..3 } {
                let mut e = [[0.0f64; 3]; 2];
                for c in 0..np {
                    let x = |g: &str| gas.iter().position(|n| n == g).map(|g| vmr[(c * gas.len() + g) * n..][..n].to_vec()).unwrap();
                    let (h, dry) = (x("h2o"), |v: &[f64], h: &[f64]| v.iter().zip(h).map(|(v, h)| v / (1.0 - h)).collect::<Vec<_>>());
                    let mut a = Atmosphere::from_layers(&p[c * (n + 1)..(c + 1) * (n + 1)], &lay[c * n..(c + 1) * n], &vec![0.0; n], &vec![0.0; n])?;
                    (a.h2o, a.o3) = (dry(&h, &h), dry(&x("o3"), &h));
                    (a.co2, a.ch4, a.n2o, a.o2) = (x("co2")[n - 1], x("ch4")[n - 1], x("n2o")[n - 1], x("o2")[n - 1]);
                    for (m, &mu0) in mu.iter().enumerate() {
                        let at = |l: usize| (c * mu.len() + m) * (n + 1) + l;
                        let albedo = if solar { up[at(n)] / dn[at(n)] } else { 0.0 };
                        let model = Model::new(Options { gases, streams, tsi: if solar { dn[at(0)] / mu0 } else { 1361.0 }, curvature: false, shortwave: solar, longwave: !solar, longwave_angles: angles, ..Default::default() })?;
                        let skin = if solar { None } else { Some(v("t_lev")?[c * (n + 1) + n]) };
                        let col = Column { lat: 0.0, lon: 0.0, atmosphere: a.clone(), aerosol: AerosolInput::None, clouds: Clouds::Types(vec![]), surface: Surface::Broadband(albedo), ocean_fraction: 0.0, thermal: Thermal { skin_temperature: skin, emissivity: 1.0 } };
                        let o = model.run(&col, &SolarInterval::fixed_angle(mu0), &mut Workspace::default())?;
                        let r = o.longwave.map_or([o.clear.toa_up, o.clear.sfc_down], |l| [l.clear.toa_up, l.clear.sfc_down]);
                        for (e, d) in e.iter_mut().zip([r[0] - up[at(0)], r[1] - dn[at(n)]]) {
                            *e = [e[0] + d, e[1] + d * d, e[2].max(d.abs())];
                        }
                    }
                }
                let k = (np * mu.len()) as f64;
                let s = |e: [f64; 3]| format!("{:+.2} / {:.2} / {:.2}", e[0] / k, (e[1] / k).sqrt(), e[2]);
                let what = if solar { "solar, 5 sun angles".to_string() } else { format!("longwave, {angles} emission angle(s)") };
                println!("  {what:<32} to space {:<24} to the ground {}", s(e[0]), s(e[1]));
            }
        }
    }
    Ok(())
}
