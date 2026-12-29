//! aktina against ECMWF's ecRad on its own test case: a pole-to-pole section of IFS model columns.
//! `cargo run --release --example compare_ecrad -- ref/ecrad.bin`

use aktina::tables::Tables;
use aktina::*;

fn main() -> Result<(), String> {
    let t = Tables::parse(&std::fs::read(std::env::args().nth(1).ok_or("usage: compare_ecrad ecrad.bin")?).map_err(|e| e.to_string())?)?;
    let v = |n: &str| t.f64(n);
    let (lat, mu, alb, albd) = (v("lat")?, v("cos_solar_zenith_angle")?, v("sw_albedo")?, v("sw_albedo_direct")?);
    let (p, tt, q, o3) = (v("pressure_hl")?, v("temperature_hl")?, v("q")?, v("o3_mmr")?);
    let (cf, ql, qi, rl, ri, op, fsd) = (v("cloud_fraction")?, v("q_liquid")?, v("q_ice")?, v("re_liquid")?, v("re_ice")?, v("overlap_param")?, v("fractional_std")?);
    let (co2, ch4, n2o, o2) = (v("co2_vmr")?, v("ch4_vmr")?, v("n2o_vmr")?, v("o2_vmr")?);
    let nc = lat.len();
    let n = q.len() / nc;
    // The second comparison uses the gas tables, cloud optics and two streams of ecRad, so only the code differs.
    for (tag, gases, streams) in [("rrtmg", Gases::Rrtmgp, 2), ("ecckd", Gases::EcCkd, 2), ("ecckd", Gases::EcCkd, 4)] {
        let get = |n: &str| v(&format!("{tag}_{n}"));
        let (up, dn, upc, dnc, cover) = (get("flux_up_sw")?, get("flux_dn_sw")?, get("flux_up_sw_clear")?, get("flux_dn_sw_clear")?, get("cloud_cover")?);
        let mut st = [[0.0f64; 4]; 5]; // n, bias, square, reference
        let mut dcover = 0.0f64;
        for c in 0..nc {
            if mu[c] <= 0.01 {
                continue;
            }
            let (l, h) = (c * n..(c + 1) * n, c * (n + 1)..(c + 1) * (n + 1));
            let ph = &p[h.clone()];
            let th = &tt[h.clone()];
            let tl: Vec<f64> = (0..n).map(|i| (th[i] * ph[i] + th[i + 1] * ph[i + 1]) / (ph[i] + ph[i + 1])).collect();
            let mut atmosphere = Atmosphere::from_layers(ph, &tl, &q[l.clone()], &o3[l.clone()])?;
            (atmosphere.co2, atmosphere.ch4, atmosphere.n2o, atmosphere.o2) = (co2[l.end - 1], ch4[l.end - 1], n2o[l.end - 1], o2[l.end - 1]); // well mixed: values at the ground
            // ecRad albedo intervals: < 0.25, 0.44, 0.69, 1.19, 2.38 µm and beyond.
            let six = |a: &[f64]| std::array::from_fn(|b| {
                let wl = [6.5, 3.37, 2.76, 2.31, 2.04, 1.77, 1.44, 1.27, 0.96, 0.70, 0.52, 0.39, 0.30, 0.23][b];
                a[c * 6 + [0.25, 0.44, 0.69, 1.19, 2.38].iter().filter(|&&x| wl > x).count()]
            });
            let col = Column {
                lat: lat[c], lon: 0.0, atmosphere, aerosol: AerosolInput::None, ocean_fraction: 0.0, thermal: Thermal::default(),
                surface: Surface::Bands { direct: six(&albd), diffuse: six(&alb) },
                clouds: Clouds::Profile(CloudProfile {
                    fraction: cf[l.clone()].to_vec(), liquid: ql[l.clone()].to_vec(), ice: qi[l.clone()].to_vec(),
                    liquid_radius: rl[l.clone()].iter().map(|x| x * 1e6).collect(), ice_radius: ri[l.clone()].iter().map(|x| x * 1e6).collect(),
                    inhomogeneity: fsd[l.clone()].to_vec(), decorrelation_length: 0.0, overlap_parameter: Some(op[c * (n - 1)..(c + 1) * (n - 1)].to_vec()),
                }),
            };
            let (top, sfc) = (h.start, h.end - 1);
            let model = Model::new(Options { gases, streams, tsi: dn[top] / mu[c], curvature: false, ..Default::default() })?;
            let o = model.run(&col, &SolarInterval::fixed_angle(mu[c]), &mut Workspace::default())?;
            dcover = dcover.max((o.cloud_cover - cover[c]).abs());
            let cre = |a: f64, b: f64| a - b;
            for (s, (x, r)) in st.iter_mut().zip([
                (o.clear.sfc_down, dnc[sfc]), (o.all.sfc_down, dn[sfc]), (cre(o.all.sfc_down, o.clear.sfc_down), cre(dn[sfc], dnc[sfc])),
                (o.clear.toa_up, upc[top]), (o.all.toa_up, up[top]),
            ]) {
                *s = [s[0] + 1.0, s[1] + x - r, s[2] + (x - r) * (x - r), s[3] + r];
            }
        }
        println!("aktina with {gases:?}, {streams} streams, against ecRad ({tag} gas optics, 2 streams, Tripleclouds): {} sunlit columns; largest difference in cloud cover {dcover:.1e}", st[0][0]);
        for (name, s) in ["SSR, clear sky", "SSR, all sky", "cloud effect on SSR", "TOA up, clear sky", "TOA up, all sky"].iter().zip(st) {
            println!("  {name:<20} mean {:7.1}  bias {:+6.2} ({:+5.1} %)  rms {:6.2} W m-2", s[3] / s[0], s[1] / s[0], 100.0 * s[1] / s[3], (s[2] / s[0]).sqrt());
        }
    }
    Ok(())
}
