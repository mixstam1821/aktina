//! How much longwave and solar radiation lose when the input is less detailed than full profiles, on ecRad's 32 columns from pole to pole:
//! `cargo run --release -p aktina --example input_detail -- ref/ecrad-lw.bin`
//!
//! A. Clear sky: full profiles against the standard atmosphere bent through 850, 500 and 250 hPa and the ground.
//! B. Clouds: complete cloud profiles against three cloud types (below 700, 700-400, above 400 hPa), as MERRA-2's 2D files give them,
//!    with cloud heights that are fixed, or taken from the profile of cloud water.

use aktina::tables::Tables;
use aktina::*;

/// Pressures between which the shares `s` and `1 - s` of the cloud water of one type lie.
fn extent(p: &[f64], water: &[f64], s: f64) -> Option<(f64, f64)> {
    let total: f64 = water.iter().sum();
    if total <= 0.0 {
        return None;
    }
    let find = |share: f64| {
        let mut sum = 0.0;
        for (l, w) in water.iter().enumerate() {
            if sum + w >= share * total && *w > 0.0 {
                return p[l] + (p[l + 1] - p[l]) * (share * total - sum) / w;
            }
            sum += w;
        }
        p[water.len()]
    };
    let (a, b) = (find(s), find(1.0 - s));
    Some((a, b.max(a + 100.0)))
}

fn main() -> Result<(), String> {
    let t = Tables::parse(&std::fs::read(std::env::args().nth(1).ok_or("usage: input_detail ecrad-lw.bin")?).map_err(|e| e.to_string())?)?;
    let v = |n: &str| t.f64(n);
    let (lat, skin) = (v("lat")?, v("skin_temperature")?);
    let (p, tt, q, o3) = (v("pressure_hl")?, v("temperature_hl")?, v("q")?, v("o3_mmr")?);
    let (cf, ql, qi) = (v("cloud_fraction")?, v("q_liquid")?, v("q_ice")?);
    let nc = lat.len();
    let n = q.len() / nc;
    let model = Model::new(Options { longwave: true, overlap: Overlap::Random, ..Default::default() })?;
    let flux = |lat: f64, skin: f64, a: &Atmosphere, clouds: Clouds| -> Result<[f64; 3], String> {
        let c = Column { lat, lon: 0.0, atmosphere: a.clone(), aerosol: AerosolInput::None, clouds, surface: Surface::Broadband(0.1), ocean_fraction: 0.0, thermal: Thermal { skin_temperature: Some(skin), emissivity: 0.98 } };
        let o = model.run(&c, &SolarInterval::fixed_angle(0.5), &mut Workspace::default())?;
        let l = o.longwave.unwrap();
        Ok([l.all.toa_up, l.all.sfc_down, o.all.sfc_down])
    };
    let names = ["profile through 850, 500, 250 hPa", "clouds at fixed heights", "clouds between 10 and 90 % of the water", "clouds between 25 and 75 %", "clouds between 5 and 95 %", "the same, fixed optical depth (night)"];
    let mut st = [[[0.0f64; 3]; 3]; 6]; // case, flux, (bias, square, largest)
    for c in 0..nc {
        let (l, h) = (c * n..(c + 1) * n, c * (n + 1)..(c + 1) * (n + 1));
        let (ph, th) = (&p[h.clone()], &tt[h.clone()]);
        let tl: Vec<f64> = (0..n).map(|i| (th[i] * ph[i] + th[i + 1] * ph[i + 1]) / (ph[i] + ph[i + 1])).collect();
        let full = Atmosphere::from_layers(ph, &tl, &q[l.clone()], &o3[l.clone()])?;
        let pm: Vec<f64> = (0..n).map(|i| full.p_lay(i)).collect();
        let at = |x: &[f64], p: f64| {
            let i = pm.iter().position(|x| *x > p)?;
            Some(x[i - 1] + (x[i] - x[i - 1]) * (p / pm[i - 1]).ln() / (pm[i] / pm[i - 1]).ln())
        };
        let mut few = Atmosphere::standard(lat[c], 131.0, ph[n].min(108_000.0))?;
        few.set_surface_temperature(th[n])?;
        let mut known: Vec<_> = [85_000.0, 50_000.0, 25_000.0].iter().map(|&p| (p, at(&tl, p), at(&q[l.clone()], p))).collect();
        known.push((f64::INFINITY, None, Some(q[l.end - 1])));
        few.pass_through(&known)?;
        few.set_water_path(full.water_path())?;
        few.set_ozone_column(full.ozone_column())?;
        let clear = flux(lat[c], skin[c], &full, Clouds::Types(vec![]))?;
        let mut e = vec![];
        let few = flux(lat[c], skin[c], &few, Clouds::Types(vec![]))?;
        e.push([few[0] - clear[0], few[1] - clear[1], few[2] - clear[2]]);

        // The reference has the same three types, but each layer keeps its own optical depth.
        let (f, w, i) = (&cf[l.clone()], &ql[l.clone()], &qi[l.clone()]);
        let mass: Vec<f64> = (0..n).map(|k| (ph[k + 1] - ph[k]) / 9.80665).collect();
        let tau: Vec<f64> = (0..n).map(|k| 1500.0 * mass[k] * (w[k] / 10.0 + i[k] / (0.917 * 30.0))).collect(); // grid mean, 0.6 um
        let water: Vec<f64> = tau.clone();
        let bounds = [(70_000.0, f64::INFINITY), (40_000.0, 70_000.0), (0.0, 40_000.0)];
        let fixed = [(80_000.0, 90_000.0), (54_000.0, 62_000.0), (25_000.0, 35_000.0)];
        let layered = Clouds::Profile(CloudProfile {
            fraction: { let mut g = vec![0.0; n]; for (a, b) in bounds { let m = (0..n).filter(|&k| pm[k] >= a && pm[k] < b).map(|k| f[k]).fold(0.0, f64::max); for k in 0..n { if pm[k] >= a && pm[k] < b && tau[k] > 0.0 { g[k] = m } } } g },
            liquid: w.to_vec(), ice: i.to_vec(), liquid_radius: vec![10.0; n], ice_radius: vec![30.0; n], inhomogeneity: vec![0.0; n], decorrelation_length: 0.0,
            overlap_parameter: Some((0..n - 1).map(|k| if bounds.iter().any(|(a, b)| pm[k] >= *a && pm[k + 1] < *b) { 1.0 } else { 0.0 }).collect()),
        });
        let truth = flux(lat[c], skin[c], &full, layered)?;
        for (how, night) in [(None, false), (Some(0.1), false), (Some(0.25), false), (Some(0.05), false), (Some(0.05), true)] {
            let mut types = vec![];
            for ((b, fixed), thick) in bounds.iter().zip(fixed).zip([8.0, 6.0, 1.0]) {
                let inside = |k: &usize| pm[*k] >= b.0 && pm[*k] < b.1;
                let m = (0..n).filter(inside).filter(|&k| tau[k] > 0.0).map(|k| f[k]).fold(0.0, f64::max);
                let part: Vec<f64> = (0..n).map(|k| if inside(&k) { water[k] } else { 0.0 }).collect();
                let sum: f64 = part.iter().sum();
                if m < 1e-3 || sum / m < 1e-3 {
                    continue;
                }
                let scale = |x: f64| 2e4 + (x - 2e4) * (ph[n].min(101_325.0) - 2e4) / (101_325.0 - 2e4);
                let (top, base) = match how { None => (scale(fixed.0), scale(fixed.1)), Some(s) => extent(ph, &part, s).unwrap() };
                let ice = b.0 == 0.0;
                types.push(Cloud { fraction: m, optical_depth: if night { thick } else { (sum / m).min(300.0) }, effective_radius: if ice { 30.0 } else { 10.0 }, phase: if ice { Phase::Ice } else { Phase::Liquid }, top_pressure: top, base_pressure: base, inhomogeneity: 0.0 });
            }
            let x = flux(lat[c], skin[c], &full, Clouds::Types(types))?;
            e.push([x[0] - truth[0], x[1] - truth[1], x[2] - truth[2]]);
        }
        for (s, e) in st.iter_mut().zip(&e) {
            for (s, e) in s.iter_mut().zip(e) {
                *s = [s[0] + e / nc as f64, s[1] + e * e / nc as f64, s[2].max(e.abs())];
            }
        }
    }
    println!("{nc} columns, W m-2: bias / rms / largest{:>12}{:>28}{:>28}", "outgoing", "longwave down", "solar down");
    for (name, s) in names.iter().zip(st) {
        print!("{name:<42}");
        // At night only longwave counts.
        for s in s.iter().take(if name.contains("night") { 2 } else { 3 }) {
            print!("{:>+12.2} {:>6.2} {:>7.2} ", s[0], s[1].sqrt(), s[2]);
        }
        println!();
    }
    Ok(())
}
