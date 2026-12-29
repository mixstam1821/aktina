//! Small invented data set in the layout of real files, to try the program without downloads.

use crate::config::*;
use std::f64::consts::PI;

/// Writes `meteorology.nc`, `clouds.nc`, `aerosol.nc`, `surface.nc` and `demo.json` to a directory.
pub fn write(dir: &str) -> Result<String, String> {
    std::fs::create_dir_all(dir).map_err(|e| format!("{dir}: {e}"))?;
    // Absolute paths, so that the configuration works from any directory.
    let full = std::fs::canonicalize(dir).map_err(|e| format!("{dir}: {e}"))?;
    let dir = full.to_str().ok_or("the directory name is not valid text")?;
    let e = |e: netcdf::Error| format!("{dir}: {e}");
    let axis = |a: f64, d: f64, n: usize| (0..n).map(|i| a + d * i as f64).collect::<Vec<f64>>();
    let (lat, lon) = (axis(30.0, 0.5, 31), axis(15.0, 0.625, 25));
    let hours = axis(0.5, 1.0, 48);
    type Func = Box<dyn Fn(f64, f64, f64) -> f64>;
    let wave = |x: f64, y: f64, t: f64| 0.5 + 0.5 * ((x * 0.7 + t * 0.15).sin() * (y * 0.9 - t * 0.05).cos());
    let files: Vec<(&str, Vec<f64>, Vec<f64>, Vec<(&str, &str, Func)>)> = vec![
        ("meteorology.nc", lat.clone(), lon.clone(), vec![
            ("PS", "Pa", Box::new(|a, o, _| 101_300.0 - 6000.0 * ((a * 0.8).sin() * (o * 0.6).cos()).max(0.0))),
            ("T2M", "K", Box::new(|a, _, t| 306.0 - 0.6 * (a - 30.0) + 4.0 * (2.0 * PI * (t - 9.0) / 24.0).sin())),
            ("TQV", "kg m-2", Box::new(move |a, o, t| 18.0 + 14.0 * wave(a, o, t))),
            ("TO3", "Dobsons", Box::new(|a, _, _| 300.0 + 2.0 * (a - 30.0))),
        ]),
        // A coarser grid, as for satellite clouds.
        ("clouds.nc", axis(30.5, 1.0, 15), axis(15.5, 1.0, 15), vec![
            ("low_cloud_fraction", "%", Box::new(move |a, o, t| (90.0 * wave(a, o, t) - 45.0).max(0.0))),
            ("low_cloud_optical_depth", "1", Box::new(move |a, o, t| 4.0 + 16.0 * wave(o, a, t))),
            ("high_cloud_fraction", "%", Box::new(move |a, o, t| (80.0 * wave(o, a, -t) - 40.0).max(0.0))),
            ("high_cloud_optical_depth", "1", Box::new(move |a, o, t| 0.5 + 3.0 * wave(a, o, -t))),
        ]),
        ("aerosol.nc", lat.clone(), lon.clone(), vec![
            ("TOTEXTTAU", "1", Box::new(move |a, o, t| 0.08 + 0.35 * wave(a * 0.5, o * 0.5, t))),
            ("TOTSCATAU", "1", Box::new(move |a, o, t| 0.94 * (0.08 + 0.35 * wave(a * 0.5, o * 0.5, t)))),
            ("TOTANGSTR", "1", Box::new(|a, _, _| 0.4 + 0.08 * (a - 30.0))),
        ]),
        ("surface.nc", lat, lon, vec![("ALBEDO", "1", Box::new(|a, o, _| 0.12 + 0.12 * (1.0 + (a * 0.8).sin() * (o * 0.6).cos()) / 2.0))]),
    ];
    for (name, la, lo, vars) in files {
        let mut f = netcdf::create(format!("{dir}/{name}")).map_err(e)?;
        f.add_attribute("title", "aktina demonstration data: invented values, not observations").map_err(e)?;
        for (n, x, u) in [("time", &hours, "hours since 2020-07-01 00:00:00"), ("lat", &la, "degrees_north"), ("lon", &lo, "degrees_east")] {
            f.add_dimension(n, x.len()).map_err(e)?;
            let mut v = f.add_variable::<f64>(n, &[n]).map_err(e)?;
            v.put_attribute("units", u).map_err(e)?;
            v.put_values(x, ..).map_err(e)?;
        }
        for (n, u, g) in vars {
            let mut v = f.add_variable::<f32>(n, &["time", "lat", "lon"]).map_err(e)?;
            v.put_attribute("units", u).map_err(e)?;
            let mut x = vec![];
            for t in &hours {
                for a in &la {
                    x.extend(lo.iter().map(|o| g(*a, *o, *t) as f32));
                }
            }
            v.put_values(&x, ..).map_err(e)?;
        }
    }
    let v = |s: &str| Some(Field::Variable(s.into()));
    let ty = |t: CloudType, f: &str, o: &str| CloudType { fraction: Field::Variable(f.into()), optical_depth: Field::Variable(o.into()), ..t };
    let p = |f: &str| format!("{dir}/{f}");
    let c = Config {
        name: "demo".into(),
        period: Period { start: "2020-07-01".into(), end: "2020-07-02".into(), step: Step::Hour, hours: vec![] },
        meteorology: Meteorology { path: p("meteorology.nc"), surface_pressure: v("PS"), temperature_2m: v("T2M"), water_vapour: v("TQV"), ozone: v("TO3"), ..Default::default() },
        clouds: Clouds::Types {
            path: p("clouds.nc"),
            types: vec![ty(CloudType::low(), "low_cloud_fraction", "low_cloud_optical_depth"), ty(CloudType::high(), "high_cloud_fraction", "high_cloud_optical_depth")],
            optical_depth_is_grid_mean: false,
        },
        aerosol: AerosolConfig::Column(AerosolFields { path: p("aerosol.nc"), aod: v("TOTEXTTAU"), scattering_aod: v("TOTSCATAU"), angstrom: v("TOTANGSTR"), asymmetry: Some(Field::Value(0.7)), ..Default::default() }),
        surface: SurfaceFields { path: p("surface.nc"), albedo: v("ALBEDO"), ..Default::default() },
        output: OutputConfig { path: p("fluxes_{yyyy}{mm}{dd}.nc"), ..Default::default() },
        ..Default::default()
    };
    let j = p("demo.json");
    c.save(&j)?;
    Ok(j)
}
