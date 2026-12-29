//! Whole runs on small files written in the layouts that real data sets use.

use aktina_app::config::*;
use aktina_app::{case::Case, config, demo, driver};

fn var(s: &str) -> Opt {
    Some(Field::Variable(s.into()))
}
fn read(path: &str, name: &str) -> Vec<f32> {
    netcdf::open(path).unwrap().variable(name).unwrap().get_values(..).unwrap()
}
fn run(c: Config) -> Result<Vec<String>, String> {
    driver::run(c, |_| {})
}
fn close(a: &[f32], b: &[f32], tol: f32) {
    assert_eq!(a.len(), b.len());
    let d = a.iter().zip(b).map(|(a, b)| (a - b).abs()).fold(0.0, f32::max);
    assert!(d <= tol, "largest difference {d}");
}

#[test]
fn templates_round_trip() {
    for (k, _) in TEMPLATES {
        let c = config::template(k).unwrap();
        c.validate().unwrap();
        assert_eq!(serde_json::from_str::<Config>(&c.to_json()).unwrap(), c, "{k}");
    }
    let e = serde_json::from_str::<Config>(r#"{"period":{"start":"2020-01-01","end":"2020-01-02"},"physics":{"overlapp":"random"}}"#).unwrap_err();
    assert!(e.to_string().contains("overlapp"));
}

#[test]
fn demo_grid_day_mean_points_and_hours() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path().to_str().unwrap();
    let c = Config::load(&demo::write(dir).unwrap()).unwrap();
    let files = run(c.clone()).unwrap();
    assert_eq!(files.len(), 2);
    let hourly = read(&files[0], "ssr");
    assert_eq!(hourly.len(), 24 * 31 * 25);
    assert!(hourly.iter().all(|x| x.is_finite() && *x >= 0.0));
    assert!(run(c.clone()).unwrap_err().contains("exists already"));

    // Daily means are the means of the hours.
    let mut d = c.clone();
    d.output.frequency = Frequency::Day;
    d.output.path = format!("{dir}/daily.nc");
    run(d).unwrap();
    let mean: Vec<f32> = (0..775).map(|i| (0..24).map(|h| hourly[h * 775 + i]).sum::<f32>() / 24.0).collect();
    close(&read(&format!("{dir}/daily.nc"), "ssr")[..775], &mean, 0.01);

    // One station in the middle of a cell of all inputs that have the output grid, chosen hours only.
    let mut p = c.clone();
    p.domain.points = vec![Point { name: "Athens".into(), lat: 38.0, lon: 23.75 }];
    p.clouds = Clouds::None;
    p.period.hours = vec![9, 10];
    p.output.path = format!("{dir}/point.nc");
    p.output.variables = vec!["ssr".into(), "ssr_clear".into(), "dni".into()];
    run(p).unwrap();
    let x = read(&format!("{dir}/point.nc"), "ssr");
    assert_eq!(x.len(), 4);
    let clear = read(&files[0], "ssr_clear");
    close(&x[..2], &[clear[9 * 775 + 16 * 25 + 14], clear[10 * 775 + 16 * 25 + 14]], 0.01);
}

/// Pressures of the test column, top first (Pa).
const P: [f64; 9] = [1.0, 1000.0, 5000.0, 15000.0, 30000.0, 50000.0, 70000.0, 85000.0, 100000.0];

struct Layout {
    bottom_first: bool,
    lon0: f64,
    /// thickness, interface or levels
    vertical: &'static str,
}

fn write_profiles(path: &str, l: &Layout) {
    let mut f = netcdf::create(path).unwrap();
    let (lat, lon) = ([30.0, 40.0], [l.lon0, l.lon0 + 10.0]);
    for (n, x, u) in [("time", &[6.0, 9.0, 12.0][..], "hours since 2020-07-01"), ("lat", &lat[..], "degrees_north"), ("lon", &lon[..], "degrees_east")] {
        f.add_dimension(n, x.len()).unwrap();
        let mut v = f.add_variable::<f64>(n, &[n]).unwrap();
        v.put_attribute("units", u).unwrap();
        v.put_values(x, ..).unwrap();
    }
    f.add_dimension("lev", 8).unwrap();
    f.add_dimension("ilev", 9).unwrap();
    let centre: Vec<f64> = (0..8).map(|k| 0.5 * (P[k] + P[k + 1])).collect();
    let order = |mut v: Vec<f64>| { if l.bottom_first { v.reverse() } v };
    {
        let mut v = f.add_variable::<f64>("lev", &["lev"]).unwrap();
        let c = if l.vertical == "levels" { v.put_attribute("units", "hPa").unwrap(); centre.iter().map(|p| p / 100.0).collect() } else { (0..8).map(f64::from).collect() };
        v.put_values(&order(c), ..).unwrap();
    }
    let mut put = |name: &str, units: &str, dim: &str, g: &dyn Fn(usize) -> f64, n: usize| {
        let mut v = f.add_variable::<f32>(name, &["time", dim, "lat", "lon"]).unwrap();
        v.put_attribute("units", units).unwrap();
        let mut x = vec![];
        for _ in 0..3 {
            for a in order((0..n).map(g).collect()) {
                x.extend([a as f32; 4]);
            }
        }
        v.put_values(&x, ..).unwrap();
    };
    put("DELP", "Pa", "lev", &|k| P[k + 1] - P[k], 8);
    put("PLE", "Pa", "ilev", &|k| P[k], 9);
    put("T", "K", "lev", &|k| 215.0 + 10.0 * k as f64, 8);
    put("QV", "kg kg-1", "lev", &|k| [3e-6, 3e-6, 4e-6, 5e-5, 6e-4, 2e-3, 6e-3, 1e-2][k], 8);
    put("O3", "kg kg-1", "lev", &|k| [6e-6, 1e-5, 2e-6, 2e-7, 1e-7, 1e-7, 8e-8, 6e-8][k], 8);
    put("CLOUD", "1", "lev", &|k| [0.0, 0.0, 0.0, 0.3, 0.0, 0.0, 0.4, 0.0][k], 8);
    put("QL", "g kg-1", "lev", &|k| if k == 6 { 0.05 } else { 0.0 }, 8);
    put("QI", "kg kg-1", "lev", &|k| if k == 3 { 1e-5 } else { 0.0 }, 8);
    for (s, _, _) in aktina::model::MERRA_SPECIES {
        put(s, "kg kg-1", "lev", &|k| if k > 5 { 1e-9 } else { 0.0 }, 8);
    }
    let mut v = f.add_variable::<f32>("PS", &["time", "lat", "lon"]).unwrap();
    v.put_attribute("units", "hPa").unwrap();
    v.put_values(&[1000.0f32; 12], ..).unwrap();
}

#[test]
fn profile_layouts_agree() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path().to_str().unwrap();
    let mut results = vec![];
    for (i, l) in [
        Layout { bottom_first: false, lon0: 20.0, vertical: "thickness" },
        Layout { bottom_first: true, lon0: 20.0, vertical: "thickness" },
        Layout { bottom_first: true, lon0: 380.0, vertical: "interface" },
        Layout { bottom_first: false, lon0: 20.0, vertical: "levels" },
        Layout { bottom_first: true, lon0: 20.0, vertical: "levels" },
    ]
    .iter()
    .enumerate()
    {
        let path = format!("{dir}/in{i}.nc");
        write_profiles(&path, l);
        let mut m = Meteorology { path: path.clone(), temperature: var("T"), specific_humidity: var("QV"), ozone_mmr: var("O3"), ..Default::default() };
        match l.vertical {
            "thickness" => m.layer_thickness = var("DELP"),
            "interface" => m.interface_pressure = var("PLE"),
            _ => m.surface_pressure = var("PS"),
        }
        let out = format!("{dir}/out{i}.nc");
        let c = Config {
            period: Period { start: "2020-07-01".into(), end: "2020-07-01".into(), step: Step::Hour, hours: vec![8, 9, 10] },
            meteorology: m,
            clouds: Clouds::Profile(CloudFields { path: path.clone(), fraction: var("CLOUD"), liquid: var("QL"), ice: var("QI"), ..Default::default() }),
            aerosol: AerosolConfig::Merra2 { path },
            output: OutputConfig { path: out.clone(), variables: ["ssr", "toa_up", "cloud_cover", "aerosol_od", "cloud_od"].map(String::from).to_vec(), ..Default::default() },
            ..Default::default()
        };
        run(c).unwrap();
        let lon: Vec<f64> = netcdf::open(&out).unwrap().variable("lon").unwrap().get_values(..).unwrap();
        assert_eq!(lon, [20.0, 30.0]);
        results.push(["ssr", "toa_up", "cloud_cover", "aerosol_od", "cloud_od"].map(|n| read(&out, n)));
    }
    let r = &results[0];
    assert!(r[0].iter().all(|x| *x > 300.0) && r[3][0] > 0.01 && r[4][0] > 5.0);
    assert!(r[2].iter().all(|x| (x - (1.0 - 0.7 * 0.6)).abs() < 0.08), "{:?}", r[2]);
    // The first three describe exactly the same layers.
    for x in &results[1..3] {
        for k in 0..5 {
            close(&x[k], &r[k], 1e-2);
        }
    }
    // Pressure levels put the interfaces half-way between levels, so layers differ slightly.
    close(&results[3][0], &results[4][0], 1e-2);
    close(&results[3][0], &r[0], 12.0);
}

#[test]
fn missing_values_and_monthly_labels() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path().to_str().unwrap();
    for m in [6, 7, 8] {
        let mut f = netcdf::create(format!("{dir}/m2020{m:02}.nc")).unwrap();
        for (n, x, u) in [("time", &[0.0][..], format!("days since 2020-{m:02}-01")), ("lat", &[35.0, 36.0][..], "degrees_north".into()), ("lon", &[20.0, 21.0][..], "degrees_east".into())] {
            f.add_dimension(n, x.len()).unwrap();
            let mut v = f.add_variable::<f64>(n, &[n]).unwrap();
            v.put_attribute("units", u).unwrap();
            v.put_values(x, ..).unwrap();
        }
        let mut v = f.add_variable::<i16>("cf", &["time", "lat", "lon"]).unwrap();
        for (k, x) in [("scale_factor", 0.01), ("add_offset", 0.0)] {
            v.put_attribute(k, x).unwrap();
        }
        v.set_fill_value(-999i16).unwrap();
        v.put_attribute("units", "percent").unwrap();
        v.put_values(&[1000i16 * (m - 5), 0, -999, 5000], ..).unwrap();
        let mut v = f.add_variable::<f32>("tau", &["time", "lat", "lon"]).unwrap();
        v.put_values(&[8.0f32, 1e15, 8.0, 8.0], ..).unwrap(); // missing where there is no cloud
    }
    let ty = CloudType { fraction: Field::Variable("cf".into()), optical_depth: Field::Variable("tau".into()), ..CloudType::low() };
    let c = Config {
        period: Period { start: "2020-06-01".into(), end: "2020-08-31".into(), step: Step::Month, hours: vec![] },
        clouds: Clouds::Types { path: format!("{dir}/m{{yyyy}}{{mm}}.nc"), types: vec![ty], optical_depth_is_grid_mean: false },
        output: OutputConfig { path: format!("{dir}/o.nc"), variables: vec!["ssr".into(), "cloud_cover".into()], ..Default::default() },
        ..Default::default()
    };
    run(c).unwrap();
    let (s, cc) = (read(&format!("{dir}/o.nc"), "ssr"), read(&format!("{dir}/o.nc"), "cloud_cover"));
    // Each month uses its own file, although it is labelled with the first day.
    for (m, want) in [0.1f32, 0.2, 0.3].iter().enumerate() {
        assert!((cc[m * 4] - want).abs() < 1e-6, "{cc:?}");
        assert_eq!(cc[m * 4 + 1], 0.0);
        assert!(s[m * 4 + 2].is_nan() && s[m * 4 + 3].is_finite());
    }
}

/// MERRA-2 can leave the albedo empty in the dark. The day mean must not be lost because of the hour of sunrise.
#[test]
fn albedo_missing_in_the_dark() {
    let tmp = tempfile::tempdir().unwrap();
    let path = format!("{}/albedo.nc", tmp.path().to_str().unwrap());
    {
        let mut f = netcdf::create(&path).unwrap();
        for (n, v) in [("time", (0..24).map(|h| h as f64 * 60.0).collect::<Vec<_>>()), ("lat", vec![37.5, 38.0, 38.5]), ("lon", vec![23.125, 23.75, 24.375])] {
            f.add_dimension(n, v.len()).unwrap();
            let mut x = f.add_variable::<f64>(n, &[n]).unwrap();
            x.put_values(&v, ..).unwrap();
            if n == "time" {
                x.put_attribute("units", "minutes since 2020-07-01 00:30:00").unwrap();
            }
        }
        let mut x = f.add_variable::<f32>("ALBEDO", &["time", "lat", "lon"]).unwrap();
        x.put_attribute("_FillValue", 1e15f32).unwrap();
        // Present from 05:30 to 15:30 UTC; the sun is up from about 03:10 to 17:50.
        let v: Vec<f32> = (0..24 * 9).map(|i| if (5..16).contains(&(i / 9)) { 0.2 } else { 1e15 }).collect();
        x.put_values(&v, ..).unwrap();
    }
    let ssr = |albedo: Opt, out: &str| {
        let mut c = config::template("blank").unwrap();
        c.period = Period { start: "2020-07-01".into(), end: "2020-07-01".into(), ..c.period };
        c.period.step = Step::Hour;
        c.domain.points = vec![Point { name: "Athens".into(), lat: 38.0, lon: 23.75 }];
        c.clouds = Clouds::None;
        c.surface = config::SurfaceFields { path: path.clone(), albedo, ..Default::default() };
        c.output.path = format!("{}/{out}", tmp.path().to_str().unwrap());
        c.output.frequency = Frequency::Day;
        run(c.clone()).unwrap();
        read(&c.output.path, "ssr")[0]
    };
    let (gaps, full) = (ssr(var("ALBEDO"), "a.nc"), ssr(Some(Field::Value(0.2)), "b.nc"));
    assert!(gaps.is_finite() && (gaps - full).abs() < 0.01, "{gaps} {full}");
}

/// Tibet: the ground is at 550 hPa, above the usual pressures of low and middle clouds.
#[test]
fn clouds_over_high_ground() {
    let tmp = tempfile::tempdir().unwrap();
    let ssr = |cover: [f64; 3]| {
        let mut c = config::template("blank").unwrap();
        c.period = Period { start: "2020-01-05".into(), end: "2020-01-05".into(), step: Step::Hour, hours: vec![6] };
        c.domain.points = vec![Point { name: "Tibet".into(), lat: 33.0, lon: 90.0 }];
        c.meteorology.surface_pressure = Some(Field::Value(55_000.0));
        let types = [CloudType::low(), CloudType::mid(), CloudType::high()].into_iter().zip(cover);
        let types = types.map(|(t, x)| CloudType { fraction: Field::Value(x), optical_depth: Field::Value(5.0), ..t });
        c.clouds = Clouds::Types { path: String::new(), types: types.collect(), optical_depth_is_grid_mean: false };
        c.physics.overlap = "random".into();
        c.output.path = format!("{}/t.nc", tmp.path().to_str().unwrap());
        c.output.overwrite = true;
        run(c.clone()).unwrap();
        read(&c.output.path, "ssr")[0]
    };
    let (none, some, full) = (ssr([0.0; 3]), ssr([0.6, 0.6, 0.0]), ssr([1.0, 1.0, 1.0]));
    assert!(none > some && some > full && full > 0.0, "{none} {some} {full}");
}

#[test]
fn quick_case() {
    let c = Case::default();
    assert_eq!(serde_json::from_str::<Case>(&c.to_json()).unwrap(), c);
    let r = c.run().unwrap();
    assert_eq!(r.len(), 24);
    let noon = r.iter().map(|r| r.2.all.sfc_down).fold(0.0, f64::max);
    assert!((850.0..1000.0).contains(&noon), "{noon}");
    assert!(Case { ssa: 1.5, ..c }.run().unwrap_err().contains("single-scattering"));
}

/// Longwave at night, and daily means made afterwards from an hourly file.
#[test]
fn longwave_and_averages() {
    use aktina_app::average::{average, To};
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path().to_str().unwrap();
    let mut c = Config::load(&demo::write(dir).unwrap()).unwrap();
    c.output.variables = ["ssr", "lw_down", "lw_up", "lw_net", "olr", "net_toa", "toa_net"].map(String::from).to_vec();
    let files = run(c.clone()).unwrap();
    let get = |v: &str| read(&files[0], v);
    let (ssr, down, up, net, olr) = (get("ssr"), get("lw_down"), get("lw_up"), get("lw_net"), get("olr"));
    assert!(ssr.contains(&0.0));
    assert!(olr.iter().all(|x| (150.0..340.0).contains(x)) && down.iter().all(|x| (200.0..480.0).contains(x)));
    close(&net, &down.iter().zip(&up).map(|(a, b)| a - b).collect::<Vec<_>>(), 1e-3);
    close(&get("net_toa"), &get("toa_net").iter().zip(&olr).map(|(a, b)| a - b).collect::<Vec<_>>(), 1e-3);

    let out = format!("{dir}/means.nc");
    average(&files[..1], &out, To::Day, false).unwrap();
    c.output.frequency = Frequency::Day;
    c.output.path = format!("{dir}/daily.nc");
    run(c).unwrap();
    for v in ["ssr", "olr", "lw_net"] {
        let direct = read(&format!("{dir}/daily.nc"), v);
        let a = read(&out, v);
        close(&a, &direct[..a.len()], 0.01);
    }
    // One day is not a month.
    assert!(average(&files[..1], &format!("{dir}/m.nc"), To::Month, false).is_err());
    average(&files[..1], &format!("{dir}/m.nc"), To::Month, true).unwrap();
}

/// The optical depth at night can come from a file, and is used only in the dark.
#[test]
fn night_optical_depth_from_a_variable() {
    let tmp = tempfile::tempdir().unwrap();
    let mut c = Config::load(&demo::write(tmp.path().to_str().unwrap()).unwrap()).unwrap();
    c.output.overwrite = true;
    c.output.variables = ["toa_down", "olr"].map(String::from).to_vec();
    let result = |c: &Config| {
        let f = run(c.clone()).unwrap();
        (read(&f[0], "toa_down"), read(&f[0], "olr"))
    };
    let (sun, usual) = result(&c);
    if let Clouds::Types { types, .. } = &mut c.clouds {
        for t in types {
            t.night_optical_depth = Some(std::mem::replace(&mut t.optical_depth, Field::Value(0.0)));
        }
    }
    let (_, night) = result(&c);
    let (mut dark, mut changed) = (0, 0);
    for ((s, a), b) in sun.iter().zip(&usual).zip(&night) {
        if *s == 0.0 {
            dark += 1;
            assert!((a - b).abs() < 0.01, "{a} {b}");
        } else if (a - b).abs() > 1.0 {
            changed += 1;
        }
    }
    assert!(dark > 0 && changed > 0);
}
