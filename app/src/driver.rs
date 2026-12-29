//! Runs a configuration: opens the inputs, loops over time, writes the output.

use crate::config::{AerosolConfig, Clouds as CloudConfig, Config, Field, Frequency, Opt, Step};
use crate::input::{native_grid, Catalogue, Input, Kind, Loaded};
use crate::output::{variable, Header, Var, Writer};
use crate::regrid::{wrap, Grid, Target};
use crate::time;
use aktina::cloud_profile::{decorrelation_length, ice_radius, liquid_radius};
use aktina::model::MERRA_SPECIES;
use aktina::*;
use std::time::Instant;

/// Message of a column without data (as opposed to wrong data).
const MISSING: &str = "missing";

struct TypeInputs {
    fraction: Input,
    optical_depth: Input,
    radius: Input,
    ice: bool,
    top: Input,
    base: Input,
    inhomogeneity: Option<Input>,
    night_optical_depth: Option<Input>,
}

enum CloudInputs {
    None,
    Types(Vec<TypeInputs>, bool),
    /// fraction, liquid, ice, liquid radius, ice radius, inhomogeneity
    Profile(Box<[Option<Input>; 6]>),
}

enum AerosolInputs {
    None,
    /// aod, scattering aod, ssa, asymmetry, angstrom, scale height; then for longwave dust, sea salt, sulfate, organic
    /// carbon, black carbon, dust mass
    Column(Box<[Option<Input>; 12]>),
    Species(Vec<Input>),
}

/// All inputs of a run, opened and checked.
pub struct Prepared {
    pub config: Config,
    pub target: Target,
    pub steps: Vec<(f64, f64)>,
    pub notes: Vec<String>,
    /// Quantity and where it comes from.
    pub inputs: Vec<(String, String)>,
    met: Box<[Option<Input>; 11]>,
    /// Pressure, temperature and humidity of `meteorology.levels`.
    levels: Vec<(f64, [Option<Input>; 2])>,
    clouds: CloudInputs,
    aerosol: AerosolInputs,
    /// albedo, visible direct and diffuse, near-infrared direct and diffuse, ocean fraction, emissivity
    surface: Box<[Option<Input>; 7]>,
}

pub fn steps(c: &Config) -> Result<Vec<(f64, f64)>, String> {
    let (start, end) = (time::parse_day(&c.period.start)?, time::parse_day(&c.period.end)? + time::DAY);
    let mut out = vec![];
    if c.period.step == Step::Month {
        let mut t = time::month_start(start);
        while t < end {
            out.push((t.max(start), time::next_month(t).min(end)));
            t = time::next_month(t);
        }
        return Ok(out);
    }
    let dt = match c.period.step {
        Step::Hour => 3600.0,
        Step::ThreeHour => 10800.0,
        _ => time::DAY,
    };
    let n = ((end - start) / dt).round() as usize;
    for i in 0..n {
        let t = start + i as f64 * dt;
        let h = (t.rem_euclid(time::DAY) / 3600.0).round() as u32;
        if c.period.hours.is_empty() || c.period.hours.contains(&h) {
            out.push((t, t + dt));
        }
    }
    if out.is_empty() {
        return Err("no step falls on the chosen hours".into());
    }
    Ok(out)
}

impl Prepared {
    pub fn new(config: Config) -> Result<Self, String> {
        config.validate()?;
        let steps = steps(&config)?;
        let mut cat = Catalogue::new(steps[0].0, steps[steps.len() - 1].1);
        let mut inputs = vec![];
        let mut open = |label: String, f: &Opt, path: &str, kind: Kind| -> Result<Option<Input>, String> {
            let Some(f) = f else { return Ok(None) };
            let i = cat.open(&label, f, path, kind)?;
            inputs.push((label, i.describe()));
            Ok(Some(i))
        };
        let m = &config.meteorology;
        let mut met = vec![];
        for (n, f, k) in [
            ("surface_pressure", &m.surface_pressure, Kind::Pressure),
            ("temperature_2m", &m.temperature_2m, Kind::Temperature),
            ("water_vapour", &m.water_vapour, Kind::Water),
            ("ozone", &m.ozone, Kind::Ozone),
            ("temperature", &m.temperature, Kind::Temperature),
            ("specific_humidity", &m.specific_humidity, Kind::MassRatio),
            ("ozone_mmr", &m.ozone_mmr, Kind::MassRatio),
            ("layer_thickness", &m.layer_thickness, Kind::Pressure),
            ("interface_pressure", &m.interface_pressure, Kind::Pressure),
            ("skin_temperature", if config.longwave() { &m.skin_temperature } else { &None }, Kind::Temperature),
            ("humidity_2m", &m.humidity_2m, Kind::MassRatio),
        ] {
            met.push(open(format!("meteorology.{n}"), f, &m.path, k)?);
        }
        let mut levels = vec![];
        for l in &m.levels {
            let hpa = l.pressure / 100.0;
            levels.push((l.pressure, [
                open(format!("meteorology.temperature {hpa} hPa"), &l.temperature, &m.path, Kind::Temperature)?,
                open(format!("meteorology.humidity {hpa} hPa"), &l.humidity, &m.path, Kind::MassRatio)?,
            ]));
        }
        let clouds = match &config.clouds {
            CloudConfig::None => CloudInputs::None,
            CloudConfig::Types { path, types, optical_depth_is_grid_mean } => {
                let mut v = vec![];
                for t in types {
                        let mut get = |n: &str, f: &Field, k| open(format!("clouds.{}.{n}", t.name), &Some(f.clone()), path, k).map(Option::unwrap);
                    v.push(TypeInputs {
                        fraction: get("fraction", &t.fraction, Kind::Fraction)?,
                        optical_depth: get("optical_depth", &t.optical_depth, Kind::Plain)?,
                        radius: get("radius", &t.radius, Kind::Micron)?,
                        ice: t.ice,
                        top: get("top_pressure", &t.top_pressure, Kind::Pressure)?,
                        base: get("base_pressure", &t.base_pressure, Kind::Pressure)?,
                        inhomogeneity: t.inhomogeneity.as_ref().map(|f| get("inhomogeneity", f, Kind::Plain)).transpose()?,
                        night_optical_depth: t.night_optical_depth.as_ref().filter(|_| config.longwave()).map(|f| get("night_optical_depth", f, Kind::Plain)).transpose()?,
                    });
                }
                CloudInputs::Types(v, *optical_depth_is_grid_mean)
            }
            CloudConfig::Profile(c) => {
                let mut v = vec![];
                for (n, f, k) in [
                    ("fraction", &c.fraction, Kind::Fraction),
                    ("liquid", &c.liquid, Kind::MassRatio),
                    ("ice", &c.ice, Kind::MassRatio),
                    ("liquid_radius", &c.liquid_radius, Kind::Micron),
                    ("ice_radius", &c.ice_radius, Kind::Micron),
                    ("inhomogeneity", &c.inhomogeneity, Kind::Plain),
                ] {
                    v.push(open(format!("clouds.{n}"), f, &c.path, k)?);
                }
                CloudInputs::Profile(Box::new(six(v)))
            }
        };
        let aerosol = match &config.aerosol {
            AerosolConfig::None => AerosolInputs::None,
            AerosolConfig::Column(a) => {
                let mut v = vec![];
                for (n, f) in [("aod", &a.aod), ("scattering_aod", &a.scattering_aod), ("ssa", &a.ssa), ("asymmetry", &a.asymmetry), ("angstrom", &a.angstrom), ("scale_height", &a.scale_height)] {
                    v.push(open(format!("aerosol.{n}"), f, &a.path, Kind::Plain)?);
                }
                let none = None;
                for (n, f) in [("dust_aod", &a.dust_aod), ("sea_salt_aod", &a.sea_salt_aod), ("sulfate_aod", &a.sulfate_aod), ("organic_carbon_aod", &a.organic_carbon_aod), ("black_carbon_aod", &a.black_carbon_aod), ("dust_mass", &a.dust_mass)] {
                    v.push(open(format!("aerosol.{n}"), if config.longwave() { f } else { &none }, &a.path, Kind::Plain)?);
                }
                AerosolInputs::Column(Box::new(v.try_into().unwrap_or_else(|_| unreachable!())))
            }
            AerosolConfig::Merra2 { path } => AerosolInputs::Species(
                MERRA_SPECIES.iter().map(|(n, ..)| open(format!("aerosol.{n}"), &Some(Field::Variable((*n).into())), path, Kind::MassRatio).map(Option::unwrap)).collect::<Result<_, _>>()?,
            ),
        };
        let s = &config.surface;
        let mut surf = vec![];
        for (n, f) in [("albedo", &s.albedo), ("vis_direct", &s.vis_direct), ("vis_diffuse", &s.vis_diffuse), ("nir_direct", &s.nir_direct), ("nir_diffuse", &s.nir_diffuse), ("ocean_fraction", &s.ocean_fraction), ("emissivity", if config.longwave() { &s.emissivity } else { &None })] {
            surf.push(open(format!("surface.{n}"), f, &s.path, Kind::Fraction)?);
        }

        // Output places: stations, a regular grid, or the grid of the first input that has one.
        let mut first = met.iter().flatten().filter_map(|i| i.source()).collect::<Vec<_>>();
        if let CloudInputs::Types(t, _) = &clouds {
            first.extend(t.iter().filter_map(|t| t.fraction.source()));
        }
        if let AerosolInputs::Column(a) = &aerosol {
            first.extend(a.iter().flatten().filter_map(|i| i.source()));
        }
        first.extend(surf.iter().flatten().filter_map(|i| i.source()));
        let d = &config.domain;
        let target = if !d.points.is_empty() {
            Target::Points {
                names: d.points.iter().map(|p| p.name.clone()).collect(),
                lat: d.points.iter().map(|p| p.lat).collect(),
                lon: d.points.iter().map(|p| wrap(p.lon)).collect(),
            }
        } else if let Some([dy, dx]) = d.resolution {
            let [s, n, w, e] = d.region.unwrap_or([-90.0, 90.0, -180.0, 180.0]);
            let axis = |a: f64, b: f64, d: f64| (0..(((b - a) / d) + 1e-6).floor().max(1.0) as usize).map(|i| a + (i as f64 + 0.5) * d).collect::<Vec<_>>();
            let mut lon: Vec<f64> = axis(w, e, dx).into_iter().map(wrap).collect();
            lon.sort_by(f64::total_cmp);
            Target::Grid(Grid { lat: axis(s, n, dy), lon })
        } else if let Some(s) = first.first() {
            Target::Grid(native_grid(s, d.region))
        } else {
            return Err("every input is a constant: give a resolution or points, so that the output grid is known".into());
        };
        if target.is_empty() {
            return Err("no grid cell centre lies inside the region".into());
        }
        // Vertical grid.
        let mut notes = std::mem::take(&mut cat.notes);
        if let AerosolInputs::Column(a) = &aerosol {
            if config.longwave() && a[6..11].iter().all(Option::is_none) {
                notes.push("no aerosol types given (dust_aod ...): aerosol has no effect on longwave radiation".into());
            }
        }
        if let Some(t) = &met[4] {
            let src = t.source().ok_or("meteorology.temperature must be a variable")?;
            if met[7].is_none() && met[8].is_none() {
                if src.level_pressure.is_none() {
                    return Err("meteorology: the profiles are not on pressure levels, so give layer_thickness or interface_pressure".into());
                }
                if met[0].is_none() {
                    return Err("meteorology: data on pressure levels also need surface_pressure".into());
                }
            }
            if met[6].is_none() && met[3].is_none() {
                notes.push("no ozone data: standard ozone profiles are used".into());
            }
        } else {
            for (i, n) in [(0, "surface_pressure"), (2, "water_vapour"), (3, "ozone")] {
                if met[i].is_none() {
                    notes.push(format!("no meteorology.{n}: the standard atmosphere is used"));
                }
            }
        }
        if config.longwave() && met[9].is_none() {
            notes.push("no skin_temperature: longwave uses the air temperature at the ground".into());
        }
        let paths: std::collections::BTreeSet<String> = steps.iter().map(|s| time::expand(&config.output.path, s.0)).collect();
        if !config.output.overwrite {
            if let Some(p) = paths.iter().find(|p| std::path::Path::new(p).exists()) {
                return Err(format!("{p} exists already (set output.overwrite, or choose another path)"));
            }
        }
        let met: Box<[Option<Input>; 11]> = Box::new(met.try_into().unwrap_or_else(|_| unreachable!()));
        Ok(Self { config, target, steps, notes, inputs, met, levels, clouds, aerosol, surface: Box::new(surf.try_into().unwrap_or_else(|_| unreachable!())) })
    }

    /// Text shown before a run and by `aktina check`.
    pub fn report(&self) -> String {
        let mut s = String::new();
        for (a, b) in &self.inputs {
            s += &format!("  {a:<36} {b}\n");
        }
        let place = match &self.target {
            Target::Grid(g) => format!("{} x {} grid, {:.3} to {:.3} N, {:.3} to {:.3} E", g.lat.len(), g.lon.len(), g.lat[0], g.lat[g.lat.len() - 1], g.lon[0], g.lon[g.lon.len() - 1]),
            Target::Points { names, .. } => format!("{} points", names.len()),
        };
        s += &format!("  output: {place}\n  steps:  {} from {} to {}\n", self.steps.len(), time::iso(self.steps[0].0), time::iso(self.steps[self.steps.len() - 1].1));
        for n in &self.notes {
            s += &format!("  note: {n}\n");
        }
        s
    }
}

fn six(v: Vec<Option<Input>>) -> [Option<Input>; 6] {
    v.try_into().unwrap_or_else(|_| unreachable!())
}

/// Inputs of one time step, on the output places.
struct Frame {
    met: Vec<Option<Loaded>>,
    pressure_levels: Option<Vec<f64>>,
    levels: Vec<(f64, [Option<Loaded>; 2])>,
    clouds: Vec<Vec<Option<Loaded>>>,
    aerosol: Vec<Option<Loaded>>,
    surface: Vec<Option<Loaded>>,
}

impl Prepared {
    fn load(&mut self, start: f64, end: f64, lit: &[bool]) -> Result<Frame, String> {
        let linear = self.config.physics.time_interpolation == "linear";
        let target = &self.target;
        let get = |i: &mut Option<Input>, w: Option<&Input>| i.as_mut().map(|i| i.load(start, end, linear, target, w)).transpose();
        let pressure_levels = self.met[4].as_ref().and_then(|t| t.source()).and_then(|s| s.level_pressure.clone());
        let met = self.met.iter_mut().map(|i| get(i, None)).collect::<Result<_, _>>()?;
        let levels = self.levels.iter_mut().map(|(p, [t, q])| Ok((*p, [get(t, None)?, get(q, None)?]))).collect::<Result<_, String>>()?;
        let clouds = match &mut self.clouds {
            CloudInputs::None => vec![],
            CloudInputs::Types(t, _) => t
                .iter_mut()
                .map(|t| {
                    // In-cloud properties are averaged with the cloud fraction as weight.
                    let f = &t.fraction;
                    let inside = |i: &mut Input| i.load(start, end, linear, target, Some(f)).map(Some);
                    let mut v = vec![None, inside(&mut t.optical_depth)?, inside(&mut t.radius)?, inside(&mut t.top)?, inside(&mut t.base)?, t.inhomogeneity.as_mut().map(|i| inside(i).map(Option::unwrap)).transpose()?, t.night_optical_depth.as_mut().map(|i| inside(i).map(Option::unwrap)).transpose()?];
                    v[0] = Some(t.fraction.load(start, end, linear, target, None)?);
                    Ok(v)
                })
                .collect::<Result<_, String>>()?,
            CloudInputs::Profile(p) => vec![p.iter_mut().map(|i| get(i, None)).collect::<Result<_, _>>()?],
        };
        let aerosol = match &mut self.aerosol {
            AerosolInputs::None => vec![],
            AerosolInputs::Column(a) => a.iter_mut().map(|i| get(i, None)).collect::<Result<_, _>>()?,
            AerosolInputs::Species(v) => v.iter_mut().map(|i| i.load(start, end, linear, target, None).map(Some)).collect::<Result<_, _>>()?,
        };
        let mut surface: Vec<Option<Loaded>> = self.surface.iter_mut().map(|i| get(i, None)).collect::<Result<_, _>>()?;
        // Reanalyses leave the albedo empty in the dark, which can include the hours of sunrise and sunset.
        // It changes slowly, so the nearest hour that has a value is used,
        // and then the nearest cell.
        if end - start <= 10800.0 {
            for (field, input) in surface.iter_mut().zip(self.surface.iter_mut()) {
                let (Some(field), Some(input)) = (field, input) else { continue };
                for hours in [1.0, -1.0, 2.0, -2.0, 3.0, -3.0] {
                    if !field.has_gap(lit) {
                        break;
                    }
                    let d = hours * 3600.0;
                    if let Ok(near) = input.load(start + d, end + d, linear, target, None) {
                        field.fill_gaps(&near);
                    }
                }
                // Single hours have no neighbours in time: use the nearest cell to the east or west.
                if let Target::Grid(g) = target {
                    // Some data sets place the sunset up to 16 minutes, 4 degrees, too far east or west.
                    let spacing = if g.lon.len() > 1 { (g.lon[1] - g.lon[0]).abs() } else { 5.0 };
                    field.fill_from_row(lit, g.lon.len(), (5.0 / spacing).ceil() as usize);
                }
            }
        }
        Ok(Frame { met, pressure_levels, levels, clouds, aerosol, surface })
    }

    /// Assemble the column of place `i`. In the dark, solar properties do not matter and may be missing.
    fn column(&self, f: &Frame, i: usize, day: f64, dark: bool) -> Result<Column, String> {
        let (lat, lon) = self.target.at(i);
        let val = |l: &Option<Loaded>, default: f64| -> Result<f64, String> {
            let x = l.as_ref().map_or(default, |l| l.at(i));
            if x.is_nan() { Err(MISSING.into()) } else { Ok(x) }
        };
        let given = |l: &Option<Loaded>| -> Result<Option<f64>, String> { l.as_ref().map(|_| val(l, 0.0)).transpose() };
        let ph = &self.config.physics;

        // Atmosphere; `level[k]` is the file level of model layer k (top first).
        let mut level = vec![];
        let mut atmosphere = if let Some(t) = &f.met[4] {
            let n = t.levels();
            let q = f.met[5].as_ref().unwrap();
            let same = |l: &Loaded, what: &str| if l.levels() == n { Ok(()) } else { Err(format!("{what} has {} levels, temperature {n}", l.levels())) };
            same(q, "specific humidity")?;
            let mut p = vec![];
            if let Some(e) = &f.met[8] {
                if e.levels() != n + 1 {
                    return Err(format!("interface_pressure has {} levels, expected {}", e.levels(), n + 1));
                }
                p = (0..=n).map(|l| e.level(l, i)).collect();
                level = (0..n).collect();
                if p[0] > p[n] {
                    p.reverse();
                    level.reverse();
                }
            } else if let Some(d) = &f.met[7] {
                same(d, "layer_thickness")?;
                level = (0..n).collect();
                // Model layers are thinnest at the top.
                if d.level(0, i) > d.level(n - 1, i) {
                    level.reverse();
                }
                p.push(1.0);
                for &l in &level {
                    p.push(p[p.len() - 1] + d.level(l, i));
                }
            } else {
                let c = f.pressure_levels.as_ref().ok_or("no vertical coordinate")?;
                let ps = val(&f.met[0], 0.0)?;
                let mut o: Vec<usize> = (0..n).collect();
                o.sort_by(|a, b| c[*a].total_cmp(&c[*b]));
                p.push((c[o[0]] - 0.5 * (c[o[1]] - c[o[0]])).max(1.0));
                for (k, &l) in o.iter().enumerate() {
                    // Skip levels under the ground; the lowest layer ends at the surface.
                    let below = if k + 1 < n { 0.5 * (c[l] + c[o[k + 1]]) } else { f64::INFINITY };
                    level.push(l);
                    if below > ps - 200.0 {
                        p.push(ps);
                        break;
                    }
                    p.push(below);
                }
            }
            if p.iter().any(|x| x.is_nan()) {
                return Err(MISSING.into());
            }
            // Values that are missing just above the ground take the value of the level above.
            let take = |v: &Loaded| -> Result<Vec<f64>, String> {
                let mut x: Vec<f64> = level.iter().map(|&l| v.level(l, i)).collect();
                for k in 1..x.len() {
                    if x[k].is_nan() {
                        x[k] = x[k - 1];
                    }
                }
                if x[0].is_nan() { Err(MISSING.into()) } else { Ok(x) }
            };
            let o3 = match &f.met[6] {
                Some(o) => {
                    same(o, "ozone_mmr")?;
                    take(o)?
                }
                None => vec![0.0; level.len()],
            };
            let mut a = Atmosphere::from_layers(&p, &take(t)?, &take(q)?, &o3)?;
            if f.met[6].is_none() {
                a.use_standard_ozone(lat, day)?;
            }
            a
        } else {
            let mut a = Atmosphere::standard(lat, day, val(&f.met[0], 101_325.0)?)?;
            if let Some(t) = given(&f.met[1])? {
                a.set_surface_temperature(t)?;
            }
            // Levels under the ground may be missing.
            let soft = |l: &Option<Loaded>| l.as_ref().map(|l| l.at(i)).filter(|x| !x.is_nan());
            let mut known: Vec<_> = f.levels.iter().map(|(p, [t, q])| (*p, soft(t), soft(q))).collect();
            if let Some(q) = soft(&f.met[10]) {
                known.push((f64::INFINITY, None, Some(q)));
            }
            a.pass_through(&known)?;
            a
        };
        if let Some(w) = given(&f.met[2])? {
            atmosphere.set_water_path(w)?;
        }
        if let Some(o) = given(&f.met[3])? {
            atmosphere.set_ozone_column(o)?;
        }
        (atmosphere.co2, atmosphere.ch4, atmosphere.n2o) = (ph.co2_ppm * 1e-6, ph.ch4_ppm * 1e-6, ph.n2o_ppm * 1e-6);
        let nlay = atmosphere.t.len();
        let ocean_fraction = val(&f.surface[5], 0.0)?.clamp(0.0, 1.0);

        let clouds = match &self.clouds {
            CloudInputs::None => Clouds::Types(vec![]),
            CloudInputs::Types(t, grid_mean) => {
                let mut v = vec![];
                // Constant cloud pressures are meant for the surface at sea level. Over high ground the clouds move
                // up with it, linearly between the surface and 200 hPa, so that they keep their order.
                let ps = atmosphere.p_lev[atmosphere.p_lev.len() - 1].min(101_325.0);
                let height = |l: &Option<Loaded>| -> Result<f64, String> {
                    let p = val(l, 0.0)?;
                    let fixed = matches!(l, Some(Loaded::Value(_)));
                    Ok(if fixed && p > 2e4 { 2e4 + (p - 2e4) * (ps - 2e4) / (101_325.0 - 2e4) } else { p })
                };
                for (t, l) in t.iter().zip(&f.clouds) {
                    let fraction = val(&l[0], 0.0)?;
                    if fraction <= 0.0 {
                        continue; // optical depth is usually missing here
                    }
                    let phase = if t.ice { Phase::Ice } else { Phase::Liquid };
                    let (lo, hi) = self.limits(phase);
                    let tau = match (l[1].as_ref().map_or(0.0, |l| l.at(i)), &l[6]) {
                        (x, night @ Some(_)) if dark && !(x > 0.0) => val(night, 0.0)?.max(0.0),
                        _ => val(&l[1], 0.0)?,
                    };
                    v.push(Cloud {
                        fraction: if fraction < 1.0 + 1e-3 { fraction.min(1.0) } else { fraction },
                        optical_depth: if *grid_mean { tau / fraction } else { tau },
                        effective_radius: val(&l[2], 10.0)?.clamp(lo, hi),
                        phase,
                        top_pressure: height(&l[3])?,
                        base_pressure: height(&l[4])?,
                        inhomogeneity: val(&l[5], 0.0)?,
                    });
                }
                Clouds::Types(v)
            }
            CloudInputs::Profile(_) => {
                let l = &f.clouds[0];
                let n = f.met[4].as_ref().unwrap().levels();
                let take = |k: usize| -> Result<Option<Vec<f64>>, String> {
                    let Some(x) = &l[k] else { return Ok(None) };
                    if x.levels() != 0 && x.levels() != n {
                        return Err(format!("clouds have {} levels, temperature {n}: both must use the same layers", x.levels()));
                    }
                    Ok(Some(level.iter().map(|&j| if x.levels() == 0 { x.at(i) } else { x.level(j, i) }).map(|x| if x.is_nan() { 0.0 } else { x.max(0.0) }).collect()))
                };
                let zero = || vec![0.0; nlay];
                let mut p = CloudProfile {
                    fraction: take(0)?.unwrap(),
                    liquid: take(1)?.unwrap_or_else(zero),
                    ice: take(2)?.unwrap_or_else(zero),
                    liquid_radius: take(3)?.unwrap_or_default(),
                    ice_radius: take(4)?.unwrap_or_default(),
                    inhomogeneity: take(5)?.unwrap_or_else(|| vec![ph.cloud_inhomogeneity; nlay]),
                    decorrelation_length: ph.decorrelation_length.unwrap_or_else(|| decorrelation_length(lat)),
                    overlap_parameter: None,
                };
                let content = |q: f64, l: usize| {
                    let rho = atmosphere.p_lay(l) / (287.05 * atmosphere.t[l]);
                    if p.fraction[l] > 1e-6 { 1000.0 * rho * q / p.fraction[l] } else { 0.0 }
                };
                let land = ocean_fraction < 0.5;
                if p.liquid_radius.is_empty() {
                    let number = ph.droplet_number[usize::from(!land)];
                    p.liquid_radius = (0..nlay).map(|l| liquid_radius(content(p.liquid[l], l), number, land)).collect();
                }
                if p.ice_radius.is_empty() {
                    p.ice_radius = (0..nlay).map(|l| ice_radius(content(p.ice[l], l), atmosphere.t[l], lat)).collect();
                }
                Clouds::Profile(p)
            }
        };

        let aerosol = match &self.aerosol {
            AerosolInputs::None => AerosolInput::None,
            AerosolInputs::Column(_) => {
                // Types missing somewhere count as none; so does everything missing in the dark.
                let part = |k: usize| f.aerosol[k].as_ref().map(|x| x.at(i)).filter(|x| x.is_finite()).map(|x| x.max(0.0));
                let types = AerosolTypes {
                    dust: part(6).unwrap_or(0.0), sea_salt: part(7).unwrap_or(0.0), sulfate: part(8).unwrap_or(0.0),
                    organic_carbon: part(9).unwrap_or(0.0), black_carbon: part(10).unwrap_or(0.0), dust_mass: part(11),
                };
                let aod = if dark { 0.0 } else { val(&f.aerosol[0], 0.0)?.max(0.0) };
                let ssa = if dark { 1.0 } else { match given(&f.aerosol[1])? {
                    Some(s) => if aod > 0.0 { (s / aod).clamp(0.0, 1.0) } else { 1.0 },
                    None => val(&f.aerosol[2], 0.95)?,
                } };
                if aod == 0.0 && types == (AerosolTypes { dust_mass: types.dust_mass, ..Default::default() }) {
                    AerosolInput::None
                } else {
                    AerosolInput::Column {
                        optics: if dark { Aerosol::single(0.55, 0.0, 1.0, 0.7, 1.3) } else { Aerosol::single(0.55, aod, ssa, val(&f.aerosol[3], 0.7)?, val(&f.aerosol[4], 1.3)?) },
                        types,
                        profile: AerosolProfile::ScaleHeight(val(&f.aerosol[5], 2000.0)?),
                    }
                }
            }
            AerosolInputs::Species(_) => {
                let mut v = vec![[0.0; 15]; nlay];
                for (s, x) in f.aerosol.iter().enumerate() {
                    let x = x.as_ref().unwrap();
                    if x.levels() <= level.iter().copied().max().unwrap_or(0) {
                        return Err(format!("aerosol has {} levels, fewer than the meteorology", x.levels()));
                    }
                    for (l, &j) in level.iter().enumerate() {
                        let q = x.level(j, i);
                        v[l][s] = if q.is_nan() { 0.0 } else { q.max(0.0) };
                    }
                }
                AerosolInput::Species(v)
            }
        };

        let surface = if dark {
            Surface::Broadband(0.0)
        } else if f.surface[0].is_some() {
            Surface::Broadband(val(&f.surface[0], 0.0)?)
        } else {
            let pair = |a: usize, b: usize| -> Result<(f64, f64), String> {
                let (x, y) = (given(&f.surface[a])?, given(&f.surface[b])?);
                Ok((x.or(y).unwrap_or(0.0), y.or(x).unwrap_or(0.0)))
            };
            let ((vis_direct, vis_diffuse), (nir_direct, nir_diffuse)) = (pair(1, 2)?, pair(3, 4)?);
            Surface::VisNir { vis_direct, vis_diffuse, nir_direct, nir_diffuse }
        };
        Ok(Column { lat, lon, atmosphere, aerosol, clouds, surface, ocean_fraction, thermal: Thermal { skin_temperature: given(&f.met[9])?, emissivity: val(&f.surface[6], 0.98)?.clamp(0.0, 1.0) } })
    }

    fn limits(&self, p: Phase) -> (f64, f64) {
        if p == Phase::Ice { (5.0, 90.0) } else { (2.5, 21.5) }
    }
}

/// Collects steps into records of the output.
struct Accumulator {
    sum: Vec<Vec<f64>>,
    count: Vec<Vec<u32>>,
    steps: u32,
    start: f64,
    end: f64,
}

impl Accumulator {
    fn new(vars: usize, places: usize) -> Self {
        Self { sum: vec![vec![0.0; places]; vars], count: vec![vec![0; places]; vars], steps: 0, start: 0.0, end: 0.0 }
    }

    fn finish(&mut self, vars: &[&Var]) -> Vec<Vec<f32>> {
        let out = vars
            .iter()
            .enumerate()
            .map(|(v, d)| {
                // A mean flux needs every step; cloud and aerosol properties exist only in daylight.
                let all = d.units == "W m-2" || d.name == "daylight";
                self.sum[v].iter().zip(&self.count[v]).map(|(s, &n)| if n == 0 || all && n < self.steps { f32::NAN } else { (s / n as f64) as f32 }).collect()
            })
            .collect();
        for v in &mut self.sum {
            v.fill(0.0);
        }
        for v in &mut self.count {
            v.fill(0);
        }
        self.steps = 0;
        out
    }
}

/// Run a configuration. `log` receives progress lines.
pub fn run(config: Config, mut log: impl FnMut(String)) -> Result<Vec<String>, String> {
    let begin = Instant::now();
    let mut p = Prepared::new(config)?;
    let cfg = p.config.clone();
    log(format!("aktina {} run '{}'\n{}", env!("CARGO_PKG_VERSION"), cfg.name, p.report()));
    let pool = rayon::ThreadPoolBuilder::new().num_threads(cfg.threads).build().map_err(|e| e.to_string())?;
    let model = Model::new(cfg.options()?)?;
    let vars: Vec<&Var> = cfg.output.variables.iter().map(|v| variable(v).unwrap()).collect();
    let places = p.target.len();
    let json = cfg.to_json();
    let mut acc = Accumulator::new(vars.len(), places);
    let mut writer: Option<(String, Writer)> = None;
    let mut files = vec![];
    let (mut missing, mut invalid, mut warned) = (0usize, 0usize, false);
    let mut last = Instant::now();
    let steps = p.steps.clone();
    let group = |t: f64| match cfg.output.frequency {
        Frequency::Step => t,
        Frequency::Day => (t / time::DAY).floor(),
        Frequency::Month => time::month_start(t),
    };
    for (k, &(start, end)) in steps.iter().enumerate() {
        let interval = if cfg.physics.equation_of_time { SolarInterval::new(start, end)? } else { SolarInterval::mean_time(start, end)? };
        // Nothing to read while the whole domain is dark.
        let lit: Vec<bool> = pool.install(|| {
            use rayon::prelude::*;
            (0..places).into_par_iter().map(|i| { let (a, o) = p.target.at(i); !interval.angles(a, o, 1).mu.is_empty() }).collect()
        });
        let longwave = model.options.longwave;
        let sun = model.options.shortwave;
        let results: Vec<Result<Output, String>> = if longwave || lit.iter().any(|x| *x) {
            let frame = p.load(start, end, &lit)?;
            let day = solar::day_of_year(0.5 * (start + end));
            let (p, iv) = (&p, [interval]);
            pool.install(|| model.run_many(places, &iv, |i| if longwave || lit[i] { Ok((p.column(&frame, i, day, !sun || !lit[i])?, 0)) } else { Err(String::new()) }))
        } else {
            (0..places).map(|_| Err(String::new())).collect()
        };
        let zero = Fluxes::default();
        let night = Output { all_no_aerosol: Some(zero), clear_no_aerosol: Some(zero), cloud_cover: f64::NAN, cloud_optical_depth: f64::NAN, aerosol_optical_depth: f64::NAN, ..Default::default() };
        let (mut good, mut first) = (0, None);
        for (i, r) in results.iter().enumerate() {
            let o = match r {
                Ok(o) => { good += 1; o }
                Err(e) if e.is_empty() => &night,
                Err(e) if e == MISSING => { missing += 1; continue }
                Err(e) => { invalid += 1; first.get_or_insert((i, e)); continue }
            };
            for (v, d) in vars.iter().enumerate() {
                let x = (d.get)(o);
                if !x.is_nan() {
                    acc.sum[v][i] += x;
                    acc.count[v][i] += 1;
                }
            }
        }
        if let Some((i, e)) = first {
            let (a, o) = p.target.at(i);
            let msg = format!("{} at {a:.2} N, {o:.2} E: {e}", time::iso(start));
            if good == 0 {
                return Err(msg);
            }
            if !warned {
                log(format!("warning: columns with wrong input are left empty; first case {msg}"));
                warned = true;
            }
        }
        if acc.steps == 0 {
            acc.start = start;
        }
        acc.steps += 1;
        acc.end = end;
        let flush = steps.get(k + 1).is_none_or(|n| cfg.output.frequency == Frequency::Step || group(n.0) != group(start));
        if flush {
            let path = time::expand(&cfg.output.path, acc.start);
            if writer.as_ref().is_none_or(|(w, _)| *w != path) {
                let title = if cfg.name.is_empty() { "aktina" } else { &cfg.name };
                let h = Header { title, config: &json, cell_methods: "time: mean", compression: cfg.output.compression };
                writer = Some((path.clone(), Writer::create(&path, &p.target, &cfg.output.variables, &h)?));
                files.push(path);
            }
            let data = acc.finish(&vars);
            writer.as_mut().unwrap().1.write(acc.start, acc.end, &data)?;
        }
        if last.elapsed().as_secs_f64() > 5.0 || k == 0 || k + 1 == steps.len() {
            last = Instant::now();
            let s = begin.elapsed().as_secs_f64();
            let left = s / (k + 1) as f64 * (steps.len() - k - 1) as f64;
            log(format!("{}  step {}/{} ({:.0} %)  {:.0} s elapsed, about {:.0} s left", time::iso(start), k + 1, steps.len(), 100.0 * (k + 1) as f64 / steps.len() as f64, s, left));
        }
    }
    if missing > 0 {
        log(format!("note: {missing} columns had missing input and are empty"));
    }
    if invalid > 0 {
        log(format!("warning: {invalid} columns had wrong input and are empty"));
    }
    log(format!("DONE in {:.1} s: {}", begin.elapsed().as_secs_f64(), files.join(", ")));
    Ok(files)
}
