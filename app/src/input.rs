//! Reading netCDF inputs: finds files and times, understands axes and units, and remaps to the target.

use crate::config::{Detailed, Field};
use crate::regrid::{wrap, Grid, Remap, Target};
use crate::time;
use netcdf::{AttributeValue, Extent};
use std::collections::{BTreeSet, HashMap};
use std::sync::Arc;

/// What a quantity is, to convert its units.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    Plain,
    Pressure,
    Temperature,
    Fraction,
    MassRatio,
    Water,
    Ozone,
    Micron,
}

/// Factor and offset from the units of the file; `None` when the units are not recognised.
fn conversion(kind: Kind, units: &str) -> Option<(f64, f64)> {
    let u = units.to_lowercase().replace("**", "").replace('^', "").replace(['_', '.'], " ");
    let u = u.trim();
    let f = |x: f64| Some((x, 0.0));
    match kind {
        Kind::Plain => f(1.0),
        Kind::Pressure => match u {
            "pa" | "pascal" | "pascals" => f(1.0),
            "hpa" | "mb" | "mbar" | "millibar" | "millibars" | "hectopascals" => f(100.0),
            _ => None,
        },
        Kind::Temperature => match u {
            "k" | "kelvin" => f(1.0),
            "c" | "degc" | "celsius" | "degrees celsius" | "deg c" | "°c" => Some((1.0, 273.15)),
            _ => None,
        },
        Kind::Fraction => match u {
            "" | "1" | "(0 - 1)" | "0-1" | "fraction" | "none" | "unitless" | "dimensionless" => f(1.0),
            "%" | "percent" => f(0.01),
            _ => None,
        },
        Kind::MassRatio => match u {
            "kg kg-1" | "kg/kg" | "kg kg" | "1" => f(1.0),
            "g kg-1" | "g/kg" => f(1e-3),
            "mg kg-1" | "mg/kg" => f(1e-6),
            _ => None,
        },
        Kind::Water => match u {
            "kg m-2" | "kg/m2" | "mm" => f(1.0),
            "cm" | "g cm-2" | "g/cm2" => f(10.0),
            _ => None,
        },
        Kind::Ozone => match u {
            "dobsons" | "dobson" | "du" | "dobson units" | "dobson unit" => f(1.0),
            "kg m-2" | "kg/m2" => f(1.0 / 2.1415e-5),
            "cm-atm" | "atm-cm" | "atm cm" => f(1000.0),
            _ => None,
        },
        Kind::Micron => match u {
            "m" | "meter" | "metre" => f(1e6),
            "um" | "µm" | "μm" | "micron" | "microns" | "micrometer" | "micrometers" | "10-6 m" => f(1.0),
            _ => None,
        },
    }
}

pub fn text(v: Option<netcdf::Result<AttributeValue>>) -> String {
    match v {
        Some(Ok(AttributeValue::Str(s))) => s.trim_end_matches('\0').to_string(),
        Some(Ok(AttributeValue::Strs(s))) => s.join(" "),
        _ => String::new(),
    }
}

fn number(v: Option<netcdf::Result<AttributeValue>>) -> Option<f64> {
    use AttributeValue::*;
    Some(match v?.ok()? {
        Uchar(x) => x as f64,
        Schar(x) => x as f64,
        Ushort(x) => x as f64,
        Short(x) => x as f64,
        Uint(x) => x as f64,
        Int(x) => x as f64,
        Ulonglong(x) => x as f64,
        Longlong(x) => x as f64,
        Float(x) => x as f64,
        Double(x) => x,
        Shorts(x) => *x.first()? as f64,
        Ints(x) => *x.first()? as f64,
        Floats(x) => *x.first()? as f64,
        Doubles(x) => *x.first()?,
        _ => return None,
    })
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Axis {
    Time,
    Level,
    Lat,
    Lon,
    /// Another dimension, read at a fixed index.
    Fixed(usize),
}

fn axis_of(file: &netcdf::File, dim: &str) -> Option<Axis> {
    let n = dim.to_lowercase();
    let units = file.variable(dim).map(|v| text(v.attribute_value("units")).to_lowercase()).unwrap_or_default();
    if units.contains(" since ") || matches!(n.as_str(), "time" | "valid_time") {
        Some(Axis::Time)
    } else if units.starts_with("degrees_n") || units.starts_with("degree_n") || matches!(n.as_str(), "lat" | "latitude") {
        Some(Axis::Lat)
    } else if units.starts_with("degrees_e") || units.starts_with("degree_e") || matches!(n.as_str(), "lon" | "longitude") {
        Some(Axis::Lon)
    } else if matches!(n.as_str(), "lev" | "level" | "levels" | "plev" | "pressure" | "pressure_level" | "isobaricinhpa" | "model_level" | "hybrid" | "layer" | "ilev" | "edge" | "interface") {
        Some(Axis::Level)
    } else {
        None
    }
}

pub fn open(path: &str) -> Result<netcdf::File, String> {
    netcdf::open(path).map_err(|e| format!("{path}: {e}"))
}

/// `NAME[dim=3]` -> name and selections.
fn parse_name(s: &str) -> Result<(String, Vec<(String, usize)>), String> {
    let Some((name, rest)) = s.split_once('[') else { return Ok((s.trim().to_string(), vec![])) };
    let bad = || format!("cannot read '{s}' (expected NAME[dimension=index])");
    let rest = rest.trim().strip_suffix(']').ok_or_else(bad)?;
    let sel = rest
        .split(',')
        .map(|p| {
            let (d, i) = p.split_once('=').ok_or_else(bad)?;
            Ok((d.trim().to_string(), i.trim().parse().map_err(|_| bad())?))
        })
        .collect::<Result<_, String>>()?;
    Ok((name.trim().to_string(), sel))
}

/// Every time step of a file pattern inside the period.
#[derive(Debug)]
struct TimeIndex {
    /// Unix time, file, record. Empty times mean "no time axis": one file, valid always.
    entries: Vec<(f64, usize, usize)>,
    files: Vec<String>,
    monthly: bool,
}

/// A variable of the input data, ready to be read at any time.
pub struct Source {
    label: String,
    var: String,
    scale: f64,
    offset: f64,
    index: Arc<TimeIndex>,
    axes: Vec<Axis>,
    levels: usize,
    /// Pressures (Pa) when the vertical axis is a pressure coordinate.
    pub level_pressure: Option<Vec<f64>>,
    pub lat: Vec<f64>,
    pub lon: Vec<f64>,
    remap: Option<Remap>,
    cache: Vec<(usize, Arc<Vec<f32>>)>,
}

/// One quantity: a constant, or data.
pub enum Input {
    Value(f64),
    Data(Box<Source>),
}

/// A loaded field: `[level][place]`, or one value for all.
#[derive(Clone)]
pub enum Loaded {
    Value(f64),
    Data { v: Arc<Vec<f32>>, places: usize },
}

impl Loaded {
    pub fn at(&self, i: usize) -> f64 {
        self.level(0, i)
    }
    pub fn level(&self, l: usize, i: usize) -> f64 {
        match self {
            Loaded::Value(x) => *x,
            Loaded::Data { v, places } => v[l * places + i] as f64,
        }
    }
    pub fn levels(&self) -> usize {
        match self {
            Loaded::Value(_) => 0,
            Loaded::Data { v, places } => v.len() / places,
        }
    }
    /// Is a value missing at any of the marked places?
    pub fn has_gap(&self, places: &[bool]) -> bool {
        matches!(self, Loaded::Data { v, .. } if v.iter().zip(places).any(|(x, needed)| *needed && x.is_nan()))
    }
    /// Take values missing at the marked places from the nearest cell in the same row of `width`, at most `reach` cells away.
    pub fn fill_from_row(&mut self, places: &[bool], width: usize, reach: usize) {
        if !self.has_gap(places) {
            return;
        }
        let Loaded::Data { v, .. } = self else { return };
        let old = v.clone();
        let v = Arc::make_mut(v);
        for i in (0..places.len()).filter(|&i| places[i] && old[i].is_nan()) {
            let row = i / width * width;
            let near = (1..=reach.min(width)).flat_map(|d| [(i - row).checked_sub(d), Some(i - row + d).filter(|x| *x < width)]).flatten();
            if let Some(x) = near.map(|k| old[row + k]).find(|x| !x.is_nan()) {
                v[i] = x;
            }
        }
    }
    /// Take missing values from `other`.
    pub fn fill_gaps(&mut self, other: &Loaded) {
        if let (Loaded::Data { v, .. }, Loaded::Data { v: o, .. }) = (self, other) {
            for (x, o) in Arc::make_mut(v).iter_mut().zip(o.iter()) {
                if x.is_nan() {
                    *x = *o;
                }
            }
        }
    }
}

/// Opens inputs and shares file indexes between variables of the same data set.
pub struct Catalogue {
    start: f64,
    end: f64,
    indexes: HashMap<String, Arc<TimeIndex>>,
    pub notes: Vec<String>,
}

impl Catalogue {
    pub fn new(start: f64, end: f64) -> Self {
        Self { start, end, indexes: HashMap::new(), notes: vec![] }
    }

    pub fn open(&mut self, label: &str, field: &Field, section_path: &str, kind: Kind) -> Result<Input, String> {
        let d = match field {
            Field::Value(x) => return Ok(Input::Value(*x)),
            Field::Variable(s) => Detailed { var: s.clone(), path: None, scale: 1.0, offset: 0.0 },
            Field::Detailed(d) => d.clone(),
        };
        let path = d.path.as_deref().filter(|p| !p.is_empty()).unwrap_or(section_path);
        if path.is_empty() {
            return Err(format!("{label}: variable '{}' has no file path", d.var));
        }
        let index = self.index(path).map_err(|e| format!("{label}: {e}"))?;
        let (var, select) = parse_name(&d.var)?;
        let fname = &index.files[index.entries[0].1];
        let file = open(fname)?;
        let v = file.variable(&var).ok_or_else(|| {
            let mut n: Vec<String> = file.variables().map(|v| v.name()).collect();
            n.truncate(40);
            format!("{label}: no variable '{var}' in {fname} (it has: {})", n.join(", "))
        })?;
        let mut axes = vec![];
        let (mut lat, mut lon, mut levels, mut level_pressure) = (None, None, 1, None);
        for dim in v.dimensions() {
            let name = dim.name();
            let coord = || -> Result<Vec<f64>, String> {
                file.variable(&name).ok_or(format!("{fname}: no coordinate for '{name}'"))?.get_values(..).map_err(|e| format!("{fname}: {name}: {e}"))
            };
            let ax = if let Some((_, i)) = select.iter().find(|(d, _)| *d == name) {
                if *i >= dim.len() {
                    return Err(format!("{label}: {name}={i} is outside 0-{}", dim.len() - 1));
                }
                Axis::Fixed(*i)
            } else {
                match axis_of(&file, &name) {
                    Some(a) => a,
                    None if dim.len() == 1 => Axis::Fixed(0),
                    None => return Err(format!("{label}: choose an index for dimension '{name}' of {var}, for example {var}[{name}=0]")),
                }
            };
            match ax {
                Axis::Lat => lat = Some(coord()?),
                Axis::Lon => lon = Some(coord()?),
                Axis::Level => {
                    levels = dim.len();
                    if let Some(c) = file.variable(&name) {
                        let u = text(c.attribute_value("units"));
                        if let Some((f, _)) = conversion(Kind::Pressure, &u) {
                            level_pressure = c.get_values::<f64, _>(..).ok().map(|v| v.iter().map(|x| x * f).collect());
                        }
                    }
                }
                _ => {}
            }
            axes.push(ax);
        }
        for (d, _) in &select {
            if !v.dimensions().iter().any(|x| x.name() == *d) {
                return Err(format!("{label}: {var} has no dimension '{d}'"));
            }
        }
        let units = text(v.attribute_value("units"));
        let (f, o) = conversion(kind, &units).unwrap_or_else(|| {
            self.notes.push(format!("{label}: units '{units}' of {var} not recognised, values used unchanged"));
            (1.0, 0.0)
        });
        if (f, o) != (1.0, 0.0) {
            self.notes.push(format!("{label}: {var} converted from '{units}'"));
        }
        let (Some(lat), Some(lon)) = (lat, lon) else {
            return Err(format!("{label}: {var} has no latitude or longitude dimension"));
        };
        Ok(Input::Data(Box::new(Source {
            label: label.into(),
            var,
            scale: f * d.scale,
            offset: o * d.scale + d.offset,
            index,
            axes,
            levels,
            level_pressure,
            lat,
            lon,
            remap: None,
            cache: vec![],
        })))
    }

    fn index(&mut self, pattern: &str) -> Result<Arc<TimeIndex>, String> {
        if let Some(i) = self.indexes.get(pattern) {
            return Ok(i.clone());
        }
        // One period of margin on each side lets values be interpolated across file boundaries.
        let mut names = BTreeSet::new();
        let margin = if pattern.contains("{dd}") || pattern.contains("{doy}") { 1.0 } else { 31.0 };
        let mut t = self.start - margin * time::DAY;
        while t < self.end + margin * time::DAY {
            names.insert(time::expand(pattern, t));
            t += time::DAY;
        }
        let mut files = BTreeSet::new();
        for n in &names {
            for f in glob::glob(n).map_err(|e| format!("bad file pattern '{n}': {e}"))?.flatten() {
                files.insert(f.to_string_lossy().into_owned());
            }
        }
        if files.is_empty() {
            return Err(format!("no file matches {}", time::expand(pattern, self.start)));
        }
        let files: Vec<String> = files.into_iter().collect();
        let mut entries = vec![];
        for (i, f) in files.iter().enumerate() {
            let file = open(f)?;
            let tv = file.variables().find(|v| v.dimensions().len() <= 1 && text(v.attribute_value("units")).contains(" since ") && v.len() > 0
                && (v.dimensions().first().is_some_and(|d| d.name() == v.name()) || v.dimensions().is_empty() || v.name().to_lowercase().contains("time")));
            match tv {
                Some(v) => {
                    let x: Vec<f64> = v.get_values(..).map_err(|e| format!("{f}: {e}"))?;
                    let t = time::decode(&x, &text(v.attribute_value("units")), &text(v.attribute_value("calendar")).to_lowercase()).map_err(|e| format!("{f}: {e}"))?;
                    entries.extend(t.into_iter().enumerate().map(|(k, t)| (t, i, k)));
                }
                None if files.len() == 1 => entries.push((f64::NAN, 0, 0)),
                None => return Err(format!("{f}: several files match but this one has no time axis")),
            }
        }
        entries.sort_by(|a, b| a.0.total_cmp(&b.0));
        entries.dedup_by(|a, b| a.0 == b.0);
        let mut monthly = false;
        if entries.len() > 1 {
            let mut gaps: Vec<f64> = entries.windows(2).map(|w| w[1].0 - w[0].0).collect();
            gaps.sort_by(f64::total_cmp);
            monthly = (27.0 * time::DAY..32.0 * time::DAY).contains(&gaps[gaps.len() / 2]);
        }
        let i = Arc::new(TimeIndex { entries, files, monthly });
        self.indexes.insert(pattern.into(), i.clone());
        Ok(i)
    }
}

/// How a step uses the input records.
#[derive(Debug, Clone, PartialEq)]
enum Pick {
    One(usize),
    Between(usize, usize, f64),
    Mean(Vec<usize>),
}

impl TimeIndex {
    fn pick(&self, start: f64, end: f64, linear: bool) -> Result<Pick, String> {
        let e = &self.entries;
        if e.len() == 1 && e[0].0.is_nan() {
            return Ok(Pick::One(0));
        }
        // Monthly data are valid for the whole month, whatever day they are labelled with.
        let month = |t: f64| time::month_start(t);
        let valid = |t: f64| if self.monthly { 0.5 * (month(t) + time::next_month(t)) } else { t };
        if end - start > 0.99 * time::DAY {
            let inside: Vec<usize> = (0..e.len())
                .filter(|&i| if self.monthly { month(e[i].0) == month(start) && end - start > 27.0 * time::DAY } else { e[i].0 >= start && e[i].0 < end })
                .collect();
            match inside.len() {
                0 => {}
                1 => return Ok(Pick::One(inside[0])),
                _ => return Ok(Pick::Mean(inside)),
            }
        }
        let mid = 0.5 * (start + end);
        let j = e.partition_point(|x| valid(x.0) <= mid);
        let spacing = if e.len() > 1 { (valid(e[1].0) - valid(e[0].0)).max(3600.0) } else { time::DAY };
        if j == 0 || j == e.len() {
            let i = if j == 0 { 0 } else { j - 1 };
            let gap = (valid(e[i].0) - mid).abs();
            if gap > 1.05 * spacing {
                return Err(format!("no data near {}; the closest record is {}", time::iso(mid), time::iso(e[i].0)));
            }
            return Ok(Pick::One(i));
        }
        let (a, b) = (valid(e[j - 1].0), valid(e[j].0));
        if b - a > 3.05 * spacing && b - a > 3.0 * time::DAY {
            return Err(format!("no data between {} and {}", time::iso(a), time::iso(b)));
        }
        let f = (mid - a) / (b - a);
        Ok(if f < 1e-6 {
            Pick::One(j - 1)
        } else if !linear {
            Pick::One(if f < 0.5 { j - 1 } else { j })
        } else {
            Pick::Between(j - 1, j, f)
        })
    }
}

impl Source {
    fn raw(&self, entry: usize) -> Result<Vec<f32>, String> {
        let (_, f, k) = self.index.entries[entry];
        let name = &self.index.files[f];
        let file = open(name)?;
        let v = file.variable(&self.var).ok_or(format!("{}: no variable '{}' in {name}", self.label, self.var))?;
        let dims = v.dimensions();
        if dims.len() != self.axes.len() {
            return Err(format!("{}: {} changes shape in {name}", self.label, self.var));
        }
        let ext: Vec<Extent> = self
            .axes
            .iter()
            .zip(dims)
            .map(|(a, d)| match a {
                Axis::Time => Extent::from(k..k + 1),
                Axis::Fixed(i) => Extent::from(*i..*i + 1),
                _ => Extent::from(0..d.len()),
            })
            .collect();
        let mut x: Vec<f32> = v.get_values(ext).map_err(|e| format!("{name}: {}: {e}", self.var))?;
        // Missing values, then packing, then units.
        let miss: Vec<f32> = ["_FillValue", "missing_value"].iter().filter_map(|a| number(v.attribute_value(a))).map(|m| m as f32).collect();
        let (s, o) = (number(v.attribute_value("scale_factor")).unwrap_or(1.0), number(v.attribute_value("add_offset")).unwrap_or(0.0));
        let (s, o) = (s * self.scale, o * self.scale + self.offset);
        for x in &mut x {
            *x = if miss.contains(x) || !(x.abs() < 1e14) { f32::NAN } else { (*x as f64 * s + o) as f32 };
        }
        // To [level][lat][lon].
        let order = [Axis::Level, Axis::Lat, Axis::Lon];
        let kept: Vec<Axis> = self.axes.iter().copied().filter(|a| order.contains(a)).collect();
        let sorted: Vec<Axis> = order.iter().copied().filter(|a| kept.contains(a)).collect();
        if kept != sorted {
            let len = |a: &Axis| match a {
                Axis::Level => self.levels,
                Axis::Lat => self.lat.len(),
                _ => self.lon.len(),
            };
            let stride = |ax: &Axis| kept.iter().skip_while(|k| *k != ax).skip(1).map(&len).product::<usize>();
            let s: Vec<usize> = sorted.iter().map(stride).collect();
            let n: Vec<usize> = sorted.iter().map(len).collect();
            let mut y = Vec::with_capacity(x.len());
            let three = n.len() == 3;
            for i in 0..if three { n[0] } else { 1 } {
                for j in 0..n[n.len() - 2] {
                    for k in 0..n[n.len() - 1] {
                        let base = if three { i * s[0] } else { 0 };
                        y.push(x[base + j * s[s.len() - 2] + k * s[s.len() - 1]]);
                    }
                }
            }
            x = y;
        }
        Ok(x)
    }

    fn record(&mut self, entry: usize, target: &Target, weight: Option<&Source>) -> Result<Arc<Vec<f32>>, String> {
        // A variable always has the same weight, so the record alone identifies the result.
        if let Some((_, v)) = self.cache.iter().find(|(k, _)| *k == entry) {
            return Ok(v.clone());
        }
        if self.remap.is_none() {
            self.remap = Some(Remap::new(&self.lat, &self.lon, target));
        }
        let remap = self.remap.as_ref().unwrap();
        let x = self.raw(entry)?;
        let w = match weight {
            Some(w) if !remap.is_copy() && w.lat == self.lat && w.lon == self.lon && Arc::ptr_eq(&w.index, &self.index) => Some(w.raw(entry)?),
            _ => None,
        };
        let n = self.lat.len() * self.lon.len();
        let mut out = Vec::with_capacity(self.levels * target.len());
        for l in 0..self.levels {
            remap.apply(&x[l * n..(l + 1) * n], w.as_deref(), &mut out);
        }
        let out = Arc::new(out);
        if self.cache.len() >= 2 {
            self.cache.remove(0);
        }
        self.cache.push((entry, out.clone()));
        Ok(out)
    }
}

impl Input {
    /// Values for the step `[start, end)`. `weight` (cloud fraction) is used when cells are averaged.
    pub fn load(&mut self, start: f64, end: f64, linear: bool, target: &Target, weight: Option<&Input>) -> Result<Loaded, String> {
        let s = match self {
            Input::Value(x) => return Ok(Loaded::Value(*x)),
            Input::Data(s) => s,
        };
        let weight = match weight {
            Some(Input::Data(w)) => Some(&**w),
            _ => None,
        };
        let pick = s.index.pick(start, end, linear).map_err(|e| format!("{}: {e}", s.label))?;
        let places = target.len();
        let v = match pick {
            Pick::One(i) => s.record(i, target, weight)?,
            Pick::Between(i, j, f) => {
                let (a, b) = (s.record(i, target, weight)?, s.record(j, target, weight)?);
                let f = f as f32;
                // Where one side is missing (cloud properties of a clear sky), use the other.
                Arc::new(a.iter().zip(b.iter()).map(|(a, b)| if a.is_nan() { *b } else if b.is_nan() { *a } else { a + f * (b - a) }).collect())
            }
            Pick::Mean(ix) => {
                let mut sum = vec![0.0f64; s.levels * places];
                let mut n = vec![0u32; s.levels * places];
                for i in ix {
                    for ((s, n), x) in sum.iter_mut().zip(&mut n).zip(s.record(i, target, weight)?.iter()) {
                        if !x.is_nan() {
                            *s += *x as f64;
                            *n += 1;
                        }
                    }
                }
                Arc::new(sum.iter().zip(&n).map(|(s, n)| if *n > 0 { (s / *n as f64) as f32 } else { f32::NAN }).collect())
            }
        };
        Ok(Loaded::Data { v, places })
    }

    pub fn source(&self) -> Option<&Source> {
        match self {
            Input::Data(s) => Some(s),
            _ => None,
        }
    }

    /// `(first, last)` time and the number of files, for reports.
    pub fn describe(&self) -> String {
        match self {
            Input::Value(x) => format!("{x} (constant)"),
            Input::Data(s) => {
                let e = &s.index.entries;
                let when = if e[0].0.is_nan() { "no time axis".into() } else { format!("{} to {}, {} records", time::iso(e[0].0), time::iso(e[e.len() - 1].0), e.len()) };
                format!("{} in {} file(s), {}x{}{}, {when}", s.var, s.index.files.len(), s.lat.len(), s.lon.len(), if s.levels > 1 { format!(", {} levels", s.levels) } else { String::new() })
            }
        }
    }
}

/// The horizontal grid of a source as an output grid, optionally cut to a region.
pub fn native_grid(s: &Source, region: Option<[f64; 4]>) -> Grid {
    let mut lat = s.lat.clone();
    let mut lon: Vec<f64> = s.lon.iter().map(|x| wrap(*x)).collect();
    lat.sort_by(f64::total_cmp);
    lon.sort_by(f64::total_cmp);
    if let Some([a, b, w, e]) = region {
        lat.retain(|x| (a - 1e-9..=b + 1e-9).contains(x));
        lon.retain(|x| (0..2).any(|k| (w - 1e-9..=e + 1e-9).contains(&(x + 360.0 * k as f64))));
    }
    Grid { lat, lon }
}

/// Variables of a file, for the interface: name, dimensions and units.
pub fn inspect(pattern: &str, day: f64) -> Result<(String, Vec<(String, String, String, String)>), String> {
    let p = time::expand(pattern, day);
    let f = glob::glob(&p).map_err(|e| e.to_string())?.flatten().next().ok_or(format!("no file matches {p}"))?;
    let f = f.to_string_lossy().into_owned();
    let file = open(&f)?;
    let v = file
        .variables()
        .map(|v| {
            let d: Vec<String> = v.dimensions().iter().map(|d| format!("{} {}", d.name(), d.len())).collect();
            (v.name(), d.join(" × "), text(v.attribute_value("units")), text(v.attribute_value("long_name")))
        })
        .collect();
    Ok((f, v))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn index(t: &[f64], monthly: bool) -> TimeIndex {
        TimeIndex { entries: t.iter().enumerate().map(|(i, t)| (*t, 0, i)).collect(), files: vec!["a".into()], monthly }
    }

    #[test]
    fn hourly_steps_interpolate_or_hit_the_centre() {
        let h = 3600.0;
        let centred = index(&[0.5 * h, 1.5 * h, 2.5 * h], false);
        assert_eq!(centred.pick(h, 2.0 * h, true).unwrap(), Pick::One(1));
        let on_the_hour = index(&[0.0, h, 2.0 * h], false);
        assert_eq!(on_the_hour.pick(h, 2.0 * h, true).unwrap(), Pick::Between(1, 2, 0.5));
        assert!(on_the_hour.pick(240.0 * h, 241.0 * h, true).is_err());
    }

    #[test]
    fn monthly_data_belong_to_their_month() {
        let d = |s: &str| time::parse_day(s).unwrap();
        // MERRA-2 labels monthly means with the first day of the month.
        let m = index(&[d("2020-06-01"), d("2020-07-01"), d("2020-08-01")], true);
        assert_eq!(m.pick(d("2020-07-01"), d("2020-08-01"), true).unwrap(), Pick::One(1));
        assert_eq!(m.pick(d("2020-07-16"), d("2020-07-17"), true).unwrap(), Pick::One(1));
        assert!(matches!(m.pick(d("2020-07-05"), d("2020-07-06"), true).unwrap(), Pick::Between(0, 1, _)));
    }

    #[test]
    fn units() {
        assert_eq!(conversion(Kind::Pressure, "hPa"), Some((100.0, 0.0)));
        assert_eq!(conversion(Kind::Ozone, "Dobsons"), Some((1.0, 0.0)));
        assert!((conversion(Kind::Ozone, "kg m**-2").unwrap().0 * 0.0064 - 298.9).abs() < 0.1);
        assert_eq!(conversion(Kind::Fraction, "%"), Some((0.01, 0.0)));
        assert_eq!(conversion(Kind::Pressure, "bananas"), None);
        assert_eq!(parse_name("tau[cloud_type=3]").unwrap(), ("tau".into(), vec![("cloud_type".into(), 3)]));
    }
}
