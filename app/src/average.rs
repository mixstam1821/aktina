//! Daily, monthly and yearly means of output files.

use crate::time;
use std::collections::HashSet;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum To {
    Day,
    Month,
    Year,
}

impl To {
    pub fn parse(s: &str) -> Result<Self, String> {
        Ok(match s {
            "day" | "daily" => To::Day,
            "month" | "monthly" => To::Month,
            "year" | "yearly" => To::Year,
            _ => return Err(format!("'{s}' must be day, month or year")),
        })
    }
    pub fn name(self) -> &'static str {
        ["day", "month", "year"][self as usize]
    }
    /// The calendar interval (UTC) that contains a time.
    fn bounds(self, t: f64) -> (f64, f64) {
        match self {
            To::Day => { let d = (t / time::DAY).floor() * time::DAY; (d, d + time::DAY) }
            To::Month => (time::month_start(t), time::next_month(t)),
            To::Year => { let y = time::civil(t).0; (time::unix(y, 1, 1), time::unix(y + 1, 1, 1)) }
        }
    }
}

/// What [`average`] did.
#[derive(Debug, Default, PartialEq)]
pub struct Report {
    /// Records written.
    pub written: usize,
    /// Start of every day, month or year left out because steps are missing.
    pub incomplete: Vec<String>,
}

struct Step {
    file: usize,
    record: usize,
    start: f64,
    end: f64,
}

/// Average aktina output files over days, months or years (UTC), weighted with the length of each step.
///
/// Give all files of the period, in any order. A day, month or year that is not fully covered is left out, because the
/// mean of a few hours is not a daily mean; `partial` keeps it. A flux that is missing in one step is missing in the
/// mean; cloud and aerosol properties are averaged over the steps that have them.
pub fn average(inputs: &[String], output: &str, to: To, partial: bool) -> Result<Report, String> {
    let first = inputs.first().ok_or("no input files")?;
    if inputs.iter().any(|p| std::fs::canonicalize(p).ok().is_some_and(|a| Some(a) == std::fs::canonicalize(output).ok())) {
        return Err(format!("{output} is also an input"));
    }
    let files = inputs.iter().map(|p| netcdf::open(p).map_err(|e| format!("{p}: {e}"))).collect::<Result<Vec<_>, _>>()?;
    let mut steps = vec![];
    for (f, (file, path)) in files.iter().zip(inputs).enumerate() {
        let b = file.variable("time_bnds").ok_or(format!("{path} has no time_bnds: is it an output of aktina?"))?;
        let b = b.get_values::<f64, _>(..).map_err(|e| format!("{path}: {e}"))?;
        steps.extend(b.chunks_exact(2).enumerate().map(|(record, b)| Step { file: f, record, start: b[0], end: b[1] }));
    }
    if steps.is_empty() {
        return Err("the input files have no time steps".into());
    }
    steps.sort_by(|a, b| a.start.total_cmp(&b.start));
    if let Some(w) = steps.windows(2).find(|w| w[1].start < w[0].end - 1.0) {
        return Err(format!("the step at {} is there twice", time::iso(w[1].start)));
    }
    if let Some(s) = steps.iter().find(|s| to.bounds(s.start).1 < s.end - 1.0) {
        return Err(format!("the step at {} is longer than a {}", time::iso(s.start), to.name()));
    }

    // Variables to average, in the order of the first file.
    let err = |e: netcdf::Error| format!("{output}: {e}");
    let source = &files[0];
    let timed = |v: &netcdf::Variable| v.dimensions().first().is_some_and(|d| d.name() == "time");
    let names: Vec<String> = source.variables().filter(|v| timed(v) && !v.name().starts_with("time")).map(|v| v.name()).collect();
    let shape: Vec<usize> = match names.first().and_then(|n| source.variable(n)) {
        Some(v) => v.dimensions()[1..].iter().map(|d| d.len()).collect(),
        None => return Err(format!("{first} has nothing to average")),
    };
    let size: usize = shape.iter().product();
    for (f, p) in files.iter().zip(inputs) {
        for n in &names {
            let v = f.variable(n).ok_or(format!("{p} has no variable {n}, but {first} has"))?;
            if v.dimensions()[1..].iter().map(|d| d.len()).ne(shape.iter().copied()) {
                return Err(format!("{p} and {first} have different grids"));
            }
        }
    }

    // Copy the structure.
    let part = format!("{output}.part");
    let mut out = netcdf::create(&part).map_err(err)?;
    for d in source.dimensions() {
        if d.name() == "time" { out.add_unlimited_dimension("time") } else { out.add_dimension(&d.name(), d.len()) }.map_err(err)?;
    }
    for v in source.variables() {
        let name = v.name();
        let dims: Vec<String> = v.dimensions().iter().map(|d| d.name()).collect();
        let dims: Vec<&str> = dims.iter().map(String::as_str).collect();
        let text = name == "station_name";
        let mut w = if text {
            out.add_string_variable(&name, &dims)
        } else if names.contains(&name) {
            out.add_variable::<f32>(&name, &dims)
        } else {
            out.add_variable::<f64>(&name, &dims)
        }
        .map_err(err)?;
        if names.contains(&name) {
            w.set_fill_value(f32::NAN).map_err(err)?;
            let chunk: Vec<usize> = std::iter::once(1).chain(shape.iter().copied()).collect();
            w.set_chunking(&chunk).map_err(err)?;
            w.set_compression(4, true).map_err(err)?;
        }
        for a in v.attributes().filter(|a| a.name() != "_FillValue") {
            w.put_attribute(a.name(), a.value().map_err(err)?).map_err(err)?;
        }
        if text {
            for i in 0..v.len() {
                w.put_string(&v.get_string(i).map_err(err)?, i).map_err(err)?;
            }
        } else if !timed(&v) {
            w.put_values(&v.get_values::<f64, _>(..).map_err(err)?, ..).map_err(err)?;
        }
    }
    for a in source.attributes() {
        out.add_attribute(a.name(), a.value().map_err(err)?).map_err(err)?;
    }
    out.add_attribute("averaged", format!("means per {} of {} steps from {} file(s), by aktina {}", to.name(), steps.len(), files.len(), env!("CARGO_PKG_VERSION"))).map_err(err)?;

    let needs_all: HashSet<&str> = names.iter().map(String::as_str).filter(|n| crate::output::variable(n).is_none_or(|v| v.units == "W m-2" || v.name == "daylight")).collect();
    let mut report = Report::default();
    let (mut sum, mut weight) = (vec![0.0f64; size], vec![0.0f64; size]);
    let mut buffer = vec![0.0f32; size];
    let mut i = 0;
    while i < steps.len() {
        let (a, b) = to.bounds(steps[i].start);
        let n = steps[i..].iter().take_while(|s| s.start < b).count();
        let group = &steps[i..i + n];
        i += n;
        let covered: f64 = group.iter().map(|s| s.end - s.start).sum();
        let whole = (covered - (b - a)).abs() < 1.0;
        if !whole {
            let day = time::iso(a);
            report.incomplete.push(day[..match to { To::Day => 10, To::Month => 7, To::Year => 4 }].into());
            if !partial {
                continue;
            }
        }
        let k = report.written;
        let (start, end) = if whole { (a, b) } else { (group[0].start, group[n - 1].end) };
        out.variable_mut("time").unwrap().put_value(0.5 * (start + end), k).map_err(err)?;
        out.variable_mut("time_bnds").unwrap().put_values(&[start, end], (k, ..2)).map_err(err)?;
        for name in &names {
            sum.fill(0.0);
            weight.fill(0.0);
            for s in group {
                let v = files[s.file].variable(name).unwrap();
                match shape[..] {
                    [y, x] => v.get_values_into(&mut buffer, (s.record, ..y, ..x)),
                    [x] => v.get_values_into(&mut buffer, (s.record, ..x)),
                    _ => return Err(format!("{name} has an unexpected shape")),
                }
                .map_err(|e| format!("{}: {e}", inputs[s.file]))?;
                let w = s.end - s.start;
                for ((t, u), x) in sum.iter_mut().zip(&mut weight).zip(&buffer) {
                    if !x.is_nan() {
                        *t += w * *x as f64;
                        *u += w;
                    }
                }
            }
            let all = needs_all.contains(name.as_str());
            for ((o, t), u) in buffer.iter_mut().zip(&sum).zip(&weight) {
                *o = if *u == 0.0 || all && *u < covered - 1.0 { f32::NAN } else { (t / u) as f32 };
            }
            let mut v = out.variable_mut(name).unwrap();
            match shape[..] {
                [y, x] => v.put_values(&buffer, (k, ..y, ..x)),
                _ => v.put_values(&buffer, (k, ..size)),
            }
            .map_err(err)?;
        }
        report.written += 1;
    }
    out.close().map_err(err)?;
    if report.written == 0 {
        let _ = std::fs::remove_file(&part);
        return Err(format!("no {} is complete (for example {}). Add --partial to average the steps there are", to.name(), report.incomplete[0]));
    }
    std::fs::rename(&part, output).map_err(|e| format!("{output}: {e}"))?;
    Ok(report)
}

/// `aktina average day|month|year INPUT.nc... [--out OUTPUT.nc] [--partial]`
pub fn command(args: &[String]) -> Result<String, String> {
    let usage = "usage: aktina average day|month|year INPUT.nc... [--out OUTPUT.nc] [--partial]";
    let to = To::parse(args.first().ok_or(usage)?)?;
    let (mut inputs, mut out, mut partial) = (vec![], None, false);
    let mut rest = args[1..].iter();
    while let Some(a) = rest.next() {
        match a.as_str() {
            "--out" | "-o" => out = Some(rest.next().ok_or(usage)?.clone()),
            "--partial" => partial = true,
            x if x.starts_with('-') => return Err(format!("unknown option {x}\n{usage}")),
            _ => inputs.push(a.clone()),
        }
    }
    let first = inputs.first().ok_or(usage)?;
    let out = out.unwrap_or_else(|| format!("{}_{}.nc", first.trim_end_matches(".nc"), to.name()));
    let r = average(&inputs, &out, to, partial)?;
    let mut s = format!("wrote {out}: {} {}(s)", r.written, to.name());
    if !r.incomplete.is_empty() {
        s += &format!("\n{} incomplete {}(s) {}: {}{}", r.incomplete.len(), to.name(), if partial { "averaged over the steps there are" } else { "left out" }, r.incomplete[..r.incomplete.len().min(5)].join(", "), if r.incomplete.len() > 5 { ", ..." } else { "" });
    }
    Ok(s)
}
