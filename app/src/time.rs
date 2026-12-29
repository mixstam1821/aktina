//! Dates, netCDF time axes and file-name patterns. Everything is UTC, in Unix seconds.

use aktina::solar::days_from_civil;

pub const DAY: f64 = 86400.0;

/// (year, month, day) of a Unix time.
pub fn civil(unix: f64) -> (i64, u32, u32) {
    let z = (unix / DAY).floor() as i64 + 719468;
    let era = z.div_euclid(146097);
    let doe = z.rem_euclid(146097);
    let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    (yoe + era * 400 + i64::from(m <= 2), m as u32, (doy - (153 * mp + 2) / 5 + 1) as u32)
}

pub fn unix(y: i64, m: u32, d: u32) -> f64 {
    days_from_civil(y, m, d) as f64 * DAY
}

pub fn month_start(t: f64) -> f64 {
    let (y, m, _) = civil(t);
    unix(y, m, 1)
}

pub fn next_month(t: f64) -> f64 {
    let (y, m, _) = civil(t);
    if m == 12 { unix(y + 1, 1, 1) } else { unix(y, m + 1, 1) }
}

pub fn iso(t: f64) -> String {
    let (y, m, d) = civil(t);
    let s = (t.rem_euclid(DAY)).round() as u32;
    format!("{y:04}-{m:02}-{d:02}T{:02}:{:02}", s / 3600, s % 3600 / 60)
}

/// `2020-07-01`
pub fn parse_day(s: &str) -> Result<f64, String> {
    let bad = || format!("'{s}' is not a date (expected 2020-07-01)");
    let p: Vec<i64> = s.trim().split('-').map(|x| x.parse().map_err(|_| bad())).collect::<Result<_, _>>()?;
    let [y, m, d] = p[..] else { return Err(bad()) };
    if !(1..=12).contains(&m) || d < 1 || !(1600..=3000).contains(&y) {
        return Err(bad());
    }
    let t = unix(y, m as u32, d as u32);
    if civil(t) != (y, m as u32, d as u32) {
        return Err(bad());
    }
    Ok(t)
}

/// Convert a netCDF time coordinate (`hours since 1980-01-01 00:30:00`) to Unix seconds.
pub fn decode(values: &[f64], units: &str, calendar: &str) -> Result<Vec<f64>, String> {
    if !matches!(calendar, "" | "standard" | "gregorian" | "proleptic_gregorian") {
        return Err(format!("calendar '{calendar}' is not supported"));
    }
    let bad = || format!("cannot read time units '{units}'");
    let (unit, since) = units.split_once(" since ").ok_or_else(bad)?;
    let scale = match unit.trim().to_lowercase().as_str() {
        "seconds" | "second" | "s" | "sec" => 1.0,
        "minutes" | "minute" | "min" => 60.0,
        "hours" | "hour" | "h" | "hr" => 3600.0,
        "days" | "day" | "d" => DAY,
        _ => return Err(bad()),
    };
    let since = since.trim().trim_end_matches("UTC").trim_end_matches('Z').trim();
    let (date, clock) = since.split_once(['T', ' ']).unwrap_or((since, ""));
    let mut p = date.split('-').map(|x| x.parse::<i64>());
    let (Some(Ok(y)), Some(Ok(m)), Some(Ok(d))) = (p.next(), p.next(), p.next()) else { return Err(bad()) };
    if !(1..=12).contains(&m) || !(1..=31).contains(&d) {
        return Err(bad());
    }
    let clock = clock.trim().split(['+', ' ']).next().unwrap_or("");
    let mut sec = 0.0;
    for (x, f) in clock.split(':').filter(|x| !x.is_empty()).zip([3600.0, 60.0, 1.0]) {
        sec += x.parse::<f64>().map_err(|_| bad())? * f;
    }
    let base = unix(y, m as u32, d as u32) + sec;
    Ok(values.iter().map(|v| base + v * scale).collect())
}

/// Fill the date tokens of a file pattern.
pub fn expand(pattern: &str, t: f64) -> String {
    let (y, m, d) = civil(t);
    let doy = (t / DAY).floor() as i64 - days_from_civil(y, 1, 1) + 1;
    pattern
        .replace("{yyyy}", &format!("{y:04}"))
        .replace("{yy}", &format!("{:02}", y.rem_euclid(100)))
        .replace("{mm}", &format!("{m:02}"))
        .replace("{dd}", &format!("{d:02}"))
        .replace("{doy}", &format!("{doy:03}"))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn dates() {
        for s in ["1970-01-01", "2000-02-29", "1999-12-31", "2026-12-25", "1900-03-01"] {
            assert_eq!(&iso(parse_day(s).unwrap())[..10], s);
        }
        assert!(parse_day("2021-02-29").is_err());
        assert_eq!(expand("a{yyyy}{mm}{dd}.{doy}*", parse_day("2020-12-31").unwrap()), "a20201231.366*");
        assert_eq!(next_month(parse_day("2020-12-05").unwrap()), parse_day("2021-01-01").unwrap());
    }
    #[test]
    fn time_axes() {
        let t = decode(&[0.0, 60.0], "minutes since 2020-07-01 00:30:00", "standard").unwrap();
        assert_eq!(iso(t[1]), "2020-07-01T01:30");
        assert_eq!(iso(decode(&[1.5], "days since 1900-01-01", "").unwrap()[0]), "1900-01-02T12:00");
        assert!(decode(&[1.0], "days since 2000-01-01", "noleap").is_err());
    }
}
