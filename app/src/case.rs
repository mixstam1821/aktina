//! A quick case: one place, values typed in by hand, one or many times.

use crate::config::{options, Physics, Step};
use crate::output::{variable, Header, Writer, VARIABLES};
use crate::regrid::{wrap, Target};
use crate::{driver, time};
use aktina::*;
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CaseCloud {
    pub fraction: f64,
    pub optical_depth: f64,
    /// µm
    pub radius: f64,
    pub ice: bool,
    /// hPa
    pub top: f64,
    pub base: f64,
    #[serde(default)]
    pub inhomogeneity: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Case {
    pub lat: f64,
    pub lon: f64,
    pub start: String,
    pub end: String,
    pub step: Step,
    /// UTC hours, empty for all.
    pub hours: Vec<u32>,
    /// hPa
    pub pressure: f64,
    /// °C; `null` keeps the standard atmosphere.
    pub temperature: Option<f64>,
    /// kg m-2
    pub water_vapour: Option<f64>,
    /// Dobson units
    pub ozone: Option<f64>,
    /// Temperature of the surface itself, °C; `null` uses the air temperature.
    pub skin_temperature: Option<f64>,
    pub emissivity: f64,
    pub aod: f64,
    pub ssa: f64,
    pub asymmetry: f64,
    pub angstrom: f64,
    /// Share of desert dust in `aod`, 0-1, for longwave radiation. The rest is treated as sulfate.
    pub dust: f64,
    pub clouds: Vec<CaseCloud>,
    /// Used when `ocean` is false.
    pub albedo_vis: f64,
    pub albedo_nir: f64,
    pub ocean: bool,
    pub physics: Physics,
}

impl Default for Case {
    fn default() -> Self {
        Self {
            lat: 40.63,
            lon: 22.95,
            start: "2020-07-15".into(),
            end: "2020-07-15".into(),
            step: Step::Hour,
            hours: vec![],
            pressure: 1010.0,
            temperature: None,
            water_vapour: Some(25.0),
            ozone: Some(320.0),
            skin_temperature: None,
            emissivity: 0.98,
            aod: 0.2,
            ssa: 0.94,
            asymmetry: 0.7,
            angstrom: 1.4,
            dust: 0.0,
            clouds: vec![],
            albedo_vis: 0.08,
            albedo_nir: 0.28,
            ocean: false,
            physics: Physics { aerosol_effect: true, ..Default::default() },
        }
    }
}

pub type Row = (f64, f64, Output);

impl Case {
    pub fn load(path: &str) -> Result<Self, String> {
        let s = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
        serde_json::from_str(&s).map_err(|e| format!("{path}: {e}"))
    }

    pub fn to_json(&self) -> String {
        serde_json::to_string_pretty(self).expect("case is serialisable") + "\n"
    }

    pub fn run(&self) -> Result<Vec<Row>, String> {
        let period = crate::config::Period { start: self.start.clone(), end: self.end.clone(), step: self.step, hours: self.hours.clone() };
        if time::parse_day(&self.end)? < time::parse_day(&self.start)? {
            return Err("the period ends before it starts".into());
        }
        if !self.hours.is_empty() && matches!(self.step, Step::Day | Step::Month) {
            return Err("hours can only be chosen for hourly and 3-hourly steps".into());
        }
        let steps = driver::steps(&crate::config::Config { period, ..Default::default() })?;
        let model = Model::new(Options { longwave: true, ..options(&self.physics)? })?;
        let spans = steps.iter().map(|s| SolarInterval::new(s.0, s.1)).collect::<Result<Vec<_>, _>>()?;
        let column = |i: usize| -> Result<(Column, usize), String> {
            let (a, b) = steps[i];
            let mut atmosphere = Atmosphere::standard(self.lat, solar::day_of_year(0.5 * (a + b)), self.pressure * 100.0)?;
            if let Some(t) = self.temperature {
                atmosphere.set_surface_temperature(t + 273.15)?;
            }
            if let Some(w) = self.water_vapour {
                atmosphere.set_water_path(w)?;
            }
            if let Some(o) = self.ozone {
                atmosphere.set_ozone_column(o)?;
            }
            let p = &self.physics;
            (atmosphere.co2, atmosphere.ch4, atmosphere.n2o) = (p.co2_ppm * 1e-6, p.ch4_ppm * 1e-6, p.n2o_ppm * 1e-6);
            let aerosol = if self.aod == 0.0 {
                AerosolInput::None
            } else {
                AerosolInput::Column { optics: Aerosol::single(0.55, self.aod, self.ssa, self.asymmetry, self.angstrom), profile: AerosolProfile::ScaleHeight(2000.0), types: AerosolTypes { dust: self.aod * self.dust, sulfate: self.aod * (1.0 - self.dust), ..Default::default() } }
            };
            let clouds = self
                .clouds
                .iter()
                .map(|c| Cloud {
                    fraction: c.fraction,
                    optical_depth: c.optical_depth,
                    effective_radius: c.radius,
                    phase: if c.ice { Phase::Ice } else { Phase::Liquid },
                    top_pressure: c.top * 100.0,
                    base_pressure: c.base * 100.0,
                    inhomogeneity: c.inhomogeneity,
                })
                .collect();
            let (v, n) = (self.albedo_vis, self.albedo_nir);
            Ok((
                Column {
                    lat: self.lat,
                    lon: self.lon,
                    atmosphere,
                    aerosol,
                    clouds: Clouds::Types(clouds),
                    surface: Surface::VisNir { vis_direct: v, vis_diffuse: v, nir_direct: n, nir_diffuse: n },
                    ocean_fraction: f64::from(u8::from(self.ocean)),
                    thermal: Thermal { skin_temperature: self.skin_temperature.map(|t| t + 273.15), emissivity: self.emissivity },
                },
                i,
            ))
        };
        let out = model.run_many(steps.len(), &spans, column);
        steps.iter().zip(out).map(|(s, o)| Ok((s.0, s.1, o?))).collect()
    }

    fn names(&self) -> Vec<String> {
        VARIABLES.iter().filter(|v| !v.needs_aerosol_free || self.physics.aerosol_effect).map(|v| v.name.to_string()).collect()
    }

    pub fn csv(&self, rows: &[Row]) -> String {
        let names = self.names();
        let mut s = format!("start,end,{}\n", names.join(","));
        for (a, b, o) in rows {
            let v: Vec<String> = names.iter().map(|n| format!("{:.3}", (variable(n).unwrap().get)(o))).collect();
            s += &format!("{},{},{}\n", time::iso(*a), time::iso(*b), v.join(","));
        }
        s
    }

    /// Write `.nc` or `.csv`, by extension.
    pub fn save(&self, rows: &[Row], path: &str) -> Result<(), String> {
        if !path.ends_with(".nc") {
            return std::fs::write(path, self.csv(rows)).map_err(|e| format!("{path}: {e}"));
        }
        let target = Target::Points { names: vec!["case".into()], lat: vec![self.lat], lon: vec![wrap(self.lon)] };
        let names = self.names();
        let json = self.to_json();
        let mut w = Writer::create(path, &target, &names, &Header { title: "aktina quick case", config: &json, cell_methods: "time: mean", compression: 0 })?;
        for (a, b, o) in rows {
            let d: Vec<Vec<f32>> = names.iter().map(|n| vec![(variable(n).unwrap().get)(o) as f32]).collect();
            w.write(*a, *b, &d)?;
        }
        Ok(())
    }
}
