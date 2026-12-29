//! The JSON configuration. Every run is fully described by one of these files.

use serde::{Deserialize, Serialize};

/// Where a quantity comes from.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum Field {
    /// The same value everywhere.
    Value(f64),
    /// A netCDF variable. `NAME[dim=3]` picks one index of an extra dimension.
    Variable(String),
    /// A variable with its own file or a conversion `x * scale + offset`.
    Detailed(Detailed),
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Detailed {
    pub var: String,
    /// File pattern, when it differs from the path of the section.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub path: Option<String>,
    #[serde(default = "one", skip_serializing_if = "is_one")]
    pub scale: f64,
    #[serde(default, skip_serializing_if = "is_zero")]
    pub offset: f64,
}

fn one() -> f64 { 1.0 }
fn is_one(x: &f64) -> bool { *x == 1.0 }
fn is_zero(x: &f64) -> bool { *x == 0.0 }
fn is_true(x: &bool) -> bool {
    *x
}
fn two() -> usize {
    2
}
fn four() -> usize {
    4
}
fn is_four(x: &usize) -> bool {
    *x == 4
}
fn ecckd() -> String {
    "ecckd".into()
}
fn is_ecckd(x: &str) -> bool {
    x == "ecckd"
}
fn is_two(x: &usize) -> bool {
    *x == 2
}
fn yes() -> bool {
    true
}
fn is_false(x: &bool) -> bool { !*x }

pub type Opt = Option<Field>;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "lowercase")]
pub enum Step {
    #[default]
    Hour,
    #[serde(rename = "3hour")]
    ThreeHour,
    Day,
    Month,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Period {
    /// First and last day, both included: `2020-07-01`.
    pub start: String,
    pub end: String,
    #[serde(default)]
    pub step: Step,
    /// UTC hours to compute, 0-23. Empty means all. Only for hourly and 3-hourly steps.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub hours: Vec<u32>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Point {
    pub name: String,
    pub lat: f64,
    pub lon: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
#[serde(deny_unknown_fields)]
pub struct Domain {
    /// `[south, north, west, east]` in degrees. Omit for the whole input grid.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub region: Option<[f64; 4]>,
    /// `[dlat, dlon]` in degrees. Omit to keep the grid of the first input that has one.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub resolution: Option<[f64; 2]>,
    /// Stations. When given, only these places are computed.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub points: Vec<Point>,
}

macro_rules! section {
    ($(#[$m:meta])* $name:ident { $($(#[$fm:meta])* $f:ident),* $(,)? } $($extra:tt)*) => {
        $(#[$m])*
        #[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
        #[serde(deny_unknown_fields)]
        pub struct $name {
            /// File pattern: `{yyyy}`, `{mm}`, `{dd}`, `{doy}` and `*` are expanded.
            #[serde(default, skip_serializing_if = "String::is_empty")]
            pub path: String,
            $($(#[$fm])* #[serde(default, skip_serializing_if = "Option::is_none")] pub $f: Opt,)*
            $($extra)*
        }
        impl $name {
            pub const FIELDS: &'static [&'static str] = &[$(stringify!($f)),*];
            pub fn get(&self, n: &str) -> &Opt { match n { $(stringify!($f) => &self.$f,)* _ => &None } }
            pub fn set(&mut self, n: &str, v: Opt) { match n { $(stringify!($f) => self.$f = v,)* _ => {} } }
        }
    };
}

/// Temperature and specific humidity at one pressure, for example 850 hPa.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Level {
    /// Pa
    pub pressure: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub temperature: Opt,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub humidity: Opt,
}

section! {
    /// Atmospheric state. With `temperature` and `specific_humidity` full profiles are used; without
    /// them a standard atmosphere is scaled to the column amounts.
    Meteorology {
        surface_pressure, temperature_2m, water_vapour, ozone,
        temperature, specific_humidity, ozone_mmr,
        /// Vertical grid of the profiles, one of: thickness of each layer, pressure at the interfaces, or
        /// nothing for data on pressure levels.
        layer_thickness, interface_pressure,
        /// For longwave. Without it the air temperature at the ground is used.
        skin_temperature,
        /// Specific humidity near the ground, to shape the standard profile.
        humidity_2m,
    }
    /// Known values at a few pressures, to shape the standard profile when there are no full profiles.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub levels: Vec<Level>,
}
section! {
    /// Clouds as vertical profiles.
    CloudFields { fraction, liquid, ice, liquid_radius, ice_radius, inhomogeneity }
}
section! {
    /// Either column properties at 0.55 µm, or the 15 MERRA-2 species.
    AerosolFields {
        aod, scattering_aod, ssa, asymmetry, angstrom, scale_height,
        /// Parts of `aod` by type, for longwave radiation.
        dust_aod, sea_salt_aod, sulfate_aod, organic_carbon_aod, black_carbon_aod,
        /// kg m-2; gives the size of the dust.
        dust_mass,
    }
}
section! {
    SurfaceFields { albedo, vis_direct, vis_diffuse, nir_direct, nir_diffuse, ocean_fraction, emissivity }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CloudType {
    pub name: String,
    pub fraction: Field,
    pub optical_depth: Field,
    /// µm
    pub radius: Field,
    #[serde(default, skip_serializing_if = "is_false")]
    pub ice: bool,
    /// Pa
    pub top_pressure: Field,
    pub base_pressure: Field,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub inhomogeneity: Opt,
    /// Used for thermal radiation in the dark, when the file has no optical depth there.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub night_optical_depth: Opt,
}

impl CloudType {
    pub fn low() -> Self { Self::new("low", 10.0, false, 80_000.0, 90_000.0) }
    pub fn mid() -> Self { Self::new("middle", 10.0, false, 54_000.0, 62_000.0) }
    pub fn high() -> Self { Self::new("high", 30.0, true, 25_000.0, 35_000.0) }
    fn new(name: &str, radius: f64, ice: bool, top: f64, base: f64) -> Self {
        Self {
            name: name.into(),
            fraction: Field::Value(0.0),
            optical_depth: Field::Value(0.0),
            radius: Field::Value(radius),
            ice,
            top_pressure: Field::Value(top),
            base_pressure: Field::Value(base),
            inhomogeneity: None,
            night_optical_depth: None,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
#[serde(tag = "kind", rename_all = "lowercase")]
pub enum Clouds {
    #[default]
    None,
    /// A few cloud types with column optical depths (satellites, low/middle/high covers).
    Types {
        #[serde(default)]
        path: String,
        types: Vec<CloudType>,
        /// Set when optical depths are averages over the whole grid box instead of the cloudy part.
        #[serde(default, skip_serializing_if = "is_false")]
        optical_depth_is_grid_mean: bool,
    },
    /// Cloud fraction and water on the layers of the meteorology (reanalyses, models).
    Profile(CloudFields),
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
#[serde(tag = "kind", rename_all = "lowercase")]
pub enum AerosolConfig {
    #[default]
    None,
    Column(AerosolFields),
    /// Mixing ratios DU001 ... OCPHOBIC on the layers of the meteorology.
    Merra2 { path: String },
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Physics {
    /// For cloud types: `exclusive`, `random` or `maximum`.
    pub overlap: String,
    /// For cloud profiles, m. `null` uses the latitude dependence of Shonk et al. (2010).
    pub decorrelation_length: Option<f64>,
    /// For cloud profiles without an inhomogeneity field.
    pub cloud_inhomogeneity: f64,
    /// Droplets per cm³ over land and ocean, used when no liquid radius is given.
    pub droplet_number: [f64; 2],
    pub solar_constant: f64,
    /// Solar angles per step; `null` chooses 2 (up to 3 h) or 5.
    pub solar_angles: Option<usize>,
    pub earth_curvature: bool,
    /// False gives a sun that is overhead at Greenwich at 12:00 UTC every day, only to compare with models that do so.
    #[serde(default = "yes", skip_serializing_if = "is_true")]
    pub equation_of_time: bool,
    /// Also compute every column without aerosol.
    pub aerosol_effect: bool,
    /// Parts per million by volume (dry air).
    pub co2_ppm: f64,
    pub ch4_ppm: f64,
    pub n2o_ppm: f64,
    /// `linear` or `nearest`, for inputs that are coarser in time than the step.
    pub time_interpolation: String,
    /// Angles for thermal radiation, 1-4.
    #[serde(default = "two", skip_serializing_if = "is_two")]
    pub thermal_angles: usize,
    /// Streams of the solar solver, 4 or 2.
    #[serde(default = "four", skip_serializing_if = "is_four")]
    pub streams: usize,
    /// Gas tables: `ecckd` or `rrtmgp`.
    #[serde(default = "ecckd", skip_serializing_if = "is_ecckd")]
    pub gas_tables: String,
}

impl Default for Physics {
    fn default() -> Self {
        Self {
            overlap: "exclusive".into(),
            decorrelation_length: None,
            cloud_inhomogeneity: 0.75,
            droplet_number: [300.0, 100.0],
            solar_constant: 1361.0,
            solar_angles: None,
            earth_curvature: true,
            equation_of_time: true,
            aerosol_effect: false,
            co2_ppm: 420.0,
            ch4_ppm: 1.92,
            n2o_ppm: 0.336,
            time_interpolation: "linear".into(),
            thermal_angles: 2,
            streams: 4,
            gas_tables: ecckd(),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "lowercase")]
pub enum Frequency {
    /// One record per computed step.
    #[default]
    Step,
    Day,
    Month,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct OutputConfig {
    /// `{yyyy}`, `{mm}` and `{dd}` split the output into several files.
    pub path: String,
    /// Mean over the computed steps of each day or month, instead of every step.
    pub frequency: Frequency,
    pub variables: Vec<String>,
    /// Deflate level, 0-9.
    pub compression: i32,
    pub overwrite: bool,
}

pub const DEFAULT_VARIABLES: [&str; 15] = [
    "ssr", "ssr_direct", "ssr_net", "toa_down", "toa_up", "toa_net", "ssr_clear", "toa_up_clear", "lw_down", "lw_up", "olr", "lw_down_clear", "olr_clear",
    "net_surface", "net_toa",
];

impl Default for OutputConfig {
    fn default() -> Self {
        Self {
            path: "aktina_{yyyy}{mm}.nc".into(),
            frequency: Frequency::Step,
            variables: DEFAULT_VARIABLES.map(String::from).to_vec(),
            compression: 4,
            overwrite: false,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Config {
    #[serde(default)]
    pub name: String,
    pub period: Period,
    #[serde(default)]
    pub domain: Domain,
    #[serde(default)]
    pub meteorology: Meteorology,
    #[serde(default)]
    pub clouds: Clouds,
    #[serde(default)]
    pub aerosol: AerosolConfig,
    #[serde(default)]
    pub surface: SurfaceFields,
    #[serde(default)]
    pub physics: Physics,
    #[serde(default)]
    pub output: OutputConfig,
    /// 0 uses every core.
    #[serde(default)]
    pub threads: usize,
}

impl Default for Config {
    fn default() -> Self {
        Self {
            name: "my-run".into(),
            period: Period { start: "2020-07-01".into(), end: "2020-07-31".into(), step: Step::Hour, hours: vec![] },
            domain: Domain::default(),
            meteorology: Meteorology::default(),
            clouds: Clouds::default(),
            aerosol: AerosolConfig::default(),
            surface: SurfaceFields { albedo: Some(Field::Value(0.2)), ..Default::default() },
            physics: Physics::default(),
            output: OutputConfig::default(),
            threads: 0,
        }
    }
}

impl Config {
    pub fn load(path: &str) -> Result<Self, String> {
        let s = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
        serde_json::from_str(&s).map_err(|e| format!("{path}: {e}"))
    }

    pub fn to_json(&self) -> String {
        serde_json::to_string_pretty(self).expect("configuration is serialisable") + "\n"
    }

    pub fn save(&self, path: &str) -> Result<(), String> {
        std::fs::write(path, self.to_json()).map_err(|e| format!("{path}: {e}"))
    }

    /// Everything that can be checked without opening data files.
    pub fn validate(&self) -> Result<(), String> {
        let (a, b) = (crate::time::parse_day(&self.period.start)?, crate::time::parse_day(&self.period.end)?);
        if b < a {
            return Err("the period ends before it starts".into());
        }
        if !self.period.hours.is_empty() {
            if matches!(self.period.step, Step::Day | Step::Month) {
                return Err("hours can only be chosen for hourly and 3-hourly steps".into());
            }
            if self.period.hours.iter().any(|h| *h > 23) {
                return Err("hours must be 0-23".into());
            }
        }
        if let Some([s, n, w, e]) = self.domain.region {
            if !(-90.0 <= s && s < n && n <= 90.0 && w < e && w >= -180.0 && e <= 360.0) {
                return Err("region must be [south, north, west, east] with south < north and west < east".into());
            }
        }
        if let Some([a, b]) = self.domain.resolution {
            if !(a > 0.0 && b > 0.0 && a <= 45.0 && b <= 90.0) {
                return Err("resolution must be positive degrees".into());
            }
        }
        for p in &self.domain.points {
            if !(-90.0..=90.0).contains(&p.lat) || !(-180.0..=360.0).contains(&p.lon) {
                return Err(format!("point {}: {}, {} is not on Earth", p.name, p.lat, p.lon));
            }
        }
        let m = &self.meteorology;
        if m.temperature.is_some() != m.specific_humidity.is_some() {
            return Err("meteorology: full profiles need both temperature and specific_humidity".into());
        }
        let profiles = m.temperature.is_some();
        if matches!(self.clouds, Clouds::Profile(_)) && !profiles {
            return Err("cloud profiles need meteorology profiles on the same layers".into());
        }
        if matches!(self.aerosol, AerosolConfig::Merra2 { .. }) && !profiles {
            return Err("MERRA-2 aerosol species need meteorology profiles on the same layers".into());
        }
        if let Clouds::Profile(c) = &self.clouds {
            if c.fraction.is_none() || c.liquid.is_none() && c.ice.is_none() {
                return Err("cloud profiles need fraction and liquid or ice".into());
            }
        }
        if let Clouds::Types { types, .. } = &self.clouds {
            if types.is_empty() {
                return Err("list at least one cloud type, or set clouds to none".into());
            }
        }
        if let AerosolConfig::Column(c) = &self.aerosol {
            if c.aod.is_none() {
                return Err("aerosol: aod is missing".into());
            }
            if c.ssa.is_some() && c.scattering_aod.is_some() {
                return Err("aerosol: give ssa or scattering_aod, not both".into());
            }
        }
        if !m.levels.is_empty() && profiles {
            return Err("meteorology: levels are only for runs without full profiles".into());
        }
        if m.levels.iter().any(|l| !(l.pressure > 10_000.0 && l.pressure < 105_000.0)) {
            return Err("meteorology: levels need a pressure in Pa, above 10000".into());
        }
        let s = &self.surface;
        let four = [&s.vis_direct, &s.vis_diffuse, &s.nir_direct, &s.nir_diffuse];
        let vn = four.iter().any(|f| f.is_some());
        if s.albedo.is_some() && vn || self.shortwave() && s.albedo.is_none() && !vn {
            return Err("surface: give either albedo, or the visible and near-infrared albedos".into());
        }
        if vn && (s.vis_direct.is_none() && s.vis_diffuse.is_none() || s.nir_direct.is_none() && s.nir_diffuse.is_none()) {
            return Err("surface: a visible and a near-infrared albedo are both needed".into());
        }
        self.options()?;
        if self.output.path.trim().is_empty() {
            return Err("output path is empty".into());
        }
        if !(0..=9).contains(&self.output.compression) {
            return Err("compression must be 0-9".into());
        }
        if self.output.variables.is_empty() {
            return Err("choose at least one output variable".into());
        }
        for v in &self.output.variables {
            let d = crate::output::variable(v).ok_or(format!("unknown output variable '{v}'"))?;
            if d.needs_aerosol_free && !self.physics.aerosol_effect {
                return Err(format!("output '{v}' needs physics.aerosol_effect = true"));
            }
        }
        if !matches!(self.physics.time_interpolation.as_str(), "linear" | "nearest") {
            return Err("time_interpolation must be linear or nearest".into());
        }
        Ok(())
    }

    pub fn options(&self) -> Result<aktina::Options, String> {
        Ok(aktina::Options { shortwave: self.shortwave(), longwave: self.longwave(), ..options(&self.physics)? })
    }

    fn uses(&self, f: fn(&crate::output::Var) -> bool) -> bool {
        self.output.variables.iter().filter_map(|v| crate::output::variable(v)).any(f)
    }
    /// Solar radiation is computed when an output variable needs it, and so is thermal radiation.
    pub fn shortwave(&self) -> bool {
        self.uses(|v| v.solar) || !self.longwave()
    }
    pub fn longwave(&self) -> bool {
        self.uses(|v| v.thermal)
    }
}

pub fn options(p: &Physics) -> Result<aktina::Options, String> {
    let overlap = match p.overlap.as_str() {
        "exclusive" => aktina::Overlap::Exclusive,
        "random" => aktina::Overlap::Random,
        "maximum" => aktina::Overlap::Maximum,
        o => return Err(format!("overlap '{o}' must be exclusive, random or maximum")),
    };
    if !(1000.0..=1700.0).contains(&p.solar_constant) {
        return Err("solar_constant must be 1000-1700 W m-2".into());
    }
    if p.solar_angles.is_some_and(|n| !(1..=12).contains(&n)) {
        return Err("solar_angles must be 1-12".into());
    }
    if !(0.0..=10.0).contains(&p.cloud_inhomogeneity) || p.decorrelation_length.is_some_and(|d| d < 0.0) {
        return Err("cloud_inhomogeneity must be 0-10 and decorrelation_length not negative".into());
    }
    let gases = match p.gas_tables.as_str() {
        "ecckd" => aktina::Gases::EcCkd,
        "rrtmgp" => aktina::Gases::Rrtmgp,
        o => return Err(format!("unknown gas_tables '{o}': use ecckd or rrtmgp")),
    };
    if !(1..=4).contains(&p.thermal_angles) {
        return Err("thermal_angles must be 1-4".into());
    }
    if p.droplet_number.iter().any(|n| !(1.0..=5000.0).contains(n)) {
        return Err("droplet_number must be 1-5000 per cm3".into());
    }
    if [p.co2_ppm, p.ch4_ppm, p.n2o_ppm].iter().any(|x| !(0.0..=1e5).contains(x)) {
        return Err("gas amounts must be positive, in ppm".into());
    }
    Ok(aktina::Options {
        tsi: p.solar_constant,
        angles: p.solar_angles,
        overlap,
        aerosol_free: p.aerosol_effect,
        curvature: p.earth_curvature,
        longwave_angles: p.thermal_angles,
        streams: p.streams,
        gases,
        ..Default::default()
    })
}

/// Ready-made configurations for common data sets.
pub fn template(kind: &str) -> Result<Config, String> {
    let v = |s: &str| Some(Field::Variable(s.into()));
    let d = |var: &str, path: &str| Some(Field::Detailed(Detailed { var: var.into(), path: Some(path.into()), scale: 1.0, offset: 0.0 }));
    let ty = |t: CloudType, f: &str, o: &str| CloudType { fraction: Field::Variable(f.into()), optical_depth: Field::Variable(o.into()), ..t };
    let merra_surface = SurfaceFields {
        path: "/data/merra2/rad/MERRA2_*.tavg1_2d_rad_Nx.{yyyy}{mm}{dd}*.nc4".into(),
        vis_direct: v("ALBVISDR"), vis_diffuse: v("ALBVISDF"), nir_direct: v("ALBNIRDR"), nir_diffuse: v("ALBNIRDF"), emissivity: v("EMIS"),
        ..Default::default()
    };
    let merra_aerosol = AerosolConfig::Column(AerosolFields {
        path: "/data/merra2/aer/MERRA2_*.tavg1_2d_aer_Nx.{yyyy}{mm}{dd}*.nc4".into(),
        aod: v("TOTEXTTAU"), scattering_aod: v("TOTSCATAU"), angstrom: v("TOTANGSTR"), asymmetry: Some(Field::Value(0.7)),
        dust_aod: v("DUEXTTAU"), sea_salt_aod: v("SSEXTTAU"), sulfate_aod: v("SUEXTTAU"), organic_carbon_aod: v("OCEXTTAU"), black_carbon_aod: v("BCEXTTAU"), dust_mass: v("DUCMASS"),
        ..Default::default()
    });
    let level = |p: f64, t: &str, q: &str| Level { pressure: p, temperature: v(t), humidity: v(q) };
    let levels = || vec![level(85_000.0, "T850", "Q850"), level(50_000.0, "T500", "Q500"), level(25_000.0, "T250", "Q250")];
    let night = |t: CloudType, x: f64| CloudType { night_optical_depth: Some(Field::Value(x)), ..t };
    let slv = "/data/merra2/slv/MERRA2_*.tavg1_2d_slv_Nx.{yyyy}{mm}{dd}*.nc4";
    let base = Config::default();
    Ok(match kind {
        "merra2" => Config {
            name: "merra2-profiles".into(),
            meteorology: Meteorology {
                path: "/data/merra2/asm/MERRA2_*.inst3_3d_asm_Nv.{yyyy}{mm}{dd}*.nc4".into(),
                temperature: v("T"), specific_humidity: v("QV"), ozone_mmr: v("O3"), layer_thickness: v("DELP"), skin_temperature: d("TS", slv),
                ..Default::default()
            },
            clouds: Clouds::Profile(CloudFields {
                path: "/data/merra2/asm/MERRA2_*.inst3_3d_asm_Nv.{yyyy}{mm}{dd}*.nc4".into(),
                fraction: d("CLOUD", "/data/merra2/rad3d/MERRA2_*.tavg3_3d_rad_Nv.{yyyy}{mm}{dd}*.nc4"), liquid: v("QL"), ice: v("QI"),
                ..Default::default()
            }),
            aerosol: AerosolConfig::Merra2 { path: "/data/merra2/aer3d/MERRA2_*.inst3_3d_aer_Nv.{yyyy}{mm}{dd}*.nc4".into() },
            surface: merra_surface,
            ..base
        },
        "merra2-2d" => Config {
            name: "merra2-columns".into(),
            meteorology: Meteorology { path: slv.into(), surface_pressure: v("PS"), temperature_2m: v("T2M"), water_vapour: v("TQV"), ozone: v("TO3"), skin_temperature: v("TS"), humidity_2m: v("QV2M"), levels: levels(), ..Default::default() },
            clouds: Clouds::Types {
                path: "/data/merra2/rad/MERRA2_*.tavg1_2d_rad_Nx.{yyyy}{mm}{dd}*.nc4".into(),
                types: vec![night(ty(CloudType::low(), "CLDLOW", "TAULOW"), 8.0), night(ty(CloudType::mid(), "CLDMID", "TAUMID"), 6.0), night(ty(CloudType::high(), "CLDHGH", "TAUHGH"), 1.0)],
                optical_depth_is_grid_mean: false,
            },
            aerosol: merra_aerosol, surface: merra_surface,
            physics: Physics { overlap: "random".into(), ..Default::default() },
            ..base
        },
        "era5" => Config {
            name: "era5-profiles".into(),
            meteorology: Meteorology {
                path: "/data/era5/era5_pl_{yyyy}{mm}.nc".into(),
                temperature: v("t"), specific_humidity: v("q"), ozone_mmr: v("o3"), surface_pressure: d("sp", "/data/era5/era5_sfc_{yyyy}{mm}.nc"), skin_temperature: d("skt", "/data/era5/era5_sfc_{yyyy}{mm}.nc"),
                ..Default::default()
            },
            clouds: Clouds::Profile(CloudFields { path: "/data/era5/era5_pl_{yyyy}{mm}.nc".into(), fraction: v("cc"), liquid: v("clwc"), ice: v("ciwc"), ..Default::default() }),
            aerosol: AerosolConfig::Column(AerosolFields { path: "/data/cams/eac4_{yyyy}{mm}.nc".into(), aod: v("aod550"), ssa: Some(Field::Value(0.94)), asymmetry: Some(Field::Value(0.7)), angstrom: Some(Field::Value(1.3)), dust_aod: v("duaod550"), sea_salt_aod: v("ssaod550"), sulfate_aod: v("suaod550"), organic_carbon_aod: v("omaod550"), black_carbon_aod: v("bcaod550"), ..Default::default() }),
            surface: SurfaceFields { path: "/data/era5/era5_sfc_{yyyy}{mm}.nc".into(), albedo: v("fal"), ..Default::default() },
            ..base
        },
        "satellite" => Config {
            name: "satellite-clouds".into(),
            meteorology: Meteorology { path: slv.into(), surface_pressure: v("PS"), temperature_2m: v("T2M"), water_vapour: v("TQV"), ozone: v("TO3"), skin_temperature: v("TS"), humidity_2m: v("QV2M"), levels: levels(), ..Default::default() },
            clouds: Clouds::Types {
                path: "/data/clouds/clouds_{yyyy}{mm}.nc".into(),
                types: vec![
                    night(ty(CloudType::low(), "low_cloud_fraction", "low_cloud_optical_depth"), 8.0),
                    night(ty(CloudType::mid(), "middle_cloud_fraction", "middle_cloud_optical_depth"), 6.0),
                    night(ty(CloudType::high(), "high_cloud_fraction", "high_cloud_optical_depth"), 1.0),
                ],
                optical_depth_is_grid_mean: false,
            },
            aerosol: merra_aerosol, surface: merra_surface,
            ..base
        },
        "blank" => base,
        k => return Err(format!("no template '{k}': use merra2, merra2-2d, era5, satellite or blank")),
    })
}
pub const TEMPLATES: [(&str, &str); 5] = [
    ("merra2", "MERRA-2, full profiles"),
    ("merra2-2d", "MERRA-2, single-level fields"),
    ("era5", "ERA5 pressure levels + CAMS aerosol"),
    ("satellite", "Satellite cloud types + MERRA-2"),
    ("blank", "Blank"),
];
