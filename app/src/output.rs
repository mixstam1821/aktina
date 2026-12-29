//! CF-compliant netCDF output.

use crate::regrid::Target;
use crate::time;
use aktina::{Fluxes, LwOutput, Output};

pub struct Var {
    pub name: &'static str,
    pub long_name: &'static str,
    pub standard_name: &'static str,
    pub units: &'static str,
    pub needs_aerosol_free: bool,
    /// Needs solar or thermal radiation; neither for cloud and aerosol properties.
    pub solar: bool,
    pub thermal: bool,
    pub get: fn(&Output) -> f64,
}

macro_rules! vars {
    ($($n:literal, $l:literal, $s:literal, $u:literal, $a:literal, $k:ident, $f:expr;)*) => {
        &[$(Var { name: $n, long_name: $l, standard_name: $s, units: $u, needs_aerosol_free: $a, solar: $k.0, thermal: $k.1, get: $f }),*]
    };
}
const SW: (bool, bool) = (true, false);
const LW: (bool, bool) = (false, true);
const BOTH: (bool, bool) = (true, true);
const ANY: (bool, bool) = (false, false);

/// A thermal flux, NaN when it was not computed.
fn lw(o: &Output, f: fn(&LwOutput) -> f64) -> f64 {
    o.longwave.as_ref().map_or(f64::NAN, f)
}

fn free(o: &Output, f: fn(&LwOutput) -> f64) -> f64 {
    o.longwave_no_aerosol.as_ref().map_or(f64::NAN, f)
}

fn na(f: Option<Fluxes>, g: fn(&Fluxes) -> f64) -> f64 {
    f.map_or(f64::NAN, |f| g(&f))
}

pub const VARIABLES: &[Var] = vars! {
    "ssr", "Surface downwelling solar radiation", "surface_downwelling_shortwave_flux_in_air", "W m-2", false, SW, |o| o.all.sfc_down;
    "ssr_direct", "Direct beam at the surface, horizontal plane", "surface_direct_downwelling_shortwave_flux_in_air", "W m-2", false, SW, |o| o.all.sfc_direct;
    "ssr_diffuse", "Diffuse solar radiation at the surface", "surface_diffuse_downwelling_shortwave_flux_in_air", "W m-2", false, SW, |o| o.all.sfc_diffuse();
    "dni", "Direct normal irradiance", "surface_direct_along_beam_shortwave_flux_in_air", "W m-2", false, SW, |o| o.all.sfc_direct_normal;
    "par", "Photosynthetically active radiation at the surface, 0.4-0.7 um", "surface_downwelling_photosynthetic_radiative_flux_in_air", "W m-2", false, SW, |o| o.par;
    "uv", "Ultraviolet radiation at the surface, below 0.4 um", "surface_downwelling_ultraviolet_flux_in_air", "W m-2", false, SW, |o| o.uv;
    "ssr_up", "Solar radiation reflected by the surface", "surface_upwelling_shortwave_flux_in_air", "W m-2", false, SW, |o| o.all.sfc_up;
    "ssr_net", "Net solar radiation at the surface", "surface_net_downward_shortwave_flux", "W m-2", false, SW, |o| o.all.sfc_net();
    "toa_down", "Incoming solar radiation at the top of the atmosphere", "toa_incoming_shortwave_flux", "W m-2", false, SW, |o| o.all.toa_down;
    "toa_up", "Outgoing solar radiation at the top of the atmosphere", "toa_outgoing_shortwave_flux", "W m-2", false, SW, |o| o.all.toa_up;
    "toa_net", "Net solar radiation at the top of the atmosphere", "toa_net_downward_shortwave_flux", "W m-2", false, SW, |o| o.all.toa_net();
    "atm_absorbed", "Solar radiation absorbed by the atmosphere", "", "W m-2", false, SW, |o| o.all.atmosphere_absorbed();
    "ssr_clear", "Surface downwelling solar radiation without clouds", "surface_downwelling_shortwave_flux_in_air_assuming_clear_sky", "W m-2", false, SW, |o| o.clear.sfc_down;
    "ssr_direct_clear", "Direct beam at the surface without clouds", "", "W m-2", false, SW, |o| o.clear.sfc_direct;
    "ssr_net_clear", "Net solar radiation at the surface without clouds", "surface_net_downward_shortwave_flux_assuming_clear_sky", "W m-2", false, SW, |o| o.clear.sfc_net();
    "toa_up_clear", "Outgoing solar radiation at the top of the atmosphere without clouds", "toa_outgoing_shortwave_flux_assuming_clear_sky", "W m-2", false, SW, |o| o.clear.toa_up;
    "toa_net_clear", "Net solar radiation at the top of the atmosphere without clouds", "toa_net_downward_shortwave_flux_assuming_clear_sky", "W m-2", false, SW, |o| o.clear.toa_net();
    "cre_sfc", "Cloud radiative effect at the surface (net)", "", "W m-2", false, SW, |o| o.all.sfc_net() - o.clear.sfc_net();
    "cre_toa", "Cloud radiative effect at the top of the atmosphere", "", "W m-2", false, SW, |o| o.all.toa_net() - o.clear.toa_net();
    "are_sfc", "Direct aerosol radiative effect at the surface (net)", "", "W m-2", true, SW, |o| o.all.sfc_net() - na(o.all_no_aerosol, Fluxes::sfc_net);
    "are_toa", "Direct aerosol radiative effect at the top of the atmosphere", "", "W m-2", true, SW, |o| o.all.toa_net() - na(o.all_no_aerosol, Fluxes::toa_net);
    "are_sfc_clear", "Direct aerosol radiative effect at the surface without clouds (net)", "", "W m-2", true, SW, |o| o.clear.sfc_net() - na(o.clear_no_aerosol, Fluxes::sfc_net);
    "are_toa_clear", "Direct aerosol radiative effect at the top of the atmosphere without clouds", "", "W m-2", true, SW, |o| o.clear.toa_net() - na(o.clear_no_aerosol, Fluxes::toa_net);
    "ssr_noaer", "Surface downwelling solar radiation without aerosol", "", "W m-2", true, SW, |o| na(o.all_no_aerosol, |f| f.sfc_down);
    "lw_down", "Surface downwelling longwave radiation", "surface_downwelling_longwave_flux_in_air", "W m-2", false, LW, |o| lw(o, |l| l.all.sfc_down);
    "lw_up", "Surface upwelling longwave radiation, emitted and reflected", "surface_upwelling_longwave_flux_in_air", "W m-2", false, LW, |o| lw(o, |l| l.all.sfc_up);
    "lw_net", "Net longwave radiation at the surface, positive downward", "surface_net_downward_longwave_flux", "W m-2", false, LW, |o| lw(o, |l| l.all.sfc_net());
    "olr", "Outgoing longwave radiation at the top of the atmosphere", "toa_outgoing_longwave_flux", "W m-2", false, LW, |o| lw(o, |l| l.all.toa_up);
    "atm_absorbed_lw", "Longwave radiation gained by the atmosphere, negative when it cools", "", "W m-2", false, LW, |o| lw(o, |l| l.all.atmosphere_absorbed());
    "lw_down_clear", "Surface downwelling longwave radiation without clouds", "surface_downwelling_longwave_flux_in_air_assuming_clear_sky", "W m-2", false, LW, |o| lw(o, |l| l.clear.sfc_down);
    "lw_net_clear", "Net longwave radiation at the surface without clouds, positive downward", "surface_net_downward_longwave_flux_assuming_clear_sky", "W m-2", false, LW, |o| lw(o, |l| l.clear.sfc_net());
    "olr_clear", "Outgoing longwave radiation at the top of the atmosphere without clouds", "toa_outgoing_longwave_flux_assuming_clear_sky", "W m-2", false, LW, |o| lw(o, |l| l.clear.toa_up);
    "are_lw_sfc", "Longwave aerosol radiative effect at the surface (net)", "", "W m-2", true, LW, |o| lw(o, |l| l.all.sfc_net()) - free(o, |l| l.all.sfc_net());
    "are_lw_toa", "Longwave aerosol radiative effect at the top of the atmosphere", "", "W m-2", true, LW, |o| free(o, |l| l.all.toa_up) - lw(o, |l| l.all.toa_up);
    "are_lw_sfc_clear", "Longwave aerosol radiative effect at the surface without clouds (net)", "", "W m-2", true, LW, |o| lw(o, |l| l.clear.sfc_net()) - free(o, |l| l.clear.sfc_net());
    "are_lw_toa_clear", "Longwave aerosol radiative effect at the top of the atmosphere without clouds", "", "W m-2", true, LW, |o| free(o, |l| l.clear.toa_up) - lw(o, |l| l.clear.toa_up);
    "cre_lw_sfc", "Longwave cloud radiative effect at the surface (net)", "", "W m-2", false, LW, |o| lw(o, |l| l.all.sfc_net() - l.clear.sfc_net());
    "cre_lw_toa", "Longwave cloud radiative effect at the top of the atmosphere", "toa_longwave_cloud_radiative_effect", "W m-2", false, LW, |o| lw(o, |l| l.clear.toa_up - l.all.toa_up);
    "net_surface", "Net radiation at the surface, solar and longwave, positive downward", "surface_net_downward_radiative_flux", "W m-2", false, BOTH, |o| o.all.sfc_net() + lw(o, |l| l.all.sfc_net());
    "net_toa", "Net radiation at the top of the atmosphere, solar and longwave, positive downward", "toa_net_downward_radiative_flux", "W m-2", false, BOTH, |o| o.all.toa_net() - lw(o, |l| l.all.toa_up);
    "cre_net_toa", "Net cloud radiative effect at the top of the atmosphere, solar and longwave", "", "W m-2", false, BOTH, |o| o.all.toa_net() - o.clear.toa_net() + lw(o, |l| l.clear.toa_up - l.all.toa_up);
    "cloud_cover", "Total cloud cover seen by the model", "cloud_area_fraction", "1", false, ANY, |o| o.cloud_cover;
    "cloud_od", "Grid-mean cloud optical depth, 0.44-0.63 um", "atmosphere_optical_thickness_due_to_cloud", "1", false, ANY, |o| o.cloud_optical_depth;
    "aerosol_od", "Aerosol optical depth, 0.44-0.63 um", "atmosphere_optical_thickness_due_to_ambient_aerosol_particles", "1", false, SW, |o| o.aerosol_optical_depth;
    "daylight", "Fraction of the step with the sun above the horizon", "", "1", false, SW, |o| o.daylight_fraction;
};

pub fn variable(name: &str) -> Option<&'static Var> {
    VARIABLES.iter().find(|v| v.name == name)
}

/// An open output file with an unlimited time dimension.
pub struct Writer {
    file: netcdf::FileMut,
    names: Vec<String>,
    shape: Vec<usize>,
    records: usize,
}

pub struct Header<'a> {
    pub title: &'a str,
    pub config: &'a str,
    pub cell_methods: &'a str,
    pub compression: i32,
}

impl Writer {
    pub fn create(path: &str, target: &Target, vars: &[String], h: &Header) -> Result<Self, String> {
        let e = |e: netcdf::Error| format!("{path}: {e}");
        if let Some(d) = std::path::Path::new(path).parent().filter(|d| !d.as_os_str().is_empty()) {
            std::fs::create_dir_all(d).map_err(|x| format!("{}: {x}", d.display()))?;
        }
        let mut f = netcdf::create(path).map_err(e)?;
        f.add_unlimited_dimension("time").map_err(e)?;
        f.add_dimension("bnds", 2).map_err(e)?;
        {
            let mut v = f.add_variable::<f64>("time", &["time"]).map_err(e)?;
            for (k, x) in [("units", "seconds since 1970-01-01 00:00:00"), ("calendar", "standard"), ("standard_name", "time"), ("long_name", "Middle of the averaging interval"), ("axis", "T"), ("bounds", "time_bnds")] {
                v.put_attribute(k, x).map_err(e)?;
            }
        }
        f.add_variable::<f64>("time_bnds", &["time", "bnds"]).map_err(e)?;
        let (lat, lon) = match target {
            Target::Grid(g) => (&g.lat, &g.lon),
            Target::Points { lat, lon, .. } => (lat, lon),
        };
        let (dims, shape): (Vec<&str>, Vec<usize>) = match target {
            Target::Grid(_) => {
                f.add_dimension("lat", lat.len()).map_err(e)?;
                f.add_dimension("lon", lon.len()).map_err(e)?;
                (vec!["time", "lat", "lon"], vec![lat.len(), lon.len()])
            }
            Target::Points { names, .. } => {
                f.add_dimension("station", lat.len()).map_err(e)?;
                let mut v = f.add_string_variable("station_name", &["station"]).map_err(e)?;
                v.put_attribute("cf_role", "timeseries_id").map_err(e)?;
                for (i, n) in names.iter().enumerate() {
                    v.put_string(n, i).map_err(e)?;
                }
                (vec!["time", "station"], vec![lat.len()])
            }
        };
        let grid = matches!(target, Target::Grid(_));
        for (n, x, units, std, ax) in [("lat", lat, "degrees_north", "latitude", "Y"), ("lon", lon, "degrees_east", "longitude", "X")] {
            let mut v = f.add_variable::<f64>(n, &[if grid { n } else { "station" }]).map_err(e)?;
            v.put_attribute("units", units).map_err(e)?;
            v.put_attribute("standard_name", std).map_err(e)?;
            if grid {
                v.put_attribute("axis", ax).map_err(e)?;
            }
            v.put_values(x, ..).map_err(e)?;
        }
        for n in vars {
            let d = variable(n).ok_or(format!("unknown output variable '{n}'"))?;
            let mut v = f.add_variable::<f32>(n, &dims).map_err(e)?;
            v.set_fill_value(f32::NAN).map_err(e)?;
            let chunk: Vec<usize> = std::iter::once(1).chain(shape.iter().copied()).collect();
            v.set_chunking(&chunk).map_err(e)?;
            if h.compression > 0 {
                v.set_compression(h.compression, true).map_err(e)?;
            }
            v.put_attribute("units", d.units).map_err(e)?;
            v.put_attribute("long_name", d.long_name).map_err(e)?;
            if !d.standard_name.is_empty() {
                v.put_attribute("standard_name", d.standard_name).map_err(e)?;
            }
            v.put_attribute("cell_methods", h.cell_methods).map_err(e)?;
            if !grid {
                v.put_attribute("coordinates", "lat lon station_name").map_err(e)?;
            }
        }
        let now = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0.0, |d| d.as_secs_f64());
        for (k, v) in [
            ("Conventions", "CF-1.10"),
            ("title", h.title),
            ("source", concat!("aktina ", env!("CARGO_PKG_VERSION"))),
            ("references", "Pincus et al. (2019), doi:10.1029/2019MS001621"),
            ("history", &format!("{}Z created by aktina", time::iso(now))),
            ("aktina_configuration", h.config),
        ] {
            f.add_attribute(k, v).map_err(e)?;
        }
        if !grid {
            f.add_attribute("featureType", "timeSeries").map_err(e)?;
        }
        Ok(Self { file: f, names: vars.to_vec(), shape, records: 0 })
    }

    /// Append one record; `data[variable][place]`.
    pub fn write(&mut self, start: f64, end: f64, data: &[Vec<f32>]) -> Result<(), String> {
        let e = |e: netcdf::Error| format!("writing output: {e}");
        let k = self.records;
        self.file.variable_mut("time").unwrap().put_value(0.5 * (start + end), k).map_err(e)?;
        self.file.variable_mut("time_bnds").unwrap().put_values(&[start, end], (k, ..2)).map_err(e)?;
        for (n, d) in self.names.iter().zip(data) {
            let mut v = self.file.variable_mut(n).unwrap();
            match self.shape[..] {
                [a, b] => v.put_values(d, (k, ..a, ..b)),
                [a] => v.put_values(d, (k, ..a)),
                _ => unreachable!(),
            }
            .map_err(e)?;
        }
        self.records += 1;
        self.file.sync().map_err(e)
    }
}
