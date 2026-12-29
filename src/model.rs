//! The column model: inputs in the variables satellites and reanalyses provide, fluxes out.

use crate::atmosphere::Atmosphere;
use crate::cloud_profile::{region_split, total_cover, CloudProfile};
use crate::gas_optics::{GasOpticalDepth, GasOptics, N_BAND, N_BAND_LW};
use crate::longwave::{Longwave, LwCloud, LwOutput, LwSky, LwWorkspace};
use crate::ecckd::EcCkd;
use crate::four_stream::{moments, Moments, Slab4, Work4};
use crate::particles::{Aerosol, CloudSpectral, Optics, ParticleOptics, Phase, Species, VISIBLE_BAND};
use crate::solar::{SolarInterval, MAX_ANGLES};
use crate::solver::{Boundary, LayerRef, Regions, Slab, Work};
use rayon::prelude::*;

/// Boundary fluxes, W m-2, averaged over the interval (night included).
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Fluxes {
    /// Incoming solar at the top of the atmosphere.
    pub toa_down: f64,
    /// Reflected (outgoing) solar at the top of the atmosphere.
    pub toa_up: f64,
    /// Downwelling surface solar radiation (SSR, global horizontal).
    pub sfc_down: f64,
    /// Part of `sfc_down` in the unscattered beam.
    pub sfc_direct: f64,
    /// The same beam on a plane facing the sun (direct normal irradiance).
    pub sfc_direct_normal: f64,
    /// Reflected by the surface.
    pub sfc_up: f64,
}

impl Fluxes {
    pub fn toa_net(&self) -> f64 {
        self.toa_down - self.toa_up
    }
    pub fn sfc_net(&self) -> f64 {
        self.sfc_down - self.sfc_up
    }
    pub fn sfc_diffuse(&self) -> f64 {
        self.sfc_down - self.sfc_direct
    }
    pub fn atmosphere_absorbed(&self) -> f64 {
        self.toa_net() - self.sfc_net()
    }
    fn add(&mut self, w: f64, mu: f64, [up, down, direct, sfc_up]: [f64; 4]) {
        self.sfc_direct_normal += w * direct / mu;
        self.toa_up += w * up;
        self.sfc_down += w * down;
        self.sfc_direct += w * direct;
        self.sfc_up += w * sfc_up;
    }
}

/// One cloud type: a plane-parallel layer covering part of the column.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Cloud {
    /// 0-1.
    pub fraction: f64,
    /// In-cloud optical depth at 0.6 µm (not multiplied by the cloud fraction).
    pub optical_depth: f64,
    /// µm.
    pub effective_radius: f64,
    pub phase: Phase,
    /// Pa.
    pub top_pressure: f64,
    /// Pa.
    pub base_pressure: f64,
    /// Fractional standard deviation of optical depth inside the cloud (0 = uniform). Above zero the
    /// cloud is split into a thin and a thick part, as in Tripleclouds.
    pub inhomogeneity: f64,
}

impl Cloud {
    /// Low liquid cloud, 800-900 hPa, 10 µm droplets.
    pub fn low(fraction: f64, optical_depth: f64) -> Self {
        Self { fraction, optical_depth, effective_radius: 10.0, phase: Phase::Liquid, top_pressure: 80_000.0, base_pressure: 90_000.0, inhomogeneity: 0.0 }
    }
    /// Middle liquid cloud, 540-620 hPa, 10 µm droplets.
    pub fn mid(fraction: f64, optical_depth: f64) -> Self {
        Self { fraction, optical_depth, effective_radius: 10.0, phase: Phase::Liquid, top_pressure: 54_000.0, base_pressure: 62_000.0, inhomogeneity: 0.0 }
    }
    /// High ice cloud, 250-350 hPa, 30 µm crystals.
    pub fn high(fraction: f64, optical_depth: f64) -> Self {
        Self { fraction, optical_depth, effective_radius: 30.0, phase: Phase::Ice, top_pressure: 25_000.0, base_pressure: 35_000.0, inhomogeneity: 0.0 }
    }
}

/// Clouds of a column.
#[derive(Debug, Clone, PartialEq)]
pub enum Clouds {
    /// A few cloud types with column optical depths (satellite products, low/middle/high covers).
    /// Solved exactly: every combination allowed by [`Overlap`] is a separate column.
    Types(Vec<Cloud>),
    /// Vertical profiles of cloud fraction and water (reanalyses, models). Solved with Tripleclouds.
    Profile(CloudProfile),
}

/// How cloud types at different heights share the sky.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Overlap {
    /// Types never overlap, so fractions add up. Right for satellite cloud types (ISCCP, CLARA,
    /// MODIS), where every pixel is assigned to exactly one type.
    #[default]
    Exclusive,
    /// Types in different height ranges overlap at random. Usual for reanalysis low/mid/high cover.
    Random,
    /// Maximum overlap between height ranges.
    Maximum,
}

/// Vertical distribution of the column aerosol.
#[derive(Debug, Clone, PartialEq)]
pub enum AerosolProfile {
    /// Exponential decrease with height; scale height in m.
    ScaleHeight(f64),
    /// Relative extinction per layer, in the order of `Atmosphere` (top first).
    Weights(Vec<f64>),
}

/// Aerosol input.
#[derive(Debug, Clone, PartialEq)]
pub enum AerosolInput {
    None,
    /// `types` describes the same aerosol for thermal radiation; without it, column aerosol is transparent there.
    Column { optics: Aerosol, profile: AerosolProfile, types: AerosolTypes },
    /// Fully resolved: optics per layer (top first) and band, e.g. from `ParticleOptics::merra`.
    Layers(Vec<[Optics; N_BAND]>),
    /// Mass mixing ratios (kg per kg air) of the MERRA-2 / GOCART species, top layer first, in the
    /// order of [`MERRA_SPECIES`]. Humidity growth uses the relative humidity of each layer.
    Species(Vec<[f64; 15]>),
}

impl AerosolProfile {
    /// Share of the column optical depth in each layer.
    fn shares(&self, atm: &Atmosphere) -> Result<Vec<f64>, String> {
        let nlay = atm.t.len();
        let w: Vec<f64> = match self {
            AerosolProfile::ScaleHeight(h) => {
                if !(100.0..=20_000.0).contains(h) {
                    return Err(format!("aerosol scale height {h} m outside 100-20000 m"));
                }
                let z = atm.heights();
                (0..nlay).map(|l| (-z[l + 1] / h).exp() - (-z[l] / h).exp()).collect()
            }
            AerosolProfile::Weights(w) => {
                if w.len() != nlay || w.iter().any(|x| !(*x >= 0.0 && x.is_finite())) {
                    return Err(format!("aerosol weights must be {nlay} non-negative numbers"));
                }
                w.clone()
            }
        };
        let sum: f64 = w.iter().sum();
        if sum <= 0.0 {
            return Err("aerosol weights sum to zero".into());
        }
        Ok(w.into_iter().map(|w| w / sum).collect())
    }
}

/// What a column aerosol is made of: extinction optical depths at 0.55 µm by type. They give its optics for thermal
/// radiation, where optical depth at 0.55 µm alone says little: at the same value, coarse dust matters ten times
/// more than smoke.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct AerosolTypes {
    pub dust: f64,
    /// Column mass of the dust, kg m-2. With the optical depth it fixes the size of the particles.
    /// `None`: [`DUST_MASS_EXTINCTION`].
    pub dust_mass: Option<f64>,
    pub sea_salt: f64,
    pub sulfate: f64,
    pub organic_carbon: f64,
    pub black_carbon: f64,
}

/// Extinction of dust at 0.55 µm per mass when the mass is not given, m2 kg-1. About the global mean of models.
pub const DUST_MASS_EXTINCTION: f64 = 700.0;

/// Mean radius of the five MERRA-2 dust bins (µm), and the share of each in emitted mass (Ginoux et al. 2001).
const DUST_RADIUS: [f64; 5] = [0.73, 1.4, 2.4, 4.5, 8.0];
const DUST_EMITTED: [f64; 5] = [0.1, 0.25, 0.25, 0.25, 0.25];
/// Share of the sea-salt mass in the five MERRA-2 bins, assumed.
const SEA_SALT_MASS: [f64; 5] = [0.0, 0.02, 0.25, 0.5, 0.23];

/// Mass shares of the dust bins that give the wanted mass extinction, for the extinction `k` of each bin: the emitted
/// sizes, tilted by a power of the radius. Transport removes large particles first, so the tilt is usually negative.
fn dust_sizes(k: &[f64; 5], wanted: f64) -> [f64; 5] {
    let shares = |a: f64| {
        let w: [f64; 5] = std::array::from_fn(|b| DUST_EMITTED[b] * DUST_RADIUS[b].powf(a));
        let s: f64 = w.iter().sum();
        w.map(|w| w / s)
    };
    // Mass extinction falls steadily with the exponent.
    let (mut lo, mut hi) = (-8.0, 8.0);
    for _ in 0..40 {
        let mid = 0.5 * (lo + hi);
        let e: f64 = shares(mid).iter().zip(k).map(|(w, k)| w * k).sum();
        if e > wanted { lo = mid } else { hi = mid }
    }
    shares(0.5 * (lo + hi))
}

/// MERRA-2 variable names, species and size bin of [`AerosolInput::Species`].
pub const MERRA_SPECIES: [(&str, Species, usize); 15] = [
    ("DU001", Species::Dust, 0),
    ("DU002", Species::Dust, 1),
    ("DU003", Species::Dust, 2),
    ("DU004", Species::Dust, 3),
    ("DU005", Species::Dust, 4),
    ("SS001", Species::SeaSalt, 0),
    ("SS002", Species::SeaSalt, 1),
    ("SS003", Species::SeaSalt, 2),
    ("SS004", Species::SeaSalt, 3),
    ("SS005", Species::SeaSalt, 4),
    ("SO4", Species::Sulfate, 0),
    ("BCPHILIC", Species::BlackCarbonPhilic, 0),
    ("BCPHOBIC", Species::BlackCarbonPhobic, 0),
    ("OCPHILIC", Species::OrganicCarbonPhilic, 0),
    ("OCPHOBIC", Species::OrganicCarbonPhobic, 0),
];

/// Surface albedo.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Surface {
    Broadband(f64),
    /// Visible (< 0.7 µm) and near-infrared, for direct and diffuse light.
    VisNir { vis_direct: f64, vis_diffuse: f64, nir_direct: f64, nir_diffuse: f64 },
    /// Per RRTMGP band, direct and diffuse.
    Bands { direct: [f64; N_BAND], diffuse: [f64; N_BAND] },
}

impl Surface {
    /// Direct and diffuse albedo of every g-point.
    fn per_g(&self, s: &Spectrum) -> Result<[Vec<f64>; 2], String> {
        let split = |v: f64, n: f64| s.nir.iter().map(|f| f * n + (1.0 - f) * v).collect::<Vec<_>>();
        let out = match *self {
            Surface::Broadband(a) => [vec![a; s.ng], vec![a; s.ng]],
            Surface::VisNir { vis_direct, vis_diffuse, nir_direct, nir_diffuse } => [split(vis_direct, nir_direct), split(vis_diffuse, nir_diffuse)],
            Surface::Bands { direct, diffuse } => [direct, diffuse].map(|a| s.bands.iter().map(|r| r.iter().map(|&(b, w)| w * a[b]).sum()).collect()),
        };
        match out.iter().flatten().find(|a| !(-1e-12..=1.0 + 1e-12).contains(*a)) {
            Some(a) => Err(format!("surface albedo {a} outside 0-1")),
            None => Ok(out),
        }
    }
}

#[derive(Debug, Clone)]
pub struct Column {
    /// Degrees north.
    pub lat: f64,
    /// Degrees east.
    pub lon: f64,
    pub atmosphere: Atmosphere,
    pub aerosol: AerosolInput,
    pub clouds: Clouds,
    pub surface: Surface,
    /// Share of the grid box covered by open water, whose albedo follows the sun (Taylor et al. 1996);
    /// `surface` then describes the rest. Keep 0 when the albedo data already include the ocean.
    pub ocean_fraction: f64,
    /// Surface for thermal radiation, used with `Options::longwave`.
    pub thermal: Thermal,
}

/// Surface properties for thermal radiation.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Thermal {
    /// Temperature of the surface itself, K. `None`: the air temperature at the ground.
    pub skin_temperature: Option<f64>,
    /// 0-1.
    pub emissivity: f64,
}

impl Default for Thermal {
    fn default() -> Self {
        Self { skin_temperature: None, emissivity: 0.98 }
    }
}

/// Albedo of open water for direct light (Taylor et al. 1996) and for diffuse light.
pub fn ocean_albedo(mu: f64) -> (f64, f64) {
    (0.037 / (1.1 * mu.powf(1.4) + 0.15), 0.06)
}

/// Gas absorption tables.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Gases {
    /// ecCKD of ECMWF: 32 g-points, solar and thermal. Closest to line-by-line, and the fastest.
    EcCkd,
    /// RRTMGP: 112 solar and 128 thermal g-points.
    Rrtmgp,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Options {
    pub gases: Gases,
    /// Streams of the solar solver: 4, or 2 as in most climate models.
    pub streams: usize,
    /// Total solar irradiance at 1 AU, W m-2.
    pub tsi: f64,
    /// Solar angles per interval; `None` picks 2 up to three hours and 5 for longer averages.
    pub angles: Option<usize>,
    pub overlap: Overlap,
    pub cloud_spectral: CloudSpectral,
    /// Also compute the column without aerosol, to get aerosol radiative effects.
    pub aerosol_free: bool,
    /// Shorten the slant path at low sun for the curvature of the Earth (Rodgers 1967).
    pub curvature: bool,
    /// Compute solar radiation.
    pub shortwave: bool,
    /// Compute thermal radiation.
    pub longwave: bool,
    /// Angles for thermal radiation, 1-4.
    pub longwave_angles: usize,
}

impl Default for Options {
    fn default() -> Self {
        Self { gases: Gases::EcCkd, streams: 4, tsi: 1361.0, angles: None, overlap: Overlap::Exclusive, cloud_spectral: CloudSpectral::GPoint, aerosol_free: false, curvature: true, shortwave: true, longwave: false, longwave_angles: 2 }
    }
}

#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Output {
    /// Clouds and aerosols as given.
    pub all: Fluxes,
    /// Same without clouds.
    pub clear: Fluxes,
    /// Same without aerosol (only when `Options::aerosol_free`).
    pub all_no_aerosol: Option<Fluxes>,
    /// Neither clouds nor aerosol (only when `Options::aerosol_free`).
    pub clear_no_aerosol: Option<Fluxes>,
    /// All-sky downwelling surface flux in each RRTMGP band.
    pub sfc_down_band: [f64; N_BAND],
    /// All-sky ultraviolet radiation at the surface (below 0.4 µm), W m-2.
    pub uv: f64,
    /// All-sky photosynthetically active radiation at the surface (0.4-0.7 µm), W m-2.
    pub par: f64,
    /// Total cloud cover implied by the overlap assumption.
    pub cloud_cover: f64,
    /// Aerosol optical depth of the band 0.44-0.63 µm.
    pub aerosol_optical_depth: f64,
    /// Grid-mean cloud optical depth of the same band.
    pub cloud_optical_depth: f64,
    pub daylight_fraction: f64,
    /// Thermal radiation (only with `Options::longwave`).
    pub longwave: Option<LwOutput>,
    /// Same without aerosol (only when also `Options::aerosol_free`).
    pub longwave_no_aerosol: Option<LwOutput>,
}

/// Scratch memory, reused between columns.
#[derive(Default)]
pub struct Workspace {
    gas: GasOpticalDepth,
    slabs: Vec<Slab>,
    work: Work,
    slabs4: Vec<Slab4>,
    work4: Work4,
    lw: LwWorkspace,
}

pub struct Model {
    pub gas: GasOptics,
    pub particles: ParticleOptics,
    pub longwave: Option<Longwave>,
    /// Used instead of `gas` with [`Gases::EcCkd`].
    pub ckd: Option<EcCkd>,
    pub options: Options,
    spectrum: Spectrum,
    types: TypeTable<N_BAND>,
    types_lw: Option<TypeTable<N_BAND_LW>>,
}

/// Optics of the aerosol types, prepared once: dust per mass for each size, the others per unit of visible optical depth on steps of 1 %
/// in relative humidity.
struct TypeTable<const B: usize> {
    dust: [[Optics; B]; 5],
    dust_visible: [f64; 5],
    humid: [Vec<[Optics; B]>; 4],
}

impl<const B: usize> TypeTable<B> {
    const STEPS: usize = 101;

    fn new(visible: &ParticleOptics, table: &ParticleOptics<B>) -> Self {
        let kinds: [(Species, &[f64]); 4] =
            [(Species::SeaSalt, &SEA_SALT_MASS), (Species::Sulfate, &[1.0]), (Species::OrganicCarbonPhilic, &[1.0]), (Species::BlackCarbonPhobic, &[1.0])];
        Self {
            dust: std::array::from_fn(|b| table.merra_bin(Species::Dust, b, 1.0, 0.0)),
            dust_visible: std::array::from_fn(|b| visible.merra_bin(Species::Dust, b, 1.0, 0.0)[VISIBLE_BAND].t),
            humid: kinds.map(|(sp, sizes)| {
                (0..Self::STEPS)
                    .map(|i| {
                        let rh = (i as f64 / (Self::STEPS - 1) as f64).min(0.99);
                        let used = || sizes.iter().enumerate().filter(|(_, w)| **w > 0.0);
                        let v: f64 = used().map(|(b, w)| visible.merra_bin(sp, b, *w, rh)[VISIBLE_BAND].t).sum();
                        let mut sum = [Optics::default(); B];
                        for (b, w) in used() {
                            for (s, o) in sum.iter_mut().zip(table.merra_bin(sp, b, w / v, rh)) {
                                *s += o;
                            }
                        }
                        sum
                    })
                    .collect()
            }),
        }
    }
}

/// The g-points of the solar solver and how they relate to the 14 bands of the aerosol tables and to colours.
struct Spectrum {
    ng: usize,
    solar: Vec<f64>,
    bands: Vec<Vec<(usize, f64)>>,
    nir: Vec<f64>,
    par: Vec<f64>,
    uv: Vec<f64>,
}

impl Spectrum {
    fn rrtmgp(gas: &GasOptics) -> Self {
        // Band 9 (0.625-0.778 µm) straddles 0.7 µm and gets the mean of the two albedos. The parts of bands inside 0.4-0.7 µm are
        // weighted with the solar spectrum at the top of the atmosphere (5777 K Planck).
        let per = |f: &dyn Fn(usize) -> f64| gas.band_of_g.iter().map(|&b| f(b)).collect();
        Self {
            ng: gas.ng,
            solar: gas.solar.clone(),
            bands: gas.band_of_g.iter().map(|&b| vec![(b, 1.0)]).collect(),
            nir: per(&|b| if b < 9 { 1.0 } else if b == 9 { 0.5 } else { 0.0 }),
            par: per(&|b| [0.526, 1.0, 0.469][if (9..12).contains(&b) { b - 9 } else { return 0.0 }]),
            uv: per(&|b| if b == 11 { 0.531 } else if b > 11 { 1.0 } else { 0.0 }),
        }
    }

    fn ecckd(c: &EcCkd, tsi: f64) -> Self {
        let sum: f64 = c.solar.iter().sum();
        Self {
            ng: c.ng,
            solar: c.solar.iter().map(|s| s * tsi / sum).collect(),
            bands: c.band_share.chunks(N_BAND).map(|r| r.iter().copied().enumerate().filter(|x| x.1 > 0.0).collect()).collect(),
            nir: c.nir.clone(),
            par: c.par.clone(),
            uv: c.uv.clone(),
        }
    }

    /// Average band values to the g-points.
    fn optics(&self, b: &[Optics; N_BAND]) -> Vec<Optics> {
        self.bands.iter().map(|r| r.iter().fold(Optics::default(), |mut s, &(i, w)| { s += Optics { t: w * b[i].t, ts: w * b[i].ts, tsg: w * b[i].tsg }; s })).collect()
    }
}

struct Placed {
    layers: std::ops::Range<usize>,
    /// Share of the cloud water in each layer (proportional to layer mass).
    share: Vec<f64>,
    group: usize,
}

impl Model {
    pub fn new(options: Options) -> Result<Self, String> {
        let mut m = Self::with_tables(GasOptics::builtin(), ParticleOptics::builtin(), options)?;
        if options.gases == Gases::EcCkd {
            let c = EcCkd::shortwave();
            m.spectrum = Spectrum::ecckd(&c, options.tsi);
            m.ckd = Some(c);
            m.particles = ParticleOptics::<N_BAND>::ecckd();
            m.longwave = options.longwave.then(|| Longwave { angles: options.longwave_angles, ..Longwave::ecckd() });
        }
        Ok(m)
    }

    /// Use other RRTMGP coefficient files, e.g. the 224-g-point set.
    pub fn with_tables(mut gas: GasOptics, particles: ParticleOptics, options: Options) -> Result<Self, String> {
        if !(1000.0..=1700.0).contains(&options.tsi) {
            return Err(format!("total solar irradiance {} W m-2 outside 1000-1700", options.tsi));
        }
        if options.angles.is_some_and(|n| n == 0 || n > MAX_ANGLES) {
            return Err(format!("number of solar angles must be 1-{MAX_ANGLES}"));
        }
        if !(1..=4).contains(&options.longwave_angles) {
            return Err("number of longwave angles must be 1-4".into());
        }
        if options.streams != 2 && options.streams != 4 {
            return Err("streams must be 2 or 4".into());
        }
        gas.set_tsi(options.tsi);
        let longwave = options.longwave.then(|| Longwave { angles: options.longwave_angles, ..Longwave::builtin() });
        let spectrum = Spectrum::rrtmgp(&gas);
        let types = TypeTable::new(&particles, &particles);
        let types_lw = longwave.as_ref().map(|l| TypeTable::new(&particles, &l.particles));
        Ok(Self { gas, particles, longwave, ckd: None, options, spectrum, types, types_lw })
    }

    /// Mean fluxes of one column over one interval.
    pub fn run(&self, column: &Column, interval: &SolarInterval, ws: &mut Workspace) -> Result<Output, String> {
        let atm = &column.atmosphere;
        atm.validate()?;
        if !(-90.0..=90.0).contains(&column.lat) || !(-360.0..=360.0).contains(&column.lon) {
            return Err(format!("location {}, {} is not on Earth", column.lat, column.lon));
        }
        let (nlay, ng) = (atm.t.len(), self.spectrum.ng);
        if !(0.0..=1.0).contains(&column.ocean_fraction) {
            return Err(format!("ocean fraction {} outside 0-1", column.ocean_fraction));
        }
        let [alb_dir, alb_dif] = column.surface.per_g(&self.spectrum)?;
        let aerosol = self.aerosol_layers(column)?;
        let mut types: Vec<Cloud> = vec![];
        let mut profile = None;
        match &column.clouds {
            Clouds::Types(c) => {
                self.place(c, atm)?; // validates every cloud, including empty ones
                for c in c.iter().filter(|c| c.fraction > 0.0 && c.optical_depth > 0.0) {
                    if c.inhomogeneity > 0.0 {
                        let (area, f) = region_split(c.inhomogeneity);
                        types.extend((0..2).map(|k| Cloud { fraction: c.fraction * area[k], optical_depth: c.optical_depth * f[k], ..*c }));
                    } else {
                        types.push(*c);
                    }
                }
            }
            Clouds::Profile(p) => {
                p.validate(nlay)?;
                if (0..nlay).any(|l| p.is_cloudy(l)) {
                    profile = Some((p, p.regions(atm)));
                }
            }
        }
        let placed = self.place(&types, atm)?;
        let scenes = self.scenes(&types, &placed)?;

        let long = interval.end - interval.start > 3.0 * 3600.0 + 1.0;
        let n = self.options.angles.unwrap_or(if long { 5 } else { 2 });
        let sun = interval.angles(column.lat, column.lon, n);
        let mut out = Output {
            daylight_fraction: sun.daylight_fraction,
            aerosol_optical_depth: aerosol.iter().map(|b| b[VISIBLE_BAND].t).sum(),
            cloud_cover: match &profile {
                Some((_, (r, _))) => total_cover(r),
                None => 1.0 - scenes.clear,
            },
            cloud_optical_depth: match &profile {
                Some((p, _)) => (0..nlay).filter(|&l| p.is_cloudy(l)).map(|l| self.profile_optics(p, atm, l, None).t * p.fraction[l]).sum(),
                None => types.iter().map(|c| c.fraction * c.optical_depth).sum(),
            },
            ..Default::default()
        };
        if self.options.aerosol_free {
            out.all_no_aerosol = Some(Fluxes::default());
            out.clear_no_aerosol = Some(Fluxes::default());
        }
        if let Some(lw) = &self.longwave {
            let (with, without) = self.run_longwave(lw, column, &types, &placed, &scenes, profile.as_ref(), &mut ws.lw)?;
            (out.longwave, out.longwave_no_aerosol) = (Some(with), without);
        }
        if sun.mu.is_empty() || !self.options.shortwave {
            return Ok(out);
        }
        // Slant paths use an effective angle; the energy entering at the top always uses the true one.
        let path: Vec<f64> = sun.mu.iter().map(|&m| if self.options.curvature { (1224.0 * m * m + 1.0).sqrt() / 35.0 } else { m }).collect();
        let weight: Vec<f64> = (0..path.len()).map(|m| sun.weight[m] * sun.mu[m] / path[m]).collect();

        // Gas optics is independent of clouds, aerosol and sun: computed once.
        if let Some(c) = &self.ckd {
            let p_lay: Vec<f64> = (0..nlay).map(|l| atm.p_lay(l)).collect();
            c.optical_depth(&atm.p_lev, &p_lay, &atm.t, &atm.h2o, |n, l| atm.mole_ratio(n, l), &mut ws.gas.absorption, &mut ws.gas.rayleigh);
        } else {
            let (tmin, tmax) = self.gas.temp_limits();
            let p_lay: Vec<f64> = (0..nlay).map(|l| atm.p_lay(l).clamp(self.gas.press_min, self.gas.press_max)).collect();
            let t_lay: Vec<f64> = atm.t.iter().map(|t| t.clamp(tmin, tmax)).collect();
            let mut vmr = vec![0.0; nlay * self.gas.gas_names.len()];
            for (g, name) in self.gas.gas_names.iter().enumerate() {
                let row = &mut vmr[g * nlay..(g + 1) * nlay];
                match name.as_str() {
                    "h2o" => row.copy_from_slice(&atm.h2o),
                    "o3" => row.copy_from_slice(&atm.o3),
                    "co2" => row.fill(atm.co2),
                    "ch4" => row.fill(atm.ch4),
                    "n2o" => row.fill(atm.n2o),
                    "o2" => row.fill(atm.o2),
                    "n2" => row.fill(atm.n2),
                    _ => {}
                }
            }
            self.gas.optical_depth(&atm.p_lev, &p_lay, &t_lay, &vmr, &mut ws.gas);
        }

        let ocean = column.ocean_fraction;
        let mut ad = Vec::with_capacity(ng * sun.mu.len());
        for &m in &sun.mu {
            let o = ocean_albedo(m).0;
            ad.extend(alb_dir.iter().map(|a| (1.0 - ocean) * a + ocean * o));
        }
        let af: Vec<f64> = alb_dif.iter().map(|a| (1.0 - ocean) * a + ocean * 0.06).collect();
        let bc = Boundary { albedo_direct: &ad, albedo_diffuse: &af, solar: &self.spectrum.solar };
        let insolation = sun.insolation * self.options.tsi;
        let clear_layers: Vec<LayerRef> = (0..nlay).map(|l| (0, l)).collect();

        let passes: &[bool] = if self.options.aerosol_free { &[true, false] } else { &[true] };
        for &with_aerosol in passes {
            let aer: &[_] = if with_aerosol { &aerosol } else { &[] };
            match &profile {
                None => self.build_slabs(nlay, aer, &types, &placed, &path, ws),
                Some((p, (r, f))) => self.build_regions(aer, p, atm, r, f, &path, ws),
            }
            let mut clear = Fluxes { toa_down: insolation, ..Default::default() };
            let mut all = clear;
            let mut band = [0.0; N_BAND];
            let (mut par, mut uv) = (0.0, 0.0);
            let sums = |v: [&[f64]; 4]| v.map(|v| v.iter().sum::<f64>());
            let mut add_band = |w: f64, down: &[f64]| {
                for (g, d) in down.iter().enumerate() {
                    for &(b, f) in &self.spectrum.bands[g] {
                        band[b] += w * f * d;
                    }
                    par += w * self.spectrum.par[g] * d;
                    uv += w * self.spectrum.uv[g] * d;
                }
            };
            let share = if profile.is_some() { 0.0 } else { scenes.clear };
            let four = self.options.streams == 4;
            let mut sink = |m: usize, up: &[f64], down: &[f64], dir: &[f64], sup: &[f64]| {
                let f = sums([up, down, dir, sup]);
                clear.add(weight[m], sun.mu[m], f);
                all.add(weight[m] * share, sun.mu[m], f);
                add_band(weight[m] * share, down);
            };
            if four {
                ws.work4.solve_scene(ng, &ws.slabs4, &clear_layers, &path, &bc, true, &mut sink);
            } else {
                ws.work.solve_scene(ng, &ws.slabs, &clear_layers, &path, &bc, true, 0, &mut sink);
            }
            if let Some((_, (r, _))) = &profile {
                let mut sink = |m: usize, up: &[f64], down: &[f64], dir: &[f64], sup: &[f64]| {
                    all.add(weight[m], sun.mu[m], sums([up, down, dir, sup]));
                    add_band(weight[m], down);
                };
                if four {
                    ws.work4.solve_tripleclouds(ng, &ws.slabs4, r, &path, &bc, &mut sink);
                } else {
                    ws.work.solve_tripleclouds(ng, &ws.slabs, r, &path, &bc, &mut sink);
                }
            }
            for (share, members) in &scenes.cloudy {
                let mut layers = clear_layers.clone();
                let mut lowest = 0;
                for &c in members {
                    let r = placed[c].layers.clone();
                    lowest = lowest.max(r.end - 1);
                    for (j, l) in r.enumerate() {
                        layers[l] = (c + 1, j);
                    }
                }
                let mut sink = |m: usize, up: &[f64], down: &[f64], dir: &[f64], sup: &[f64]| {
                    let w = weight[m] * share;
                    all.add(w, sun.mu[m], sums([up, down, dir, sup]));
                    add_band(w, down);
                };
                if four {
                    ws.work4.solve_scene(ng, &ws.slabs4, &layers, &path, &bc, false, &mut sink);
                } else {
                    ws.work.solve_scene(ng, &ws.slabs, &layers, &path, &bc, false, lowest, &mut sink);
                }
            }
            if with_aerosol {
                (out.all, out.clear, out.sfc_down_band, out.par, out.uv) = (all, clear, band, par, uv);
            } else {
                (out.all_no_aerosol, out.clear_no_aerosol) = (Some(all), Some(clear));
            }
        }
        Ok(out)
    }

    fn run_longwave(&self, lw: &Longwave, column: &Column, types: &[Cloud], placed: &[Placed], scenes: &Scenes, profile: Option<&(&CloudProfile, (Regions, Vec<[f64; 2]>))>, ws: &mut LwWorkspace) -> Result<(LwOutput, Option<LwOutput>), String> {
        let atm = &column.atmosphere;
        let ng = lw.ng();
        let Thermal { skin_temperature, emissivity } = column.thermal;
        if !(0.0..=1.0).contains(&emissivity) {
            return Err(format!("surface emissivity {emissivity} outside 0-1"));
        }
        let skin = skin_temperature.unwrap_or_else(|| *atm.level_temperatures().last().unwrap());
        if !(150.0..=355.0).contains(&skin) {
            return Err(format!("surface temperature {skin} K is not plausible"));
        }
        let aerosol = self.aerosol_infrared(lw, column)?;
        let res = self.options.cloud_spectral;
        let layer_optics = |l: usize, g: usize| {
            let p = profile.unwrap().0;
            let path = 1000.0 * (atm.p_lev[l + 1] - atm.p_lev[l]) / crate::gas_optics::GRAVITY / p.fraction[l].min(1.0);
            let mut o = Optics::default();
            for (phase, q, re) in [(Phase::Liquid, p.liquid[l], p.liquid_radius[l]), (Phase::Ice, p.ice[l], p.ice_radius[l])] {
                if q > 0.0 {
                    o += lw.cloud(res, g, phase, q * path, re);
                }
            }
            o
        };
        let sky = match profile {
            Some((_, (r, scaling))) => LwSky::Regions { regions: r, scaling, optics: &layer_optics },
            None => LwSky::Scenes {
                clear: scenes.clear,
                cloudy: &scenes.cloudy,
                clouds: types
                    .iter()
                    .zip(placed)
                    .map(|(c, p)| {
                        // The visible optical depth fixes the amount of water, which fixes the thermal optical depth.
                        let path = self.particles.water_path(c.phase, c.optical_depth, c.effective_radius);
                        LwCloud { layers: p.layers.clone(), share: &p.share, optics: (0..ng).map(|g| lw.cloud(res, g, c.phase, path, c.effective_radius)).collect() }
                    })
                    .collect(),
            },
        };
        let with = lw.run(atm, skin, emissivity, &aerosol, &sky, ws);
        let without = self.options.aerosol_free.then(|| if aerosol.is_empty() { with } else { lw.run(atm, skin, emissivity, &[], &sky, ws) });
        Ok((with, without))
    }

    /// Optics of the aerosol types per layer and band of `table`, not delta-scaled; empty without types. The visible optical depth of a
    /// type fixes its mass in each layer, and the mass its optics.
    fn type_layers<const B: usize>(&self, table: &TypeTable<B>, atm: &Atmosphere, profile: &AerosolProfile, t: &AerosolTypes) -> Result<Vec<[Optics; B]>, String> {
        let all = [t.dust, t.sea_salt, t.sulfate, t.organic_carbon, t.black_carbon];
        if let Some(x) = all.iter().find(|x| !(-1e-6..20.0).contains(*x)) {
            return Err(format!("aerosol optical depth {x} of one type outside 0-20"));
        }
        if all.iter().all(|x| *x <= 0.0) {
            return Ok(vec![]);
        }
        let share = profile.shares(atm)?;
        let mut out = vec![[Optics::default(); B]; share.len()];
        let mut add = |l: usize, tau: f64, o: &[Optics; B]| {
            for (s, o) in out[l].iter_mut().zip(o) {
                *s += Optics { t: tau * o.t, ts: tau * o.ts, tsg: tau * o.tsg };
            }
        };
        if t.dust > 0.0 {
            let wanted = t.dust_mass.filter(|m| *m > 0.0).map_or(DUST_MASS_EXTINCTION, |m| t.dust / m);
            let sizes = dust_sizes(&table.dust_visible, wanted);
            let visible: f64 = sizes.iter().zip(&table.dust_visible).map(|(w, k)| w * k).sum();
            for (l, h) in share.iter().enumerate() {
                for (w, o) in sizes.iter().zip(&table.dust) {
                    add(l, w * t.dust * h / visible, o);
                }
            }
        }
        for (i, tau) in all[1..].iter().enumerate().filter(|(_, x)| **x > 0.0) {
            for (l, h) in share.iter().enumerate() {
                let x = atm.relative_humidity(l) * (TypeTable::<B>::STEPS - 1) as f64;
                let (j, f) = (x as usize, x.fract());
                add(l, tau * h * (1.0 - f), &table.humid[i][j]);
                add(l, tau * h * f, &table.humid[i][j + 1]);
            }
        }
        Ok(out)
    }

    /// Thermal aerosol optics per layer and band, not delta-scaled. Empty when there is none, or when nothing is known about it.
    pub fn aerosol_infrared(&self, lw: &Longwave, column: &Column) -> Result<Vec<[Optics; N_BAND_LW]>, String> {
        let atm = &column.atmosphere;
        let nlay = atm.t.len();
        let mut out = vec![[Optics::default(); N_BAND_LW]; nlay];
        match &column.aerosol {
            AerosolInput::Species(v) => {
                for (l, o) in out.iter_mut().enumerate() {
                    let mass = (atm.p_lev[l + 1] - atm.p_lev[l]) / crate::gas_optics::GRAVITY;
                    let rh = atm.relative_humidity(l);
                    for ((_, sp, bin), q) in MERRA_SPECIES.iter().zip(&v[l]).filter(|(_, q)| **q > 0.0) {
                        for (s, o) in o.iter_mut().zip(lw.particles.merra_bin(*sp, *bin, q * mass, rh)) {
                            *s += o;
                        }
                    }
                }
            }
            AerosolInput::Column { profile, types, .. } => return self.type_layers(self.types_lw.as_ref().unwrap(), atm, profile, types),
            _ => return Ok(vec![]),
        }
        Ok(out)
    }

    /// Many columns in parallel. `input(i)` returns the column and the index of its interval.
    pub fn run_many<F>(&self, n: usize, intervals: &[SolarInterval], input: F) -> Vec<Result<Output, String>>
    where
        F: Fn(usize) -> Result<(Column, usize), String> + Sync,
    {
        (0..n)
            .into_par_iter()
            .map_init(Workspace::default, |ws, i| {
                let (c, k) = input(i)?;
                self.run(&c, intervals.get(k).ok_or("interval index out of range")?, ws)
            })
            .collect()
    }

    /// Aerosol optics per layer and band, not delta-scaled. Empty when there is none.
    fn aerosol_layers(&self, c: &Column) -> Result<Vec<[Optics; N_BAND]>, String> {
        let nlay = c.atmosphere.t.len();
        match &c.aerosol {
            AerosolInput::None => Ok(vec![]),
            AerosolInput::Layers(v) => {
                if v.len() != nlay {
                    return Err(format!("aerosol has {} layers, the atmosphere {nlay}", v.len()));
                }
                let bad = |o: &Optics| !(o.t >= 0.0 && o.ts >= 0.0 && o.ts <= o.t * (1.0 + 1e-9) && o.tsg.abs() <= o.ts && o.t < 100.0);
                if v.iter().flatten().any(bad) {
                    return Err("aerosol layer optics are not physical".into());
                }
                Ok(v.clone())
            }
            AerosolInput::Species(v) => {
                if v.len() != nlay {
                    return Err(format!("aerosol has {} layers, the atmosphere {nlay}", v.len()));
                }
                if let Some(x) = v.iter().flatten().find(|x| !(-1e-12..1e-4).contains(*x)) {
                    return Err(format!("aerosol mixing ratio {x} kg/kg is not plausible"));
                }
                let a = &c.atmosphere;
                Ok((0..nlay)
                    .map(|l| {
                        let mass = (a.p_lev[l + 1] - a.p_lev[l]) / crate::gas_optics::GRAVITY;
                        let rh = a.relative_humidity(l);
                        let mut sum = [Optics::default(); N_BAND];
                        for ((_, sp, bin), q) in MERRA_SPECIES.iter().zip(&v[l]) {
                            if *q > 0.0 {
                                for (s, o) in sum.iter_mut().zip(self.particles.merra_bin(*sp, *bin, q * mass, rh)) {
                                    *s += o;
                                }
                            }
                        }
                        sum
                    })
                    .collect())
            }
            AerosolInput::Column { optics, profile, types } => {
                optics.validate()?;
                let bands = optics.bands(&self.gas);
                // With types, their tables give the spectral shape; the given optical depth, Ångström
                // exponent and single-scattering albedo at 0.55 µm hold.
                let mut layers = if bands[VISIBLE_BAND].t > 0.0 { self.type_layers(&self.types, &c.atmosphere, profile, types)? } else { vec![] };
                if !layers.is_empty() {
                    // Mean wavelength of a band, and the bands of 0.44-0.63 and 0.78-1.24 µm, between which Ångström exponents are compared.
                    let wave = |b: usize| (1e4 / self.gas.band_wavenumber[b].0 * 1e4 / self.gas.band_wavenumber[b].1).sqrt();
                    let (v, n) = (VISIBLE_BAND, VISIBLE_BAND - 2);
                    let slope = |visible: f64, infrared: f64| (infrared / visible).ln() / (wave(n) / wave(v)).ln();
                    let sum = |b: usize| layers.iter().fold((0.0, 0.0), |s, o| (s.0 + o[b].t, s.1 + o[b].ts));
                    let (t, ts) = sum(v);
                    let bend = slope(bands[v].t, bands[n].t) - slope(t, sum(n).0);
                    let extinction: [f64; N_BAND] = std::array::from_fn(|b| bands[v].t / t * (wave(b).min(2.0) / wave(v)).powf(bend));
                    // Absorption: that of the types, up to doubled, and what is still missing spread evenly over the spectrum.
                    let (wanted, own) = ((bands[v].t - bands[v].ts) / bands[v].t, (t - ts) / t);
                    let times = if own > 0.0 { (wanted / own).min(2.0) } else { 0.0 };
                    let rest = (wanted - times * own).max(0.0);
                    for o in &mut layers {
                        for (o, e) in o.iter_mut().zip(extinction) {
                            let (t, g) = (e * o.t, if o.ts > 0.0 { o.tsg / o.ts } else { 0.0 });
                            let ts = (t * (1.0 - rest) - times * e * (o.t - o.ts)).max(0.0);
                            *o = Optics { t, ts, tsg: ts * g };
                        }
                    }
                    return Ok(layers);
                }
                let w = profile.shares(&c.atmosphere)?;
                Ok(w.iter()
                    .map(|w| bands.map(|o| Optics { t: o.t * w, ts: o.ts * w, tsg: o.tsg * w }))
                    .collect())
            }
        }
    }

    /// Check the clouds and assign each one to model layers.
    fn place(&self, clouds: &[Cloud], atm: &Atmosphere) -> Result<Vec<Placed>, String> {
        let nlay = atm.t.len();
        let mut out: Vec<Placed> = vec![];
        for c in clouds {
            if !(0.0..=1.0).contains(&c.fraction) {
                return Err(format!("cloud fraction {} outside 0-1 (is it in percent?)", c.fraction));
            }
            if !(0.0..=1000.0).contains(&c.optical_depth) {
                return Err(format!("cloud optical depth {} outside 0-1000", c.optical_depth));
            }
            let (lo, hi) = self.particles.radius_limits(c.phase);
            if !(lo..=hi).contains(&c.effective_radius) {
                return Err(format!("{:?} cloud effective radius {} µm outside {lo}-{hi}", c.phase, c.effective_radius));
            }
            if !(0.0..=10.0).contains(&c.inhomogeneity) {
                return Err(format!("cloud inhomogeneity {} outside 0-10", c.inhomogeneity));
            }
            if !(c.top_pressure > 0.0 && c.base_pressure > c.top_pressure) {
                return Err(format!("cloud top {} Pa must be above its base {} Pa", c.top_pressure, c.base_pressure));
            }
            let first = (0..nlay).find(|&l| atm.p_lay(l) >= c.top_pressure);
            let last = (0..nlay).rev().find(|&l| atm.p_lay(l) <= c.base_pressure);
            let layers = match (first, last) {
                (Some(a), Some(b)) if a <= b => a..b + 1,
                // Thinner than a layer, or below the surface: use the layer nearest its middle.
                _ => {
                    let mid = 0.5 * (c.top_pressure + c.base_pressure);
                    let l = (0..nlay).find(|&l| atm.p_lev[l + 1] >= mid).unwrap_or(nlay - 1);
                    l..l + 1
                }
            };
            let dp = |l: usize| atm.p_lev[l + 1] - atm.p_lev[l];
            let sum: f64 = layers.clone().map(dp).sum();
            out.push(Placed { share: layers.clone().map(|l| dp(l) / sum).collect(), layers, group: usize::MAX });
        }
        // Clouds that share a layer belong to the same height group and exclude each other.
        let mut order: Vec<usize> = (0..out.len()).collect();
        order.sort_by_key(|&i| out[i].layers.start);
        let (mut group, mut end) = (0, 0);
        for i in order {
            if out[i].layers.start >= end {
                group += 1;
            }
            end = end.max(out[i].layers.end);
            out[i].group = group;
        }
        Ok(out)
    }

    /// Cloud combinations and the fraction of sky each one covers.
    fn scenes(&self, clouds: &[Cloud], placed: &[Placed]) -> Result<Scenes, String> {
        let mut ids: Vec<usize> = (0..clouds.len()).collect();
        ids.sort_by_key(|&i| placed[i].layers.start);
        let mut groups: Vec<Vec<usize>> = vec![];
        if self.options.overlap == Overlap::Exclusive {
            if !ids.is_empty() {
                groups.push(ids);
            }
        } else {
            for i in ids {
                match groups.last_mut() {
                    Some(g) if placed[g[0]].group == placed[i].group => g.push(i),
                    _ => groups.push(vec![i]),
                }
            }
        }
        // Cover of each group; allow rounding noise in the input.
        let mut cover = vec![];
        for g in &groups {
            let f: f64 = g.iter().map(|&i| clouds[i].fraction).sum();
            // At given heights the covers are separate measurements, so a sum above 1 in one height group (thin
            // air over high ground) only means overlap; it is capped at full cover below.
            if f > 1.001 && self.options.overlap == Overlap::Exclusive {
                return Err(format!(
                    "fractions of mutually exclusive cloud types add up to {f:.3}; use random or maximum overlap if they are covers at different heights"
                ));
            }
            cover.push((f, 1.0 / f.max(1.0)));
        }
        let mut cloudy: Vec<(f64, Vec<usize>)> = vec![];
        let mut clear;
        if self.options.overlap == Overlap::Maximum {
            // Every group fills [0, cover] of the sky; cut the sky at all type boundaries.
            let mut cuts = vec![0.0];
            for (g, c) in groups.iter().zip(&cover) {
                let mut x = 0.0;
                for &i in g {
                    x += clouds[i].fraction * c.1;
                    cuts.push(x);
                }
            }
            cuts.sort_by(f64::total_cmp);
            clear = 1.0 - cuts.last().unwrap();
            for w in cuts.windows(2) {
                if w[1] - w[0] < 1e-12 {
                    continue;
                }
                let mid = 0.5 * (w[0] + w[1]);
                let mut members = vec![];
                for (g, c) in groups.iter().zip(&cover) {
                    let mut x = 0.0;
                    for &i in g {
                        x += clouds[i].fraction * c.1;
                        if mid < x {
                            members.push(i);
                            break;
                        }
                    }
                }
                cloudy.push((w[1] - w[0], members));
            }
        } else {
            let n: usize = groups.iter().map(|g| g.len() + 1).product();
            if n > 4096 {
                return Err(format!("{n} cloud combinations; merge some cloud types"));
            }
            cloudy.push((1.0, vec![]));
            for (g, c) in groups.iter().zip(&cover) {
                let mut next = vec![];
                for (w, m) in &cloudy {
                    let free = 1.0 - c.0 * c.1;
                    if free > 0.0 {
                        next.push((w * free, m.clone()));
                    }
                    for &i in g {
                        let mut m = m.clone();
                        m.push(i);
                        next.push((w * clouds[i].fraction * c.1, m));
                    }
                }
                cloudy = next;
            }
            clear = 0.0;
            cloudy.retain(|(w, m)| {
                if m.is_empty() {
                    clear += w;
                }
                !m.is_empty() && *w > 0.0
            });
        }
        clear = clear.max(0.0);
        // Neighbours in the list differ as high up as possible: the solver keeps everything below the first difference.
        cloudy.sort_by_cached_key(|(_, m)| {
            let mut k: Vec<(std::cmp::Reverse<usize>, usize)> = m.iter().map(|&c| (std::cmp::Reverse(placed[c].layers.end), c)).collect();
            k.sort();
            k
        });
        Ok(Scenes { clear, cloudy })
    }

    /// Slab 0 is the cloud-free column; slab i + 1 holds the layers of cloud i.
    fn build_slabs(&self, nlay: usize, aer: &[[Optics; N_BAND]], clouds: &[Cloud], placed: &[Placed], mu: &[f64], ws: &mut Workspace) {
        let (ng, four) = (self.spectrum.ng, self.options.streams == 4);
        let count = clouds.len() + 1;
        if four && ws.slabs4.len() < count {
            ws.slabs4.resize_with(count, Slab4::default);
        }
        if !four && ws.slabs.len() < count {
            ws.slabs.resize_with(count, Slab::default);
        }
        let haze: Vec<Vec<Optics>> = aer.iter().map(|a| self.spectrum.optics(a)).collect();
        for s in 0..count {
            let layers = if s == 0 { 0..nlay } else { placed[s - 1].layers.clone() };
            let cloud: Option<Vec<Optics>> = (s > 0).then(|| {
                let c = &clouds[s - 1];
                let path = self.particles.water_path(c.phase, c.optical_depth, c.effective_radius);
                (0..ng).map(|g| self.cloud_at(g, c.phase, path, c.effective_radius)).collect()
            });
            let n = layers.len();
            if four { ws.slabs4[s].resize(n, ng) } else { ws.slabs[s].resize(n, ng) }
            for (j, l) in layers.enumerate() {
                let share = if s == 0 { 0.0 } else { placed[s - 1].share[j] };
                self.fill(ws, s, j, l, haze.get(l).map(Vec::as_slice), cloud.as_deref().map(|c| (c, share)));
            }
            if four { ws.slabs4[s].solve(ng, mu) } else { ws.slabs[s].two_stream(ng, mu) }
        }
    }

    /// Cloud optics of a g-point; the RRTMGP tables also come by band.
    fn cloud_at(&self, g: usize, phase: Phase, path: f64, radius: f64) -> Optics {
        let (lo, hi) = self.particles.radius_limits(phase);
        let band = self.ckd.is_none() && self.options.cloud_spectral == CloudSpectral::Band;
        let (res, i) = if band { (CloudSpectral::Band, self.gas.band_of_g[g]) } else { (CloudSpectral::GPoint, g) };
        self.particles.cloud(res, i, phase, path, radius.clamp(lo, hi))
    }

    /// Optical properties of layer `j` of slab `s`: gas of model layer `l`, aerosol, and a multiple of a cloud. Delta scaling is linear in
    /// optical depth, so one scaling of the cloud serves all layers.
    fn fill(&self, ws: &mut Workspace, s: usize, j: usize, l: usize, haze: Option<&[Optics]>, cloud: Option<(&[Optics], f64)>) {
        let ng = self.spectrum.ng;
        let (abs, ray) = (&ws.gas.absorption[l * ng..(l + 1) * ng], &ws.gas.rayleigh[l * ng..(l + 1) * ng]);
        for g in 0..ng {
            let a = haze.map_or_else(Optics::default, |h| h[g]);
            let (c, f) = cloud.map_or((Optics::default(), 0.0), |(c, f)| (c[g], f));
            let extinction = abs[g] + ray[g] + a.t + f * c.t;
            if self.options.streams == 4 {
                let (x, y) = (moments(a), moments(c));
                let sum: Moments = std::array::from_fn(|i| x[i] + f * y[i]);
                ws.slabs4[s].set(ng, j, g, abs[g], ray[g], sum, extinction);
            } else {
                let (mut o, d, at) = (a.delta_scaled(), c.delta_scaled(), j * ng + g);
                o += Optics { t: f * d.t, ts: f * d.ts, tsg: f * d.tsg };
                let (t, ts) = (abs[g] + ray[g] + o.t, ray[g] + o.ts);
                let slab = &mut ws.slabs[s];
                slab.tau[at] = t;
                slab.ssa[at] = if t > 0.0 { ts / t } else { 0.0 };
                slab.g[at] = if ts > 0.0 { o.tsg / ts } else { 0.0 };
                slab.tau_true[at] = extinction;
            }
        }
    }
}

impl Model {
    /// In-cloud optics of a profile layer (liquid + ice, not delta-scaled); `g = None` for the visible band.
    fn profile_optics(&self, p: &CloudProfile, atm: &Atmosphere, l: usize, g: Option<usize>) -> Optics {
        let path = 1000.0 * (atm.p_lev[l + 1] - atm.p_lev[l]) / crate::gas_optics::GRAVITY / p.fraction[l].min(1.0);
        let mut o = Optics::default();
        for (phase, q, re) in [(Phase::Liquid, p.liquid[l], p.liquid_radius[l]), (Phase::Ice, p.ice[l], p.ice_radius[l])] {
            if q > 0.0 {
                o += match g {
                    Some(g) => self.cloud_at(g, phase, q * path, re),
                    None => {
                        let (lo, hi) = self.particles.radius_limits(phase);
                        self.particles.cloud(CloudSpectral::Band, VISIBLE_BAND, phase, q * path, re.clamp(lo, hi))
                    }
                };
            }
        }
        o
    }

    /// Slab 0 is the cloud-free column; slabs 1 and 2 are the thin and thick cloudy regions.
    fn build_regions(&self, aer: &[[Optics; N_BAND]], p: &CloudProfile, atm: &Atmosphere, r: &Regions, scaling: &[[f64; 2]], path: &[f64], ws: &mut Workspace) {
        let (ng, nlay, four) = (self.spectrum.ng, r.fraction.len(), self.options.streams == 4);
        self.build_slabs(nlay, aer, &[], &[], path, ws);
        if four && ws.slabs4.len() < 3 {
            ws.slabs4.resize_with(3, Slab4::default);
        }
        if !four && ws.slabs.len() < 3 {
            ws.slabs.resize_with(3, Slab::default);
        }
        let n = r.cloudy.iter().flatten().count();
        for k in 1..3 {
            if four { ws.slabs4[k].resize(n, ng) } else { ws.slabs[k].resize(n, ng) }
        }
        for (l, j) in r.cloudy.iter().enumerate().filter_map(|(l, j)| j.map(|j| (l, j))) {
            let cloud: Vec<Optics> = (0..ng).map(|g| self.profile_optics(p, atm, l, Some(g))).collect();
            let haze = aer.get(l).map(|a| self.spectrum.optics(a));
            for k in 0..2 {
                self.fill(ws, k + 1, j, l, haze.as_deref(), Some((&cloud, scaling[l][k])));
            }
        }
        for k in 1..3 {
            if four { ws.slabs4[k].solve(ng, path) } else { ws.slabs[k].two_stream(ng, path) }
        }
    }
}

struct Scenes {
    clear: f64,
    cloudy: Vec<(f64, Vec<usize>)>,
}
