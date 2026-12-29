//! Python bindings. Shapes, broadcasting and defaults are handled in `aktina/__init__.py`.

use aktina::*;
use numpy::{IntoPyArray, PyArray1, PyArray2, PyArrayMethods, PyReadonlyArray1, PyReadonlyArray2, PyReadonlyArray3};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

/// Columns of `scalars`, in order. NaN in any of them marks a missing column.
const N_SCALAR: usize = 19;
/// Per cloud type: fraction, optical depth, effective radius (µm), ice flag, top and base (Pa), inhomogeneity.
const N_CLOUD: usize = 7;
const N_FLUX: usize = 5;
/// Longwave: all sky then clear sky, each toa_up, sfc_down, sfc_up.
const N_LW: usize = 6;

#[pyclass]
struct Solver(Model);

#[pymethods]
impl Solver {
    #[new]
    fn new(tsi: f64, angles: Option<usize>, overlap: &str, aerosol_free: bool, curvature: bool, longwave: bool, streams: usize, rrtmgp: bool) -> PyResult<Self> {
        let overlap = match overlap {
            "exclusive" => Overlap::Exclusive,
            "random" => Overlap::Random,
            "maximum" => Overlap::Maximum,
            o => return Err(PyValueError::new_err(format!("unknown overlap '{o}': use exclusive, random or maximum"))),
        };
        Model::new(Options { tsi, angles, overlap, aerosol_free, curvature, longwave, streams, gases: if rrtmgp { Gases::Rrtmgp } else { Gases::EcCkd }, ..Default::default() }).map(Self).map_err(PyValueError::new_err)
    }

    /// Returns fluxes `(n, 20)` = [all, clear, all without aerosol, clear without aerosol] ×
    /// [toa_down, toa_up, sfc_down, sfc_direct, sfc_up] all-sky band fluxes `(n, 14)`,
    /// the daylight fraction and longwave fluxes `(n, 6)` (NaN when not requested).
    #[allow(clippy::too_many_arguments, clippy::type_complexity)]
    fn run<'py>(
        &self,
        py: Python<'py>,
        intervals: PyReadonlyArray2<'py, f64>,
        slot: Option<(f64, f64)>,
        which: PyReadonlyArray1<'py, i64>,
        scalars: PyReadonlyArray2<'py, f64>,
        clouds: PyReadonlyArray3<'py, f64>,
        profile: Option<(PyReadonlyArray2<'py, f64>, PyReadonlyArray2<'py, f64>, PyReadonlyArray2<'py, f64>, PyReadonlyArray2<'py, f64>)>,
        aerosol_weights: Option<PyReadonlyArray2<'py, f64>>,
    ) -> PyResult<(Bound<'py, PyArray2<f64>>, Bound<'py, PyArray2<f64>>, Bound<'py, PyArray1<f64>>, Bound<'py, PyArray2<f64>>)> {
        let err = |e: String| PyValueError::new_err(e);
        let contiguous = |_| PyValueError::new_err("arrays must be C-contiguous");
        let n = scalars.as_array().nrows();
        let nc = clouds.as_array().shape()[1];
        if scalars.as_array().ncols() != N_SCALAR || clouds.as_array().shape() != [n, nc, N_CLOUD] || which.len()? != n {
            return Err(err("inconsistent array shapes".into()));
        }
        let iv = intervals.as_array();
        let sun = iv
            .rows()
            .into_iter()
            .map(|r| if r[1] > r[0] { SolarInterval::with_slot(r[0], r[1], slot) } else { Ok(SolarInterval::instant(r[0])) })
            .collect::<Result<Vec<_>, _>>()
            .map_err(err)?;
        let (sc, cl, wh) = (scalars.as_slice().map_err(contiguous)?, clouds.as_slice().map_err(contiguous)?, which.as_slice().map_err(contiguous)?);
        let nl = profile.as_ref().map_or(0, |p| p.1.as_array().ncols());
        let prof = match &profile {
            Some((p, t, q, o)) => {
                if p.as_array().shape() != [n, nl + 1] || [t, q, o].iter().any(|a| a.as_array().shape() != [n, nl]) {
                    return Err(err("profiles need shapes (n, layers + 1) for pressure and (n, layers) otherwise".into()));
                }
                Some((p.as_slice().map_err(contiguous)?, t.as_slice().map_err(contiguous)?, q.as_slice().map_err(contiguous)?, o.as_slice().map_err(contiguous)?))
            }
            None => None,
        };
        let nw = if nl > 0 { nl } else { 0 };
        let weights = match &aerosol_weights {
            Some(w) if nw > 0 && w.as_array().shape() == [n, nw] => Some(w.as_slice().map_err(contiguous)?),
            Some(_) => return Err(err("aerosol_weights needs a full profile and shape (n, layers)".into())),
            None => None,
        };
        const MISSING: &str = "\0missing";
        let model = &self.0;
        let build = |i: usize| -> Result<(Column, usize), String> {
            let s = &sc[i * N_SCALAR..(i + 1) * N_SCALAR];
            let c = &cl[i * nc * N_CLOUD..(i + 1) * nc * N_CLOUD];
            if s.iter().chain(c).any(|v| v.is_nan()) {
                return Err(MISSING.into());
            }
            let k = wh[i] as usize;
            let (lat, lon) = (s[0], s[1]);
            let mut descending = false;
            let mut atmosphere = match prof {
                Some((p, t, q, o)) => {
                    let (p, r) = (&p[i * (nl + 1)..(i + 1) * (nl + 1)], i * nl..(i + 1) * nl);
                    if p.iter().chain(&t[r.clone()]).chain(&q[r.clone()]).chain(&o[r.clone()]).any(|v| v.is_nan()) {
                        return Err(MISSING.into());
                    }
                    descending = p[0] > p[nl];
                    Atmosphere::from_layers(p, &t[r.clone()], &q[r.clone()], &o[r])?
                }
                None => {
                    let iv = &sun[k];
                    let mut a = Atmosphere::standard(lat, solar::day_of_year(0.5 * (iv.start + iv.end)), s[2])?;
                    if s[3] >= 0.0 {
                        a.set_surface_temperature(s[3])?;
                    }
                    a
                }
            };
            // Negative means "not given": keep what the profile or standard atmosphere has.
            if s[4] >= 0.0 {
                atmosphere.set_water_path(s[4])?;
            }
            if s[5] >= 0.0 {
                atmosphere.set_ozone_column(s[5])?;
            }
            atmosphere.co2 = s[13];
            let aerosol = if s[6] == 0.0 && s[17] == 0.0 {
                AerosolInput::None
            } else {
                AerosolInput::Column {
                    optics: Aerosol::single(0.55, s[6], s[7], s[8], s[9]),
                    profile: match weights {
                        Some(w) => {
                            let mut w = w[i * nl..(i + 1) * nl].to_vec();
                            if descending { w.reverse() }
                            AerosolProfile::Weights(w)
                        }
                        None => AerosolProfile::ScaleHeight(s[12]),
                    },
                    types: AerosolTypes { dust: s[17], dust_mass: (s[18] > 0.0).then_some(s[18]), ..Default::default() },
                }
            };
            let clouds = c
                .chunks_exact(N_CLOUD)
                .map(|c| Cloud {
                    fraction: c[0],
                    optical_depth: c[1],
                    effective_radius: c[2],
                    phase: if c[3] > 0.5 { Phase::Ice } else { Phase::Liquid },
                    top_pressure: c[4],
                    base_pressure: c[5],
                    inhomogeneity: c[6],
                })
                .collect();
            let surface = Surface::VisNir { vis_direct: s[10], vis_diffuse: s[10], nir_direct: s[11], nir_diffuse: s[11] };
            Ok((Column { lat, lon, atmosphere, aerosol, clouds: Clouds::Types(clouds), surface, ocean_fraction: s[14], thermal: Thermal { skin_temperature: (s[15] >= 0.0).then_some(s[15]), emissivity: s[16] } }, k))
        };
        let out = py.detach(|| model.run_many(n, &sun, build));
        let mut lw = vec![f64::NAN; n * N_LW];
        let (mut f, mut b, mut d) = (vec![f64::NAN; n * 4 * N_FLUX], vec![f64::NAN; n * 14], vec![f64::NAN; n]);
        for (i, o) in out.into_iter().enumerate() {
            match o {
                Ok(o) => {
                    for (j, x) in [Some(o.all), Some(o.clear), o.all_no_aerosol, o.clear_no_aerosol].into_iter().enumerate() {
                        if let Some(x) = x {
                            let at = (i * 4 + j) * N_FLUX;
                            f[at..at + N_FLUX].copy_from_slice(&[x.toa_down, x.toa_up, x.sfc_down, x.sfc_direct, x.sfc_up]);
                        }
                    }
                    b[i * 14..(i + 1) * 14].copy_from_slice(&o.sfc_down_band);
                    d[i] = o.daylight_fraction;
                    if let Some(l) = o.longwave {
                        for (j, x) in [l.all, l.clear].into_iter().enumerate() {
                            lw[i * N_LW + j * 3..][..3].copy_from_slice(&[x.toa_up, x.sfc_down, x.sfc_up]);
                        }
                    }
                }
                Err(e) if e == MISSING => {}
                Err(e) => return Err(PyValueError::new_err(format!("column {i}: {e}"))),
            }
        }
        Ok((f.into_pyarray(py).reshape([n, 4 * N_FLUX])?, b.into_pyarray(py).reshape([n, 14])?, d.into_pyarray(py), lw.into_pyarray(py).reshape([n, N_LW])?))
    }
}

#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<Solver>()?;
    m.add("__version__", env!("CARGO_PKG_VERSION"))
}
