"""aktina: fast radiative transfer, solar (shortwave) and longwave (thermal).

    >>> import aktina
    >>> out = aktina.run("2020-07", lat=38.0, lon=23.7, interval="month",
    ...                  water_vapour=22, ozone=320, aod=0.18, ssa=0.94, asymmetry=0.7, albedo=0.18,
    ...                  cloud_fraction=[0.10, 0.05, 0.08], cloud_optical_depth=[8, 6, 2])
    >>> out["ssr"], out["ssr_net"], out["toa_down"], out["toa_net"]
"""
from __future__ import annotations

import numpy as np

from ._core import Solver, __version__

__all__ = ["run", "run_dataset", "BAND_EDGES_UM", "__version__"]

#: Wavelength limits (µm) of the 14 bands of ``ssr_band``. Exact with ``gas_tables="rrtmgp"``; with "ecckd" the near-infrared is shared out
#: by the solar spectrum at the top of the atmosphere.
BAND_EDGES_UM = 1e4 / np.array([[820, 2680], [2680, 3250], [3250, 4000], [4000, 4650], [4650, 5150], [5150, 6150],
                                [6150, 7700], [7700, 8050], [8050, 12850], [12850, 16000], [16000, 22650],
                                [22650, 29000], [29000, 38000], [38000, 50000]])[:, ::-1]

_LOW, _MID, _HIGH = (10.0, 0.0, 80000.0, 90000.0), (10.0, 0.0, 54000.0, 62000.0), (30.0, 1.0, 25000.0, 35000.0)
_SECONDS = {"hour": 3600.0, "3hour": 10800.0, "day": 86400.0}


def _intervals(time, interval, label):
    t = np.asarray(time)
    if t.dtype.kind in "OUS":
        t = t.astype("datetime64")
    if t.dtype.kind != "M":
        raise TypeError("time must be datetime64, datetime or ISO strings (UTC)")
    if np.isnat(t).any():
        raise ValueError("time contains NaT")
    if interval == "month":
        m = t.astype("datetime64[M]")
        a, b = m.astype("datetime64[s]").astype("f8"), (m + np.timedelta64(1, "M")).astype("datetime64[s]").astype("f8")
        return np.stack([a, b], -1)
    s = t.astype("datetime64[ms]").astype("f8") / 1e3
    if interval == "instant":
        return np.stack([s, s], -1)
    try:
        d = _SECONDS[interval] if isinstance(interval, str) else float(interval)
    except KeyError:
        raise ValueError(f"interval must be 'hour', '3hour', 'day', 'month', 'instant' or seconds, not {interval!r}") from None
    if not d > 0:
        raise ValueError("interval must be positive")
    try:
        s = s - {"start": 0.0, "center": 0.5, "end": 1.0}[label] * d
    except KeyError:
        raise ValueError("label must be 'start', 'center' or 'end'") from None
    return np.stack([s, s + d], -1)


def run(time, lat, lon, *, interval="hour", label="start", utc_slot=None,
        surface_pressure=101325.0, temperature_2m=None, water_vapour=None, ozone=None, co2=420e-6,
        aod=0.0, ssa=0.95, asymmetry=0.70, angstrom=1.3, aerosol_scale_height=2000.0, aerosol_weights=None,
        albedo=None, albedo_vis=None, albedo_nir=None,
        cloud_fraction=None, cloud_optical_depth=None, cloud_effective_radius=None, cloud_ice=None,
        cloud_top_pressure=None, cloud_base_pressure=None, cloud_inhomogeneity=0.0, ocean_fraction=0.0,
        p_lev=None, temperature=None, specific_humidity=None, ozone_mmr=None,
        longwave=False, skin_temperature=None, emissivity=0.98, dust_aod=0.0, dust_mass=None,
        overlap="exclusive", tsi=1361.0, angles=None, aerosol_free=False, curvature=True,
        streams=4, gas_tables="ecckd"):
    """Interval-mean solar fluxes (W m-2, night included) for many columns in parallel.

    All location, atmosphere, aerosol and surface arguments broadcast against each other; the output
    has the broadcast shape. A NaN in any input of a column gives NaN output for that column.

    time : datetime64 or ISO string, UTC
    interval : "hour", "3hour", "day", "month", "instant" or a length in seconds
    label : where ``time`` sits in the interval, "start" (default), "center" (MERRA-2) or "end" (ERA5)
    utc_slot : (h0, h1); average only these UTC hours of every day (monthly-mean diurnal cycles)
    surface_pressure : Pa.  temperature_2m : K.  water_vapour : kg m-2 (mm).  ozone : Dobson units
    aod, ssa, asymmetry : column aerosol at 0.55 µm.  angstrom : Ångström exponent
    albedo : broadband surface albedo, or albedo_vis / albedo_nir split at 0.7 µm
    cloud_* : last axis is the cloud type. ``cloud_optical_depth`` is in-cloud, at 0.6 µm. With three
        types and nothing else given they are low liquid, middle liquid and high ice cloud.
        Radii in µm, pressures in Pa; inhomogeneity is the fractional standard deviation of optical depth
    ocean_fraction : share of open water, whose albedo depends on the sun; albedo describes the rest
    p_lev, temperature, specific_humidity, ozone_mmr : full profiles on the last axis (Pa, K, kg/kg,
        kg/kg; p_lev has one more value), either order; replaces the standard atmosphere
    longwave : also compute longwave radiation. Give water_vapour and temperature_2m (or a full profile)
    streams : 4 or 2, of the solar solver.  gas_tables : "ecckd" or "rrtmgp"
    dust_aod : dust part of ``aod``, for longwave.  dust_mass : kg m-2, gives the particle size
    skin_temperature : K, of the surface itself (default: the air above it).  emissivity : of the surface
    overlap : "exclusive" (satellite cloud types), "random" (reanalysis covers) or "maximum"
    aerosol_free : also return ``*_noaer`` fluxes, for aerosol radiative effects

    Returns a dict: ssr, ssr_direct, ssr_diffuse, ssr_up, ssr_net, toa_down, toa_up, toa_net, the same
    with ``_clear`` (no clouds), ssr_band (last axis: BAND_EDGES_UM) and daylight_fraction.
    With longwave: lw_down, lw_up, lw_net (at the surface, net positive down), olr (outgoing at the top),
    the same with ``_clear``, and net_surface and net_toa (solar + longwave, positive down).
    """
    if gas_tables not in ("ecckd", "rrtmgp"):
        raise ValueError("gas_tables must be 'ecckd' or 'rrtmgp'")
    if (albedo is None) == (albedo_vis is None and albedo_nir is None):
        raise ValueError("give either albedo, or both albedo_vis and albedo_nir")
    if albedo is None and (albedo_vis is None or albedo_nir is None):
        raise ValueError("give both albedo_vis and albedo_nir")
    vis, nir = (albedo, albedo) if albedo is not None else (albedo_vis, albedo_nir)
    # -1 = "not given"; user values are checked first so that a real negative is an error.
    def optional(v, name):
        if v is None:
            return -1.0
        v = np.asarray(v, "f8")
        if (v < 0).any():
            raise ValueError(f"{name} must not be negative")
        return v
    if (np.asarray(aod, "f8") < 0).any():
        raise ValueError("aod must not be negative")
    iv = _intervals(time, interval, label)
    cols = [lat, lon, surface_pressure, optional(temperature_2m, "temperature_2m"), optional(water_vapour, "water_vapour"),
            optional(ozone, "ozone"), aod, ssa, asymmetry, angstrom, vis, nir, aerosol_scale_height, co2, ocean_fraction,
            optional(skin_temperature, "skin_temperature"), emissivity, dust_aod, optional(dust_mass, "dust_mass")]
    cols = [np.asarray(c, "f8") for c in cols]

    clouds = {"fraction": cloud_fraction, "tau": cloud_optical_depth, "re": cloud_effective_radius,
              "ice": cloud_ice, "top": cloud_top_pressure, "base": cloud_base_pressure,
              "inhom": cloud_inhomogeneity if cloud_fraction is not None else None}
    clouds = {k: np.asarray(v, "f8") for k, v in clouds.items() if v is not None}
    if clouds and not {"fraction", "tau"} <= clouds.keys():
        raise ValueError("clouds need both cloud_fraction and cloud_optical_depth")
    nc = max((v.shape[-1] if v.ndim else 1 for v in clouds.values()), default=0)
    if clouds:
        clouds = {k: v if v.ndim else v[None] for k, v in clouds.items()}
        given = {"re", "ice", "top", "base"} & clouds.keys()
        if len(given) < 4:
            if nc != 3:
                raise ValueError("defaults exist only for three types (low, middle, high); give cloud_effective_radius, "
                                 "cloud_ice, cloud_top_pressure and cloud_base_pressure")
            for j, k in enumerate(("re", "ice", "top", "base")):
                clouds.setdefault(k, np.array([_LOW[j], _MID[j], _HIGH[j]]))

    prof = [p_lev, temperature, specific_humidity, ozone_mmr]
    if any(p is not None for p in prof):
        if any(p is None for p in prof):
            raise ValueError("a full profile needs p_lev, temperature, specific_humidity and ozone_mmr")
        prof = [np.asarray(p, "f8") for p in prof]
        if temperature_2m is not None:
            raise ValueError("temperature_2m only applies to the standard atmosphere")
    else:
        prof = None

    lead = [c.shape for c in cols] + [iv.shape[:-1]] + [v.shape[:-1] for v in clouds.values()]
    lead += [p.shape[:-1] for p in prof] if prof else []
    if aerosol_weights is not None:
        aerosol_weights = np.asarray(aerosol_weights, "f8")
        lead.append(aerosol_weights.shape[:-1])
    shape = np.broadcast_shapes(*lead)
    n = int(np.prod(shape, dtype=int))

    def flat(a, tail=()):
        return np.ascontiguousarray(np.broadcast_to(a, shape + tail).reshape((n,) + tail))

    unique, which = np.unique(iv.reshape(-1, 2), axis=0, return_inverse=True)
    which = flat(np.asarray(which).reshape(iv.shape[:-1])).astype("i8")
    scalars = np.stack([flat(c) for c in cols], -1)
    cl = np.empty((n, nc, 7))
    for j, k in enumerate(("fraction", "tau", "re", "ice", "top", "base", "inhom")):
        if nc:
            cl[..., j] = flat(clouds[k], (nc,))
    pr = tuple(flat(p, p.shape[-1:]) for p in prof) if prof else None
    w = flat(aerosol_weights, aerosol_weights.shape[-1:]) if aerosol_weights is not None else None

    solver = Solver(float(tsi), angles, overlap, bool(aerosol_free), bool(curvature), bool(longwave), int(streams), gas_tables == "rrtmgp")
    f, band, day, lw = solver.run(np.ascontiguousarray(unique), utc_slot, which, scalars, cl, pr, w)
    f = f.reshape(shape + (4, 5))
    out = {}
    for j, tag in enumerate(("", "_clear", "_noaer", "_clear_noaer")[: 4 if aerosol_free else 2]):
        toa_down, toa_up, down, direct, up = np.moveaxis(f[..., j, :], -1, 0)
        out |= {"ssr" + tag: down, "ssr_direct" + tag: direct, "ssr_diffuse" + tag: down - direct, "ssr_up" + tag: up,
                "ssr_net" + tag: down - up, "toa_up" + tag: toa_up, "toa_net" + tag: toa_down - toa_up}
        if not tag:
            out["toa_down"] = toa_down
    if longwave:
        lw = lw.reshape(shape + (2, 3))
        for j, tag in enumerate(("", "_clear")):
            olr, down, up = np.moveaxis(lw[..., j, :], -1, 0)
            out |= {"lw_down" + tag: down, "lw_up" + tag: up, "lw_net" + tag: down - up, "olr" + tag: olr,
                    "net_surface" + tag: out["ssr_net" + tag] + down - up, "net_toa" + tag: out["toa_net" + tag] - olr}
    out["ssr_band"] = band.reshape(shape + (14,))
    out["daylight_fraction"] = day.reshape(shape)
    return {k: v[()] if v.ndim == 0 else v for k, v in out.items()}


def run_dataset(ds, *, cloud_dim="cloud", layer_dim="layer", level_dim="level", **options):
    """`run` for an xarray.Dataset whose variables carry the argument names of `run`.

    ``time``, ``lat`` and ``lon`` may be coordinates. Returns a Dataset on the same dimensions.
    """
    import xarray as xr

    names = set(run.__kwdefaults__) - {"interval", "label", "utc_slot", "overlap", "tsi", "angles", "aerosol_free", "curvature", "longwave", "streams", "gas_tables"}
    unknown = set(ds.data_vars) - names - {"time", "lat", "lon"}
    if unknown:
        raise ValueError(f"variables not understood: {sorted(unknown)}; expected names: {sorted(names)}")
    own = {cloud_dim, layer_dim, level_dim}
    arrays = {k: ds[k] for k in ("time", "lat", "lon", *ds.data_vars) if k in ds}
    for k in ("time", "lat", "lon"):
        if k not in arrays:
            raise ValueError(f"dataset has no '{k}'")
    # Output dimensions: in the order of the variable that has most of them, then any others.
    dims = []
    for a in sorted(arrays.values(), key=lambda a: -len(set(a.dims) - own)):
        dims += [d for d in a.dims if d not in own and d not in dims]
    size = {d: ds.sizes[d] for d in dims}
    args = {}
    for k, a in arrays.items():
        tail = [d for d in a.dims if d in own]
        if len(tail) > 1:
            raise ValueError(f"'{k}' has more than one vertical or cloud dimension")
        a = a.transpose(*[d for d in dims if d in a.dims], *tail)
        args[k] = a.values.reshape([size[d] if d in a.dims else 1 for d in dims] + [ds.sizes[d] for d in tail])
    out = run(args.pop("time"), args.pop("lat"), args.pop("lon"), **args, **options)
    coords = {k: v for k, v in ds.coords.items() if not set(v.dims) & own}
    res = xr.Dataset({k: (dims + (["band"] if k == "ssr_band" else []), v) for k, v in out.items()}, coords=coords)
    for k in res.data_vars:
        res[k].attrs["units"] = "1" if k == "daylight_fraction" else "W m-2"
    res.attrs["source"] = f"aktina {__version__}"
    return res
