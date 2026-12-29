# Configuration

A run is one JSON file. The interface reads and writes the same files. Unknown names are errors, so typing mistakes
do not pass silently. `aktina check FILE` opens every input and reports what will be used.

```json
{
  "name": "greece-july",
  "period":  { "start": "2020-07-01", "end": "2020-07-31", "step": "hour", "hours": [6, 7, 8, 9, 10, 11, 12] },
  "domain":  { "region": [34, 42, 19, 29] },
  "meteorology": {
    "path": "/data/MERRA2_400.tavg1_2d_slv_Nx.{yyyy}{mm}{dd}.nc4",
    "surface_pressure": "PS", "temperature_2m": "T2M", "water_vapour": "TQV", "ozone": "TO3"
  },
  "clouds": {
    "kind": "types", "path": "/data/clouds_{yyyy}{mm}.nc",
    "types": [
      { "name": "low", "fraction": "cf_low", "optical_depth": "cod_low", "radius": 12,
        "top_pressure": 80000, "base_pressure": 90000 },
      { "name": "high", "fraction": "cf[layer=2]", "optical_depth": "cod[layer=2]", "radius": 30, "ice": true,
        "top_pressure": { "var": "ctp_high", "scale": 100 }, "base_pressure": 40000 }
    ]
  },
  "aerosol": { "kind": "column", "path": "/data/MERRA2_400.tavg1_2d_aer_Nx.{yyyy}{mm}{dd}.nc4",
               "aod": "TOTEXTTAU", "scattering_aod": "TOTSCATAU", "angstrom": "TOTANGSTR", "asymmetry": 0.7 },
  "surface": { "albedo": 0.2 },
  "output":  { "path": "/results/greece_{yyyy}{mm}.nc", "frequency": "day", "variables": ["ssr", "toa_net"] }
}
```

## Quantities

A quantity is one of

- a **number**: the same everywhere;
- a **variable name**: `"TQV"`. For an extra dimension pick an index: `"cf[cloud_type=2]"`;
- an **object**: `{ "var": "x", "scale": 1, "offset": 0, "path": "/other/file.nc" }`, all but `var` optional. The value is
  `x * scale + offset`.

Files must have latitude and longitude dimensions with regular spacing in each direction; order and longitude
convention do not matter. `_FillValue`, `missing_value`, `scale_factor` and `add_offset` are applied. Units are converted
from the `units` attribute (hPa, °C, %, g/kg, cm of water, kg m⁻² or cm-atm of ozone, m to µm). Unknown units are used
unchanged and reported.

**Paths** may contain `{yyyy}`, `{yy}`, `{mm}`, `{dd}`, `{doy}` and `*`. Files without a time axis are valid always.

## period

| | |
|---|---|
| `start`, `end` | first and last day, included, UTC |
| `step` | `hour`, `3hour`, `day`, `month`: the interval that is computed |
| `hours` | UTC hours to compute, for `hour` and `3hour`; omit for all |

For hourly steps, inputs are interpolated to the middle of the step (`physics.time_interpolation`). For daily and monthly
steps, all input records inside the step are averaged. Monthly data belong to their whole month, whatever day they are
labelled with. Mean clouds in long steps lose their daily cycle: prefer hourly steps with `output.frequency` = `month`.

For hourly and 3-hourly steps, a missing albedo (reanalyses leave it empty in the dark) is taken from the nearest hour, at
most 3 hours away, or else from the nearest cell to the east or west, at most 5 degrees away.

## domain

| | |
|---|---|
| `region` | `[south, north, west, east]` |
| `resolution` | `[dlat, dlon]`; omit to use the grid of the first input |
| `points` | `[{ "name": "Athens", "lat": 37.97, "lon": 23.72 }]`: stations instead of a grid, nearest cell |

Between grids, first-order conservative averaging is used. In-cloud quantities are weighted with cloud fraction.

## meteorology

Column amounts scale a standard atmosphere: `surface_pressure` (Pa), `temperature_2m` (K), `water_vapour` (kg m⁻²),
`ozone` (Dobson units); all optional.

Full profiles: `temperature` (K), `specific_humidity` (kg/kg), `ozone_mmr` (kg/kg), with one of

- `layer_thickness` (Pa), for model layers such as MERRA-2 `DELP`;
- `interface_pressure` (Pa), one more level than the layers;
- `surface_pressure`, when the vertical axis itself is pressure.

`water_vapour` and `ozone`, if also given, rescale the profiles.

**For longwave radiation**, also optional: `skin_temperature` (K, of the ground or sea itself; default the 2 m temperature),
`humidity_2m` (kg/kg), and `levels`, known values at some pressures (Pa) that correct the standard atmosphere:

```json
"levels": [{ "pressure": 85000, "temperature": "T850", "humidity": "Q850" }]
```

Give at least 850 and 500 hPa if you can: they halve the error of longwave fluxes.

## clouds

`"kind": "none"`.

`"kind": "types"`: a list of `types`, each with `name`, `fraction`, `optical_depth` (in-cloud, 0.6 µm), `radius` (µm: 1-50 for water, 5-60 for ice), `ice`,
`top_pressure`, `base_pressure` (Pa) optional `inhomogeneity`, and optional `night_optical_depth` (a number or a variable), used for longwave in the dark where the file
has no optical depth. Pressures given as numbers are for a surface at sea
level; over high ground the clouds are moved up. Pressures from a file are used as they are. Set `optical_depth_is_grid_mean` when optical depths are
averages over the whole grid box. The rule for sharing the sky is `physics.overlap`.

`"kind": "profile"`: `fraction`, `liquid` and `ice` (kg/kg, grid mean) on the layers of the meteorology. Optional
`liquid_radius`, `ice_radius` (µm) and `inhomogeneity`.

## aerosol

`"kind": "none"`.

`"kind": "column"`: `aod`, `ssa` or `scattering_aod`, `asymmetry` (0.7), `angstrom` (1.3), `scale_height` (2000 m), at 0.55 µm.
For longwave radiation also the optical depth of each type, all optional: `dust_aod`, `sea_salt_aod`, `sulfate_aod`, `organic_carbon_aod`,
`black_carbon_aod`, and `dust_mass` (kg m⁻²), which gives the size of the dust. For solar radiation they add spectral detail; `aod`, `angstrom` and the single-scattering albedo are kept. Without them, column
aerosol has no effect on longwave.

`"kind": "merra2"`: a `path` with `DU001`-`DU005`, `SS001`-`SS005`, `SO4`, `BCPHILIC`, `BCPHOBIC`, `OCPHILIC`, `OCPHOBIC` (kg/kg)
on the layers of the meteorology.

## surface

Either `albedo`, or `vis_direct`, `vis_diffuse`, `nir_direct`, `nir_diffuse` (split at 0.7 µm; one of each pair is enough).
`ocean_fraction` adds open water whose albedo follows the sun; use it only when the albedo data describe land alone.
`emissivity` is for longwave radiation (default 0.98).

## physics

| | default | |
|---|---|---|
| `overlap` | `exclusive` | for types: `exclusive`, `random`, `maximum` |
| `decorrelation_length` | `null` | for profiles, m; `null` follows latitude |
| `cloud_inhomogeneity` | 0.75 | for profiles: standard deviation / mean of in-cloud water |
| `droplet_number` | `[300, 100]` | per cm³ over land and ocean, when no radius is given |
| `solar_constant` | 1361 | W m⁻² at the mean distance |
| `solar_angles` | `null` | `null`: 2 up to 3 h, else 5 |
| `earth_curvature` | `true` | shorter slant paths at low sun |
| `equation_of_time` | `true` | `false` ignores that the sun is up to 16 minutes early or late. Only for hour-by-hour comparison with models that ignore it, as MERRA-2 appears to |
| `streams` | 4 | solar solver: 4, or 2 as in most climate models |
| `gas_tables` | `ecckd` | or `rrtmgp` |
| `thermal_angles` | 2 | angles for longwave radiation, 1-4 |
| `aerosol_effect` | `false` | also compute without aerosol |
| `co2_ppm`, `ch4_ppm`, `n2o_ppm` | 420, 1.92, 0.336 | |
| `time_interpolation` | `linear` | or `nearest` |

## output

| | default | |
|---|---|---|
| `path` | `aktina_{yyyy}{mm}.nc` | date tokens split the output |
| `frequency` | `step` | `day` or `month` average the computed steps |
| `variables` | 15 fluxes | see below |
| `compression` | 4 | 0-9 |
| `overwrite` | `false` | |

`ssr`, `ssr_direct`, `ssr_diffuse`, `dni`, `par`, `uv`, `ssr_up`, `ssr_net`, `toa_down`, `toa_up`, `toa_net`, `atm_absorbed`, `ssr_clear`,
`ssr_direct_clear`, `ssr_net_clear`, `toa_up_clear`, `toa_net_clear`, `cre_sfc`, `cre_toa` are solar; `lw_down`, `lw_up`, `lw_net`, `olr`, `atm_absorbed_lw`,
`lw_down_clear`, `lw_net_clear`, `olr_clear`, `cre_lw_sfc`, `cre_lw_toa` are longwave (with `aerosol_effect` also `are_lw_sfc`, `are_lw_toa`,
`are_lw_sfc_clear`, `are_lw_toa_clear`); `net_surface`, `net_toa`, `cre_net_toa` are both together;
`cloud_cover`, `cloud_od`, `aerosol_od`, `daylight` describe the column. Net fluxes are positive downward. With
`aerosol_effect` also (solar) `are_sfc`, `are_toa`, `are_sfc_clear`, `are_toa_clear`, `ssr_noaer`.

Longwave is computed only when a longwave variable is chosen; without one, a run takes about half the time.

The files follow CF-1.10 and contain the configuration that made them (`aktina_configuration`). Columns with missing
input are empty and counted in the log. A mean flux is empty when any of its steps is missing.

## Means of files you already have

`aktina average day FILES...` and `aktina average month FILES...` average results over days or months, for all variables, without computing
radiation again. Days and months with missing hours are left out, unless `--partial` is given. `--out NAME.nc` chooses the
output name. From Rust: `aktina_app::average::average`.

`threads`: processor cores, 0 for all.
