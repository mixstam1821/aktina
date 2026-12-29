# aktina

<img src="https://raw.githubusercontent.com/mixstam1821/aktina/main/docs/images/aktina-logo.svg" alt="aktina" height="90">

**Computes solar (shortwave) and thermal (longwave) radiation at the ground and at the top of the atmosphere, from satellite
and reanalysis files.**
You give it netCDF files with clouds, aerosol, water vapour and albedo. It gives you netCDF maps of radiation, from
hourly to monthly. Written in Rust. *(ακτίνα: ray, beam.)*

![Solar and thermal radiation in one column of air](https://raw.githubusercontent.com/mixstam1821/aktina/main/docs/images/atmosphere.svg)

*One March day over northern Greece, with three cloud types and dust. Every number was computed by aktina.*

> **Status: experimental.** Checked against other radiation models, and against 17 ground stations on twelve days. Not peer reviewed. Built on ecRad and RTE+RRTMGP; what is theirs and what is new is listed below.

## What aktina is based on

aktina is a new program that stands on two open-source radiation codes:

- **[ecRad](https://github.com/ecmwf-ifs/ecrad)** (ECMWF, Apache-2.0): gas absorption (ecCKD), cloud optics, cloud overlap
- **[RTE+RRTMGP](https://github.com/earth-system-radiation/rte-rrtmgp)** (Pincus, Mlawer & Delamere, BSD-3-Clause): longwave solver, aerosol optics, and an optional second set of gas tables and solar solver

**Core physics, equation by equation.** *Translated* means the original Fortran was rewritten in Rust. *Own code* means written for aktina.

| physics | equations from | code in aktina |
|---|---|---|
| gas absorption, black-body emission | ecCKD: Hogan & Matricardi 2022 | **translated** from ecRad, with its tables |
| cloud optics | Mie theory; ice: Baum et al. 2014 | tables of ecRad; own code |
| cloud particle sizes | Martin et al. 1994; Sun & Rikus 1999 | as in ecRad |
| aerosol optics | MERRA-2 aerosol tables of RRTMGP | **translated** from RTE+RRTMGP, with its tables |
| **solar transfer in a layer** | delta-four-stream: Liou et al. 1988; delta scaling: Wiscombe 1977 | **own code**, own matrix form of the solution |
| solar transfer through all layers | adding method: Zhang et al. 2013; Shonk & Hogan 2008 | **own code** |
| **longwave transfer in a layer** | Clough et al. 1992; scattering: Tang et al. 2018; angles: Hogan 2024 | **translated** from RTE+RRTMGP |
| cloud layers that partly overlap | Tripleclouds: Shonk & Hogan 2008 | overlap rules **translated** from ecRad; solvers **own code** |
| standard atmospheres, where no profile is given | AFGL profiles | data of RRTMG_SW (AER); **own code** |
| sun position, ocean albedo, low sun | Michalsky 1988; Taylor et al. 1996; Rodgers 1967 | **own code** |

**What aktina adds** (new methods and assumptions, not taken from another code):

- hourly to monthly means with sun angles chosen from the real path of the sun
- low, middle and high cloud combined exactly, without random numbers
- dust particle size from the optical depth and mass of the dust, and from it the infrared effect of dust
- infrared effect of the other aerosol types from their visible optical depth
- cloud heights, and cloud optical depth at night, from profiles of cloud water
- temperature and humidity profiles through a few known levels
- assumptions for gaps: clouds at night and over mountains, missing albedo, fixed constants
- everything around the physics: reading and regridding netCDF, averaging, command line, interface, Python package, scripts

The added parts are **not peer reviewed**. [METHODS, section 9](https://github.com/mixstam1821/aktina/blob/main/docs/METHODS.md#9-what-is-original-in-aktina) gives the equation of each, the evidence for it, and what has not been shown.
The code, including these parts, was written with Claude (Anthropic) at the author's request.

**Background.** The author worked with the FORTH radiative transfer model during his PhD in atmospheric physics. After moving to software development, he started aktina to combine that background with Rust. It is based only on the open-source codes and published methods above; it is not related to the FORTH model and not a translation of it.

## Quick start

```sh
git clone https://github.com/mixstam1821/aktina
cd aktina
./setup.sh                 # installs the program and the Python packages, and runs a test
```

On Linux this takes a ready program if one fits, otherwise it builds from source (needs [Rust](https://rustup.rs) 1.95 or newer and
`sudo apt install build-essential cmake`; the first build takes a few minutes).

| I want to | command |
|---|---|
| try it without any data | `aktina demo demo` then `aktina run demo/demo.json` |
| use the interface | `aktina` |
| compute radiation from MERRA-2 | `python download.py ...` then `python runaktina.py ...` |
| compare with ground stations | `./validate.sh 2026-07-10 2026-07-12` |

The last two are in the folder `scripts`. **[Step by step guide](https://github.com/mixstam1821/aktina/blob/main/docs/QUICKSTART.md)**

Without git: download `aktina-linux-x86_64.tar.gz` from the [Releases page](https://github.com/mixstam1821/aktina/releases), unpack it and run `./setup.sh` there.

The **Quick case** tab of the interface computes one place and a few hours from typed values.

![The interface](https://raw.githubusercontent.com/mixstam1821/aktina/main/docs/images/full-run.png)

## Use real data: MERRA-2 over Greece

MERRA-2 is free, global, hourly from 1980, and has everything aktina needs.

**1. Get a free NASA account** at [urs.earthdata.nasa.gov](https://urs.earthdata.nasa.gov). Then, on that site, open
*Applications → Authorized Apps → Approve More Applications* and approve **NASA GESDISC DATA ARCHIVE**.

**2. Download.** Each download gets its own folder. Only the hours and the region you ask for are transferred.

```sh
cd scripts && . venv/bin/activate          # made by setup.sh

python download.py --mode hourly  --time_range "2026-01-05 10:00" "2026-01-05 13:00"     # both ends included
python download.py --mode hourly  --time_range "2026-01-05" "2026-01-07" --region 34 42 19 29
python download.py --mode monthly --time_range "2026-01" "2026-03" --region world
```

The region is south, north, west, east; without it you get Greece. Times are UTC.

Hourly downloads include the full profiles of temperature, humidity and ozone, and the heights of the clouds, every 3 hours. They matter
for longwave radiation. Large regions leave them out unless you add `--profiles yes`; for solar radiation alone, `--profiles no` is enough
and downloads less.

**3. Run**, with the folder name that the download printed:

```sh
python runaktina.py --input merra2_hourly_20260105-1000_20260105-1300_34_42_19_29
```

For hourly data you can also get daily or monthly means: add `--average day month`.

The folder `results` then holds the radiation (`aktina.nc`), maps and statistics against MERRA-2's own radiation
(`comparison.png`, `comparison.csv`) and the configuration (`aktina.json`), which you can edit in the interface.

**Single hours and the position of the sun.** MERRA-2 appears to ignore the equation of time, the up to 16 minutes that
the real sun is early or late. aktina includes it. Hourly maps then differ in the east and west; `--merra_sun` gives aktina
the same simplified sun, for comparison only.

Monthly input holds one mean cloud cover per month and misses the daily cycle of clouds. Hourly input is more accurate.

### Check against ground stations

```sh
cd scripts
./validate.sh 2026-07-10 2026-07-12                # seven stations in the USA, no BSRN account needed
./validate.sh 2026-07-10 2026-07-12 BSRN_USER      # also Europe and the Mediterranean
```

This downloads the measurements and MERRA-2 around every station, runs aktina there, and writes tables and an interactive page. The stations belong to
BSRN, the reference network for radiation; [accounts are free](https://bsrn.awi.de/data/conditions-of-data-release/).

### Where the data come from

| data set | gives | where |
|---|---|---|
| MERRA-2 `M2T1NXSLV` | pressure, temperature and humidity at several levels, water vapour, ozone | [NASA GES DISC](https://disc.gsfc.nasa.gov/datasets/M2T1NXSLV_5.12.4/summary) |
| MERRA-2 `M2T1NXRAD` | clouds, albedo, emissivity | [NASA GES DISC](https://disc.gsfc.nasa.gov/datasets/M2T1NXRAD_5.12.4/summary) |
| MERRA-2 `M2T1NXAER` | aerosol | [NASA GES DISC](https://disc.gsfc.nasa.gov/datasets/M2T1NXAER_5.12.4/summary) |
| MERRA-2 `M2T3NVASM` | profiles of temperature, humidity, ozone and cloud on 72 layers | [NASA GES DISC](https://disc.gsfc.nasa.gov/datasets/M2T3NVASM_5.12.4/summary) |
| CLAAS-3 | satellite clouds, Europe and Africa, from 2004 | [CM SAF](https://doi.org/10.5676/EUM_SAF_CM/CLAAS/V003) |
| CERES SYN1deg | satellite clouds, global, hourly, 1° | [NASA CERES](https://ceres.larc.nasa.gov/data/) (order netCDF) |
| ERA5 | cloud, humidity and temperature profiles | [Copernicus CDS](https://cds.climate.copernicus.eu) |

If all inputs are from MERRA-2, the result is close to the radiation MERRA-2 already provides. aktina is useful when
you **replace** something, for example MERRA-2 clouds by satellite clouds, or hold one input fixed to see its effect.

### Your own files

A file works if it is netCDF, has regular latitude and longitude axes, and has a time axis. You do not need to merge,
rename or regrid anything: files may have different grids and time steps, and units are converted. In the
configuration, each quantity is a variable name or a number:

```json
"clouds": {
  "kind": "types",
  "path": "/data/clouds/clouds_{yyyy}{mm}.nc",
  "types": [
    { "name": "low", "fraction": "my_low_cover", "optical_depth": "my_low_depth", "radius": 10,
      "top_pressure": 80000, "base_pressure": 90000 }
  ]
}
```

`{yyyy}`, `{mm}` and `{dd}` stand for the date, and `*` for anything. Satellite projections (SEVIRI, FCI full disk)
and HDF4 files must be converted to a netCDF latitude-longitude grid first.

## Commands

| command | |
|---|---|
| `aktina` | open the interface |
| `aktina template merra2-2d > run.json` | print a configuration: `merra2-2d`, `merra2`, `era5`, `satellite`, `blank` |
| `aktina check run.json` | open every input and report, without computing |
| `aktina run run.json` | run here |
| `aktina start run.json` | run in the background, with a log file |
| `aktina average day FILE.nc` | daily means of an hourly result; also `month` |
| `aktina case case.json out.nc` | one place with typed values |

## If something goes wrong

| message or symptom | what to do |
|---|---|
| `rustc 1.94 is not supported` | `rustup update stable` |
| the build stops at netCDF or HDF5 | `sudo apt install build-essential cmake` |
| the download says 401 or 403 | approve **NASA GESDISC DATA ARCHIVE** (step 1), then try again |
| BSRN refused the login | check the user name and password of your BSRN account; NASA's is a different one |
| `aktina: command not found` | open a new terminal |
| a file or variable is not found | `aktina check` names it; compare with `ncdump -h file.nc` |
| daylight columns are reported empty | an input has missing values there |

## How it works

![The four steps of the model](https://raw.githubusercontent.com/mixstam1821/aktina/main/docs/images/how-it-works.svg)

**Gases.** ecCKD (Hogan & Matricardi 2022), the newest gas tables of ECMWF. The spectrum is sorted by absorption strength, so 32 calculations do the work of 112, and closer to line-by-line.

**Solar.** Radiance is followed along two directions in each hemisphere (delta-four-stream) and the layers are joined with the adding method. Most climate models follow one
direction (two-stream) and are up to 12 % too bright at low sun. A layer reflects and transmits with 2×2 matrices:

```math
R + T = 2\,(1 + X\,h(YX))^{-1} - 1, \qquad R - T = 1 - 2\,(1 + Y\,h(XY))^{-1}, \qquad h(k^2) = \frac{\tanh(k\tau/2)}{k}
```

where X and Y hold the even and odd moments of the phase function. The mean over a time step is an integral over the sun's angle, done with a Gauss quadrature:

```math
\bar F = S_0 \int \mathcal T(\mu_0)\, dm(\mu_0) \approx S_0 \sum_{i=1}^{n} w_i\, \mathcal T(\mu_i), \qquad dm = (r_0/r)^2 \mu_0\, dt/\Delta t
```

**Longwave.** Along each direction, a layer of optical depth τ transmits $t = e^{-\tau/\mu}$ and emits with a Planck source linear in τ. Clouds and
aerosol also scatter (Tang et al. 2018), with $\tau' = \tau\,(1 - \omega(1+g)/2)$, $b = \tau\omega(1-g)/2$ and $c = 0.4\,b/\tau'$:

```math
I_{out} = t I_{in} + S + c\left[(1 - t^2) I_{opp} - t S_{opp} - S\right], \qquad F = \pi \sum_j w_j I_j
```

**Dust in the infrared.** Two-dimensional reanalysis files give the visible optical depth and the mass of dust, not its infrared optics. Their ratio fixes
the particle size, and the size fixes the infrared absorption and scattering:

```math
w_b \propto s_b\, r_b^{\,a}, \qquad \sum_b w_b\, k_b(0.55\,\mu m) = \frac{\tau_{dust}}{M_{dust}}, \qquad
\tau_{IR} = \tau_{dust}\, \frac{\sum_b w_b k_b(IR)}{\sum_b w_b k_b(0.55\,\mu m)}
```

All equations, with sources: [docs/METHODS.md](https://github.com/mixstam1821/aktina/blob/main/docs/METHODS.md).

### Assumptions that matter most

| assumption | when it hurts |
|---|---|
| flat, uniform columns; no cloud sides, shadows or mountains | single hours, broken cloud, steep terrain |
| clouds constant within a time step | monthly input: up to −23 % solar in the tropics. Use hourly input |
| low, middle and high cloud overlap at random | cloudy hours |
| without profiles: fixed cloud heights, and fixed optical depth at night | cloudy longwave, by tens of W m⁻² in single cases |
| dust decreases with a 2 km scale height | dust plumes higher up: the effect on outgoing longwave is 70 % larger at 4 km |
| without profiles: temperature between known levels follows the standard shape | inversions, polar night |

### Results

Solar: global, direct, diffuse, direct normal and photosynthetically active radiation at the ground; incoming, outgoing and net at the top. Longwave: arriving
at, emitted by and lost from the ground, and leaving to space. All also without clouds, the solar ones and the effects also without aerosol; cloud and aerosol
effects; net radiation of both together. Names: [docs/CONFIGURATION.md](https://github.com/mixstam1821/aktina/blob/main/docs/CONFIGURATION.md#output).

There is no random sampling, so equal input gives equal output.

### Code

| | |
|---|---|
| `src/` | the model as a library, without file handling: `ecckd` (gases), `particles`, `solar` (sun), `four_stream` (solar solver), `longwave`, `cloud_profile`, `atmosphere`, `model`; `gas_optics` and `solver` are the RRTMGP and two-stream options |
| `app/` | program: netCDF input and output, regridding, averaging, command line, interface |
| `python/` | Python package |
| `data/`, `tools/` | coefficient tables, and the script that makes them from `rrtmgp-data` and ecRad |
| `tests/`, `app/tests/` | 57 tests: Fortran and line-by-line references, energy budgets, limits, complete runs |
| `scripts/` | download MERRA-2, run, download BSRN, compare, report |
| `validation/`, `examples/` | scripts for every table in [docs/VALIDATION.md](https://github.com/mixstam1821/aktina/blob/main/docs/VALIDATION.md) |

```sh
cargo test --release --workspace --exclude aktina-python
```

## Validation against ground stations

BSRN stations in Europe, Africa and the USA, three days each in November 2025 and January, March and July 2026, hourly, with MERRA-2 input. **Steady sunshine** means hours
in which no cloud crossed the sun; it tests the radiation itself.

![Models against measurements in steady sunshine](https://raw.githubusercontent.com/mixstam1821/aktina/main/docs/images/validation-scatter.png)

| model minus measured, W m⁻² | hours | measured | aktina bias | RMSE | MERRA-2 bias | RMSE |
|---|---|---|---|---|---|---|
| steady sunshine, solar | 293 | 604.0 | −3.1 | **13.1** | +3.6 | 25.0 |
| steady sunshine, longwave down | 221 | 321.4 | −2.5 | **7.3** | −7.5 | 11.5 |
| all hours, solar (daylight) | 1774 | 307.6 | +12.0 | 100.1 | +17.6 | 103.9 |
| all hours, longwave down | 3525 | 306.1 | −6.9 | 21.8 | −9.9 | 23.6 |

With clouds both are far less exact, because both use MERRA-2's clouds: a station is a point, a grid cell is 50 km wide. Part of MERRA-2's larger solar RMSE comes from its position of the sun.

![Bias of every station](https://raw.githubusercontent.com/mixstam1821/aktina/main/docs/images/validation-stations.png)

![Hour by hour at four stations](https://raw.githubusercontent.com/mixstam1821/aktina/main/docs/images/validation-days.png)

*10-12 July 2026. At Palaiseau MERRA-2 had clouds that were not there, and aktina inherits them.*

**[Interactive page](https://mixstam1821.github.io/aktina/validation/)** (or open `docs/validation/index.html`): choose a station, a period and a quantity. Twelve days are not a climatology:
seasons, clouds and aerosol need longer comparisons. Measurements: Driemel et al. (2018), [doi:10.5194/essd-10-1491-2018](https://doi.org/10.5194/essd-10-1491-2018).

## Accuracy against other models

![Error with two and four streams](https://raw.githubusercontent.com/mixstam1821/aktina/main/docs/images/low-sun.svg)

| test | reference | result |
|---|---|---|
| solar, clear sky, 50 profiles × 5 sun angles | line-by-line (CKDMIP) | at the ground −0.1, rms 0.3 W m⁻² (two streams, as in the reference) |
| solar solver, clouds and aerosol, any sun height | 16-stream DISORT | within 1.5 %; July means within 0.3 % (two streams: 11.6 % and 1.6 %) |
| solar, cloudy pole-to-pole section | ECMWF ecRad, same tables and streams | at the ground +0.1, rms 0.4 W m⁻² |
| solar, clear sky, one year of half-hours | NREL NSRDB v4 (REST2), its own inputs | bias +0.9 %, RMSE 1.5 % |
| solar, monthly averaging, 5 sun angles | sum over every 10 minutes | ≤ 0.03 W m⁻² |
| longwave, clear sky, 50 profiles | line-by-line (CKDMIP) | to space +0.1, to the ground −0.7 W m⁻² (rms 0.3, 1.5) |
| longwave, cloudy pole-to-pole section | ECMWF ecRad, one angle in both | to space +1.0, to the ground −0.8 W m⁻² (rms 1.3, 1.0) |
| longwave effect of dust, optical depth 0.5-3 | 16-stream DISORT | 2 to 3 % too small |

**How detailed the input is matters more than the solver** for longwave. On 32 columns from pole to pole, the rms error in W m⁻² caused by the input alone is

| input | to space | to the ground |
|---|---|---|
| temperature and humidity at three heights instead of the full profile, clear sky | 5.2 | 7.3 |
| clouds at fixed heights | 20.1 | 1.9 |
| cloud heights from the profile of cloud water | 4.5 | 1.0 |
| the same, but a fixed cloud optical depth, as at night without profiles | 30.8 | 25.0 |

`download.py` therefore takes profiles, cloud heights and the optical depth at night from MERRA-2.

**On real data** (Greece, 1-3 March 2026, hourly, with the profiles), aktina minus MERRA-2: solar at the ground −0.7 %, heat to space −5.6 W m⁻² (rms 8.3),
net heat at the ground +4.7 W m⁻² (rms 6.3; 9.4 without the profiles). MERRA-2 is a model too, with an older longwave code, so this shows agreement, not truth.

All tests and how to repeat them: [docs/VALIDATION.md](https://github.com/mixstam1821/aktina/blob/main/docs/VALIDATION.md).

## Speed

Columns per second on one core (Xeon, AVX-512), solar radiation:

| | clear | 3 cloud types | 72-layer cloud profile |
|---|---|---|---|
| hourly | 11600 | 7000 | 3000 |
| monthly | | 3500 | 1500 |

A complete MERRA-2 run with solar, longwave, dust and three randomly overlapping cloud types, reading and writing included: about 3400. One hour of the whole globe (208 000 cells) then takes
about 8 s on 8 cores.

## As a library

```rust
use aktina::*;
use aktina::solar::days_from_civil;

let model = Model::new(Options::default())?;
let start = days_from_civil(2020, 7, 1) as f64 * 86400.0;
let july = SolarInterval::new(start, start + 31.0 * 86400.0)?;

let mut atmosphere = Atmosphere::standard(37.97, 197.0, 100_300.0)?;
atmosphere.set_water_path(24.0)?;
atmosphere.set_ozone_column(315.0)?;
let column = Column {
    lat: 37.97, lon: 23.72, atmosphere,
    aerosol: AerosolInput::Column {
        optics: Aerosol::single(0.55, 0.19, 0.95, 0.69, 1.4),
        profile: AerosolProfile::ScaleHeight(2000.0),
        types: AerosolTypes { dust: 0.05, ..Default::default() }, // for longwave
    },
    clouds: Clouds::Types(vec![Cloud::low(0.04, 6.0), Cloud::high(0.04, 1.5)]),
    surface: Surface::Broadband(0.18),
    ocean_fraction: 0.0, thermal: Thermal::default(),
};
let out = model.run(&column, &july, &mut Workspace::default())?;
assert!(out.all.sfc_down > 300.0 && out.all.sfc_down < out.all.toa_down);
# Ok::<(), String>(())
```

```python
import aktina   # cd python && maturin develop --release
out = aktina.run("2020-07", lat=37.97, lon=23.72, interval="month", water_vapour=24, ozone=315,
                 aod=0.19, ssa=0.95, asymmetry=0.69, albedo=0.18,
                 cloud_fraction=[0.04, 0.03, 0.04], cloud_optical_depth=[6, 5, 1.5])
```

## Credits and licence

Written by Michail Stamatis. Gas tables, cloud tables and parts of the cloud treatment come from
[ecRad](https://github.com/ecmwf-ifs/ecrad) (Hogan & Bozzo, ECMWF; ecCKD by Hogan & Matricardi). The longwave solver, aerosol tables and the optional solar
kernels come from [RTE+RRTMGP](https://github.com/earth-system-radiation/rte-rrtmgp) (Pincus, Mlawer & Delamere). Please cite
[doi:10.1029/2022MS003033](https://doi.org/10.1029/2022MS003033) and [doi:10.1029/2019MS001621](https://doi.org/10.1029/2019MS001621) with this software. BSD-3-Clause, with
parts under Apache-2.0: [THIRD_PARTY_LICENSES.md](https://github.com/mixstam1821/aktina/blob/main/THIRD_PARTY_LICENSES.md). Equations: [docs/METHODS.md](https://github.com/mixstam1821/aktina/blob/main/docs/METHODS.md).
