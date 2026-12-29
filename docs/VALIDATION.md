# Validation results

Results are from version 0.5.0, 28 December 2026, whose radiation code is unchanged in 0.6.0 and 0.6.1, except section 9. The tests of input detail in section 7 are from 0.6.0. The defaults are ecCKD gas tables and four streams; `rrtmgp` and two streams are the options kept from earlier versions. Upstream: rte-rrtmgp dc7f0d9b, rrtmgp-data dd983b15, ecRad (test data).

To reproduce, clone those repositories and pvlib-python next to this one, then:

```sh
python tools/convert_coefficients.py ../rrtmgp-data ../RRTMG_SW data ../ecrad
python validation/make_reference.py ../rrtmgp-data ../ecrad ref allsky-g112.nc ecrad_rrtmg.nc ecrad_ecckd.nc
# allsky-g112.nc: output of rrtmgp_allsky with the g112 tables; ecrad_*.nc: see section 3
cp tests/data/allsky-aerosol-g112.bin ref/                                         # if you did not make it yourself
cargo run --release -p aktina --example validate -- ref data
cargo run --release -p aktina --example dump_optics -- optics.bin && python validation/compare_disort.py optics.bin   # pip install PythonicDISORT
python validation/compare_clearsky.py ../pvlib-python/tests/data
python validation/time_and_profile.py ../ecrad
cargo run --release -p aktina --example compare_ecrad -- ref/ecrad.bin
cargo run --release -p aktina --example accuracy -- ref                            # the complete model, clear sky
cargo run --release -p aktina --example validate_lw -- ref                         # longwave
cargo run --release -p aktina --example compare_ecrad_lw -- ref/ecrad-lw.bin
```

## 1. Original Fortran and line-by-line

**The model as it runs by default**, clear sky, against line-by-line fluxes (`--example accuracy`):

```text
RRTMGP, 112 + 128 g-points, 2 streams: bias / rms / largest, W m-2
  solar, 5 sun angles              to space -0.24 / 0.32 / 1.13      to the ground -0.67 / 1.16 / 4.89
  longwave, 1 emission angle(s)    to space -0.11 / 0.46 / 1.87      to the ground +0.40 / 1.14 / 2.91
  longwave, 2 emission angle(s)    to space -0.28 / 0.50 / 1.21      to the ground +0.03 / 1.07 / 2.89
ecCKD, 32 + 32 g-points, 2 streams: bias / rms / largest, W m-2
  solar, 5 sun angles              to space -0.31 / 0.35 / 0.99      to the ground -0.11 / 0.26 / 0.75
  longwave, 1 emission angle(s)    to space +0.44 / 0.53 / 1.08      to the ground -0.43 / 0.72 / 3.18
  longwave, 2 emission angle(s)    to space +0.10 / 0.29 / 1.09      to the ground -0.70 / 1.50 / 4.56
ecCKD, 32 + 32 g-points, 4 streams: bias / rms / largest, W m-2
  solar, 5 sun angles              to space -0.86 / 0.93 / 1.92      to the ground +0.11 / 0.80 / 1.76
  longwave, 1 emission angle(s)    to space +0.44 / 0.53 / 1.08      to the ground -0.43 / 0.72 / 3.18
  longwave, 2 emission angle(s)    to space +0.10 / 0.29 / 1.09      to the ground -0.70 / 1.50 / 4.56
```

The reference fluxes appear to have been computed with two streams (solar) and one emission angle (longwave): the settings that match them best. So the rows with
two streams and one angle test the gases alone. Four streams and two angles are closer to an exact solver (sections 2 and 8), not to this
reference. The ecCKD tables were trained on profiles of this kind, so their score here may be flattering; Hogan & Matricardi (2022) give independent tests.

**The ported RRTMGP code** against the original Fortran, and its gases against line-by-line. The 224-g-point tables are not shipped; the converter writes them.

```text
allsky-aerosol-g112.bin (Band clouds) vs RTE+RRTMGP Fortran reference (every level)
  downwelling                        bias  -8.09e-10  rms   1.15e-9  max   2.84e-9 W m-2  (n = 1752)
  upwelling                          bias  -8.41e-10  rms   1.09e-9  max   1.65e-9 W m-2  (n = 1752)
  direct                             bias  -2.29e-13  rms  4.10e-13  max  1.59e-12 W m-2  (n = 1752)
CKDMIP present-day, 112 g-points, vs line-by-line (50 profiles)
    mu0  TOA down |   SSR bias / rms |  direct bias/rms |  TOA up bias/rms | absorbed bias/rms
   0.10     136.1 |   -0.12     0.55 |   -0.01     0.51 |   -0.20     0.23 |   +0.30     0.64
   0.30     408.3 |   -0.42     0.80 |   -0.36     0.73 |   -0.23     0.28 |   +0.58     0.94
   0.50     680.5 |   -0.70     1.10 |   -0.73     1.08 |   -0.23     0.31 |   +0.83     1.23
   0.70     952.7 |   -0.93     1.37 |   -1.03     1.41 |   -0.25     0.35 |   +1.04     1.51
   0.90    1224.9 |   -1.13     1.63 |   -1.28     1.70 |   -0.27     0.40 |   +1.23     1.77
  mean over angles: SSR -0.66, direct -0.68, TOA up -0.24, absorbed +0.80 W m-2
RFMIP clear sky, 224 g-points, vs RTE+RRTMGP Fortran reference (every level)
  downwelling                        bias   +1.46e-4  rms   1.95e-4  max   6.53e-4 W m-2  (n = 55998)
  upwelling                          bias   +4.60e-5  rms   5.68e-5  max   1.70e-4 W m-2  (n = 55998)
allsky-aerosol-g224.bin (Band clouds) vs RTE+RRTMGP Fortran reference (every level)
  downwelling                        bias   -2.53e-9  rms   3.16e-9  max   7.30e-9 W m-2  (n = 1752)
  upwelling                          bias   -2.14e-9  rms   2.53e-9  max   4.30e-9 W m-2  (n = 1752)
  direct                             bias  -2.51e-14  rms  6.89e-14  max  2.27e-13 W m-2  (n = 1752)
allsky-cloud-gpt-g224.bin (GPoint clouds) vs RTE+RRTMGP Fortran reference (every level)
  downwelling                        bias   -2.63e-9  rms   3.30e-9  max   7.30e-9 W m-2  (n = 1752)
  upwelling                          bias   -2.35e-9  rms   2.76e-9  max   4.35e-9 W m-2  (n = 1752)
  direct                             bias  -1.55e-14  rms  6.68e-14  max  2.27e-13 W m-2  (n = 1752)
CKDMIP present-day, 224 g-points, vs line-by-line (50 profiles)
    mu0  TOA down |   SSR bias / rms |  direct bias/rms |  TOA up bias/rms | absorbed bias/rms
   0.10     136.1 |   +0.53     0.56 |   +0.62     0.65 |   -0.08     0.10 |   -0.37     0.42
   0.30     408.3 |   +0.07     0.38 |   +0.12     0.39 |   -0.09     0.13 |   +0.04     0.37
   0.50     680.5 |   -0.31     0.69 |   -0.34     0.69 |   -0.08     0.14 |   +0.34     0.69
   0.70     952.7 |   -0.58     1.03 |   -0.68     1.08 |   -0.08     0.16 |   +0.57     1.02
   0.90    1224.9 |   -0.80     1.35 |   -0.95     1.42 |   -0.08     0.19 |   +0.76     1.31
  mean over angles: SSR -0.22, direct -0.25, TOA up -0.08, absorbed +0.27 W m-2
```

## 2. Two and four streams against 16-stream discrete ordinates

Identical spectral optical properties, mid-latitude summer, surface albedo 0.2, for three heights of the sun.

```text
Surface downwelling solar radiation, W m-2, and the error of each solver
case                  mu0 | 16 streams |       2 streams |       4 streams | TOA up: 16      2      4
clear, no aerosol     0.2 |      159.0 |   +0.7   +0.4 % |   +0.1   +0.1 % |       60.8   +0.3   +0.1
clear, no aerosol     0.5 |      485.9 |   -0.1   -0.0 % |   +0.3   +0.1 % |      128.9   +0.6   -0.1
clear, no aerosol     0.9 |      953.1 |   -1.1   -0.1 % |   +0.5   +0.1 % |      212.6   +0.4   -0.4
aerosol AOD 0.2       0.2 |      132.5 |   +6.4   +4.8 % |   +1.3   +1.0 % |       74.3   -2.8   -0.2
aerosol AOD 0.2       0.5 |      454.2 |   +2.3   +0.5 % |   -0.2   -0.0 % |      138.5   +1.3   +0.8
aerosol AOD 0.2       0.9 |      927.6 |   -2.5   -0.3 % |   +0.9   +0.1 % |      213.2   +2.9   -0.6
aerosol AOD 0.8       0.2 |       95.4 |   +8.7   +9.1 % |   -0.0   -0.0 % |       91.7   -4.2   +0.4
aerosol AOD 0.8       0.5 |      375.1 |   +9.6   +2.6 % |   -1.4   -0.4 % |      160.4   +1.7   +1.5
aerosol AOD 0.8       0.9 |      845.7 |   -2.1   -0.2 % |   +0.4   +0.0 % |      219.4   +6.9   -0.4
liquid cloud 1        0.2 |      108.3 |  +11.2  +10.4 % |   +0.0   +0.0 % |      103.8   -7.1   -0.0
liquid cloud 1        0.5 |      418.3 |   +7.6   +1.8 % |   -2.8   -0.7 % |      176.8   -2.1   +1.6
liquid cloud 1        0.9 |      913.7 |   -8.1   -0.9 % |   +1.1   +0.1 % |      233.4   +7.2   -1.0
liquid cloud 4        0.2 |       80.3 |   +9.1  +11.3 % |   -0.9   -1.1 % |      127.4   -5.2   +1.0
liquid cloud 4        0.5 |      311.3 |  +13.0   +4.2 % |   -2.3   -0.7 % |      259.3   -7.8   +1.0
liquid cloud 4        0.9 |      771.4 |   -2.6   -0.3 % |   -1.1   -0.1 % |      327.9   +3.2   +0.3
liquid cloud 10       0.2 |       57.6 |   +6.7  +11.6 % |   +0.1   +0.2 % |      144.9   -3.5   +0.2
liquid cloud 10       0.5 |      221.5 |   +7.6   +3.4 % |   +0.5   +0.2 % |      327.4   -4.7   -1.2
liquid cloud 10       0.9 |      561.7 |   +3.6   +0.6 % |   -0.9   -0.2 % |      477.4   -3.1   +0.4
liquid cloud 30       0.2 |       29.5 |   +3.0  +10.1 % |   +0.1   +0.3 % |      165.8   -0.9   +0.2
liquid cloud 30       0.5 |      112.6 |   +2.4   +2.1 % |   +0.4   +0.4 % |      407.6   -1.3   -1.3
liquid cloud 30       0.9 |      284.3 |   -0.4   -0.1 % |   -0.2   -0.1 % |      677.3   -1.4   +0.0
ice cloud 0.5         0.2 |      116.1 |   +9.5   +8.2 % |   +0.1   +0.1 % |      114.8  -10.5   -1.1
ice cloud 0.5         0.5 |      427.9 |   +5.1   +1.2 % |   -2.2   -0.5 % |      180.4   -2.3   +2.0
ice cloud 0.5         0.9 |      914.7 |   -7.4   -0.8 % |   +0.9   +0.1 % |      236.6   +6.8   -1.3
ice cloud 2           0.2 |       86.0 |   +8.2   +9.5 % |   -1.3   -1.5 % |      146.6   -8.1   +1.5
ice cloud 2           0.5 |      325.0 |   +9.9   +3.0 % |   -2.8   -0.9 % |      274.9   -9.3   +2.6
ice cloud 2           0.9 |      785.4 |   -6.1   -0.8 % |   -1.1   -0.1 % |      332.9   +4.7   +0.3
ice cloud 8           0.2 |       49.1 |   +4.7   +9.6 % |   +0.1   +0.2 % |      178.3   -4.9   +0.1
ice cloud 8           0.5 |      183.6 |   +3.2   +1.7 % |   +0.4   +0.2 % |      394.4   -3.5   -0.3
ice cloud 8           0.9 |      460.9 |   -1.8   -0.4 % |   -0.5   -0.1 % |      589.7   -1.0   +0.1
July mean at 38 N, night included
clear, no aerosol         |      350.0 |   -0.2   -0.1 % |   +0.2   +0.1 % |       84.7   +0.2   -0.1
aerosol AOD 0.2           |      334.9 |   +0.4   +0.1 % |   +0.3   +0.1 % |       88.1   +0.7   -0.0
aerosol AOD 0.8           |      295.6 |   +2.1   +0.7 % |   -0.2   -0.1 % |       95.5   +1.7   +0.2
liquid cloud 1            |      322.4 |   +0.4   +0.1 % |   -0.3   -0.1 % |      103.2   +0.9   +0.1
liquid cloud 4            |      262.7 |   +2.8   +1.1 % |   -0.8   -0.3 % |      145.5   -1.2   +0.4
liquid cloud 10           |      190.0 |   +3.1   +1.6 % |   -0.1   -0.0 % |      198.3   -2.1   -0.2
liquid cloud 30           |       96.3 |   +0.7   +0.7 % |   +0.1   +0.1 % |      266.3   -0.7   -0.2
ice cloud 0.5             |      325.2 |   -0.1   -0.0 % |   -0.2   -0.1 % |      106.0   +0.4   -0.0
ice cloud 2               |      269.6 |   +1.2   +0.5 % |   -0.9   -0.3 % |      151.7   -1.4   +0.7
ice cloud 8               |      156.5 |   +0.6   +0.4 % |   -0.0   -0.0 % |      243.0   -1.4   -0.1
```

Largest error at any sun height: two streams 11.6 %, four streams 1.5 %. In the July mean: 1.6 % and 0.3 %.

## 3. ECMWF ecRad with Tripleclouds

ecRad's own test case (`test/ifs/ecrad_meridian.nc`): IFS columns from pole to pole with cloud profiles, without aerosol. ecRad was built in double precision and run
from `configCY49R1.nam` with the Tripleclouds solver, `use_aerosols = false`, cloud optics per g-point, and either RRTMG or ecCKD gas optics.

```text
aktina with Rrtmgp, 2 streams, against ecRad (rrtmg gas optics, 2 streams, Tripleclouds): 28 sunlit columns; largest difference in cloud cover 0.0e0
  SSR, clear sky       mean   695.7  bias  -2.33 ( -0.3 %)  rms   2.86 W m-2
  SSR, all sky         mean   571.1  bias  -6.29 ( -1.1 %)  rms  10.50 W m-2
  cloud effect on SSR  mean  -124.6  bias  -3.96 ( +3.2 %)  rms   8.58 W m-2
  TOA up, clear sky    mean   160.7  bias  -0.94 ( -0.6 %)  rms   4.83 W m-2
  TOA up, all sky      mean   269.7  bias  +3.84 ( +1.4 %)  rms  11.29 W m-2
aktina with EcCkd, 2 streams, against ecRad (ecckd gas optics, 2 streams, Tripleclouds): 28 sunlit columns; largest difference in cloud cover 0.0e0
  SSR, clear sky       mean   694.4  bias  +0.15 ( +0.0 %)  rms   0.36 W m-2
  SSR, all sky         mean   568.8  bias  +0.08 ( +0.0 %)  rms   0.42 W m-2
  cloud effect on SSR  mean  -125.6  bias  -0.07 ( +0.1 %)  rms   0.21 W m-2
  TOA up, clear sky    mean   159.5  bias  +0.25 ( +0.2 %)  rms   5.27 W m-2
  TOA up, all sky      mean   271.1  bias  +0.30 ( +0.1 %)  rms   5.19 W m-2
aktina with EcCkd, 4 streams, against ecRad (ecckd gas optics, 2 streams, Tripleclouds): 28 sunlit columns; largest difference in cloud cover 0.0e0
  SSR, clear sky       mean   694.4  bias  +0.95 ( +0.1 %)  rms   2.12 W m-2
  SSR, all sky         mean   568.8  bias  -0.70 ( -0.1 %)  rms   5.54 W m-2
  cloud effect on SSR  mean  -125.6  bias  -1.65 ( +1.3 %)  rms   4.68 W m-2
  TOA up, clear sky    mean   159.5  bias  -0.11 ( -0.1 %)  rms   5.30 W m-2
  TOA up, all sky      mean   271.1  bias  +0.88 ( +0.3 %)  rms   6.04 W m-2
```

The second block is the strictest test of the code: same gas tables, cloud optics, number of streams, overlap and inhomogeneity, but two separate programs. They agree
within 0.4 W m⁻² rms at the ground. The larger rms of the clear-sky flux at the top probably comes from the surface albedo, which the two programs map to the
spectrum differently. The third block shows what four streams change.

Before version 0.5.0 the comparison script gave aktina the CO₂, CH₄ and N₂O of the top layer instead of the ground. The differences printed here then were
about 1 W m⁻² (solar) and 2 W m⁻² (longwave) off. The model was not affected.

## 4. Independent clear-sky products

Both are models that publish their inputs, so this tests consistency, not truth. The McClear line is a single minute.

```text
NSRDB site from zenith angles: 40.53 N -108.55 E, residual 7.7e-03
NSRDB PSM v4 clear sky (REST2), 2023, half-hourly, zenith < 85
  global           n=  8126  mean   544.3  bias   +5.09 (+0.94 %)  RMSE   8.30 (1.53 %)  R 0.99976
  direct (horiz.)  n=  8126  mean   475.5  bias   +3.73 (+0.79 %)  RMSE   4.81 (1.01 %)  R 0.99996
  diffuse          n=  8126  mean    68.8  bias   +1.36 (+1.97 %)  RMSE   5.54 (8.05 %)  R 0.98086
CAMS McClear, one minute at 2020-06-01T12:00 UTC: aktina / McClear   TOA 1083.6 / 1084.2   global 841.9 / 848.5   direct 745.4 / 753.6   diffuse 96.5 / 94.9
```

With two streams the bias is +0.74 %, and with RRTMGP and two streams +0.61 %. The four-stream solver moves away from this product although it is closer to the
16-stream solution. The product, REST2, is a fast parametrisation itself.

## 5. Solar averaging and simplified profiles

```text
Monthly means, 7 latitudes x 12 months, against an explicit sum over every 10 minutes
  1 angles: ssr max |error| 5.683  toa_net max |error| 2.732  ssr_clear max |error| 10.178 W m-2
  2 angles: ssr max |error| 0.507  toa_net max |error| 0.356  ssr_clear max |error| 0.945 W m-2
  3 angles: ssr max |error| 0.058  toa_net max |error| 0.177  ssr_clear max |error| 0.094 W m-2
  4 angles: ssr max |error| 0.023  toa_net max |error| 0.057  ssr_clear max |error| 0.047 W m-2
  5 angles: ssr max |error| 0.015  toa_net max |error| 0.014  ssr_clear max |error| 0.024 W m-2
  6 angles: ssr max |error| 0.010  toa_net max |error| 0.007  ssr_clear max |error| 0.013 W m-2
  8 angles: ssr max |error| 0.010  toa_net max |error| 0.006  ssr_clear max |error| 0.012 W m-2
  hourly, 1 angles: max |error| 0.754 W m-2
  hourly, 2 angles: max |error| 0.019 W m-2
  hourly, 3 angles: max |error| 0.004 W m-2
Simplified profile (pressure, T2m, water vapour, total ozone) against full profile, 50 CKDMIP columns, monthly means
  ssr         mean  153.0  bias -0.20  rms 0.58  max 2.16 W m-2
  ssr_clear   mean  192.5  bias -0.23  rms 0.68  max 2.54 W m-2
  toa_net     mean  183.6  bias -0.09  rms 0.47  max 1.13 W m-2
  ssr_direct  mean   65.3  bias -0.09  rms 0.26  max 1.01 W m-2
```

## 6. Tripleclouds against separate columns

Two cloud decks (40 % ice, 50 % liquid) that overlap at random, July mean at 38 N: Tripleclouds 198.5, exact independent columns 194.0 W m-2 (`tests/physics.rs`). Tripleclouds spreads light that is reflected between the decks over the whole layer; separate columns trap it. Which is closer to nature depends on the size of the clouds.

## 7. Longwave

The ported RRTMGP solver against the original Fortran (clouds and aerosol, one angle) and line-by-line, by number of emission angles:

```text
longwave with clouds and aerosol vs RTE+RRTMGP Fortran, every level: largest difference 2.61e-12 W m-2
longwave clear sky vs line-by-line, 50 profiles, 1 angles: OLR bias -0.22 rms 0.48 max 1.62; surface down bias +0.61 rms 1.18 max 3.14 W m-2
longwave clear sky vs line-by-line, 50 profiles, 2 angles: OLR bias -0.39 rms 0.56 max 1.33; surface down bias +0.26 rms 1.05 max 2.88 W m-2
longwave clear sky vs line-by-line, 50 profiles, 3 angles: OLR bias -0.40 rms 0.55 max 1.36; surface down bias +0.25 rms 0.96 max 2.57 W m-2
longwave clear sky vs line-by-line, 50 profiles, 4 angles: OLR bias -0.40 rms 0.56 max 1.35; surface down bias +0.24 rms 0.96 max 2.60 W m-2
```

Against ecRad Tripleclouds with longwave scattering, the pole-to-pole test section, aktina minus ecRad. ecRad uses one angle:

```text
aktina with Rrtmgp, 1 emission angle(s), against ecRad with rrtmg gases (1 angle), 32 columns:
  OLR clear                      ecRad  240.58  bias  +0.25  rms  0.59 W m-2
  surface down clear             ecRad  263.47  bias  +0.54  rms  0.80 W m-2
  OLR                            ecRad  219.26  bias  +1.34  rms  1.73 W m-2
  surface down                   ecRad  281.40  bias  -0.17  rms  0.83 W m-2
  cloud effect on OLR            ecRad   21.32  bias  -1.09  rms  1.76 W m-2
  cloud effect on surface down   ecRad   17.93  bias  -0.71  rms  1.04 W m-2
aktina with Rrtmgp, 2 emission angle(s), against ecRad with rrtmg gases (1 angle), 32 columns:
  OLR clear                      ecRad  240.58  bias  +0.11  rms  0.47 W m-2
  surface down clear             ecRad  263.47  bias  +0.16  rms  0.95 W m-2
  OLR                            ecRad  219.26  bias  +1.44  rms  2.20 W m-2
  surface down                   ecRad  281.40  bias  -0.75  rms  1.42 W m-2
  cloud effect on OLR            ecRad   21.32  bias  -1.33  rms  2.31 W m-2
  cloud effect on surface down   ecRad   17.93  bias  -0.91  rms  1.52 W m-2
aktina with EcCkd, 1 emission angle(s), against ecRad with ecckd gases (1 angle), 32 columns:
  OLR clear                      ecRad  240.79  bias  +0.70  rms  1.13 W m-2
  surface down clear             ecRad  263.75  bias  -0.79  rms  1.05 W m-2
  OLR                            ecRad  220.00  bias  +1.03  rms  1.33 W m-2
  surface down                   ecRad  281.17  bias  -0.77  rms  1.00 W m-2
  cloud effect on OLR            ecRad   20.79  bias  -0.33  rms  0.49 W m-2
  cloud effect on surface down   ecRad   17.42  bias  +0.02  rms  0.21 W m-2
aktina with EcCkd, 2 emission angle(s), against ecRad with ecckd gases (1 angle), 32 columns:
  OLR clear                      ecRad  240.79  bias  +0.41  rms  0.89 W m-2
  surface down clear             ecRad  263.75  bias  -1.04  rms  1.87 W m-2
  OLR                            ecRad  220.00  bias  +1.04  rms  1.52 W m-2
  surface down                   ecRad  281.17  bias  -1.30  rms  1.71 W m-2
  cloud effect on OLR            ecRad   20.79  bias  -0.63  rms  1.13 W m-2
  cloud effect on surface down   ecRad   17.42  bias  -0.26  rms  1.05 W m-2
```

**Without full profiles** (one-off test on the 50 CKDMIP columns, script not kept). The error of longwave fluxes depends on how much is
known about the atmosphere:

| given | flux to the surface, rms error | outgoing flux, rms error |
|---|---|---|
| 2 m temperature, water vapour, ozone | 12-13 W m⁻² | |
| also 2 m humidity and temperature and humidity at 850, 500, 250 hPa | 5-8 W m⁻² (single columns up to 24) | about 5 W m⁻² |

Solar radiation hardly notices the difference (section 5); longwave does.

The same question on the 32 pole-to-pole columns of ecRad, now also for clouds (`--example input_detail -- ref/ecrad-lw.bin`). The reference is aktina with the complete profile of
air or cloud. The types are low, middle and high cloud, as in MERRA-2's 2D files:

```text
32 columns, W m-2: bias / rms / largest    outgoing               longwave down                  solar down
profile through 850, 500, 250 hPa                -0.26   5.18   11.63        +3.44   7.32   18.52        -0.25   0.42    1.20
clouds at fixed heights                          +6.04  20.09   80.68        +0.35   1.91    5.54        +4.52  10.25   26.36
clouds between 10 and 90 % of the water          +1.18   5.77   26.10        +0.04   0.91    2.69        +4.55  10.29   26.27
clouds between 25 and 75 %                       +2.41   9.78   53.45        -0.46   1.43    3.63        +4.63  10.33   26.40
clouds between 5 and 95 %                        +0.39   4.48   21.74        +0.30   0.97    2.91        +4.50  10.25   26.22
the same, fixed optical depth (night)            +0.40  30.81  111.91       +13.62  25.04   71.92
```

Heights hardly change solar radiation; its error comes from describing a cloud by one optical depth and one phase. The MERRA-2 scripts use the row 5 and 95 %, with the optical depth
at night from the same profiles.

## 8. Dust and cloud in the longwave against 16-stream discrete ordinates

One desert column (surface 315 K, air 308 K, 25 kg m⁻² of water vapour, emissivity 0.95), 128 g-points, identical optical properties and sources:

```sh
cargo run --release -p aktina --example dump_longwave -- lw.bin && python validation/compare_disort_lw.py lw.bin
```

```text
Fluxes without particles, W m-2:   to space  DISORT 321.34  aktina 320.75     to the ground  DISORT 400.38  aktina 400.62
Effect of the particles, W m-2 (positive: less to space, more to the ground)
                                         heat kept from space                  extra to the ground          
                                  DISORT   aktina  4 angles  absorb.    DISORT   aktina  4 angles  absorb.  
dust AOD 0.5                        5.25     5.08      5.04     3.34     11.49    11.25     11.17     9.41  
dust AOD 1                          9.82     9.56      9.50     6.45     21.20    20.72     20.65    17.55  
dust AOD 1, coarse (400 m2/kg)     14.83    14.45     14.39     9.76     30.88    30.01     30.02    25.53  
dust AOD 1, scale height 4 km      16.69    16.28     16.21    12.32     17.91    17.50     17.44    14.49  
dust AOD 3                         23.96    23.56     23.52    16.93     48.72    47.32     47.58    41.44  
water cloud, optical depth 10      28.89    29.23     29.26    26.29     87.23    85.89     86.11    85.73  
ice cloud, optical depth 1         77.13    76.63     76.43    72.41     13.68    13.30     13.41    12.78  
ice cloud and dust AOD 1           81.18    80.64     80.53    75.26     31.43    30.66     30.75    27.49  
4 angles: aktina with 4 instead of 2 angles; absorb.: aktina without scattering
```

## 9. Real MERRA-2 input against MERRA-2's own solar radiation

Runs by the author with version 0.2.0 (RRTMGP, two streams), solar radiation only; aktina minus MERRA-2. Both use the same clouds, so this shows how two radiation codes and
the averaging of clouds differ, not which is right.

| area and time | input | all sky | clear sky |
|---|---|---|---|
| Greece, March 2026 | hourly | −0.9 % | −1.4 % |
| Greece, March 2026 | monthly means | −1.9 % | −1.6 % |
| Tropics 0-15° N, 80-110° E, September 2026 | hourly | −9.6 % | −4.9 % |
| the same | monthly means | −23 % | |
| World, monthly | monthly means | −9 to −10 % | |

Monthly mean clouds make the sky too dark, because transmission is a convex function of optical depth: use hourly input. The clear-sky
difference in humid air is not explained by aktina's gas absorption, which is within 0.4 % of line-by-line there.

First run with longwave: version 0.5.0, Greece (34-42° N, 19-29° E), 1 to 3 March 2026, 72 hours, 2D files only, area means in W m⁻²:

| | aktina | MERRA-2 | bias | rms |
|---|---|---|---|---|
| solar at the ground, all sky (sunlit) | 390.2 | 393.1 | −2.9 | 29.7 |
| solar at the ground, clear sky (sunlit) | 414.9 | 419.6 | −4.6 | 28.5 |
| longwave to space, all sky | 248.3 | 253.1 | −4.8 | 8.7 |
| longwave to space, clear sky | 258.2 | 263.6 | −5.5 | 6.0 |
| net longwave at the ground, all sky | −88.5 | −94.9 | +6.4 | 9.4 |
| net longwave at the ground, clear sky | −98.1 | −104.5 | +6.5 | 8.8 |

The effect of clouds agrees in the mean: 9.9 against 10.5 to space, 9.6 against 9.6 at the ground. The solar rms is mostly the position of the sun, see the README.

The same hours with version 0.6.0, full profiles, cloud heights and night optical depth:

| | aktina | MERRA-2 | bias | rms |
|---|---|---|---|---|
| solar at the ground, all sky (sunlit) | 390.4 | 393.1 | −2.7 | 29.7 |
| solar at the ground, clear sky (sunlit) | 415.2 | 419.6 | −4.4 | 28.4 |
| longwave to space, all sky | 247.5 | 253.1 | −5.6 | 8.3 |
| longwave to space, clear sky | 257.2 | 263.6 | −6.4 | 6.6 |
| net longwave at the ground, all sky | −90.2 | −94.9 | +4.7 | 6.3 |
| net longwave at the ground, clear sky | −99.4 | −104.5 | +5.2 | 6.2 |

The rms at the ground falls by a third; what remains is mostly a constant offset. MERRA-2 uses the longwave code of Chou & Suarez (1994) (Molod et al. 2015, doi:10.5194/gmd-8-1339-2015).
NASA found about 4 W m⁻² less clear-sky longwave to space with RRTMG than with that code (Norris, GMAO poster, 2018). The offset to space has the same sign and is somewhat larger; the
one at the ground is not explained.

## 10. Ground stations

Run by the author with version 0.6.0 and MERRA-2 input with full profiles, at the grid cell nearest to the station: 1-3 March 2026, 10-12 November 2025, 10-12 January 2026 and 10-12 July 2026,
17 BSRN stations (12 to 16 per period). Repeat it with `scripts/validate.sh`; numbers for every station: `docs/validation/`. Model minus measurement, W m⁻²:

| | hours | measured | aktina bias / rms | MERRA-2 bias / rms |
|---|---|---|---|---|
| steady sunshine, global solar | 293 | 604.0 | −3.1 / 13.1 | +3.6 / 25.0 |
| steady sunshine, direct | 293 | 523.0 | −8.4 / 24.6 | |
| steady sunshine, diffuse | 293 | 81.0 | +5.2 / 14.8 | |
| steady sunshine, longwave down, MERRA-2 cloudless | 221 | 321.4 | −2.5 / 7.3 | −7.5 / 11.5 |
| all sky, global solar (daylight) | 1774 | 307.6 | +12.0 / 100.1 | +17.6 / 103.9 |
| all sky, direct | 1768 | 200.1 | +6.6 / 136.5 | |
| all sky, diffuse | 1774 | 107.6 | +5.5 / 73.5 | |
| all sky, longwave down | 3525 | 306.1 | −6.9 / 21.8 | −9.9 / 23.6 |
| daily means, global solar | 146 | 152.6 | +5.9 / 34.2 | +8.8 / 34.0 |
| daily means, longwave down | 144 | 306.8 | −7.0 / 14.4 | −10.0 / 16.8 |

Payerne and Tamanrasset are left out, because their grid cells lie more than 200 m higher. Steady sunshine: direct beam above 300 W m⁻² in every minute and within 2 % of a smooth curve, sun
higher than 11.5°, diffuse below 30 % of global. The models are then taken without clouds.

- All-sky errors are mostly clouds: a station is a point, a cell is 50 km wide, and both models use the same clouds.
- The first three days of March in the USA suggested that the direct beam is always too weak. With all data it is too weak at nine of twelve stations and too strong at Limassol, Lampedusa and
  Boulder, so the cause is more likely the input (aerosol, water vapour) than a fixed error of the solver. This was not tested with measured aerosol.
- Limassol: both models are too bright, aktina by 22 and MERRA-2 by 37 W m⁻². Aerosol missing in MERRA-2 is possible; so is the instrument. Not checked.
- MERRA-2's larger solar rms comes partly from its position of the sun (README).
- Longwave: aktina is nearer to the measurements than MERRA-2 at eight of eleven stations, MERRA-2 at three (Cabauw, Palaiseau, Rock Springs).
- Hours of one day are not independent, so these numbers have a larger uncertainty than their count suggests.

## Not done yet

- Ground measurements over whole seasons, in the tropics and polar regions, and with measured aerosol. Section 10 is twelve days.
- More places and seasons with longwave, and any run on real ERA5 files; that layout was tested with small synthetic files only.
- Dust sizes from optical depth and mass (METHODS, O6) against the 15 species on layers.
