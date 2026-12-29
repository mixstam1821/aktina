#!/usr/bin/env python3
"""Clear-sky surface fluxes against two independent products that publish their own inputs:
NREL NSRDB PSM v4 (REST2) for one year, and CAMS McClear (libRadtran tables).
Usage: compare_clearsky.py <pvlib-python>/tests/data"""
import sys, io
from pathlib import Path
import numpy as np, aktina
root = Path(sys.argv[1])
def show(name, m, r):
    d = m - r; print(f"  {name:<16} n={r.size:6d}  mean {r.mean():7.1f}  bias {d.mean():+7.2f} ({100*d.mean()/r.mean():+5.2f} %)  RMSE {np.sqrt((d**2).mean()):6.2f} ({100*np.sqrt((d**2).mean())/r.mean():4.2f} %)  R {np.corrcoef(m, r)[0,1]:.5f}")

L = (root / "test_psm4_2023.csv").read_text().splitlines()
c = {k: i for i, k in enumerate(L[0].split(","))}
a = np.array([[float(x or "nan") for x in s.split(",")] for s in L[1:]])
g = lambda k: a[:, c[k]]
t = np.array([f"{int(y):04d}-{int(m):02d}-{int(d):02d}T{int(h):02d}:{int(mi):02d}" for y, m, d, h, mi in a[:, 1:6]], "datetime64[s]")
# The file omits its header: site = Golden/Boulder region used by pvlib tests. Fit it from the published zenith angle.
from scipy.optimize import least_squares
sza = g("Solar Zenith Angle"); sel = np.arange(0, len(t), 37)
def mu(lat, lon, tz, tt):
    s = (tt - np.datetime64("2000-01-01T12:00")).astype("timedelta64[s]").astype(float) / 86400 - tz / 24
    l, gg = np.radians(280.46 + 0.9856474 * s), np.radians(357.528 + 0.9856003 * s)
    lam = l + np.radians(1.915 * np.sin(gg) + 0.02 * np.sin(2 * gg)); e = np.radians(23.439)
    dec = np.arcsin(np.sin(e) * np.sin(lam)); ra = np.arctan2(np.cos(e) * np.sin(lam), np.cos(lam))
    h = np.radians(280.46062 + 360.985647366 * s + lon) - ra
    return np.sin(np.radians(lat)) * np.sin(dec) + np.cos(np.radians(lat)) * np.cos(dec) * np.cos(h)
f = least_squares(lambda x: mu(x[0], x[1], -7, t[sel]) - np.cos(np.radians(sza[sel])), [40, -105])
lat, lon = f.x; print(f"NSRDB site from zenith angles: {lat:.2f} N {lon:.2f} E, residual {np.abs(f.fun).max():.1e}")
day = g("Solar Zenith Angle") < 85
o = aktina.run(t[day] + np.timedelta64(7, "h"), lat, lon, interval="instant", surface_pressure=g("Pressure")[day] * 100,
               temperature_2m=g("Temperature")[day] + 273.15, water_vapour=g("Precipitable Water")[day] * 10, ozone=g("Ozone")[day] * 1000,
               aod=g("AOD")[day], ssa=g("SSA")[day], asymmetry=g("Asymmetry")[day], angstrom=g("Alpha")[day], albedo=g("Surface Albedo")[day])
cz = np.cos(np.radians(sza[day]))
print("NSRDB PSM v4 clear sky (REST2), 2023, half-hourly, zenith < 85")
show("global", o["ssr"], g("Clearsky GHI")[day]); show("direct (horiz.)", o["ssr_direct"], g("Clearsky DNI")[day] * cz); show("diffuse", o["ssr_diffuse"], g("Clearsky DHI")[day])

txt = [s for s in (root / "cams_mcclear_1min_verbose.csv").read_text().splitlines() if s and s[0] != "#"]
v = np.array([[float(x) for x in s.split(";")[1:]] for s in txt])[0]; s = txt[0].split("/")[0][:16]
toa, ghi, bhi, dhi = v[:4] * 60; aod = v[9:16]; w = dict(BC=.21, DU=.93, SS=1., OR=.96, SU=1., NI=1., AM=1.); 
o = aktina.run(s, 55.7906, 12.5251, interval=60, surface_pressure=100850, water_vapour=v[8], ozone=v[7], aod=aod.sum(),
               ssa=float(np.dot(aod, list(w.values())) / aod.sum()), angstrom=1.3, albedo=v[-1])
print(f"CAMS McClear, one minute at {s} UTC: aktina / McClear   TOA {o['toa_down']:.1f} / {toa:.1f}   global {o['ssr']:.1f} / {ghi:.1f}   direct {o['ssr_direct']:.1f} / {bhi:.1f}   diffuse {o['ssr_diffuse']:.1f} / {dhi:.1f}")
