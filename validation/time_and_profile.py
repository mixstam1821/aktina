#!/usr/bin/env python3
"""Internal error budget: solar quadrature and the simplified (standard-atmosphere) profile mode.
Usage: time_and_profile.py <ecrad dir>"""
import sys, numpy as np, aktina, netCDF4
kw = dict(water_vapour=20., ozone=310., aod=0.2, albedo=0.2, cloud_fraction=[.2, .15, .2], cloud_optical_depth=[10., 6., 2.])
lat = np.array([-60., -30., 0., 20., 38., 55., 68.])[:, None]
mon = np.array([f"2021-{m:02d}" for m in range(1, 13)], "datetime64[M]")
print("Monthly means, 7 latitudes x 12 months, against an explicit sum over every 10 minutes")
ref = np.empty((7, 12, 3))
K = ("ssr", "toa_net", "ssr_clear")
for j, m in enumerate(mon):
    t = np.arange(m.astype("datetime64[m]") + np.timedelta64(5, "m"), (m + np.timedelta64(1, "M")).astype("datetime64[m]"), np.timedelta64(10, "m"))
    o = aktina.run(t, lat, 23.7, interval="instant", **kw); ref[:, j] = np.stack([o[k].mean(1) for k in K], -1)
for n in (1, 2, 3, 4, 5, 6, 8):
    o = aktina.run(mon, lat, 23.7, interval="month", angles=n, **kw); d = np.stack([o[k] for k in K], -1) - ref
    print(f"  {n} angles: " + "  ".join(f"{k} max |error| {np.abs(d[..., i]).max():.3f}" for i, k in enumerate(K)) + " W m-2")
h = np.datetime64("2021-07-05T00:00") + np.arange(24) * np.timedelta64(1, "h")
t = (h[:, None] + np.arange(120) * np.timedelta64(30, "s") + np.timedelta64(15, "s"))
r = aktina.run(t, 38., 23.7, interval="instant", **kw)["ssr"].mean(1)
for n in (1, 2, 3): print(f"  hourly, {n} angles: max |error| {np.abs(aktina.run(h, 38., 23.7, angles=n, **kw)['ssr'] - r).max():.3f} W m-2")

d = netCDF4.Dataset(sys.argv[1] + "/test/ckdmip/ckdmip_evaluation1_concentrations_present_reduced.nc"); A = lambda v: np.ma.filled(d[v][:], np.nan).astype("f8")
p, T = A("pressure_hl"), A("temperature_hl"); x = A("h2o_mole_fraction_fl"); q = x * 18.016 / (x * 18.016 + (1 - x) * 28.964)
tl = (T[:, 1:] * p[:, 1:] + T[:, :-1] * p[:, :-1]) / (p[:, 1:] + p[:, :-1]); o3 = A("o3_mole_fraction_fl") * 47.998 / 28.964
dp = np.diff(p, axis=1); pwv = (q * dp).sum(1) / 9.80665; du = (o3 * dp).sum(1) / 9.80665 / 0.047998 * 6.02214076e23 / 2.6867e20
t = np.datetime64("2013-01-01T00:00") + (A("time") * 86400).astype("timedelta64[s]"); la, lo = A("latitude"), A("longitude")
c = {k: v for k, v in kw.items() if k not in ("water_vapour", "ozone")}
f = aktina.run(t.astype("datetime64[M]"), la, lo, interval="month", p_lev=p, temperature=tl, specific_humidity=q, ozone_mmr=o3, **c)
s = aktina.run(t.astype("datetime64[M]"), la, lo, interval="month", surface_pressure=p[:, -1], temperature_2m=T[:, -1], water_vapour=pwv, ozone=du, **c)
print("Simplified profile (pressure, T2m, water vapour, total ozone) against full profile, 50 CKDMIP columns, monthly means")
for k in ("ssr", "ssr_clear", "toa_net", "ssr_direct"): e = s[k] - f[k]; print(f"  {k:<11} mean {np.nanmean(f[k]):6.1f}  bias {np.nanmean(e):+.2f}  rms {np.sqrt(np.nanmean(e**2)):.2f}  max {np.nanmax(np.abs(e)):.2f} W m-2")
