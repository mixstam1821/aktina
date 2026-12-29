#!/usr/bin/env python3
"""Run aktina at the stations of download_bsrn.py and compare its radiation with the measurements, and with MERRA-2's own.

    python compare_bsrn.py --input bsrn_20260301_20260303

Prints a table for every quantity and writes to the folder `results` inside the input folder:
    hours.csv         every hour and station: measured, aktina, MERRA-2
    statistics.csv    bias and RMSE per station
    comparison.png    solar and longwave radiation at each station, hour by hour

How it compares. Minutes are averaged to hours; an hour needs 50 good minutes. Values outside the physical limits of BSRN (Long &
Dutton 2002) are dropped. Global radiation is direct + diffuse where both were measured, otherwise the single instrument. aktina and
MERRA-2 are the grid cell nearest to the station, about 50 km wide.

"Steady sunshine" are hours in which the measured beam of the sun was strong and nearly constant, so no cloud crossed the sun. They are
compared with the models without clouds (longwave: only hours when MERRA-2 has no clouds either). This tests the radiation itself, not whether MERRA-2 had its clouds in the right place.
"""
import argparse
import csv
import json
import pathlib
import shutil

import netCDF4
import numpy as np
import pandas as pd
import pvlib

import runaktina                                   # runaktina.py, to run the model

SIGMA = 5.670374e-8
# title, measured, aktina, MERRA-2, only by day
ALL_SKY = [("solar, global", "global", "ssr", "SWGDN", True), ("solar, direct beam", "direct", "ssr_direct", None, True),
           ("solar, diffuse", "diffuse", "ssr_diffuse", None, True), ("longwave down", "longwave", "lw_down", "LWDOWN", False)]
SUNSHINE = [("solar, global", "global", "ssr_clear", "SWGDNCLR", True), ("solar, direct beam", "direct", "ssr_direct_clear", None, True),
            ("solar, diffuse", "diffuse", "ssr_diffuse_clear", None, True), ("longwave down", "longwave", "lw_down_clear", "LWDOWNCLR", False)]
FAR = 200                                          # stations this much (m) above or below their grid cell stay out of the means


def measured_hours(path, lat, lon):
    """Hourly means of the measurements, at the middle of each hour."""
    d = pd.read_csv(path, index_col="time", parse_dates=True)
    d.index = pd.to_datetime(d.index, utc=True)
    d = d[~d.index.duplicated()]
    sun = pvlib.solarposition.get_solarposition(d.index + pd.Timedelta(seconds=30), lat, lon)
    mu = np.cos(np.deg2rad(sun["zenith"].to_numpy())).clip(0)
    top = 1361.0 * pvlib.irradiance.get_extra_radiation(d.index).to_numpy() / 1366.1
    within = lambda x, low, high: x.where((x > low) & (x < high))
    single = within(d["global"], -4, top * 1.5 * mu ** 1.2 + 100)
    beam = within(d["direct_normal"], -4, top)
    diffuse = within(d["diffuse"], -4, top * 0.95 * mu ** 1.2 + 50)
    m = pd.DataFrame({"global": (beam * mu + diffuse).fillna(single).clip(lower=0), "direct": (beam * mu).clip(lower=0), "diffuse": diffuse.clip(lower=0),
                      "longwave": within(d["longwave_down"], 40, 700), "pressure": d["pressure"].where(d["pressure"] > 300), "mu": mu})
    hour = m.index.floor("h")
    h = m.groupby(hour).mean().where(m.groupby(hour).count() >= 50)

    def steady(x):
        x = x.dropna()
        if len(x) < 55 or x.min() < 300:
            return False
        t = (x.index - x.index[0]).total_seconds().to_numpy()
        around = x.to_numpy() - np.polyval(np.polyfit(t, x.to_numpy(), 2), t)      # the slow change with the height of the sun is allowed
        return bool(np.abs(around).max() < 0.02 * x.mean())
    h["sunshine"] = beam.groupby(hour).apply(steady) & (h["mu"] > 0.2) & (h["diffuse"] < 0.3 * h["global"])
    h.index = h.index + pd.Timedelta(minutes=30)
    return h


def model_hours(folder, program, lat, lon):
    """aktina and MERRA-2 in the grid cell nearest to the station."""
    info = json.loads((folder / "download.json").read_text())
    runaktina.check(folder, info)
    results = folder / "results"
    results.mkdir(exist_ok=True)
    (start, end, hours), = runaktina.parts(info)
    config = runaktina.configuration(folder, "hourly", start, end, hours, results / "aktina.nc", False, bool(info.get("profiles")))
    config["output"]["variables"] = ["toa_down", "ssr", "ssr_direct", "ssr_diffuse", "ssr_clear", "ssr_direct_clear", "lw_down", "lw_down_clear"]
    (results / "aktina.json").write_text(json.dumps(config, indent=2))
    runaktina.run(program, results / "aktina.json", results / "aktina.log", first=True)
    clean = lambda v: np.ma.filled(np.ma.masked_invalid(v).astype("f8"), np.nan)
    with netCDF4.Dataset(results / "aktina.nc") as f:
        i, j = int(np.abs(f["lat"][:] - lat).argmin()), int(np.abs(f["lon"][:] - lon).argmin())
        time = pd.to_datetime([str(t) for t in netCDF4.num2date(f["time"][:], f["time"].units)], utc=True)
        out = pd.DataFrame({v: clean(f[v][:, i, j]) for v in config["output"]["variables"]}, index=time)
    out["ssr_diffuse_clear"] = out["ssr_clear"] - out["ssr_direct_clear"]
    theirs = []
    for path in sorted(folder.glob("clouds_albedo_*.nc")):
        with netCDF4.Dataset(path) as f, netCDF4.Dataset(folder / path.name.replace("clouds_albedo", "atmosphere")) as g:
            time = pd.to_datetime([str(t) for t in netCDF4.num2date(f["time"][:], f["time"].units)], utc=True)
            get = lambda file, n: clean(file[n][:, i, j])
            up, e = get(f, "EMIS") * SIGMA * get(g, "TS") ** 4, get(f, "EMIS")
            # MERRA-2's file has only the net longwave: net = emissivity x (down - sigma T^4)
            solar, clear, down = get(f, "SWGDN"), get(f, "SWGDNCLR"), (get(f, "LWGNT") + up) / e
            # Its clear-sky net longwave does not follow the temperature of the ground through the day, so the same step gives nonsense there
            # (clear sky warmer than cloudy sky). Instead: the all-sky value in the hours when MERRA-2 itself has no clouds.
            theirs.append(pd.DataFrame({"SWGDN": solar, "SWGDNCLR": clear, "LWDOWN": down,
                                        "LWDOWNCLR": np.where(solar > 0.99 * clear, down, np.nan), "PS": get(g, "PS"), "T2M": get(g, "T2M")}, index=time))
    out = out.join(pd.concat(theirs))
    out.index = out.index.round("min")
    return out


def numbers(h, measured, model):
    """Hours, mean of the measurement, bias and RMSE of a model."""
    if model is None:
        return None
    x = h[[measured, model]].dropna()
    d = x[model] - x[measured]
    return (len(x), x[measured].mean(), d.mean(), float(np.sqrt((d ** 2).mean()))) if len(x) else None


def table(title, hours, quantities, rows):
    print(f"\n{title}\n{'W/m2':26s}{'hours':>7s}{'measured':>10s}{'aktina bias':>13s}{'RMSE':>7s}{'MERRA-2 bias':>14s}{'RMSE':>7s}")
    for name, measured, ours, theirs, day in quantities:
        print(name)
        parts = [(s, h) for s, h in hours.items()]
        near = [h for h in hours.values() if abs(h.attrs["higher"]) <= FAR]
        if len(near) > 1:
            parts.append(("ALL", pd.concat(near)))
        for s, h in parts:
            h = h[h["toa_down"] > 1] if day else h
            use = h[[c for c in (measured, ours, theirs) if c]].dropna()          # the same hours for both models
            a, b = numbers(use, measured, ours), numbers(use, measured, theirs)
            if not a:
                continue
            far = "" if s == "ALL" or abs(h.attrs.get("higher", 0)) <= FAR else " *"
            print(f"  {s + far:24s}{a[0]:7d}{a[1]:10.1f}{a[2]:+13.1f}{a[3]:7.1f}" + (f"{b[2]:+14.1f}{b[3]:7.1f}" if b else f"{'-':>14s}{'-':>7s}"))
            rows.append([title, name, s, a[0], f"{a[1]:.2f}", f"{a[2]:.2f}", f"{a[3]:.2f}", *((f"{b[2]:.2f}", f"{b[3]:.2f}") if b else ("", ""))])


def picture(hours, stations, path):
    try:
        import matplotlib
    except ImportError:
        print("(pip install matplotlib to also get the picture)")
        return
    matplotlib.use("Agg")
    import matplotlib.dates
    import matplotlib.pyplot as plt
    n = len(hours)
    fig, axes = plt.subplots(n, 2, figsize=(14, 2.3 * n + 1), sharex=True, squeeze=False, constrained_layout=True)
    for row, (s, h) in zip(axes, hours.items()):
        for ax, m, ours, theirs, what in ((row[0], "global", "ssr", "SWGDN", "solar"), (row[1], "longwave", "lw_down", "LWDOWN", "longwave")):
            ax.plot(h.index, h[theirs], color="#A9B2BD", lw=2, label="MERRA-2")
            ax.plot(h.index, h[ours], color="#2A78D6", lw=2, label="aktina")
            ax.plot(h.index, h[m], "o", color="#1F2A3A", ms=3.2, label="measured")
            ax.set_title(f"{s} {stations[s]['place']}: {what} at the ground", fontsize=10, loc="left")
            ax.set_ylabel("W/m²")
            ax.grid(color="#E3E7EC", lw=0.8)
            ax.spines[["top", "right"]].set_visible(False)
        row[0].set_ylim(bottom=0)
    axes[-1, 0].xaxis.set_major_formatter(matplotlib.dates.ConciseDateFormatter(axes[-1, 0].xaxis.get_major_locator()))
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="outside upper right", ncols=3, frameon=False)
    fig.savefig(path, dpi=130)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", required=True, help="a folder made by download_bsrn.py")
    p.add_argument("--aktina", default="aktina", help="the aktina program, if it is not found by itself")
    a = p.parse_args()
    folder = pathlib.Path(a.input).expanduser().resolve()
    if not (folder / "stations.json").exists():
        raise SystemExit(f"{folder} has no stations.json: it is not a folder of download_bsrn.py, or the download is not complete")
    stations = json.loads((folder / "stations.json").read_text())
    program = shutil.which(str(pathlib.Path(a.aktina).expanduser())) or shutil.which(str(pathlib.Path.home() / ".local/bin/aktina"))
    if not program:
        raise SystemExit("aktina not found. Install it, or give its path: --aktina /path/to/aktina")

    hours = {}
    for s, x in stations.items():
        print(f"{s} {x['place']}")
        h = measured_hours(folder / f"{s}.csv.gz", x["lat"], x["lon"])
        merra, = (folder / s).glob("merra2_hourly_*")
        h = h.join(model_hours(merra, program, x["lat"], x["lon"]), how="inner")
        h["sunshine"] = h["sunshine"].fillna(False).astype(bool)
        # How much the grid cell lies above the station, from the pressures. Without a barometer: from the height of the station in a
        # standard column of air with the temperature of the day.
        scale = 29.27 * (h["T2M"].mean() + 0.00325 * x["height"])
        pressure = h["pressure"].mean() * 100
        if np.isnan(pressure):
            pressure = 101325 * np.exp(-x["height"] / scale)
        h.attrs["higher"] = float(scale * np.log(pressure / h["PS"].mean()))
        h["cell_above"] = h.attrs["higher"]
        hours[s] = h

    first, last = min(h.index[0] for h in hours.values()), max(h.index[-1] for h in hours.values())
    print(f"\n{first:%Y-%m-%d %H:%M} to {last:%Y-%m-%d %H:%M} UTC, model minus measurement")
    rows = []
    table("ALL HOURS", hours, ALL_SKY, rows)
    def sunny(h):
        x = h[h["sunshine"]]
        x.attrs = h.attrs
        return x
    if any(h["sunshine"].any() for h in hours.values()):
        table("STEADY SUNSHINE, models without clouds", {s: sunny(h) for s, h in hours.items()}, SUNSHINE, rows)
    else:
        print("\nNo hour with steady sunshine at any station.")
    print("\nheight of the grid cell above the station, m: " + ", ".join(f"{s} {h.attrs['higher']:+.0f}" for s, h in hours.items()))
    if any(abs(h.attrs["higher"]) > FAR for h in hours.values()):
        print(f"* more than {FAR} m apart, not in ALL: a higher cell has thinner, colder air, so less longwave and more solar radiation")

    results = folder / "results"
    results.mkdir(exist_ok=True)
    pd.concat(hours, names=["station", "time"]).round(2).to_csv(results / "hours.csv")
    with open(results / "statistics.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["hours", "quantity", "station", "number", "measured", "aktina bias", "aktina RMSE", "MERRA-2 bias", "MERRA-2 RMSE"])
        w.writerows(rows)
    picture(hours, stations, results / "comparison.png")
    print(f"\nresults: {results}")
    print(f'\nInteractive page and figures, also for several periods together:\n  python report_bsrn.py --input "{a.input}"')


if __name__ == "__main__":
    main()
