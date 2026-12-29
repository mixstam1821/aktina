#!/usr/bin/env python3
"""Run aktina (solar and longwave radiation) on a folder made by download.py, and compare with MERRA-2's own radiation.

    python runaktina.py --input merra2_hourly_20260105-1000_20260105-1300_34_42_19_29

Add --average day, --average month or both (--average day month) to also get daily or monthly means of hourly results.

Add --merra_sun to give aktina the same sun position as MERRA-2, which seems to ignore that the real sun is up to
16 minutes early or late. The differences then come from the radiation alone. Use it only for comparisons.

Results go to a folder `results` (or `results_merra_sun`) inside the input folder:
    aktina.nc         radiation from aktina
    aktina_day.nc     its daily means (aktina_month.nc: monthly means)
    comparison.png    maps: aktina, MERRA-2 and the difference, averaged over the whole time
    comparison.csv    the same comparison for every time step
    aktina.json       the configuration (open it in the aktina interface, or: aktina run aktina.json)
    aktina.log        everything aktina reported
"""
import argparse
import csv
import datetime as dt
import json
import pathlib
import shutil
import subprocess

import netCDF4
import numpy as np

VARIABLES = ["ssr", "ssr_direct", "ssr_diffuse", "ssr_net", "ssr_clear", "toa_down", "toa_up",
             "lw_down", "lw_up", "lw_net", "lw_net_clear", "olr", "olr_clear", "net_surface", "net_toa"]
SOLAR = [("incoming at the top", "toa_down", "SWTDN"), ("ground, all sky", "ssr", "SWGDN"),
         ("ground, clear sky", "ssr_clear", "SWGDNCLR")]
LONGWAVE = [("outgoing at the top", "olr", "LWTUP"), ("outgoing, clear sky", "olr_clear", "LWTUPCLR"),
            ("net at the ground", "lw_net", "LWGNT"), ("net ground, clear sky", "lw_net_clear", "LWGNTCLR")]
PAIRS = SOLAR + LONGWAVE
MAPS = [("solar radiation at the ground", "ssr", "SWGDN"), ("outgoing longwave radiation", "olr", "LWTUP"),
        ("net longwave radiation at the ground", "lw_net", "LWGNT")]


def configuration(folder, mode, start, end, hours, output, merra_sun, profiles):
    """The aktina configuration for the files of download.py."""
    date = "{yyyy}{mm}{dd}" if mode == "hourly" else "{yyyy}{mm}"
    atmosphere, clouds, aerosol = (str(folder / f"{n}_{date}.nc") for n in ("atmosphere", "clouds_albedo", "aerosol"))
    period = {"start": str(start), "end": str(end), "step": "hour" if mode == "hourly" else "month"}
    if hours:
        period["hours"] = hours
    # Full profiles and cloud heights from the same place, or a standard atmosphere bent through a few known values
    deep = str(folder / f"profiles_{date}.nc")
    height = lambda cloud, end, usual: {"path": deep, "var": cloud + end} if profiles else usual
    if profiles:
        air = {n: {"path": deep, "var": v} for n, v in (("temperature", "T"), ("specific_humidity", "QV"), ("ozone_mmr", "O3"),
                                                        ("layer_thickness", "DELP"))}
    else:
        air = {"humidity_2m": "QV2M",
               "levels": [{"pressure": p * 100, "temperature": f"T{p}", "humidity": f"Q{p}"} for p in (850, 500, 250)]}
    return {
        "name": folder.name,
        "period": period,
        "domain": {},                        # empty: the grid of the input files
        "meteorology": {"path": atmosphere, "surface_pressure": "PS", "temperature_2m": "T2M",
                        "water_vapour": "TQV", "ozone": "TO3", "skin_temperature": "TS", **air},
        "clouds": {"kind": "types", "path": clouds, "types": [
            {"name": "low", "fraction": "CLDLOW", "optical_depth": "TAULOW", "night_optical_depth": height("LOW", "TAU", 8.0), "radius": 10,
             "top_pressure": height("LOW", "TOP", 80000), "base_pressure": height("LOW", "BASE", 90000)},
            {"name": "middle", "fraction": "CLDMID", "optical_depth": "TAUMID", "night_optical_depth": height("MID", "TAU", 6.0), "radius": 10,
             "top_pressure": height("MID", "TOP", 54000), "base_pressure": height("MID", "BASE", 62000)},
            {"name": "high", "fraction": "CLDHGH", "optical_depth": "TAUHGH", "night_optical_depth": height("HGH", "TAU", 1.0), "radius": 30, "ice": True,
             "top_pressure": height("HGH", "TOP", 25000), "base_pressure": height("HGH", "BASE", 35000)}]},
        "aerosol": {"kind": "column", "path": aerosol, "aod": "TOTEXTTAU", "scattering_aod": "TOTSCATAU",
                    "angstrom": "TOTANGSTR", "asymmetry": 0.7,
                    "dust_aod": "DUEXTTAU", "dust_mass": "DUCMASS", "sea_salt_aod": "SSEXTTAU", "sulfate_aod": "SUEXTTAU",
                    "organic_carbon_aod": "OCEXTTAU", "black_carbon_aod": "BCEXTTAU"},
        "surface": {"path": clouds, "vis_direct": "ALBVISDR", "vis_diffuse": "ALBVISDF",
                    "nir_direct": "ALBNIRDR", "nir_diffuse": "ALBNIRDF", "emissivity": "EMIS"},
        "physics": {"overlap": "random", **({"equation_of_time": False} if merra_sun else {})},
        "output": {"path": str(output), "overwrite": True, "variables": VARIABLES},
    }


def parts(info):
    """Date ranges with the same hours. A range like 5 Jan 22:00 to 7 Jan 03:00 needs up to three."""
    if info["mode"] == "monthly":
        a, b = (dt.date.fromisoformat(info[k] + "-01") for k in ("first", "last"))
        return [(a, (b + dt.timedelta(days=32)).replace(day=1) - dt.timedelta(days=1), None)]
    a, b = (dt.datetime.strptime(info[k], "%Y-%m-%d %H:%M") for k in ("first", "last"))
    day = dt.timedelta(days=1)
    d1, d2 = a.date(), b.date()
    if d1 == d2:
        return [(d1, d1, list(range(a.hour, b.hour + 1)))]
    out, tail = [], []
    if a.hour > 0:
        out.append((d1, d1, list(range(a.hour, 24))))
        d1 += day
    if b.hour < 23:
        tail.append((d2, d2, list(range(0, b.hour + 1))))
        d2 -= day
    if d1 <= d2:
        out.append((d1, d2, None))
    return out + tail


def check(folder, info):
    """Stop when a file is missing: aktina would fill short gaps by interpolation."""
    stamps, day = set(), parts(info)[0][0]
    while day <= parts(info)[-1][1]:
        stamps.add(f"{day:%Y%m%d}" if info["mode"] == "hourly" else f"{day:%Y%m}")
        day += dt.timedelta(days=1)
    names = [f"{n}_{s}.nc" for s in sorted(stamps) for n in (*(("profiles",) if info.get("profiles") else ()), "atmosphere", "clouds_albedo", "aerosol")]
    missing = [n for n in names if not (folder / n).exists()]
    if missing:
        raise SystemExit(f"{len(missing)} file(s) missing, for example {missing[0]}.\n"
                         "The download is not complete: run the same download.py command again.")
    with netCDF4.Dataset(folder / names[-3]) as f, netCDF4.Dataset(folder / names[-1]) as g:
        if "TS" not in f.variables or "DUEXTTAU" not in g.variables:
            raise SystemExit("This folder was made by an older download.py, without the data for longwave radiation.\n"
                             "Run the same download command with the new download.py: it adds what is missing.")
    if not info.get("profiles"):
        print("note: no full profiles in this folder, so longwave radiation is less accurate"
              + (" (add --profiles yes to the download command)" if info["mode"] == "hourly" else ""))


def run(program, config, log, first):
    """Run aktina. Progress and warnings go to the screen, everything to the log."""
    print(f"aktina run {config}", flush=True)
    with open(log, "w" if first else "a") as f:
        p = subprocess.Popen([program, "run", str(config)], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        lines = []
        for line in p.stdout:
            f.write(line)
            lines.append(line)
            if " step " in line or line.startswith(("DONE", "note", "warning")):
                print("  " + line, end="", flush=True)
    if p.wait():
        print("".join(lines[-5:]))
        raise SystemExit("aktina stopped with the message above.")


def append(target, source):
    """Add the time steps of one result file to another."""
    with netCDF4.Dataset(target, "a") as t, netCDF4.Dataset(source) as s:
        t.set_auto_maskandscale(False)
        s.set_auto_maskandscale(False)
        n = len(t.dimensions["time"])
        for i in range(len(s.dimensions["time"])):
            for name, v in s.variables.items():
                if v.dimensions[:1] == ("time",):
                    t[name][n + i] = v[i]


def report_empty(folder, stamp, j, holes, lat, empty):
    """Which input is missing in the sunlit cells that aktina left empty?"""
    if not holes.any():
        return
    for file in ("atmosphere", "clouds_albedo", "aerosol"):
        with netCDF4.Dataset(folder / f"{file}_{stamp}.nc") as f:
            for name, v in f.variables.items():
                if v.ndim != 3 or name.startswith("SW"):
                    continue
                gone = holes & np.ma.getmaskarray(np.ma.masked_invalid(v[j]))
                if gone.any():
                    rows = np.asarray(lat)[gone.any(axis=1)]
                    n, a, b = empty.get(name, (0, 90.0, -90.0))
                    empty[name] = (n + int(gone.sum()), min(a, rows.min()), max(b, rows.max()))


def compare(folder, results, mode):
    """Statistics weighted by area (solar: sunlit cells only), one line per time step, and maps of the time mean."""
    filled = lambda v, i: np.ma.filled(np.ma.masked_invalid(v[i]).astype("f8"), np.nan)
    total = {p[0]: np.zeros(5) for p in PAIRS}          # area, aktina, MERRA-2, difference, squared difference
    mean, steps, rows, empty = {m[1]: 0.0 for m in MAPS}, 0, [], {}
    with netCDF4.Dataset(results / "aktina.nc") as ours:
        lat, lon = ours["lat"][:], ours["lon"][:]
        area = np.cos(np.deg2rad(np.asarray(lat)))[:, None] * np.ones(len(lon))
        area = np.maximum(area, 1e-3)
        times = netCDF4.num2date(ours["time"][:], ours["time"].units, only_use_cftime_datetimes=False)
        for i, t in enumerate(times):
            stamp = f"{t:%Y%m%d}" if mode == "hourly" else f"{t:%Y%m}"
            with netCDF4.Dataset(folder / f"clouds_albedo_{stamp}.nc") as theirs:
                j = 0
                if mode == "hourly":
                    j = int(np.argmin(np.abs(theirs["time"][:] - (60 * t.hour + t.minute))))
                sun = filled(theirs["SWTDN"], j) > 1
                row = [f"{t:%Y-%m-%d %H:%M}" if mode == "hourly" else f"{t:%Y-%m}"]
                for label, x, y in PAIRS:
                    a, m = filled(ours[x], i), filled(theirs[y], j)
                    if x in mean:
                        mean[x] = mean[x] + np.array([a, m])
                    if x == "ssr":
                        report_empty(folder, stamp, j, sun & ~np.isfinite(a), lat, empty)
                    ok = np.isfinite(a) & np.isfinite(m) & (sun if (label, x, y) in SOLAR else True)
                    a, m, w = a[ok], m[ok], area[ok]
                    s = np.array([w.sum(), (w * a).sum(), (w * m).sum(), (w * (a - m)).sum(), (w * (a - m) ** 2).sum()])
                    total[label] += s
                    row += [f"{v:.2f}" for v in (s[1] / s[0], s[2] / s[0], s[3] / s[0], (s[4] / s[0]) ** 0.5)] if s[0] else [""] * 4
                rows.append(row)
                steps += 1

    with open(results / "comparison.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["time (UTC)"] + [f"{x} {k}" for _, x, _ in PAIRS for k in ("aktina", "MERRA-2", "bias", "RMSE")])
        w.writerows(rows)

    print(f"\n{rows[0][0]} to {rows[-1][0]}, {steps} {'hour' if mode == 'hourly' else 'month'}(s), area means, W/m2")
    for title, pairs in (("SOLAR (sunlit cells)", SOLAR), ("LONGWAVE (all cells)", LONGWAVE)):
        if not total[pairs[0][0]][0]:
            print(f"{title}: the sun is below the horizon everywhere at these hours")
            continue
        print(f"{title:24s}{'aktina':>9s}{'MERRA-2':>9s}{'bias':>8s}{'bias %':>8s}{'RMSE':>8s}")
        for label, _, _ in pairs:
            n, a, m, d, q = total[label]
            if n:
                print(f"  {label:22s}{a / n:9.1f}{m / n:9.1f}{d / n:+8.1f}{100 * d / abs(m):+8.1f}{(q / n) ** 0.5:8.1f}")
    for name, (count, south, north) in empty.items():
        print(f"empty cells: {name} is missing in {count} of them, between {south:.1f} and {north:.1f} degrees north")

    try:
        import matplotlib
    except ImportError:
        print("(pip install matplotlib to also get the maps)")
        return
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(len(MAPS), 3, figsize=(15, 4.2 * len(MAPS)), constrained_layout=True)
    for ax, (what, x, _) in zip(axes, MAPS):
        a, m = (np.asarray(v, "f8") / steps for v in mean[x])
        low, high = np.nanmin([a, m]), np.nanmax([a, m])
        s = np.nanpercentile(np.abs(a - m), 99.5) or 1        # a few extreme cells must not hide the rest
        for p, v, title in ((ax[0], a, "aktina"), (ax[1], m, "MERRA-2")):
            c = p.pcolormesh(lon, lat, v, vmin=low, vmax=high, cmap="viridis")
            p.set_title(f"{title}: {what}", fontsize=10)
        fig.colorbar(c, ax=ax[:2], label="W/m²")
        d = ax[2].pcolormesh(lon, lat, a - m, vmin=-s, vmax=s, cmap="RdBu_r")
        fig.colorbar(d, ax=ax[2], label="W/m²", extend="both")
        ax[2].set_title("aktina minus MERRA-2", fontsize=10)
    fig.suptitle(rows[0][0] if len(rows) == 1 else f"Mean of {rows[0][0]} to {rows[-1][0]}")
    fig.savefig(results / "comparison.png", dpi=130)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", required=True, help="a folder made by download.py")
    p.add_argument("--aktina", default="aktina", help="the aktina program, if it is not found by itself")
    p.add_argument("--merra_sun", action="store_true", help="use MERRA-2's sun position, only for comparison")
    p.add_argument("--average", nargs="+", choices=["day", "month"], default=[], help="also write daily or monthly means")
    a = p.parse_args()
    folder = pathlib.Path(a.input).expanduser().resolve()
    try:
        info = json.loads((folder / "download.json").read_text())
    except FileNotFoundError:
        raise SystemExit(f"{folder} is not a folder made by download.py (no download.json inside)")
    check(folder, info)
    program = shutil.which(a.aktina) or shutil.which(str(pathlib.Path.home() / ".local/bin/aktina"))
    if not program:
        raise SystemExit("aktina not found. Install it, or give its path: --aktina /path/to/aktina")

    results = folder / ("results_merra_sun" if a.merra_sun else "results")
    results.mkdir(exist_ok=True)
    ranges = parts(info)
    for k, (start, end, hours) in enumerate(ranges):
        end_name = "" if k == 0 else f"_{k + 1}"
        output, config = results / f"aktina{end_name}.nc", results / f"aktina{end_name}.json"
        config.write_text(json.dumps(configuration(folder, info["mode"], start, end, hours, output, a.merra_sun, bool(info.get("profiles"))), indent=2))
        run(program, config, results / "aktina.log", first=k == 0)
        if k:
            append(results / "aktina.nc", output)
            output.unlink()
    for to in a.average:
        subprocess.run([program, "average", to, str(results / "aktina.nc")])
    compare(folder, results, info["mode"])
    print(f"\nresults: {results}")


if __name__ == "__main__":
    main()
