#!/usr/bin/env python3
"""Make an interactive page and figures from the results of compare_bsrn.py. Several periods can go into one report.

    python report_bsrn.py --input bsrn_20260301_20260303 bsrn_20260710_20260712

Writes to the folder `report` (or --output):
    report.html                 one file, opens in any browser without internet: choose station, period, hours and quantity
    statistics.csv              the numbers for every choice
    validation-scatter.png      models against measurements in steady sunshine
    validation-stations.png     bias of every station
    validation-days.png         hour by hour at a few stations (--days BUD FPE chooses them)

--public leaves the hourly values of stations outside NOAA's network out of report.html, and keeps their statistics. BSRN does not
allow passing its data on without its agreement (https://bsrn.awi.de/data/conditions-of-data-release/), so use --public for a page
on the web.
"""
import argparse
import csv
import json
import pathlib

import numpy as np
import pandas as pd

# place, latitude, longitude, height in m, measured by NOAA (SURFRAD, free to publish)
STATIONS = {
    "BUD": ("Budapest, Hungary", 47.4291, 19.1822, 139, False), "INO": ("Magurele, Romania", 44.3439, 26.0123, 110, False),
    "LIM": ("Limassol, Cyprus", 34.6744, 33.0404, 31, False), "LMP": ("Lampedusa, Italy", 35.518, 12.63, 50, False),
    "PAY": ("Payerne, Switzerland", 46.8123, 6.9422, 491, False), "CNR": ("Cener, Spain", 42.816, -1.601, 471, False),
    "PAL": ("Palaiseau, France", 48.713, 2.208, 156, False), "CAB": ("Cabauw, Netherlands", 51.968, 4.928, 0, False),
    "LIN": ("Lindenberg, Germany", 52.21, 14.122, 125, False), "TOR": ("Toravere, Estonia", 58.2641, 26.4613, 70, False),
    "TAM": ("Tamanrasset, Algeria", 22.7903, 5.5292, 1385, False),
    "BON": ("Bondville, Illinois", 40.0667, -88.3667, 213, True), "GCR": ("Goodwin Creek, Mississippi", 34.2547, -89.8729, 98, True),
    "PSU": ("Rock Springs, Pennsylvania", 40.72, -77.9333, 376, True), "SXF": ("Sioux Falls, South Dakota", 43.73, -96.62, 473, True),
    "FPE": ("Fort Peck, Montana", 48.3167, -105.1, 634, True), "DRA": ("Desert Rock, Nevada", 36.626, -116.018, 1007, True),
    "BOS": ("Boulder, Colorado", 40.125, -105.237, 1689, True),
}
FAR = 200                                                     # as in compare_bsrn.py
# quantity: measured; aktina and MERRA-2 with clouds; without clouds; only by day
QUANTITIES = {"global": ("global", "ssr", "SWGDN", "ssr_clear", "SWGDNCLR", True),
              "direct": ("direct", "ssr_direct", None, "ssr_direct_clear", None, True),
              "diffuse": ("diffuse", "ssr_diffuse", None, "ssr_diffuse_clear", None, True),
              "longwave": ("longwave", "lw_down", "LWDOWN", "lw_down_clear", "LWDOWNCLR", False)}
NAMES = {"global": "solar, total", "direct": "solar, direct beam", "diffuse": "solar, diffuse", "longwave": "longwave down"}
SKIES = {"all": "all hours", "sun": "steady sunshine", "day": "daily means"}
BLUE, GRAY, INK, SOFT, GRID = "#2A78D6", "#98A1AD", "#1F2A3A", "#5A6675", "#E3E7EC"


def load(inputs):
    """All hours of all periods, with the name of the period and the height of the cell above the station."""
    frames = []
    for i in inputs:
        path = pathlib.Path(i).expanduser()
        path = path if path.is_file() else path / "results" / "hours.csv"
        if not path.exists():
            raise SystemExit(f"{path} not found. Run compare_bsrn.py --input {i} first.")
        d = pd.read_csv(path, parse_dates=["time"])
        d["time"] = pd.to_datetime(d["time"], utc=True)
        first, last = d["time"].min(), d["time"].max()
        d["start"], d["period"] = first, f"{first.day}\u2013{last.day} {last:%B %Y}" if first.month == last.month else f"{first:%d %b} \u2013 {last:%d %b %Y}"
        if "cell_above" not in d:                             # written by an older compare_bsrn.py
            d["cell_above"] = np.nan
            for s, g in d.groupby("station"):
                h = STATIONS[s][3]
                scale = 29.27 * (288 + 0.00325 * h)
                p = g["pressure"].mean() * 100
                p = 101325 * np.exp(-h / scale) if np.isnan(p) else p
                d.loc[g.index, "cell_above"] = scale * np.log(p / g["PS"].mean())
        frames.append(d)
    d = pd.concat(frames, ignore_index=True).drop_duplicates(["station", "time"]).sort_values(["start", "station", "time"])
    d["sunshine"] = d["sunshine"].astype(bool)
    return d


def choose(d, quantity, sky):
    """The hours (or days) of one quantity: measured, aktina, MERRA-2."""
    m, a, b, a0, b0, by_day = QUANTITIES[quantity]
    if sky == "sun":
        d, a, b = d[d["sunshine"]], a0, b0
    elif sky == "all" and by_day:
        d = d[d["toa_down"] > 1]
    x = pd.DataFrame({"station": d["station"], "period": d["period"], "time": d["time"], "measured": d[m], "aktina": d[a], "merra": d[b] if b else np.nan})
    x = x.dropna(subset=["measured", "aktina", "merra"] if b else ["measured", "aktina"])
    if sky == "day":
        g = x.assign(time=x["time"].dt.floor("D")).groupby(["station", "period", "time"])
        x = g.mean()[g.size() == 24].reset_index()
    return x


def numbers(x):
    """Number, mean of the measurements, then bias, RMSE and correlation of aktina and of MERRA-2."""
    if not len(x):
        return None
    out = [len(x), x["measured"].mean()]
    for m in ("aktina", "merra"):
        e = x[m] - x["measured"]
        if e.isna().any():
            out += [None] * 3
        else:
            r = np.corrcoef(x[m], x["measured"])[0, 1] if len(x) > 2 and x["measured"].std() > 0 and x[m].std() > 0 else None
            out += [e.mean(), float(np.sqrt((e ** 2).mean())), r]
    return [v if v is None or i == 0 else round(float(v), 3 if i in (4, 7) else 2) for i, v in enumerate(out)]


def statistics(d):
    """{station: {period: {sky: {quantity: numbers}}}}, with ALL for stations and periods."""
    out = {}
    near = d["cell_above"].abs() <= FAR
    periods = list(dict.fromkeys(d["period"]))
    for sky in SKIES:
        for q in QUANTITIES:
            x = choose(d, q, sky)
            n = choose(d[near], q, sky)
            for s in ["ALL", *dict.fromkeys(d["station"])]:
                y = n if s == "ALL" else x[x["station"] == s]
                for p in ["ALL", *periods]:
                    v = numbers(y if p == "ALL" else y[y["period"] == p])
                    if v:
                        out.setdefault(s, {}).setdefault(p, {}).setdefault(sky, {})[q] = v
    return out


def page(d, stats, path, public):
    here = pathlib.Path(__file__).resolve().parent
    columns = ["global", "direct", "diffuse", "longwave", "ssr", "ssr_direct", "ssr_diffuse", "lw_down",
               "ssr_clear", "ssr_direct_clear", "ssr_diffuse_clear", "lw_down_clear", "SWGDN", "LWDOWN", "SWGDNCLR", "LWDOWNCLR", "toa_down"]
    stations, periods = {}, list(dict.fromkeys(d["period"]))
    for s in sorted(dict.fromkeys(d["station"]), key=list(STATIONS).index):
        place, lat, lon, height, noaa = STATIONS[s]
        g = d[d["station"] == s]
        above = {p: round(float(x["cell_above"].iloc[0])) for p, x in g.groupby("period")}
        stations[s] = {"place": place, "lat": lat, "lon": lon, "height": height, "noaa": noaa, "above": above}
        if noaa or not public:
            v = g[columns].round(1).astype(object).where(g[columns].notna(), None)
            stations[s]["rows"] = [[int(t.timestamp()) // 1800, periods.index(p), int(sun), *row]
                                   for t, p, sun, row in zip(g["time"], g["period"], g["sunshine"], v.values.tolist())]
    data = {"stations": stations, "periods": periods, "stats": stats, "public": public, "far": FAR}
    template = (here / "report_template.html").read_text(encoding="utf-8")
    path.write_text(template.replace("/*DATA*/null", json.dumps(data, separators=(",", ":"), ensure_ascii=False).replace("</", "<\\/")), encoding="utf-8")


def style():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 11, "axes.edgecolor": SOFT, "axes.labelcolor": INK, "text.color": INK, "xtick.color": SOFT, "ytick.color": SOFT,
                         "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "axes.axisbelow": True,
                         "savefig.dpi": 160, "figure.constrained_layout.use": True})
    return plt


def scatter(d, path):
    """Steady sunshine, solar and longwave: the two models against the measurements."""
    plt = style()
    near = d[d["cell_above"].abs() <= FAR]
    fig, axes = plt.subplots(2, 2, figsize=(9.6, 9.4))
    for col, q in enumerate(("global", "longwave")):
        x = choose(near, q, "sun")
        if not len(x):
            continue
        low, high = x[["measured", "aktina", "merra"]].min().min(), x[["measured", "aktina", "merra"]].max().max()
        pad = 0.05 * (high - low)
        for row, (m, name, color) in enumerate((("aktina", "aktina", BLUE), ("merra", "MERRA-2", "#6B7683"))):
            ax = axes[row, col]
            ax.plot([low - pad, high + pad], [low - pad, high + pad], color=SOFT, lw=1)
            ax.plot(x["measured"], x[m], "o", ms=5, color=color, alpha=0.55, mew=0)
            v = numbers(x)[2:5] if m == "aktina" else numbers(x)[5:8]
            ax.text(0.04, 0.96, f"{len(x)} hours\nbias {v[0]:+.1f} W/m²\nRMSE {v[1]:.1f} W/m²\nr = {v[2]:.3f}", transform=ax.transAxes, va="top")
            ax.set(xlim=(low - pad, high + pad), ylim=(low - pad, high + pad), aspect="equal", xlabel="measured, W/m²", ylabel=f"{name}, W/m²")
            ax.set_title(f"{name}: {'solar radiation' if q == 'global' else 'longwave radiation'} at the ground", loc="left", fontsize=12, fontweight="bold")
    fig.savefig(path)
    plt.close(fig)


def station_bias(d, stats, path):
    """Bias at every station in steady sunshine."""
    plt = style()
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 5.6), sharey=True)
    names = [s for s in STATIONS if stats.get(s, {}).get("ALL", {}).get("sun", {}).get("global")]
    names.sort(key=lambda s: -STATIONS[s][1])
    far = {s for s in names if (d[d["station"] == s]["cell_above"].abs() > FAR).any()}
    for ax, q in zip(axes, ("global", "longwave")):
        ax.axvline(0, color=SOFT, lw=1.2)
        for i, s in enumerate(names):
            v = stats[s]["ALL"]["sun"].get(q)
            if not v:
                continue
            if v[5] is not None:
                ax.plot([v[2], v[5]], [i, i], color=GRID, lw=3, zorder=1)
                ax.plot(v[5], i, "o", ms=9, color=GRAY, label="MERRA-2" if i == 0 else None)
            ax.plot(v[2], i, "o", ms=9, color=BLUE, label="aktina" if i == 0 else None)
        ax.set_title(("Solar, total" if q == "global" else "Longwave down") + ": model minus measured", loc="left", fontsize=12, fontweight="bold")
        ax.set_xlabel("bias in steady sunshine, W/m²")
        ax.grid(axis="y", visible=False)
    axes[0].set_yticks(range(len(names)), [f"{STATIONS[s][0]} ({stats[s]['ALL']['sun']['global'][0]} h){' *' if s in far else ''}" for s in names], color=INK)
    axes[0].invert_yaxis()
    handles = [plt.Line2D([], [], ls="", marker="o", ms=9, color=c, label=n) for c, n in ((BLUE, "aktina"), (GRAY, "MERRA-2"))]
    fig.legend(handles=handles, loc="outside upper right", ncols=2, frameon=False)
    fig.savefig(path)
    plt.close(fig)


def days(d, names, period, path):
    """Hour by hour at a few stations."""
    plt = style()
    import matplotlib.dates as md
    d = d[d["period"] == period]
    fig, axes = plt.subplots(len(names), 2, figsize=(12.5, 2.35 * len(names) + 0.7), sharex=True, squeeze=False)
    for row, s in zip(axes, names):
        h = d[d["station"] == s].set_index("time")
        for ax, m, a, b, what in ((row[0], "global", "ssr", "SWGDN", "solar"), (row[1], "longwave", "lw_down", "LWDOWN", "longwave")):
            ax.plot(h.index, h[b], color=GRAY, lw=2, label="MERRA-2")
            ax.plot(h.index, h[a], color=BLUE, lw=2, label="aktina")
            ax.plot(h.index, h[m], "o", ms=3.4, color=INK, label="measured")
            ax.set_title(f"{STATIONS[s][0]}: {what}", loc="left", fontsize=11, fontweight="bold")
            ax.set_ylabel("W/m²")
        row[0].set_ylim(bottom=0)
    locator = md.AutoDateLocator()
    axes[-1, 0].xaxis.set_major_locator(locator)
    axes[-1, 0].xaxis.set_major_formatter(md.ConciseDateFormatter(locator))
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="outside upper right", ncols=3, frameon=False)
    fig.savefig(path)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", nargs="+", required=True, help="folders that compare_bsrn.py has worked on")
    p.add_argument("--output", default="report", help="folder for the results (default: report)")
    p.add_argument("--public", action="store_true", help="for a page on the web: hourly values only of NOAA's stations")
    p.add_argument("--days", nargs="+", type=str.upper, metavar="NAME", help="stations in validation-days.png")
    a = p.parse_args()
    d = load(a.input)
    if unknown := set(d["station"]) - set(STATIONS):
        raise SystemExit(f"unknown station {' '.join(unknown)}: add it to STATIONS in {pathlib.Path(__file__).name}")
    out = pathlib.Path(a.output).expanduser().resolve()
    out.mkdir(parents=True, exist_ok=True)
    stats = statistics(d)
    page(d, stats, out / "report.html", a.public)
    with open(out / "statistics.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["station", "period", "hours", "quantity", "number", "measured", "aktina bias", "aktina RMSE", "aktina r", "MERRA-2 bias", "MERRA-2 RMSE", "MERRA-2 r"])
        for s, x in stats.items():
            for period, y in x.items():
                for sky, z in y.items():
                    for q, v in z.items():
                        w.writerow([s, period, SKIES[sky], NAMES[q], *("" if i is None else i for i in v)])
    try:
        import matplotlib                                     # noqa: F401
    except ImportError:
        print("pip install matplotlib to also get the figures")
    else:
        scatter(d, out / "validation-scatter.png")
        station_bias(d, stats, out / "validation-stations.png")
        last = d["period"].iloc[-1]
        there = d[d["period"] == last]
        # by default the four sunniest stations of the last period, one longwave and one solar instrument at least
        full = [s for s, g in there.groupby("station") if g["global"].notna().any() and g["longwave"].notna().any()]
        names = [s for s in a.days or sorted(full, key=lambda s: -there[there["station"] == s]["sunshine"].sum())[:4] if s in set(there["station"])]
        if names:
            days(d, names, last, out / "validation-days.png")
    print(f"{len(d)} hours, {d['station'].nunique()} stations, {d['period'].nunique()} period(s)")
    v = stats.get("ALL", {}).get("ALL", {}).get("sun", {})
    for q in ("global", "longwave"):
        if q in v:
            print(f"steady sunshine, {NAMES[q]:14s} aktina {v[q][2]:+.1f} (RMSE {v[q][3]:.1f}), MERRA-2 {v[q][5]:+.1f} (RMSE {v[q][6]:.1f}) W/m2, {v[q][0]} hours")
    print(f"open in a browser: {out / 'report.html'}")


if __name__ == "__main__":
    main()
