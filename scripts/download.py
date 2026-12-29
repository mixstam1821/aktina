#!/usr/bin/env python3
"""Download MERRA-2 input for aktina, hourly or monthly, for any time range. Every download gets its own folder.

    python download.py --mode hourly  --time_range "2026-01-05 10:00" "2026-01-05 13:00"
    python download.py --mode monthly --time_range "2026-01" "2026-03" --region world

Both ends of the range are included: "10:00" "13:00" is four hours, 10, 11, 12 and 13 (UTC).
Dates without an hour, "2026-01-05" "2026-01-06", mean whole days.
If a download is interrupted, run the same command again: it continues where it stopped.

Hourly downloads also get the full profiles of temperature, humidity and ozone, and the heights of the clouds, every 3 hours.
They make the longwave radiation more accurate, and are most of the download. For large regions they are left out, unless you add
--profiles yes. Use --profiles no to save time when you only need solar radiation.

    pip install earthaccess requests numpy netCDF4 matplotlib
"""
import argparse
import datetime as dt
import getpass
import json
import os
import pathlib
import sys
import tempfile
import time
from urllib.parse import quote

import netCDF4
import numpy as np

USERNAME = ""

# name: (hourly collection, monthly collection, variables)
FILES = {
    # pressure, 2 m temperature, water vapour, ozone; for longwave also the temperature of the surface itself, and
    # temperature and humidity at 850, 500 and 250 hPa and near the ground
    "atmosphere": ("M2T1NXSLV", "M2TMNXSLV", [
        "PS", "T2M", "TQV", "TO3", "TS", "QV2M", "T850", "T500", "T250", "Q850", "Q500", "Q250"]),
    # cloud cover, cloud optical depth, albedo, emissivity, and MERRA-2's own radiation (only for comparison)
    "clouds_albedo": ("M2T1NXRAD", "M2TMNXRAD", [
        "CLDLOW", "CLDMID", "CLDHGH", "TAULOW", "TAUMID", "TAUHGH",
        "ALBVISDR", "ALBVISDF", "ALBNIRDR", "ALBNIRDF", "EMIS",
        "SWGDN", "SWGDNCLR", "SWTDN", "LWGNT", "LWGNTCLR", "LWTUP", "LWTUPCLR"]),
    # aerosol optical depth, its scattering part, Angstrom exponent; for longwave also the parts of dust, sea salt, sulfate,
    # organic and black carbon, and the mass of the dust
    "aerosol": ("M2T1NXAER", "M2TMNXAER", ["TOTEXTTAU", "TOTSCATAU", "TOTANGSTR",
                                               "DUEXTTAU", "SSEXTTAU", "SUEXTTAU", "OCEXTTAU", "BCEXTTAU", "DUCMASS"]),
}
# temperature, humidity and ozone on the 72 layers of the model, 3-hourly, and what is needed to find the clouds
PROFILES = "M2T3NVASM"
LAYERS = 72
ON_LAYERS = ["T", "QV", "O3", "DELP"]
CLOUD_WATER = ["CLOUD", "QL", "QI"]
# low, middle and high cloud of MERRA-2: limits in Pa; then top, base (at sea level) and optical depth for places where the
# profile has no cloud
CLOUDS = {"LOW": (70000, np.inf, 80000, 90000, 8.0), "MID": (40000, 70000, 54000, 62000, 6.0), "HGH": (0, 40000, 25000, 35000, 1.0)}
HEIGHTS = [f"{c}{end}" for c in CLOUDS for end in ("TOP", "BASE", "TAU")]
MANY_CELLS = 20000                         # more than this: no profiles unless asked for (about 100 x 125 degrees)
LAT = np.linspace(-90, 90, 361)            # the MERRA-2 grid
LON = -180 + 0.625 * np.arange(576)


def parse_arguments():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--mode", choices=["hourly", "monthly"], required=True)
    p.add_argument("--time_range", nargs="+", required=True, metavar="TIME",
                   help='first and last time: "2026-01-05 10:00" "2026-01-05 13:00", or "2026-01" "2026-03"')
    p.add_argument("--region", nargs="+", default=["34", "42", "19", "29"], metavar="X",
                   help="south north west east, or the word: world (default: Greece, 34 42 19 29)")
    p.add_argument("--profiles", choices=["auto", "yes", "no"], default="auto",
                   help="full profiles of the atmosphere and cloud heights, hourly mode only (default auto: yes, except for large regions)")
    p.add_argument("--output", default=".", help="where the new folder is created (default: here)")
    p.add_argument("--remember", action="store_true", help="save the NASA login in ~/.netrc, to be asked only once")
    p.add_argument("more", nargs="*", help=argparse.SUPPRESS)      # allows --time_range="A", "B"
    a = p.parse_args()

    form = "%Y-%m-%d %H:%M" if a.mode == "hourly" else "%Y-%m"
    example = '"2026-01-05 10:00" "2026-01-05 13:00"' if a.mode == "hourly" else '"2026-01" "2026-03"'
    times = [t.strip() for t in ",".join(a.time_range + a.more).split(",") if t.strip()]
    if a.mode == "hourly" and times:                        # dates without an hour mean whole days
        times = [t + end if len(t) == 10 else t for t, end in zip((times[0], times[-1]), (" 00:00", " 23:00"))] + times[2:]
    try:
        first, last = (dt.datetime.strptime(t.replace("T", " "), form) for t in times[:2] + times[:1] * (len(times) < 2))
    except (ValueError, IndexError):
        p.error(f"--time_range for {a.mode} must look like {example}")
    if len(times) > 2:
        p.error(f"--time_range needs a first and a last time, like {example}")
    if first.minute or last.minute:
        p.error("MERRA-2 is hourly: use full hours, like 10:00")
    if last < first:
        p.error("the last time is before the first")

    if [x.lower() for x in a.region] == ["world"]:
        region, place = (-90.0, 90.0, -180.0, 180.0), "world"
    else:
        try:
            region = tuple(float(x) for x in ",".join(a.region).split(",") if x.strip())
            south, north, west, east = region
        except ValueError:
            p.error("--region needs four numbers, south north west east, or the word world")
        if not (-90 <= south < north <= 90 and -180 <= west < east <= 180):
            p.error("--region must be south north west east, for example 34 42 19 29")
        place = "_".join(f"{x:g}" for x in region)
    stamp = "%Y%m%d-%H%M" if a.mode == "hourly" else "%Y%m"
    folder = pathlib.Path(a.output).expanduser() / f"merra2_{a.mode}_{first:{stamp}}_{last:{stamp}}_{place}"
    return a, first, last, region, folder


def pieces(mode, first, last):
    """One piece per NASA file: name stamp, first day, last day, first and last record, start of the file."""
    if mode == "hourly":
        day = first.date()
        while day <= last.date():
            a = first.hour if day == first.date() else 0
            b = last.hour if day == last.date() else 23
            yield f"{day:%Y%m%d}", day, day, a, b
            day += dt.timedelta(days=1)
    else:
        month = first.date()
        while month <= last.date():
            following = (month + dt.timedelta(days=32)).replace(day=1)
            yield f"{month:%Y%m}", month, following - dt.timedelta(days=1), 0, 0
            month = following


def cells(axis, low, high):
    """First and last index inside the range."""
    i = np.where((axis >= low - 1e-6) & (axis <= high + 1e-6))[0]
    if len(i) < 2:
        raise SystemExit("The region is too small: use at least 1 x 1.25 degrees")
    return int(i[0]), int(i[-1])


def complete(path, variables):
    """Is the file there, with every variable? Files from an older version of this script are downloaded again."""
    if not path.exists():
        return False
    try:
        with netCDF4.Dataset(path) as f:
            return all(v in f.variables for v in variables)
    except OSError:
        return False


def login(remember):
    import earthaccess
    import requests
    auth = None
    try:
        auth = earthaccess.login(strategy="netrc")          # saved by an earlier --remember
    except Exception:
        pass
    if auth is None or not auth.authenticated:
        user = os.environ.get("EARTHDATA_USERNAME") or USERNAME or input("NASA Earthdata user name: ")
        os.environ["EARTHDATA_USERNAME"] = user
        if not os.environ.get("EARTHDATA_PASSWORD"):
            password = getpass.getpass(f"NASA Earthdata password for {user}: ")
            while not password.isascii() or not password:
                print("That was empty or has non-English letters. Is your keyboard set to Greek? Switch it and try again.")
                password = getpass.getpass(f"NASA Earthdata password for {user}: ")
            os.environ["EARTHDATA_PASSWORD"] = password
        try:
            auth = earthaccess.login(strategy="environment")
        except Exception as e:
            raise SystemExit(f"Login failed. Check the user name and password.\n{str(e)[:300]}")
        if not auth.authenticated:
            raise SystemExit("Login failed. Check the user name and password.")
        if remember:
            save_login(user, os.environ["EARTHDATA_PASSWORD"])
    token = auth.token["access_token"]

    def bearer(r):
        r.headers["Authorization"] = "Bearer " + token
        return r
    session = requests.Session()
    session.auth = bearer
    return session


def save_login(user, password):
    path = pathlib.Path.home() / ".netrc"
    if path.exists() and "urs.earthdata.nasa.gov" in path.read_text():
        print("~/.netrc already has a NASA login; it was not changed")
        return
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_APPEND, 0o600)
    with os.fdopen(fd, "a") as f:
        f.write(f"\nmachine urs.earthdata.nasa.gov login {user} password {password}\n")
    path.chmod(0o600)
    print("login saved in ~/.netrc (readable only by you)")


def read(path, names, cut=None):
    """Raw values and units. `cut` takes the wanted part of a whole-globe file."""
    out = {}
    with netCDF4.Dataset(path) as f:
        f.set_auto_maskandscale(False)
        for n in names:
            v = f[n]
            out[n] = (np.asarray(v[cut] if cut else v[:], "f4"), getattr(v, "units", "1"))
    return out


def fetch(session, collection, names, piece, box, layers=0):
    import earthaccess
    stamp, day1, day2, h1, h2 = piece
    a, b, c, d = box
    found = earthaccess.search_data(short_name=collection, version="5.12.4", temporal=(str(day1), str(day2)))
    found = [g for g in found if f".{stamp}." in g.data_links()[0]]
    if not found:
        raise SystemExit(f"NASA has no {collection} file for {stamp}. New months appear about 3 weeks after they end.")
    level = (layers,) if layers else ()
    shape = (h2 - h1 + 1, *level, b - a + 1, d - c + 1)
    with tempfile.TemporaryDirectory() as tmp:
        # Ask NASA's subset service (OPeNDAP) for the wanted hours and region only.
        for attempt in (1, 2, 3):
            try:
                url = next(u["URL"] for u in found[0]["umm"]["RelatedUrls"] if u.get("Subtype") == "OPENDAP DATA")
                deep = f"[0:1:{layers - 1}]" if layers else ""
                want = ";".join(f"/{n}[{h1}:1:{h2}]{deep}[{a}:1:{b}][{c}:1:{d}]" for n in names)
                r = session.get(url + ".dap.nc4?dap4.ce=" + quote(want, safe="/"), timeout=600)
                r.raise_for_status()
                small = pathlib.Path(tmp, "small.nc4")
                small.write_bytes(r.content)
                return {n: (x.reshape(shape), u) for n, (x, u) in read(small, names).items()}
            except Exception as e:
                problem = f"{type(e).__name__}: {str(e)[:120]}"
                if attempt < 3:
                    time.sleep(3 * attempt)
        print(f"\n  the subset service did not work ({problem})\n  downloading the whole file instead{' (over 1 GB; or stop with Ctrl-C and add --profiles no)' if layers else ''} ...")
        paths = earthaccess.download(found[:1], tmp)
        return read(paths[0], names, (slice(h1, h2 + 1), *(slice(None) for _ in level), slice(a, b + 1), slice(c, d + 1)))


def cloud_heights(data):
    """Top and base pressure of low, middle and high cloud: 90 % of the optical depth of the cloud lies between them. And their
    optical depth inside the cloud, for the night, when MERRA-2's own (TAULOW, TAUMID, TAUHGH) is missing."""
    layer = data["DELP"][0].astype("f8")
    below = 1.0 + np.cumsum(layer, axis=1)                    # pressure under every layer; the model ends at 1 Pa
    above = below - layer
    middle = 0.5 * (above + below)
    # Optical depth of each layer, for drops of 10 and ice of 30 micrometres: 3/2 x water path / (density x radius)
    water = np.maximum(data["QL"][0] / 10.0 + data["QI"][0] / 27.5, 0.0) * layer / 9.80665 * 1500.0
    ground = below[:, -1]
    for name, (low, high, top, base, thick) in CLOUDS.items():
        w = np.where((middle >= low) & (middle < high), water, 0.0)
        total = w.sum(axis=1, keepdims=True)
        share = np.cumsum(w, axis=1) / np.maximum(total, 1e-30)
        there = total[:, 0] > 1e-4
        cover = np.where((middle >= low) & (middle < high), data["CLOUD"][0], 0.0).max(axis=1)
        tau = np.where(there & (cover > 0.01), np.clip(total[:, 0] / np.maximum(cover, 0.01), 0.05, 100.0), thick)
        data[name + "TAU"] = (tau.astype("f4"), "1")
        for end, part, usual in (("TOP", 0.05, top), ("BASE", 0.95, base)):
            k = np.argmax(share >= part, axis=1)[:, None]     # the layer where this share is reached
            pick = lambda x: np.take_along_axis(x, k, axis=1)[:, 0]
            inside = pick(w) / np.maximum(total[:, 0], 1e-30)
            f = np.clip(1.0 - (pick(share) - part) / np.maximum(inside, 1e-30), 0.0, 1.0)
            found = pick(above) + f * pick(layer)
            usual = 20000 + (usual - 20000) * (np.minimum(ground, 101325) - 20000) / (101325 - 20000)
            data[name + end] = (np.where(there, found, usual).astype("f4"), "Pa")
        data[name + "BASE"] = (np.maximum(data[name + "BASE"][0], data[name + "TOP"][0] + 100), "Pa")
    return {n: data[n] for n in ON_LAYERS + HEIGHTS}


def three_hourly(piece):
    """The 3-hour means (01:30, 04:30, ... UTC) around the wanted hours."""
    stamp, day1, day2, h1, h2 = piece
    return stamp, day1, day2, min(max((h1 - 1) // 3, 0), 7), min(max(-((1 - h2) // 3), 0), 7)


def write(path, data, piece, mode, lat, lon):
    _, day1, day2, h1, h2 = piece
    if mode == "profiles":
        minutes = [180 * h + 90 for h in range(h1, h2 + 1)]
    elif mode == "hourly":
        minutes = [60 * h + 30 for h in range(h1, h2 + 1)]
    else:
        minutes = [((day2 - day1).days + 1) * 1440 / 2]      # the middle of the month
    part = path.with_suffix(".part")
    with netCDF4.Dataset(part, "w") as f:
        for n, x, u in [("time", minutes, f"minutes since {day1} 00:00:00"),
                        ("lat", lat, "degrees_north"), ("lon", lon, "degrees_east")]:
            f.createDimension(n, len(x))
            v = f.createVariable(n, "f8", (n,))
            v.units = u
            v[:] = x
        if mode == "profiles":
            f.createDimension("lev", LAYERS)
        for n, (x, u) in data.items():
            v = f.createVariable(n, "f4", ("time", "lev", "lat", "lon") if x.ndim == 4 else ("time", "lat", "lon"), fill_value=np.float32(1e15), zlib=True, complevel=4)
            v.set_auto_maskandscale(False)
            v.units = u
            v[:] = x
    part.replace(path)                                        # only complete files get their final name


def main():
    a, first, last, region, folder = parse_arguments()
    south, north, west, east = region
    box = cells(LAT, south, north) + cells(LON, west, east)
    lat, lon = LAT[box[0]:box[1] + 1], LON[box[2]:box[3] + 1]
    todo = list(pieces(a.mode, first, last))
    profiles = a.mode == "hourly" and (a.profiles == "yes" or a.profiles == "auto" and len(lat) * len(lon) <= MANY_CELLS)
    folder.mkdir(parents=True, exist_ok=True)
    form = "%Y-%m-%d %H:%M" if a.mode == "hourly" else "%Y-%m"
    (folder / "download.json").write_text(json.dumps(
        {"mode": a.mode, "first": f"{first:{form}}", "last": f"{last:{form}}", "region": region, "profiles": profiles}, indent=2))
    print(f"folder: {folder}\n{len(todo)} {'day' if a.mode == 'hourly' else 'month'}(s), {len(lat)} x {len(lon)} cells"
          + (", with full profiles" if profiles else ""))
    if a.mode == "hourly" and a.profiles == "auto" and not profiles:
        print("Large region: without full profiles, so longwave radiation is less accurate (add --profiles yes to get them)")

    session = None
    for k, piece in enumerate(todo, 1):
        files = dict(FILES)
        if profiles:
            files["profiles"] = (PROFILES, None, ON_LAYERS + HEIGHTS)
        for name, (hourly, monthly, variables) in files.items():
            path = folder / f"{name}_{piece[0]}.nc"
            if complete(path, variables):
                print(f"[{k}/{len(todo)}] {path.name}: already here")
                continue
            session = session or login(a.remember)
            print(f"[{k}/{len(todo)}] {path.name} ... ", end="", flush=True)
            if name == "profiles":
                part = three_hourly(piece)
                write(path, cloud_heights(fetch(session, hourly, ON_LAYERS + CLOUD_WATER, part, box, LAYERS)), part, "profiles", lat, lon)
            else:
                write(path, fetch(session, hourly if a.mode == "hourly" else monthly, variables, piece, box), piece, a.mode, lat, lon)
            print(f"{path.stat().st_size / 1e6:.1f} MB")
    if __name__ == "__main__":                                # not when download_bsrn.py calls this
        print(f'\nDone. Next:\n  python runaktina.py --input "{folder}"')


if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        sys.exit("\nStopped. Run the same command again to continue.")
