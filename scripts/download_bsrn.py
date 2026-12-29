#!/usr/bin/env python3
"""Download ground measurements of solar and longwave radiation, and MERRA-2 around each station, to check aktina.

    python download_bsrn.py --time_range "2026-03-01" "2026-03-03"

Without a BSRN account you get seven stations in the USA. They belong to BSRN, and NOAA publishes their measurements for everyone
(the SURFRAD network). With an account you also get Europe and the Mediterranean:

    python download_bsrn.py --time_range "2026-03-01" "2026-03-03" --bsrn_user YOUR_NAME

An account is free: accept https://bsrn.awi.de/data/conditions-of-data-release/ and write to the address given there. The password
is asked when needed and is not saved. Other stations: --stations BUD CAB PAY BON

Everything goes to one folder, for example bsrn_20260301_20260303. Then run compare_bsrn.py. If a download is interrupted, run the
same command again. download.py must be in the same folder as this script.

    pip install pvlib earthaccess requests numpy netCDF4 matplotlib
"""
import argparse
import datetime as dt
import ftplib
import getpass
import json
import os
import pathlib
import sys
import warnings

import pandas as pd
import pvlib

if not hasattr(pvlib.iotools, "get_surfrad"):
    raise SystemExit("Your pvlib is too old. Run: pip install -U pvlib")

import download                                    # download.py, for MERRA-2

# BSRN name: (place, latitude, longitude, height in m, name in NOAA's SURFRAD network)
STATIONS = {
    "BUD": ("Budapest", 47.4291, 19.1822, 139, None), "INO": ("Magurele, Romania", 44.3439, 26.0123, 110, None),
    "LIM": ("Limassol, Cyprus", 34.6744, 33.0404, 31, None), "LMP": ("Lampedusa", 35.518, 12.63, 50, None),
    "PAY": ("Payerne, Switzerland", 46.8123, 6.9422, 491, None), "CNR": ("Cener, Spain", 42.816, -1.601, 471, None),
    "PAL": ("Palaiseau, Paris", 48.713, 2.208, 156, None), "CAB": ("Cabauw, Netherlands", 51.968, 4.928, 0, None),
    "LIN": ("Lindenberg, Germany", 52.21, 14.122, 125, None), "TOR": ("Toravere, Estonia", 58.2641, 26.4613, 70, None),
    "TAM": ("Tamanrasset, Algeria", 22.7903, 5.5292, 1385, None),
    "BON": ("Bondville, Illinois", 40.0667, -88.3667, 213, "bon"), "GCR": ("Goodwin Creek, Mississippi", 34.2547, -89.8729, 98, "gwn"),
    "PSU": ("Rock Springs, Pennsylvania", 40.72, -77.9333, 376, "psu"), "SXF": ("Sioux Falls, South Dakota", 43.73, -96.62, 473, "sxf"),
    "FPE": ("Fort Peck, Montana", 48.3167, -105.1, 634, "fpk"), "DRA": ("Desert Rock, Nevada", 36.626, -116.018, 1007, "dra"),
    "BOS": ("Boulder, Colorado", 40.125, -105.237, 1689, "tbl"),
}
COLUMNS = ["global", "direct_normal", "diffuse", "longwave_down", "pressure"]


def from_noaa(name, start, end):
    """One-minute data of a SURFRAD station; values that NOAA flags as bad are removed."""
    data, _ = pvlib.iotools.get_surfrad(name, start, end)
    data = data.rename(columns={"ghi": "global", "dni": "direct_normal", "dhi": "diffuse", "dw_ir": "longwave_down",
                                "ghi_flag": "global_flag", "dni_flag": "direct_normal_flag", "dhi_flag": "diffuse_flag", "dw_ir_flag": "longwave_down_flag"})
    for c in COLUMNS:
        if c + "_flag" in data:
            data[c] = data[c].where(data[c + "_flag"] == 0)
    data.index = data.index - pd.Timedelta(minutes=1)         # NOAA labels a minute with its end, BSRN with its start
    return data[COLUMNS]


def from_bsrn(name, start, end, user, password):
    """One-minute data of any BSRN station."""
    data, _ = pvlib.iotools.get_bsrn(name, start, end, user, password)
    data = data.rename(columns={"ghi": "global", "dni": "direct_normal", "dhi": "diffuse", "lwd": "longwave_down"})
    return data[COLUMNS]


def merra(folder, station, first, last):
    """MERRA-2 for the cells around a station, with download.py."""
    _, lat, lon, *_ = STATIONS[station]
    region = [f"{x:g}" for x in (round(lat - 0.6, 2), round(lat + 0.6, 2), round(lon - 0.8, 2), round(lon + 0.8, 2))]
    before = sys.argv
    # "=" keeps argparse from reading a negative number as an option
    sys.argv = ["download.py", "--mode", "hourly", "--profiles", "yes", "--output", str(folder / station), f"--region={','.join(region)}",
                "--time_range", f"{first} 00:00", f"{last} 23:00"]
    try:
        download.main()
    finally:
        sys.argv = before


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--time_range", nargs=2, required=True, metavar="DAY", help='first and last day, "2026-03-01" "2026-03-03"')
    p.add_argument("--stations", nargs="+", type=str.upper, metavar="NAME", help="BSRN names; default: all that your account allows. Known: " + " ".join(STATIONS))
    p.add_argument("--bsrn_user", default=os.environ.get("BSRN_USERNAME"), help="your BSRN user name")
    p.add_argument("--output", default=".", help="where the new folder is created (default: here)")
    a = p.parse_args()
    try:
        first, last = (dt.date.fromisoformat(x.strip()) for x in a.time_range)
    except ValueError:
        p.error('--time_range must look like "2026-03-01" "2026-03-03"')
    if last < first:
        p.error("the last day is before the first")
    names = a.stations or [s for s, x in STATIONS.items() if x[4] or a.bsrn_user]
    if unknown := [s for s in names if s not in STATIONS]:
        p.error(f"unknown station {' '.join(unknown)}; known: {' '.join(STATIONS)}")
    if closed := [s for s in names if not STATIONS[s][4]] if not a.bsrn_user else []:
        p.error(f"{' '.join(closed)}: a BSRN account is needed, --bsrn_user YOUR_NAME (without one: {' '.join(s for s, x in STATIONS.items() if x[4])})")

    folder = (pathlib.Path(a.output).expanduser() / f"bsrn_{first:%Y%m%d}_{last:%Y%m%d}").resolve()
    folder.mkdir(parents=True, exist_ok=True)
    start, end = pd.Timestamp(first, tz="UTC"), pd.Timestamp(last, tz="UTC") + pd.Timedelta(days=1)
    password, good = os.environ.get("BSRN_PASSWORD"), []
    print("1. Measurements")
    for s in names:
        path = folder / f"{s}.csv.gz"
        place, _, _, _, noaa = STATIONS[s]
        if path.exists():
            print(f"  {s} {place}: already here")
            good.append(s)
            continue
        if not noaa and not password:
            password = getpass.getpass(f"BSRN password for {a.bsrn_user}: ")
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                # NOAA's minute 00:00 of the next day is the last minute of the wanted one
                data = from_noaa(noaa, first, last + dt.timedelta(days=1)) if noaa else from_bsrn(s, pd.Timestamp(first), pd.Timestamp(last), a.bsrn_user, password)
        except ftplib.error_perm as e:
            if str(e).startswith("530"):
                raise SystemExit("BSRN refused the login. Check the user name and password.")
            print(f"  {s} {place}: not available ({str(e)[:80]})")
            continue
        except Exception as e:
            print(f"  {s} {place}: not available ({type(e).__name__}: {str(e)[:70]} ...)")
            continue
        if len(data):
            data = data[(data.index >= start) & (data.index < end)]
        if not data[["global", "direct_normal", "longwave_down"]].notna().any(axis=None):
            print(f"  {s} {place}: no data for these days (perhaps not published yet)")
            continue
        data.to_csv(path, index_label="time")
        good.append(s)
        print(f"  {s} {place}: {len(data)} minutes")
    if not good:
        raise SystemExit("No station has data for these days. The network may be down, or the data are not published yet: try earlier days.")

    print("\n2. MERRA-2 around each station")
    for k, s in enumerate(good, 1):
        print(f"\n--- {s} {STATIONS[s][0]} ({k} of {len(good)})")
        merra(folder, s, first, last)
    (folder / "stations.json").write_text(json.dumps(
        {s: dict(zip(("place", "lat", "lon", "height"), STATIONS[s][:4])) for s in good}, indent=2))
    print(f'\nAll done. Next:\n  python compare_bsrn.py --input "{folder.name if a.output == "." else folder}"')


if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        sys.exit("\nStopped. Run the same command again to continue.")
