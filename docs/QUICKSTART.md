# Quick start

From nothing to maps of radiation, and to a comparison with ground stations. Commands are for Linux; on a Mac they are the same, and the program is built from source.

## 1. Set up (once)

```sh
git clone https://github.com/mixstam1821/aktina
cd aktina
./setup.sh
```

It installs the program to `~/.local/bin/aktina`, makes a Python environment in `scripts/venv`, and runs a test. It must end with `Ready`. If it stops, it says what is missing; install that and run it again.

## 2. A NASA account (once, free)

MERRA-2 gives the clouds, aerosol, water vapour and temperature.

1. Register at [urs.earthdata.nasa.gov](https://urs.earthdata.nasa.gov).
2. There, open *Applications → Authorized Apps → Approve More Applications* and approve **NASA GESDISC DATA ARCHIVE**.

The scripts ask for the user name and password. **Never write your password into a script.** To be asked only once, add `--remember` to a `download.py` command: it saves the login in `~/.netrc` on your computer.

## 3. Maps for your region

```sh
cd scripts
. venv/bin/activate
python download.py --mode hourly --time_range "2026-03-01" "2026-03-03" --region 34 42 19 29
python runaktina.py --average day --input merra2_hourly_20260301-0000_20260303-2300_34_42_19_29
```

- The region is south, north, west, east. Times are UTC. The download prints the folder name for the second command.
- `results/aktina.nc` holds the radiation of every hour, `results/aktina_day.nc` the daily means, `results/comparison.png` maps next to MERRA-2's own radiation.
- A stopped download continues when you run the same command again.
- MERRA-2 appears about three weeks after the end of a month.

## 4. Compare with ground stations

```sh
./validate.sh 2026-07-10 2026-07-12
```

This takes seven stations in the USA, which need no account. It writes everything into `bsrn_20260710_20260712`:

| file | |
|---|---|
| `report/report.html` | interactive page: choose station, quantity and hours |
| `report/validation-*.png` | figures |
| `results/statistics.csv`, `results/hours.csv` | the numbers |

**Europe and the Mediterranean** need a free [BSRN account](https://bsrn.awi.de/data/conditions-of-data-release/): `./validate.sh 2026-07-10 2026-07-12 YOUR_BSRN_USER`

**Several periods in one page:**

```sh
python report_bsrn.py --input bsrn_20260110_20260112 bsrn_20260710_20260712
```

BSRN does not allow passing its data on without its agreement. For a page on the web add `--public`: it keeps the statistics of all stations, but hourly values only of NOAA's.

## 5. Your own files, and more

```sh
aktina                                   # the interface: set paths, dates and options with the mouse
aktina template satellite > run.json     # or start from a configuration file
aktina check run.json                    # opens every input and reports problems
aktina run run.json
```

All fields: [CONFIGURATION.md](CONFIGURATION.md). The physics: [METHODS.md](METHODS.md). How good it is: [VALIDATION.md](VALIDATION.md).
