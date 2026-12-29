#!/usr/bin/env python3
"""Convert the RRTMGP coefficient files (netCDF-4) to aktina's flat binary format.

Usage: convert_coefficients.py <rrtmgp-data dir> <RRTMG_SW dir> <output dir> [<ecRad dir>]

Format (little endian): magic b"AKTINA1\\0", u32 number of records, then per record:
u16 name length, name, u8 type (0=f64, 1=i32, 2=newline-joined utf-8), u8 ndim, u32*ndim, payload.
Values are copied bit for bit; nothing is refitted or tuned.
"""
import struct, sys
from pathlib import Path
import numpy as np, netCDF4

def record(name, a):
    n = name.encode()
    if isinstance(a, list):
        b = "\n".join(a).encode(); code, dims, raw = 2, (len(b),), b
    else:
        a = np.asarray(np.ma.filled(a, np.nan) if np.ma.isMaskedArray(a) and a.dtype.kind == "f" else a)
        if a.dtype.kind == "f": code, raw = 0, a.astype("<f8").tobytes()
        else: code, raw = 1, a.astype("<i4").tobytes()
        dims = a.shape
    return struct.pack("<H", len(n)) + n + struct.pack("<BB", code, len(dims)) + struct.pack(f"<{len(dims)}I", *dims) + raw

def write(path, recs):
    Path(path).write_bytes(b"AKTINA1\0" + struct.pack("<I", len(recs)) + b"".join(record(k, v) for k, v in recs.items()))
    print(path, Path(path).stat().st_size)

def text(v): return ["".join(r.astype(str)).strip() for r in np.ma.filled(v[:], b" ")]

def gas(src, dst, longwave=False):
    d = netCDF4.Dataset(src); r = {}
    own = ("plank_fraction totplnk" if longwave else
           "rayl_lower rayl_upper solar_source_quiet solar_source_facular solar_source_sunspot mg_default sb_default")
    for v in ("kmajor kminor_lower kminor_upper vmr_ref press_ref temp_ref press_ref_trop bnd_limits_wavenumber " + own).split():
        r[v] = d[v][...]
        assert not np.isnan(np.ma.filled(r[v], np.nan)).any(), v
    for v in ("key_species bnd_limits_gpt minor_limits_gpt_lower minor_limits_gpt_upper minor_scales_with_density_lower "
              "minor_scales_with_density_upper scale_by_complement_lower scale_by_complement_upper kminor_start_lower kminor_start_upper").split():
        r[v] = d[v][...]
    for v in "gas_names gas_minor identifier_minor minor_gases_lower minor_gases_upper scaling_gas_lower scaling_gas_upper".split():
        r[v] = text(d[v])
    write(dst, r)

def particles(cloud_bnd, cloud_gpt, aer, dst):
    r = {}
    for tag, f in (("bnd", cloud_bnd), ("gpt", cloud_gpt)):
        d = netCDF4.Dataset(f)
        for v in "extliq ssaliq asyliq extice ssaice asyice radliq_lwr radliq_upr diamice_lwr diamice_upr".split():
            r[f"{tag}_{v}"] = d[v][...]
    d = netCDF4.Dataset(aer)
    for v in d.variables:
        if v != "bnd_limits_wavenumber": r[v] = d[v][...]
    write(dst, r)

def standard_atmospheres(root, dst):
    """AFGL standard profiles as distributed with RRTMG_SW (TAPE5 text)."""
    r = {}
    for tag, f in (("trop", "TROP"), ("mls", "MLS"), ("mlw", "MLW"), ("saw", "SAW")):
        L = (Path(root) / "run_examples_std_atm" / f"input_rrtm_{f}-clr").read_text().splitlines()
        i = next(k for k, s in enumerate(L) if s.startswith(" 1 ")); n = int(L[i][2:5]); i += 1
        plev, play, tlay, h2o, o3 = [], [], [], [], []
        for k in range(n):
            nums = L[i].split()
            play.append(float(nums[0])); tlay.append(float(nums[1]))
            if k == 0: plev.append(float(nums[-5])); tl0 = float(nums[-4])
            t = nums[-2]  # altitude and pressure run together in a few records ("0.42965.4500")
            plev.append(float(t if t.count(".") == 1 else t[t.index(".") + 3:]))
            g = [float(x) for x in L[i + 1].split()]
            if g[2] < 1.0: vh, vo = g[0], g[2]  # volume mixing ratios relative to dry air
            else:                               # columns in molecules cm-2; g[7] = all other gases
                dry = sum(g[1:8]); vh, vo = g[0] / dry, g[2] / dry
            h2o.append(vh); o3.append(vo); i += 2
        assert all(x > y for x, y in zip(plev, plev[1:])) and all(plev[k] > play[k] > plev[k+1] for k in range(n)), tag
        dp = -np.diff(np.array(plev)) * 100; air = dp / 9.80665 / 0.028964 / (1 + np.array(h2o) * 0.018016 / 0.028964)
        print(f"  water {np.sum(np.array(h2o)*air)*0.018016:.2f} kg/m2, ozone {np.sum(np.array(o3)*air)*6.02214076e23/2.6867e20:.1f} DU")
        print(tag, n, plev[0], plev[-1], tlay[0], tl0, h2o[0], max(o3))
        r[f"{tag}_plev"] = np.array(plev[::-1]) * 100; r[f"{tag}_play"] = np.array(play[::-1]) * 100
        r[f"{tag}_tlay"] = np.array(tlay[::-1]); r[f"{tag}_tsfc"] = np.array(tl0)
        r[f"{tag}_h2o"] = np.array(h2o[::-1]); r[f"{tag}_o3"] = np.array(o3[::-1])
    write(dst, r)

# --- ecCKD (Hogan & Matricardi 2022) with cloud optics averaged to its g-points, as in ecRad ---

def planck(nu, t): return nu ** 3 / np.expm1(1.438777 * nu / t)

def mapping(d, nu, weight):
    """Weight of each wavenumber of a cloud table in each g-point: the table is linear in between, integrated over the
    spectral intervals of the k-distribution (fine quadrature of calc_mapping in ecRad)."""
    a, b, f = (np.asarray(d[v][:], "f8") for v in ("wavenumber1", "wavenumber2", "gpoint_fraction"))
    m = np.zeros((f.shape[0], len(nu))); N = 40
    for i in range(len(a)):
        x = np.clip(a[i] + (b[i] - a[i]) * (np.arange(N) + 0.5) / N, nu[0], nu[-1])
        j = np.clip(np.searchsorted(nu, x) - 1, 0, len(nu) - 2); w = (x - nu[j]) / (nu[j + 1] - nu[j])
        row = np.zeros(len(nu)); np.add.at(row, j, (1 - w) / N); np.add.at(row, j + 1, w / N)
        m += np.outer(f[:, i] * weight[i], row)
    return m / m.sum(1, keepdims=True)

def cloud_table(f, m):
    """Average a scattering table with the matrix m: extinction thin, single-scattering albedo thick (Edwards & Slingo 1996)."""
    d = netCDF4.Dataset(f); k, w, g = (np.asarray(d[v][:], "f8") for v in ("mass_extinction_coefficient", "single_scattering_albedo", "asymmetry_factor"))
    F = g * g; k, w, g = k * (1 - w * F), w * (1 - F) / (1 - w * F), g / (1 + g)
    K = k @ m.T; W = (k * w) @ m.T / K; G = (k * w * g) @ m.T / (K * W)
    r = np.sqrt((1 - w) / (1 - w * g)); r = ((1 - r) / (1 + r)) @ m.T
    W = 4 * r / ((1 + r) ** 2 - G * (1 - r) ** 2)
    g = G / (1 - G); F = g * g                                  # undo the delta scaling
    w = W / (1 - F + W * F); k = K / (1 - w * F)
    return np.asarray(d["effective_radius"][:], "f8") * 1e6, k.T / 1000, w.T, g.T    # um, m2 g-1, [g][size]

def ckd(src, clouds, aerosol, dst, dst_particles):
    d = netCDF4.Dataset(src); solar = "solar_irradiance" in d.variables; r = {}
    gases = d.constituent_id.split(); r["gases"] = gases
    for v in "temperature pressure h2o_mole_fraction".split(): r[v] = np.asarray(d[v][:], "f8")
    r["dependence"] = np.array([int(d[g + "_conc_dependence_code"][()]) for g in gases], "i4")
    r["reference"] = np.array([float(d[g + "_reference_mole_fraction"][()]) if g + "_reference_mole_fraction" in d.variables else 0 for g in gases])
    for g in gases: r["k_" + g] = np.asarray(d[g + "_molar_absorption_coeff"][:], "f8")
    a, b, f = (np.asarray(d[v][:], "f8") for v in ("wavenumber1", "wavenumber2", "gpoint_fraction")); mid = 0.5 * (a + b)
    if solar:
        weight = np.asarray(d["solar_spectral_irradiance"][:], "f8")
        r["solar"], r["rayleigh"] = d["solar_irradiance"][:], d["rayleigh_molar_scattering_coeff"][:]
    else:
        weight = planck(mid, 273.15) * (b - a)
        r["planck"], r["planck_t"] = d["planck_function"][:], d["temperature_planck"][:]
    # Share of each RRTMGP band (aerosol tables, albedo) in each g-point, and of light below 0.7 um and in 0.4-0.7 um.
    bands = np.asarray(netCDF4.Dataset(aerosol)["bnd_limits_wavenumber"][:], "f8")
    def share(lo, hi):
        s = (f * weight * np.clip((np.minimum(b, hi) - np.maximum(a, lo)) / (b - a), 0, 1)).sum(1); return s / (f * weight).sum(1)
    s = np.stack([share(lo, hi) for lo, hi in bands], 1); s[s.sum(1) == 0, -1] = 1
    r["band_share"] = s / s.sum(1, keepdims=True)
    if solar: r["nir"], r["par"], r["uv"] = share(0, 14300), share(14300, 25000), share(25000, 1e9)
    write(dst, r)

    p = {}; tables = [Path(clouds) / "mie_droplet_scattering.nc", Path(clouds) / "baum-general-habit-mixture_ice_scattering.nc"]
    for tag in ("bnd", "gpt"):
        for name, file in zip(("liq", "ice"), tables):
            nu = np.asarray(netCDF4.Dataset(file)["wavenumber"][:], "f8")
            if tag == "gpt": m = mapping(d, nu, weight)
            else:
                m = []
                for lo, hi in bands:
                    x = np.clip(np.linspace(lo, hi, 400), nu[0], nu[-1]); w = planck(x, 5777.0 if solar else 273.15)
                    m.append([np.trapezoid(w * np.interp(x, nu, e), x) for e in np.eye(len(nu))])
                m = np.array(m); m /= m.sum(1, keepdims=True)
            re, k, w, g = cloud_table(file, m); n = "rad" if name == "liq" else "diam"; q = 1 if name == "liq" else 2
            p[f"{tag}_{n}{name}_lwr"], p[f"{tag}_{n}{name}_upr"] = np.array(q * re[0]), np.array(q * re[-1])
            for v, x in (("ext", k), ("ssa", w), ("asy", g)): p[f"{tag}_{v}{name}"] = x if name == "liq" else np.stack([x, x])
    e = netCDF4.Dataset(aerosol)
    for v in e.variables:
        if v != "bnd_limits_wavenumber": p[v] = e[v][...]
    write(dst_particles, p)

if __name__ == "__main__":
    src, rrtmg, out = map(Path, sys.argv[1:4])
    if len(sys.argv) > 4:                                       # ecRad directory
        e = Path(sys.argv[4]) / "data"
        ckd(e / "ecckd-1.4_sw_climate_rgb-32b_ckd-definition.nc", e, src / "rrtmgp-aerosols-merra-sw.nc", out / "ecckd-sw-32.bin", out / "particles-sw-ecckd.bin")
        ckd(e / "ecckd-1.0_lw_climate_fsck-32b_ckd-definition.nc", e, src / "rrtmgp-aerosols-merra-lw.nc", out / "ecckd-lw-32.bin", out / "particles-lw-ecckd.bin")
    for g in (112, 224): gas(src / f"rrtmgp-gas-sw-g{g}.nc", out / f"gas-sw-g{g}.bin")
    for g in (112, 224):
        particles(src / "rrtmgp-clouds-sw-bnd.nc", src / f"rrtmgp-clouds-sw-g{g}.nc", src / "rrtmgp-aerosols-merra-sw.nc", out / f"particles-sw-g{g}.bin")
    gas(src / "rrtmgp-gas-lw-g128.nc", out / "gas-lw-g128.bin", longwave=True)
    particles(src / "rrtmgp-clouds-lw-bnd.nc", src / "rrtmgp-clouds-lw-g128.nc", src / "rrtmgp-aerosols-merra-lw.nc", out / "particles-lw-g128.bin")
    standard_atmospheres(rrtmg, out / "standard-atmospheres.bin")
