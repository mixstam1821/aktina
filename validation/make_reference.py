#!/usr/bin/env python3
"""Collect published reference problems and solutions into flat files for `examples/validate.rs`.

Usage: make_reference.py <rrtmgp-data dir> <ecrad dir> <out dir> [allsky-g112.nc]
"""
import sys
from pathlib import Path
import numpy as np, netCDF4
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from convert_coefficients import write
data, ecrad, out = map(Path, sys.argv[1:4]); out.mkdir(exist_ok=True, parents=True)
A = lambda v: np.ma.filled(v[...], np.nan).astype("f8")

# 1. RFMIP-IRF: 100 columns x 18 perturbation experiments, all gases (Pincus et al. 2016)
d = netCDF4.Dataset(next((data / "examples/rfmip-clear-sky/inputs").glob("multiple*.nc")))
names = dict(co2="carbon_dioxide", n2o="nitrous_oxide", co="carbon_monoxide", ch4="methane", o2="oxygen", n2="nitrogen",
             ccl4="carbon_tetrachloride", cfc11="cfc11", cfc12="cfc12", cfc22="hcfc22", hfc143a="hfc143a", hfc125="hfc125",
             hfc23="hfc23", hfc32="hfc32", hfc134a="hfc134a", cf4="cf4")
gm = {k: A(d[v + "_GM"]) * float(d[v + "_GM"].units) for k, v in names.items()}
ref = {v: A(netCDF4.Dataset(next((data / "examples/rfmip-clear-sky/reference").glob(f"{v}_*.nc")))[v]) for v in ("rsd", "rsu")}
r = dict(p_lev=A(d["pres_level"]), p_lay=A(d["pres_layer"]), t_lay=A(d["temp_layer"]), h2o=A(d["water_vapor"]), o3=A(d["ozone"]),
         albedo=A(d["surface_albedo"]), tsi=A(d["total_solar_irradiance"]), sza=A(d["solar_zenith_angle"]),
         gas=list(gm), gm=np.stack(list(gm.values()), 1), **ref)
print("rfmip", {k: getattr(v, "shape", v) for k, v in r.items()})
write(out / "rfmip.bin", r)

# 2. All-sky problem of RTE+RRTMGP: clouds (band and g-point tables) and MERRA aerosols
def allsky(f, dst):
    d = netCDF4.Dataset(f); r = {v: A(d[v]) for v in d.variables if v != "aero_type"}
    if "aero_type" in d.variables: r["aero_type"] = np.ma.filled(d["aero_type"][...], 0).astype("i4")
    write(dst, r)
R = data / "examples/all-sky/reference"
allsky(R / "rrtmgp-allsky-sw.nc", out / "allsky-aerosol-g224.bin")
allsky(R / "rrtmgp-allsky-sw-no-aerosols.nc", out / "allsky-cloud-band-g224.bin")
allsky(R / "rrtmgp-allsky-sw-no-aerosols-gpt-clouds.nc", out / "allsky-cloud-gpt-g224.bin")
if len(sys.argv) > 4: allsky(sys.argv[4], out / "allsky-aerosol-g112.bin")

# 3. CKDMIP: line-by-line fluxes, 50 profiles x 5 solar angles (Hogan & Matricardi 2020)
c = netCDF4.Dataset(ecrad / "test/ckdmip/ckdmip_evaluation1_concentrations_present_reduced.nc")
f = netCDF4.Dataset(ecrad / "test/ckdmip/ckdmip_evaluation1_sw_fluxes_present_reduced.nc")
p, t = A(c["pressure_hl"]), A(c["temperature_hl"])
gas = "h2o o3 co2 ch4 n2o o2 n2 cfc11 cfc12".split()
write(out / "ckdmip.bin", dict(p_lev=p, p_lay=0.5 * (p[:, 1:] + p[:, :-1]),
      t_lay=(t[:, 1:] * p[:, 1:] + t[:, :-1] * p[:, :-1]) / (p[:, 1:] + p[:, :-1]), gas=gas,
      vmr=np.stack([A(c[g + "_mole_fraction_fl"]) for g in gas], 1), mu0=A(f["mu0"]), latitude=A(c["latitude"]),
      up=A(f["flux_up_sw"]), dn=A(f["flux_dn_sw"]), direct=A(f["flux_dn_direct_sw"])))

# 4. ECMWF pole-to-pole section: inputs of ecRad and fluxes from ecRad with the Tripleclouds solver, no aerosol
if len(sys.argv) > 5:
    d = netCDF4.Dataset(ecrad / "test/ifs/ecrad_meridian.nc"); r = {}
    for v in ("lat cos_solar_zenith_angle sw_albedo sw_albedo_direct pressure_hl temperature_hl q o3_mmr co2_vmr n2o_vmr ch4_vmr o2_vmr "
              "cloud_fraction q_liquid q_ice re_liquid re_ice overlap_param fractional_std").split(): r[v] = A(d[v])
    for tag, f in zip(("rrtmg", "ecckd"), sys.argv[5:7]):
        o = netCDF4.Dataset(f)
        for v in ("flux_up_sw", "flux_dn_sw", "flux_up_sw_clear", "flux_dn_sw_clear", "flux_dn_direct_sw"): r[f"{tag}_{v}"] = A(o[v])
        r[f"{tag}_cloud_cover"] = A(o["cloud_cover_sw"])
    write(out / "ecrad.bin", r)

# 5. Longwave: make_reference.py <data> <ecrad> <out> <sw allsky> <sw ecrad rrtmg> <sw ecrad ecckd> <lw allsky-g128.nc> <lw ecrad rrtmg> <lw ecrad ecckd>
if len(sys.argv) > 9:
    allsky(sys.argv[7], out / "allsky-lw-g128.bin")
    c = netCDF4.Dataset(ecrad / "test/ckdmip/ckdmip_evaluation1_concentrations_present_reduced.nc")
    f = netCDF4.Dataset(ecrad / "test/ckdmip/ckdmip_evaluation1_lw_fluxes_present_reduced.nc")
    p, t = A(c["pressure_hl"]), A(c["temperature_hl"])
    write(out / "ckdmip-lw.bin", dict(p_lev=p, p_lay=0.5 * (p[:, 1:] + p[:, :-1]), t_lev=t,
          t_lay=(t[:, 1:] * p[:, 1:] + t[:, :-1] * p[:, :-1]) / (p[:, 1:] + p[:, :-1]), gas=gas,
          vmr=np.stack([A(c[g + "_mole_fraction_fl"]) for g in gas], 1), up=A(f["flux_up_lw"]), dn=A(f["flux_dn_lw"]),
          latitude=A(c["latitude"])))
    d = netCDF4.Dataset(ecrad / "test/ifs/ecrad_meridian.nc"); r = {}
    for v in ("lat skin_temperature lw_emissivity pressure_hl temperature_hl q o3_mmr co2_vmr n2o_vmr ch4_vmr cfc11_vmr cfc12_vmr "
              "cloud_fraction q_liquid q_ice re_liquid re_ice overlap_param fractional_std").split(): r[v] = A(d[v])
    for tag, f in zip(("rrtmg", "ecckd"), sys.argv[8:10]):
        o = netCDF4.Dataset(f)
        for v in ("flux_up_lw", "flux_dn_lw", "flux_up_lw_clear", "flux_dn_lw_clear"): r[f"{tag}_{v}"] = A(o[v])
        r[f"{tag}_cloud_cover"] = A(o["cloud_cover_lw"])
    write(out / "ecrad-lw.bin", r)
