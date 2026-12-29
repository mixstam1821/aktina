import numpy as np
import pytest
import aktina

KW = dict(water_vapour=22.0, ozone=320.0, aod=0.2, albedo=0.2)


def test_broadcast_and_budget():
    lat = np.linspace(-80, 80, 9)[:, None]
    o = aktina.run(np.arange("2020-01", "2021-01", dtype="datetime64[M]"), lat, 23.7, interval="month",
                   cloud_fraction=[0.2, 0.1, 0.1], cloud_optical_depth=[8, 5, 2], **KW)
    assert o["ssr"].shape == (9, 12) and o["ssr_band"].shape == (9, 12, 14)
    assert np.allclose(o["ssr_band"].sum(-1), o["ssr"])
    assert np.allclose(o["ssr_net"], 0.8 * o["ssr"])
    assert (o["ssr"] <= o["toa_down"]).all() and (o["ssr"] <= o["ssr_clear"] + 1e-9).all()


def test_labels_and_slots():
    a = aktina.run("2020-07-01T09:00", 38, 23.7, **KW)["ssr"]
    assert a == aktina.run("2020-07-01T09:30", 38, 23.7, label="center", **KW)["ssr"]
    assert a == aktina.run("2020-07-01T10:00", 38, 23.7, label="end", **KW)["ssr"]
    # A month equals the mean of its 24 hourly slots when the atmosphere does not change.
    s = [aktina.run("2020-07", 38, 23.7, interval="month", utc_slot=(h, h + 1), **KW)["ssr"] for h in range(24)]
    assert np.mean(s) == pytest.approx(aktina.run("2020-07", 38, 23.7, interval="month", **KW)["ssr"], abs=0.05)


def test_hours_add_up_to_a_day():
    t = np.datetime64("2020-07-01T00", "h") + np.arange(24)
    d = aktina.run("2020-07-01", 38, 23.7, interval="day", **KW)
    h = aktina.run(t, 38, 23.7, **KW)
    for k in ("toa_down", "ssr", "toa_up"):
        assert h[k].mean() == pytest.approx(d[k], abs=0.2)


def test_missing_and_invalid():
    o = aktina.run("2020-07", [10, 20], 0, interval="month", albedo=[0.2, np.nan])
    assert np.isfinite(o["ssr"][0]) and np.isnan(o["ssr"][1])
    with pytest.raises(ValueError, match="percent"):
        aktina.run("2020-07", 10, 0, albedo=0.2, cloud_fraction=[40, 0, 0], cloud_optical_depth=[5, 5, 5])
    with pytest.raises(ValueError, match="column 1"):
        aktina.run("2020-07", [10, 95], 0, albedo=0.2)
    with pytest.raises(ValueError, match="water_vapour"):
        aktina.run("2020-07", 10, 0, albedo=0.2, water_vapour=-3)
    with pytest.raises(ValueError, match="albedo"):
        aktina.run("2020-07", 10, 0)


def test_profile_order_and_weights():
    p = np.array([1.0, 1e4, 3e4, 6e4, 8e4, 1e5])
    t, q, o3 = np.array([230., 225, 260, 280, 290]), np.array([3e-6, 1e-4, 2e-3, 6e-3, 1e-2]), np.array([5e-6, 2e-7, 1e-7, 8e-8, 6e-8])
    w = np.array([0, 0, 0.1, 0.3, 0.6])
    f = lambda s: aktina.run("2020-07", 38, 23, interval="month", albedo=0.2, aod=0.3, p_lev=p[::s], temperature=t[::s],
                             specific_humidity=q[::s], ozone_mmr=o3[::s], aerosol_weights=w[::s])["ssr"]
    assert f(1) == pytest.approx(f(-1), abs=1e-9)


def test_xarray():
    xr = pytest.importorskip("xarray")
    ds = xr.Dataset(
        dict(albedo=(("lat", "lon"), np.full((3, 4), 0.2)), aod=(("time", "lat", "lon"), np.full((2, 3, 4), 0.1)),
             cloud_fraction=(("time", "cloud", "lat", "lon"), np.full((2, 3, 3, 4), 0.1)),
             cloud_optical_depth=(("cloud",), [8.0, 5.0, 2.0])),
        coords=dict(time=np.array(["2020-01", "2020-07"], "datetime64[ns]"), lat=[-30.0, 0.0, 30.0], lon=[0.0, 90, 180, 270]))
    o = aktina.run_dataset(ds, interval="month")
    assert o.ssr.dims == ("time", "lat", "lon") and o.ssr_band.sizes["band"] == 14
    ref = aktina.run("2020-07", 30, 90, interval="month", albedo=0.2, aod=0.1, cloud_fraction=[0.1] * 3, cloud_optical_depth=[8, 5, 2])
    assert float(o.ssr.sel(time="2020-07", lat=30, lon=90).squeeze()) == pytest.approx(ref["ssr"])


def test_longwave():
    kw = dict(KW, temperature_2m=300.0, longwave=True)
    o = aktina.run(["2020-07-01T10", "2020-07-01T23"], 38, 23.7, skin_temperature=[312.0, 296.0],
                   cloud_fraction=[0.5, 0, 0], cloud_optical_depth=[10, 1, 1], **kw)
    assert (o["lw_down"] > o["lw_down_clear"]).all() and (o["olr"] < o["olr_clear"]).all()
    assert o["ssr"][1] == 0 and o["net_toa"][1] == -o["olr"][1] and o["net_surface"][0] > 0 > o["net_surface"][1]
    # Surface emission: emissivity x sigma T^4 plus the reflected part.
    up = 0.98 * 5.670374e-8 * np.array([312.0, 296.0]) ** 4 + 0.02 * o["lw_down"]
    assert np.allclose(o["lw_up"], up, atol=2.0)
    assert "olr" not in aktina.run("2020-07-01T10", 38, 23.7, **KW)


def test_dust_longwave():
    kw = dict(KW, temperature_2m=305.0, longwave=True, aod=1.0)
    clean = aktina.run("2020-07-01T10", 38, 23.7, **kw)
    dust = aktina.run("2020-07-01T10", 38, 23.7, dust_aod=1.0, dust_mass=1 / 700, **kw)
    assert 5 < clean["olr"] - dust["olr"] < 30 and 8 < dust["lw_down"] - clean["lw_down"] < 45
    # The types also give the solar spectrum of the aerosol; optical depth and albedo at 0.55 um stay.
    assert np.isclose(clean["ssr"], dust["ssr"], rtol=0.05)
