#!/usr/bin/env python3
"""Longwave scattering by dust and cloud: aktina against 16-stream discrete ordinates (PythonicDISORT) on identical
optical properties and Planck sources.
Usage: cargo run --release -p aktina --example dump_longwave -- f.bin; compare_disort_lw.py f.bin"""
import sys, warnings
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from PythonicDISORT.pydisort import pydisort
warnings.filterwarnings("ignore")
NQ = 16
b = np.fromfile(sys.argv[1]); nc, n, ng = b[:3].astype(int); eps = b[3]; i = 4
def take(*shape):
    global i
    k = int(np.prod(shape)); x = b[i:i + k].reshape(shape); i += k
    return x
gas, lay, lev, sfc = take(n, ng), take(n, ng), take(n + 1, ng), take(ng)
CASES = [(take(n, ng, 3), take(6)) for _ in range(nc)]

def one(a):
    c, g = a; t, ts, tsg = CASES[c][0][:, g].T
    tau = np.maximum(gas[:, g] + t, 1e-9); w = np.clip(ts / tau, 1e-12, 1 - 1e-9)
    k = np.arange(NQ + 1); leg = np.where(ts > 0, tsg / np.maximum(ts, 1e-300), 0)[:, None] ** k; leg[:, 0] = 1
    # Source linear in optical depth between the level values, as polynomials of the depth from the top.
    cum = np.cumsum(tau); top = cum - tau
    slope = np.where(tau > 1e-5, (lev[1:, g] - lev[:-1, g]) / tau, 0)
    start = np.where(tau > 1e-5, lev[:-1, g], lay[:, g])
    r = pydisort(cum, w, leg, 0.5, 0.0, 0.0, NQ, NLeg=NQ, f_arr=leg[:, NQ], only_flux=True, BDRF=[1 - eps],
                 s_poly_coeffs=np.stack([start - slope * top, slope], 1), b_pos=eps * sfc[g])
    return float(r[1](0.0)), float(np.sum(r[2](cum[-1])))

if __name__ == "__main__":
    names = ["clear", "dust AOD 0.5", "dust AOD 1", "dust AOD 1, coarse (400 m2/kg)", "dust AOD 1, scale height 4 km", "dust AOD 3",
             "water cloud, optical depth 10", "ice cloud, optical depth 1", "ice cloud and dust AOD 1"]
    with ProcessPoolExecutor() as ex:
        d = np.array(list(ex.map(one, [(c, g) for c in range(nc) for g in range(ng)], chunksize=16))).reshape(nc, ng, 2).sum(1)
    a = np.array([c[1] for c in CASES])
    print("Fluxes without particles, W m-2:   to space  DISORT %.2f  aktina %.2f     to the ground  DISORT %.2f  aktina %.2f" % (d[0, 0], a[0, 0], d[0, 1], a[0, 1]))
    print("Effect of the particles, W m-2 (positive: less to space, more to the ground)")
    print(f"{'':32s}{'heat kept from space':^38s}{'extra to the ground':^38s}")
    print(f"{'':32s}" + 2 * f"{'DISORT':>8s}{'aktina':>9s}{'4 angles':>10s}{'absorb.':>9s}  ")
    for c in range(1, nc):
        s = f"{names[c]:32s}"
        for k, sign in ((0, -1), (1, 1)):
            e = lambda x: sign * (x[c] - x[0])
            s += f"{e(d[:, k]):8.2f}{e(a[:, k]):9.2f}{e(a[:, 2 + k]):10.2f}{e(a[:, 4 + k]):9.2f}  "
        print(s)
    print("4 angles: aktina with 4 instead of 2 angles; absorb.: aktina without scattering")
