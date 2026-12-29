#!/usr/bin/env python3
"""Two-stream error: aktina against 16-stream discrete ordinates (PythonicDISORT, Ho 2024) on identical
spectral optical properties. Usage: cargo run --release --example dump_optics -- f.bin; compare_disort.py f.bin"""
import sys, warnings
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from PythonicDISORT.pydisort import pydisort
warnings.filterwarnings("ignore")
NQ, NL, G_AER = 16, 32, 0.70
b = np.fromfile(sys.argv[1]); nc, nm, n, ng = b[:4].astype(int); i = 4
mus = b[i:i + nm]; i += nm; wts = b[i:i + 5]; i += 5; solar = b[i:i + ng]; i += ng
CASES = []
for _ in range(nc):
    ab = b[i:i + n * ng].reshape(n, ng); i += n * ng
    ray = b[i:i + n * ng].reshape(n, ng); i += n * ng
    part = b[i:i + 3 * n * ng].reshape(n, ng, 3); i += 3 * n * ng
    CASES.append((ab, ray, part, b[i:i + 4 * nm].reshape(nm, 4))); i += 4 * nm

def one(a):
    c, m = a; ab, ray, part, _ = CASES[c]; k = np.arange(NL + 1); up = dn = 0.0
    P_ray = np.zeros(NL + 1); P_ray[0], P_ray[2] = 1, 0.1
    for g in range(ng):
        sa, sc, gc = part[:, g].T; sca = ray[:, g] + sa + sc; tau = np.maximum(ab[:, g] + sca, 1e-9)
        leg = (ray[:, g, None] * P_ray + sa[:, None] * G_AER ** k + sc[:, None] * gc[:, None] ** k) / np.maximum(sca, 1e-300)[:, None]
        leg[:, 0] = 1; w = np.clip(sca / tau, 1e-9, 1 - 1e-9)
        if (tau.sum() / mus[m]) > 500 and w.max() < 1e-3: continue
        cum = np.cumsum(tau); r = pydisort(cum, w, leg, mus[m], solar[g], 0, NQ, NLeg=NQ, f_arr=leg[:, NQ], only_flux=True, NFourier=1, BDRF=[0.2 ])
        fu, fd = r[1], r[2]; t = cum[-1]; up += fu(0.0); d = fd(t); dn += d[0] + d[1]
    return up, dn
if __name__ == "__main__":
    names = ["clear, no aerosol", "aerosol AOD 0.2", "aerosol AOD 0.8", "liquid cloud 1", "liquid cloud 4", "liquid cloud 10", "liquid cloud 30", "ice cloud 0.5", "ice cloud 2", "ice cloud 8"]
    with ProcessPoolExecutor() as ex:
        res = np.array(list(ex.map(one, [(c, m) for c in range(nc) for m in range(nm)]))).reshape(nc, nm, 2)
    A = np.array([x[3] for x in CASES])
    print("Surface downwelling solar radiation, W m-2, and the error of each solver")
    print(f"{'case':<20}{'mu0':>5s} |{'16 streams':>11s} |{'2 streams':>16s} |{'4 streams':>16s} |{'TOA up: 16':>11s}{'2':>7s}{'4':>7s}")
    def line(n, x, r, a):
        e = lambda k: f"{a[k] - r[1]:+7.1f} {100 * (a[k] / r[1] - 1):+6.1f} %"
        print(f"{n:<20}{x:>5s} |{r[1]:11.1f} |{e(1):>16s} |{e(3):>16s} |{r[0]:11.1f}{a[0] - r[0]:+7.1f}{a[2] - r[0]:+7.1f}")
    for c in range(nc):
        for m in range(3): line(names[c], f"{mus[m]:.1f}", res[c, m], A[c, m])
    print("July mean at 38 N, night included")
    for c in range(nc): line(names[c], "", wts @ res[c, 3:], wts @ A[c, 3:])
