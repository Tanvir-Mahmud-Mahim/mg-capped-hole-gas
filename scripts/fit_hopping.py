"""How the sheet resistance of the insulating samples B and C rises on cooling (20 to 70 K,
read from Fig. 3(b) of Zhang et al. 2026): fits of ln R = a + (T0/T)^n for n = 1 (activation),
1/2 (Efros-Shklovskii hopping) and 1/3 (two-dimensional Mott hopping), and a free exponent.
For ES hopping in 2D, T_ES = 6.2 e^2 / (4 pi eps0 eps_r k_B xi) gives a localization length xi.
usage: python3 scripts/fit_hopping.py -> results/hopping_fits.json"""
import json
import os

import numpy as np
from scipy.optimize import curve_fit

HERE = os.path.dirname(os.path.abspath(__file__))
D = json.load(open(os.path.join(HERE, "..", "data", "zhang2026_fig3b_RT_digitized.json")))
E, EPS0, KB, ER = 1.602176634e-19, 8.8541878128e-12, 1.380649e-23, 10.4
out = {}
for key in ("B", "C"):
    arr = np.array([q for q in D[key] if 20 <= q[0] <= 70])
    T, lnR = arr[:, 0], np.log(arr[:, 1])
    res = {}
    for n in (1.0, 0.5, 1.0 / 3.0):
        f = lambda t, a, t0, n=n: a + (t0 / t) ** n  # noqa: E731
        p, cov = curve_fit(f, T, lnR, p0=(lnR.min(), 50.0), maxfev=20000)
        rms = float(np.sqrt(np.mean((f(T, *p) - lnR) ** 2)))
        res["n=%.3f" % n] = {"T0_K": float(p[1]), "T0_err_K": float(np.sqrt(cov[1, 1])), "rms_lnR": rms}
    g = lambda t, a, t0, n: a + (t0 / t) ** n  # noqa: E731
    try:
        p, cov = curve_fit(g, T, lnR, p0=(lnR.min(), 50.0, 0.5), bounds=([-50, 0.1, 0.05], [50, 1e7, 3]), maxfev=50000)
        res["free"] = {"n": float(p[2]), "n_err": float(np.sqrt(cov[2, 2])), "T0_K": float(p[1]),
                       "rms_lnR": float(np.sqrt(np.mean((g(T, *p) - lnR) ** 2)))}
    except Exception as exc:  # noqa: BLE001
        res["free"] = {"error": str(exc)}
    tes = res["n=0.500"]["T0_K"]
    res["xi_ES_nm"] = 6.2 * E ** 2 / (4 * np.pi * EPS0 * ER * KB * tes) * 1e9
    res["R_ratio_20_to_70K"] = float(arr[0, 1] / arr[-1, 1])
    out[key] = res
    print(key, json.dumps({k: (v if not isinstance(v, dict) else {a: round(b, 3) for a, b in v.items()}) for k, v in res.items()}))
json.dump(out, open(os.path.join(HERE, "..", "results", "hopping_fits.json"), "w"), indent=1)
