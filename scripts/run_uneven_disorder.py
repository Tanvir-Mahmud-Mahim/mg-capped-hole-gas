"""Can uneven disorder, on top of the uneven density that Mg at random places gives, explain the rise of the Hall density of C (and B)?

As in run_hall_patches.py (energy edge, resistor network, Hall density), with the heat part of clean gases added (run_clean_heat.py; all of it in C, a quarter in B, as their curves ask for). The spread s1 of the density is held at what Mg at random places gives (0.45 and 0.6 of the mean). The scattering rate also varies
from place to place (lognormal, spread s2, mean 1), not linked to the density or linked with a correlation of -0.7 or +0.7. g_D, (kl)_c and s2 are fitted to the resistance and the Hall density from 30 K up; 20 K is not fitted. In every place (kl) = g_D E / (E_F rate).
Result: s2 goes to zero. Places that conduct badly for other reasons than few holes do not raise the Hall density, so the rise asks for a larger spread of the density itself.
usage: python3 scripts/run_uneven_disorder.py -> results/uneven_disorder.json (about 15 min; set OMP_NUM_THREADS=1)"""
import json
import os
import sys

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_hall_patches as hp  # noqa: E402
import run_clean_heat as heat  # noqa: E402
import run_heat_law as hl  # noqa: E402
import run_microscopic as rm  # noqa: E402

me, OUT, HEAT = hp.me, os.path.join(HERE, "..", "results", "uneven_disorder.json"), {"B": 0.25, "C": 1.0}
r3 = lambda v: float("%.3g" % v)  # noqa: E731
LU, LE = np.linspace(np.log(3e-3), np.log(40), 140), np.linspace(np.log(0.02), np.log(400), 160)


def table(EF, Ts):
    """share of the holes above the edge, against ln(local density) and ln(edge / E_F of the mean density)"""
    return {T: RegularGridInterpolator((LU, LE), np.log(np.maximum([[me.frac(T, EF * np.exp(a), EF * np.exp(b)) for b in LE] for a in LU], 1e-12)), bounds_error=False, fill_value=None) for T in Ts}


def run(tab, gd, klc, s1, s2, Ts, seeds, rho=0.0, L=96):
    """resistance at Ts, resistance without an edge, Hall density over the mean density"""
    X, Y = [], []
    ln = lambda s, z: np.exp(np.sqrt(np.log(1 + s * s)) * z)  # noqa: E731
    for sd in seeds:
        z1 = hp.smooth_field(L, 6.0, sd)
        z2 = rho * z1 + np.sqrt(1 - rho * rho) * hp.smooth_field(L, 6.0, 500 + sd)
        u, v = ln(s1, z1), ln(s2, z2)
        u, v = u / u.mean(), v / v.mean()
        x, y = [], []
        for T in list(Ts) + [None]:
            f = 1.0 if T is None else np.exp(tab[T](np.stack([np.clip(np.log(u), LU[0], LU[-1]), np.clip(np.log(klc * v / gd), LE[0], LE[-1])], -1)))
            g = np.maximum(gd * u / v * f, 1e-9)
            a, b = hp.network(lambda _: g, lambda _: g * g / u, u, L)  # noqa: B023
            x.append(np.log(a))
            y.append(np.log(a * a / b))
        X.append(x)
        Y.append(y)
    R = hp.H_E2 / np.exp(np.mean(X, 0))
    return R[:-1], R[-1], np.exp(np.mean(Y, 0))[:-1]


def fit(n, tab, s1, rho):
    raw = dict(map(tuple, hl.js("zhang2026_fig3b_RT_digitized.json")[n]))
    Ts = [T for T in hp.PH[n] if 30 <= T <= 100]
    Rm, pm = np.array([raw[T] for T in Ts]), np.array([hp.PH[n][T] / hp.PH[n][100] for T in Ts])

    def tot(x, TT):
        gd, k, s2 = np.exp(x)
        R, R0, P = run(tab, gd, k, s1, s2, TT, (1, 2), rho)
        return R + heat.resistance(rm.PDEN[n], np.array(TT, float), HEAT[n]), P

    def res(x):
        R, P = tot(x, Ts)
        return np.r_[np.log(R / Rm), np.log(P / P[-1] / pm)[:-1]]
    f = least_squares(res, np.log([1.0, 1.6, 0.4]), diff_step=2e-2, max_nfev=12, bounds=([-2, -3, -4], [2, 3, 1.6]))
    R, P = tot(f.x, [20, 100])
    return {"g_D, (kl)_c, spread of the scattering": [r3(v) for v in np.exp(f.x)], "rms (%)": r3(100 * np.sqrt(np.mean(f.fun ** 2))), "Hall density at 20 K over 100 K": r3(P[0] / P[1]), "measured": r3(hp.PH[n][20] / hp.PH[n][100])}


if __name__ == "__main__":
    out = {}
    for n in "CB":
        tab = table(hp.EX[hp.KEY[n]]["subbands"]["EF_heavy_at_measured_p_meV"], [20] + [T for T in hp.PH[n] if 30 <= T <= 100])
        for s1, rho in ((0.45, 0.0), (0.6, 0.0), (0.6, -0.7), (0.6, 0.7)):
            k = "%s, spread of the density %g, correlation %g" % (n, s1, rho)
            out[k] = fit(n, tab, s1, rho)
            print(k, out[k], flush=True)
            json.dump(out, open(OUT, "w"), indent=1)
