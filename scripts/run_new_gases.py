"""Two Mg-capped gases that were not used when the rules of the paper were made: Wang et al., Appl. Phys. Lett. 123, 262107 (2023), data/gan_cold_pfet_wangyj2023.json.

Each was measured by two methods (squares and contact series), which differ by up to 23 %. Nothing in the rules is changed here.
1. heat: strength of the heat part, 50 to 225 K, with the loss k = 0.82 of the other gases, and what the rule for dense gases expects at this cold mobility
2. shape: misfit from 50 to 225 K with one number per gas, clean heat part, with the loss and without it
3. cold: change of g without the heat part from 50 to 10 K, against the logarithm and the theory of the spins (F from the six gases)
4. turn: where the resistance is lowest, 65 K / g and the balance
usage: python3 scripts/run_new_gases.py -> results/new_gases.json"""
import json
import os
import sys

import numpy as np
from scipy.optimize import brentq, least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_clean_heat as ch  # noqa: E402
import run_spin_tests as s  # noqa: E402
import run_spin_theory as t  # noqa: E402

R = os.path.join(HERE, "..", "results")
r3 = lambda v: float("%.3g" % v)  # noqa: E731
K = 0.82


def heat(T):
    return np.where(T < 30, ch.rate(30.0) * (T / 30) ** 1.7, ch.rate(np.maximum(T, 30)))


def curve(T, g1, k, f, p):
    return ch.H / np.maximum(g1 + k / np.pi * np.log(T / 100), 0.02) + f * heat(T) / (ch.QE * p)


def fit(T, r, p, k=K, f=None):
    un = lambda x: (x[0], k, f if f is not None else x[1])  # noqa: E731
    q = least_squares(lambda x: np.log(curve(T, *un(x), p) / r), [1.5] + ([1.0] if f is None else []))
    g1, _, ff = un(q.x)
    return g1, ff, 100 * np.sqrt(np.mean(q.fun ** 2))


def main():
    d = json.load(open(os.path.join(HERE, "..", "data", "gan_cold_pfet_wangyj2023.json")))
    T = np.array(d["T_K"], float)
    a = json.load(open(os.path.join(R, "spin_theory.json")))
    f0, mu = json.load(open(os.path.join(R, "new_platforms.json")))["strength"]["order of 28 gases, f0 (1 + mu* / mu0) above 1.46e13, one strength below"]["fitted"][:2]
    o, w = {}, T >= 50
    for n in ("without AlN", "with AlN"):
        p = d[n]["density, 50 to 200 K"]
        e, (W, split) = s.ef_of(p), s.w_of(p * 1e13, 0.8 if n == "with AlN" else 0.17)
        for m in ("Hall", "TLM"):
            r = np.array(d[n][m]) * 1e3
            g1, f, mis = fit(T[w], r[w], p * 1e13)
            fk = [fit(T[w], r[w], p * 1e13, k)[1] for k in (K - 0.34, K + 0.34)]
            m0 = ch.QE * p * 1e13 * ch.H / g1
            q = {"density (1e13)": p, "largest g": r3(ch.H / r.min()), "strength of heat, k = 0.82 (0.48, 1.16)": [r3(f), r3(fk[0]), r3(fk[1])], "misfit (%)": r3(mis), "cold mobility (cm2/Vs)": r3(1 / m0),
                 "strength expected by the rule for dense gases": r3(f0 * (1 + mu * m0)),
                 "misfit with one number, clean heat, with the loss and without (%)": [r3(fit(T[w], r[w], p * 1e13, k, 1.0)[2]) for k in (K, 0.0)]}
            g = ch.H / (r - heat(T) / (ch.QE * p * 1e13))
            q["g without heat, 10 K less 50 K, measured"] = r3(g[0] - g[2])
            q["the same by the logarithm"] = r3(K / np.pi * np.log(10 / 50))
            for lab, on in (("six gases, no link", 0), ("six gases, computed", 1)):
                F = a[lab]["F"]
                th = lambda gd, x: t.g_theory(x, e, gd, F, on * (W + (split / (2 * e / gd)) ** 2 * np.array([1, 0.5, 0.5])))[0]  # noqa: B023,E731
                gd = brentq(lambda v: np.mean([th(v, x) for x in (10.0, 25.0, 50.0)]) - g[:3].mean(), 0.9, 6)  # noqa: B023
                q["the same by the theory, %s" % ("spins turn" if on else "spins fixed")] = r3(th(gd, 10.0) - th(gd, 50.0))
            q["resistance within 10 % of the lowest at (K)"] = [float(v) for v in T[r < 1.1 * r.min()]]
            q["65 K / g, and the balance (K)"] = [r3(65 / q["largest g"]), r3(ch.turning_point(q["largest g"], p * 1e13)[0])]
            o["%s, %s" % (n, m)] = q
    o["g without heat, mean of both methods, less its value at 100 K"] = {}
    for n, lab in (("without AlN", "Y1"), ("with AlN", "Y2")):
        g = np.mean([ch.H / (np.array(d[n][m]) * 1e3 - heat(T) / (ch.QE * d[n]["density, 50 to 200 K"] * 1e13)) for m in ("Hall", "TLM")], 0)
        o["g without heat, mean of both methods, less its value at 100 K"][lab] = [[float(a_), r3(b_ - g[T == 100][0])] for a_, b_ in zip(T, g)]
    v = [x["g without heat, 10 K less 50 K, measured"] for k_, x in o.items() if "," in k_ and "measured" in str(x)]
    o["g without heat, 10 K less 50 K, mean of four and its error"] = [r3(np.mean(v)), r3(np.std(v, ddof=1) / 2)]
    json.dump(o, open(os.path.join(R, "new_gases.json"), "w"), indent=1)
    return o


if __name__ == "__main__":
    print(json.dumps(main(), indent=1))
