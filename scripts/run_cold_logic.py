"""A Mg-capped gas measured down to 2 K: T. Li et al., Appl. Phys. Lett. 129, 263507 (2026), data/gan_cold_logic_lit2026.json. Called L. Nothing in the rules of the paper is changed here.

Same questions as in run_new_gases.py, at the seven temperatures of the contact series (2, 50, ... 300 K).
usage: python3 scripts/run_cold_logic.py -> results/cold_logic.json"""
import json
import os

import numpy as np
import run_clean_heat as ch
import run_new_gases as n
import run_spin_tests as s
import run_spin_theory as t
from scipy.optimize import brentq

r3 = n.r3


def main():
    d = json.load(open(os.path.join(n.HERE, "..", "data", "gan_cold_logic_lit2026.json")))
    T, r = np.array(d["contact series"]["T_K"], float), np.array(d["contact series"]["sheet resistance"]) * 1e3
    h = d["Hall, with AlN"]
    Th, ph, mh = (np.array(h[k], float) for k in ("T_K", "density", "mobility"))
    a = json.load(open(os.path.join(n.R, "spin_theory.json")))
    p, o = 1.0, {"density (1e13)": 1.0}
    hall = 1 / (ch.QE * ph * 1e13 * mh)
    o["contact series over Hall, 150, 200, 250, 300 K"] = [r3(r[i] / hall[Th == T[i]][0]) for i in (3, 4, 5, 6)]
    g = ch.H / r
    o["g"] = [r3(v) for v in g]
    o["65 K / g at the largest g, and the balance (K)"] = [r3(65 / g.max()), r3(ch.turning_point(g.max(), p * 1e13)[0])]
    for lab, w in (("50 to 200 K", (T >= 50) & (T <= 200)), ("50 to 250 K", (T >= 50) & (T <= 250))):
        o["misfit, one number, clean heat, with the loss and without (%%), %s" % lab] = [r3(n.fit(T[w], r[w], p * 1e13, k, 1.0)[2]) for k in (n.K, 0.0)]
        o["strength of heat and misfit with the loss; without, %s" % lab] = [[r3(v) for v in n.fit(T[w], r[w], p * 1e13, k)[1:]] for k in (n.K, 0.0)]
    w = (T >= 50) & (T <= 200)
    o["strength of heat, 50 to 200 K, k = 0.48 and 1.16"] = [r3(n.fit(T[w], r[w], p * 1e13, k)[1]) for k in (n.K - 0.34, n.K + 0.34)]
    o["the same if the resistances were 10 % lower and higher at 150 and 200 K"] = [r3(n.fit(T[w], r[w] * np.where(T[w] > 120, 1 + c, 1), p * 1e13)[1]) for c in (-0.1, 0.1)]
    v = Th <= 230
    o["strength of heat from the Hall data, 150 to 230 K, k = 0.82, and misfit (%)"] = [r3(q) for q in n.fit(Th[v], hall[v], ph[v] * 1e13)[1:]]
    tr = {"300 K": (0.94, 0.0322, 0.3752), "2 K": (0.47, 0.1383, 0.1512)}      # printed: on-resistance, one contact, both sides (kOhm mm); gate 2 um long
    o["channel under the gate, by subtraction (kOhm per square), and over the sheet not etched"] = {k: [r3((a_ - 2 * b_ - c_) / 0.002), r3((a_ - 2 * b_ - c_) / 0.002 / (r[-1 if k == "300 K" else 0] / 1e3))] for k, (a_, b_, c_) in tr.items()}
    pT = np.interp(T, Th, ph)                                                   # density as measured, 1.0 below 150 K
    gw = {"density 1.0 at all T": ch.H / (r - n.heat(T) / (ch.QE * p * 1e13)), "density as measured": ch.H / (r - n.heat(T) / (ch.QE * pT * 1e13))}
    o["g without heat"] = {k: [r3(v) for v in x] for k, x in gw.items()}
    x = gw["density 1.0 at all T"]
    o["g without heat: 150 to 50 K, 50 to 2 K; logarithm"] = [r3(x[1] - x[3]), r3(x[0] - x[1]), r3(n.K / np.pi * np.log(50 / 150)), r3(n.K / np.pi * np.log(2 / 50))]
    e, (W, split) = s.ef_of(p), s.w_of(p * 1e13, 0.8)
    for lab, on in (("six gases, no link", 0), ("six gases, computed", 1)):
        F = a[lab]["F"]
        th = lambda gd, y: t.g_theory(y, e, gd, F, on * (W + (split / (2 * e / gd)) ** 2 * np.array([1, 0.5, 0.5])))[0]  # noqa: B023,E731
        gd = brentq(lambda v: th(v, 50.0) - x[1], 0.9, 6)  # noqa: B023
        o["theory 50 to 2 K, %s" % ("spins turn" if on else "spins fixed")] = r3(th(gd, 2.0) - th(gd, 50.0))
    json.dump(o, open(os.path.join(n.R, "cold_logic.json"), "w"), indent=1)
    return o


if __name__ == "__main__":
    print(json.dumps(main(), indent=1))
