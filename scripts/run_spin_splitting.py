"""Could a stronger spin splitting than the calculated one explain Y1, Y2 and L, and do the other gases allow it?

Yamada et al., Appl. Phys. Lett. 124, 262102 (2024), Table I: two GaN hole gases (1.3 and 0.32e13 cm^-2), spin-orbit strength alpha from weak antilocalization 0.53 meV nm and from the beating of quantum oscillations 2.0 and 2.1 meV nm,
for a hole mass of 1.2 (1.6 and 6.0 to 6.2 for 0.4); splitting 2 alpha k_F. Our calculation gives 0.1 to 0.3 meV, alpha about 0.1 meV nm.
Here the splitting of every gas is 2 alpha k_F with one alpha for all, added to the loss of spin in collisions (both levels, run_spin_two_levels.py): w = w_collisions + (splitting tau / hbar)^2 (1, 1/2, 1/2).
For each alpha: F and misfit of the six gases (g_D free), then the change of g when cold in P1, P2 and P3, and in Y1, Y2 and L with nothing else free. 'needed': the alpha that each gas alone asks for.
usage: python3 scripts/run_spin_splitting.py -> results/spin_splitting.json"""
import json
import os

import numpy as np
import run_new_gases as n
import run_spin_theory as t
from scipy.optimize import brentq

r3, R = n.r3, n.R
P = {"P1": 0.68, "P2": 0.70, "P3": 0.91, "P4": 0.74, "D": 0.96, "E": 1.2, "Y1": 1.5, "Y2": 2.4, "L": 1.0}
KF = {k: np.sqrt(2 * np.pi * v * 0.1) for k, v in P.items()}                     # 1/nm


def main():
    two = json.load(open(os.path.join(R, "spin_two_levels.json")))
    meas = list(json.load(open(os.path.join(R, "warm_holes.json"))).values())[-1]
    up = {k: np.array(v["both levels"][1:4]) / np.array(v["slow rates, top level alone"][1:4]) for k, v in two.items()}
    W0 = {k: np.sort(v) for k, v in t.W.items()}
    six, _ = t.curves()
    for k in t.W:
        t.W[k] = W0[k] * up[k]
    cold = {"P1": (8.0, 16.0, -0.018), "P2": (4.4, 16.0, -0.062), "P3": (4.4, 16.0, 0.234)}
    warm = {"Y1": (1.5, 10.0, 1.37, 0.17), "Y2": (2.4, 10.0, 1.95, 0.8), "L": (1.0, 2.0, 1.42, 0.8)}
    w0 = {k: np.sort(n.s.w_of(v[0] * 1e13, v[3])[0]) * up[k] for k, v in warm.items()}
    o = {"alpha (meV nm)": {}}

    def change(k, a, F):
        p, lo, g0, _ = warm[k]
        ef = n.s.ef_of(p)
        q = lambda v, T: t.g_theory(T, ef, v, F, w0[k] + (2 * a * KF[k] / (2 * ef / v)) ** 2 * np.array([1, 0.5, 0.5]))[0]  # noqa: E731
        x = np.linspace(0.9, 8, 72)
        y = np.array([q(v, 50.0) - g0 for v in x])
        i = np.flatnonzero((y[:-1] < 0) & (y[1:] >= 0))[-1]
        v = brentq(lambda v: q(v, 50.0) - g0, x[i], x[i + 1])
        return q(v, lo) - q(v, 50.0)
    for a in (0.0, 0.26, 0.53, 1.0, 1.5, 2.0, 2.5):
        for k in t.SPLIT:
            t.SPLIT[k] = 2 * a * KF[k]
        f = t.fit(six, t.rm.MET)
        ch = {}
        for k, (lo, hi, m) in cold.items():
            e = lambda T: t.g_theory(T, t.rm.EF[k], f["g_D"][k], f["F"], t.spin_rates(k, f["g_D"][k]))[0]  # noqa: B023,E731
            ch[k] = [m, r3(e(lo) - e(hi))]
        for k in warm:
            ch[k] = [meas[k][1], r3(change(k, a, f["F"]))]
        o["alpha (meV nm)"][str(a)] = {"F": f["F"], "rms (%)": f["rms (%)"], "change of g when cold, measured and calculated": ch}
        print(a, json.dumps(o["alpha (meV nm)"][str(a)]), flush=True)
    o["alpha that each gas asks for, F = -0.38 (meV nm)"] = {}
    for k in warm:
        xs = np.linspace(0, 4, 21)
        c = np.array([change(k, a, -0.38) for a in xs])
        i = np.flatnonzero((c[:-1] < meas[k][1]) & (c[1:] >= meas[k][1]))
        o["alpha that each gas asks for, F = -0.38 (meV nm)"][k] = r3(np.interp(meas[k][1], c[i[0]:i[0] + 2], xs[i[0]:i[0] + 2])) if len(i) else None
    print(o["alpha that each gas asks for, F = -0.38 (meV nm)"])
    json.dump(o, open(os.path.join(R, "spin_splitting.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
