"""Does the light level change what repulsion does in the cold?

With two levels instead of one the repulsion has 15 channels that help conduction instead of 3. This makes silicon with its two valleys a better conductor in the cold (Punnoose and Finkel'stein, Phys. Rev. Lett. 88, 016802 (2001)).
Here the two levels are the heavy and the light holes. They lie D = 10 meV apart (run_spin_two_levels.py) and collisions take holes from one to the other, so the 12 extra channels fade once kT falls below D + G, G = s hbar/tau.
Their logarithm is ln[E_F / (kT + D + G)], with the same F and the same factor A for poor conductors. This is the most the light level could do: the light level has only a fifth of the states, which is not taken off.
Fits: six gases with the spin rates of both levels, F free; then P1, P2, P3 when cold, and Y1, Y2 and L below 50 K, with nothing else free.
usage: python3 scripts/run_two_level_repulsion.py -> results/two_level_repulsion.json"""
import json
import os

import numpy as np
import run_new_gases as n
import run_spin_theory as t
from scipy.optimize import brentq

r3, R, G0 = n.r3, n.R, t.g_theory


def main():
    two = json.load(open(os.path.join(R, "spin_two_levels.json")))
    meas = list(json.load(open(os.path.join(R, "warm_holes.json"))).values())[-1]
    up = {k: np.array(v["both levels"][1:4]) / np.array(v["slow rates, top level alone"][1:4]) for k, v in two.items()}
    W0 = {k: np.sort(v) for k, v in t.W.items()}
    six, low = t.curves()
    o = {}
    for lab, N, D, s in (("3 channels", 0, 0.0, 0.0), ("15 channels, 10 meV apart", 12, 10.0, 0.0), ("15 channels, 10 meV apart, collisions between the levels", 12, 10.0, 0.3), ("15 channels, levels not apart (wrong for GaN, as a limit)", 12, 0.0, 0.0)):
        def g(T, ef, gd, F, w, c=1.0, n_it=80):
            a, tp = G0(T, ef, gd, F, w, c, n_it)
            kT = t.KB * T
            return max(a - t.weaker(gd) / np.pi * N * (1 - np.log1p(F) / F) * np.log(ef / (kT + D + s * 2 * ef / gd)), 1e-9), tp  # noqa: B023
        t.g_theory = g
        for k in t.W:
            t.W[k] = W0[k] * up[k]
        f = t.fit(six, t.rm.MET)
        q = {"F": f["F"], "rms (%)": f["rms (%)"], "g_D": f["g_D"], "change of g when cold, measured and calculated": {}}
        c = q["change of g when cold, measured and calculated"]
        for k, lo, hi, m in (("P1", 8.0, 16.0, -0.018), ("P2", 4.4, 16.0, -0.062), ("P3", 4.4, 16.0, 0.234)):
            e = lambda T: g(T, t.rm.EF[k], f["g_D"][k], f["F"], t.spin_rates(k, f["g_D"][k]))[0]  # noqa: B023,E731
            c[k] = [m, r3(e(lo) - e(hi))]
        for k, p, lo, g0 in (("Y1", 1.5, 10.0, 1.37), ("Y2", 2.4, 10.0, 1.95), ("L", 1.0, 2.0, 1.42)):
            ef = n.s.ef_of(p)
            w = np.sort(n.s.w_of(p * 1e13, 0.17 if k == "Y1" else 0.8)[0]) * up[k]
            e = lambda v, T: g(T, ef, v, f["F"], w)[0]  # noqa: B023,E731
            x = np.linspace(0.9, 9, 60)
            y = np.array([e(v, 50.0) - g0 for v in x])  # noqa: B023
            i = np.flatnonzero(y[:-1] * y[1:] < 0)
            c[k] = [meas[k][1], r3((lambda v: e(v, lo) - e(v, 50.0))(brentq(lambda v: e(v, 50.0) - g0, x[i[0]], x[i[0] + 1]))) if len(i) else None]  # noqa: B023
        o[lab] = q
        print(lab, json.dumps(q), flush=True)
    t.g_theory = G0
    json.dump(o, open(os.path.join(R, "two_level_repulsion.json"), "w"), indent=1)
    return o


if __name__ == "__main__":
    main()
