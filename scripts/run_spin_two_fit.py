"""The theory with the spin rates of both levels (run_spin_two_levels.py), and what else could turn a spin along the axis.

fit: six gases as in run_spin_theory.py, rates of each gas multiplied by the ratio 'both levels' over 'top level alone'. Then P1 at 8 K, and Y1, Y2 and L below 50 K.
candidates: what would give the loss along the axis of about 5 % per collision that Y1, Y2 and L ask for:
  splitting of the band by the electric field: the splitting needed is hbar/tau sqrt(w), against the calculated one;
  spins of neutral Mg: a spin that flips with a partner also ends the interference of paired waves (adds to the singlet), so g then falls on cooling instead of staying level.
usage: python3 scripts/run_spin_two_fit.py -> results/spin_two_fit.json"""
import json
import os

import numpy as np
import run_new_gases as n
import run_spin_theory as t
from scipy.optimize import brentq

r3, R = n.r3, n.R


def main():
    two = json.load(open(os.path.join(R, "spin_two_levels.json")))
    six, low = t.curves()
    W0 = {k: v.copy() for k, v in t.W.items()}
    up = {k: np.array(v["both levels"][1:4]) / np.array(v["slow rates, top level alone"][1:4]) for k, v in two.items()}
    o = {"ratio both levels over one: axis, plane": {k: [r3(v[0]), r3(v[1])] for k, v in up.items()}}
    for lab, on in (("one level", 0), ("both levels", 1)):
        for k in t.W:
            t.W[k] = np.sort(W0[k]) * (up[k] if on else 1.0)
        f = t.fit(six, t.rm.MET)
        F, gd = f["F"], f["g_D"]
        o["six gases, " + lab] = f
        h = lambda T: t.ch.resistance(t.ch.PD["P1"], np.array([T]))[0]  # noqa: E731,F841
        gg = lambda T: t.g_theory(T, t.rm.EF["P1"], gd["P1"], F, t.spin_rates("P1", gd["P1"]))[0]  # noqa: B023,E731
        o["P1, g(8 K) - g(16 K), " + lab] = r3(gg(8.0) - gg(16.0))
        y = json.load(open(os.path.join(R, "warm_holes.json")))
        y = list(y.values())[-1]
        b = o["Y1, Y2, L, change of g to the lowest temperature, measured and calculated, " + lab] = {}
        for k, p, lo, g0 in (("Y1", 1.5, 10.0, 1.37), ("Y2", 2.4, 10.0, 1.95), ("L", 1.0, 2.0, 1.42)):
            e = n.s.ef_of(p)
            w = np.sort(n.s.w_of(p * 1e13, 0.17 if k == "Y1" else 0.8)[0]) * (up[k] if on else 1.0)
            q = lambda v, T: t.g_theory(T, e, v, F, w)[0]  # noqa: B023,E731
            v = brentq(lambda v: q(v, 50.0) - g0, 0.9, 8)  # noqa: B023
            b[k] = [y[k][1], r3(q(v, lo) - q(v, 50.0))]
            if k == "L":
                b["L, if its holes are at 15, 20 and 25 K"] = [r3(q(v, T_) - q(v, 50.0)) for T_ in (15.0, 20.0, 25.0)]
            if on:
                o.setdefault("splitting of the band that would turn 5 % along the axis (meV), calculated splitting (meV)", {})[k] = [r3(2 * e / v * np.sqrt(0.05)), r3(n.s.w_of(p * 1e13, 0.17 if k == "Y1" else 0.8)[1])]
    json.dump(o, open(os.path.join(R, "spin_two_fit.json"), "w"), indent=1)
    return o


if __name__ == "__main__":
    print(json.dumps(main(), indent=1))
