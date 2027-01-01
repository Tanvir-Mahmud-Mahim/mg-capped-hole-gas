"""Do the holes lose their phase faster than by collisions among themselves, and does that explain the gases that stop losing conductance when cold?

Theory of run_spin_theory.py with the spin rates of both levels (run_spin_two_levels.py). The rate at which a hole loses its phase, in units of the collision rate, is a = c a0(T) + s:
  a0  collisions among the holes, kT ln(1 + g/2)/g (Altshuler and Aronov), c = 1 in the papers;
  s   a constant share of all collisions, as an unpaired spin that flips with the hole would give. It enters all four channels and also ends the logarithm of the repulsion for the spins.
Fits to the six gases, F and one g_D each, with c and s held or free. Then P1, P2, P3 when cold, and Y1, Y2 and L below 50 K, with nothing else free.
usage: python3 scripts/run_phase_loss.py -> results/phase_loss.json"""
import json
import os

import numpy as np
import run_new_gases as n
import run_spin_theory as t
from scipy.optimize import brentq

r3, R = n.r3, n.R
Q = {"c": 1.0, "s": 0.0}


def g_theory(T, ef, gd, F, w, c=1.0, n_it=80):
    kT, x, rf, z, rm = t.KB * T, t.x, t.rf, t.z, t.rm
    S = rf.SHAPE(kT / ef)
    mu = kT * np.log(np.expm1(ef / kT)) if ef / kT < 600 else ef
    E = np.linspace(1e-4, ef + 40 * kT, 3000)
    q = np.clip((E - mu) / kT, -300, 300)
    mdf = np.exp(q) / (kT * (1 + np.exp(q)) ** 2)
    mdf /= np.trapezoid(mdf, E)
    g0E = gd * E / ef
    hbt = 2 * ef / gd
    lin = z.delta_g(kT, ef, gd, F, S=S, log=False)
    lg = z.delta_g(kT, ef, gd, F, S=S) - lin + (1 / np.pi) * (1 - np.log1p(F) / F) * np.sum(np.log1p((w + Q["s"]) * hbt / kT))
    dint = lin + t.weaker(gd) * lg
    g, a = gd, 0.1
    for _ in range(n_it):
        gg = max(g, 1e-9)
        a = min(Q["c"] * kT * np.log1p(gg / 2) / gg / hbt + Q["s"], 1.0)
        corr = -(1 / (2 * np.pi)) * (np.sum(np.log1p(1 / (a + w))) - np.log1p(1 / a))
        t_ = 1 / (np.pi * max(gg, 0.6))
        corr *= 1 + 6 * x.Z3 * t_ ** 3 - 6.75 * x.Z4 * t_ ** 4
        gE = np.where(g0E + corr > 0.5, g0E + corr, rm.flow(g0E, max(-corr * np.pi / 2, 0.0)))
        gn = max(np.trapezoid(gE * mdf, E) + dint, 1e-9)
        if abs(gn - g) < 1e-9 * g:
            break
        g = 0.5 * (g + gn)
    return gn, 1 / a


def main():
    two = json.load(open(os.path.join(R, "spin_two_levels.json")))
    meas = list(json.load(open(os.path.join(R, "warm_holes.json"))).values())[-1]
    up = {k: np.array(v["both levels"][1:4]) / np.array(v["slow rates, top level alone"][1:4]) for k, v in two.items()}
    W0 = {k: np.sort(v) for k, v in t.W.items()}
    six, _ = t.curves()
    t.g_theory = g_theory
    o = {}

    def run(lab, c, s, both=True):
        Q.update(c=c, s=s)
        for k in t.W:
            t.W[k] = W0[k] * (up[k] if both else 1)
        f = t.fit(six, t.rm.MET)
        ch = {}
        for k, lo, hi, m in (("P1", 8.0, 16.0, -0.018), ("P2", 4.4, 16.0, -0.062), ("P3", 4.4, 16.0, 0.234)):
            e = lambda T: g_theory(T, t.rm.EF[k], f["g_D"][k], f["F"], t.spin_rates(k, f["g_D"][k]))[0]  # noqa: B023,E731
            ch[k] = [m, r3(e(lo) - e(hi))]
        for k, p, lo, g0 in (("Y1", 1.5, 10.0, 1.37), ("Y2", 2.4, 10.0, 1.95), ("L", 1.0, 2.0, 1.42)):
            ef = n.s.ef_of(p)
            w = np.sort(n.s.w_of(p * 1e13, 0.17 if k == "Y1" else 0.8)[0]) * (up[k] if both else 1)
            e = lambda v, T: g_theory(T, ef, v, f["F"], w)[0]  # noqa: B023,E731
            v = brentq(lambda v: e(v, 50.0) - g0, 0.9, 9)  # noqa: B023
            ch[k] = [meas[k][1], r3(e(v, lo) - e(v, 50.0))]
        o[lab] = {"c": r3(c), "s": r3(s), "F": f["F"], "rms (%)": f["rms (%)"], "change of g when cold, measured and calculated": ch}
        print(lab, json.dumps(o[lab]), flush=True)
        return f["rms (%)"]
    for c in (1.0, 3.0, 10.0):
        run("c = %g" % c, c, 0.0)
    for s in (0.01, 0.03, 0.1, 0.3):
        run("s = %g" % s, 1.0, s)
    json.dump(o, open(os.path.join(R, "phase_loss.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
