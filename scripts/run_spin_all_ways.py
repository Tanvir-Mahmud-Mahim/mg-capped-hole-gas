"""Do the spins turn in all directions? One number instead of the calculated rates, for the six gases and for Y1, Y2 and L, the three that take no part in the fits of the papers.

The calculation (run_spin_mixing.py) lets a collision turn a spin in the plane of the layer (3 to 8 % per collision) but hardly one along the axis (0.2 %). Here every spin direction loses the same share w per collision, the same in all gases.
Same theory, readings and F as in run_spin_theory.py. Fitted: F and w for all gases, one g_D per gas.
six: the 35 readings of the papers. nine: with Y1 and Y2 at 10, 25 and 50 K (each method by itself) and L at 2 and 50 K. Misfits of Y1, Y2 and L are also given when only their own g_D is fitted (F and w from the six gases).
'axis': the calculated rates, with the loss along the axis raised to a share a of that in the plane.
usage: python3 scripts/run_spin_all_ways.py -> results/spin_all_ways.json (about 10 min)"""
import json
import os

import numpy as np
import run_new_gases as n
import run_spin_tests as s
import run_spin_theory as t
from scipy.optimize import least_squares

r3, ch, rm, R = n.r3, n.ch, t.rm, n.R


def readings():
    six, _ = t.curves()
    o = {k: (v[:, 0], v[:, 1], ch.PD[k], rm.EF[k], t.W[k], t.SPLIT[k]) for k, v in six.items()}
    d = json.load(open(os.path.join(n.HERE, "..", "data", "gan_cold_pfet_wangyj2023.json")))
    T = np.array(d["T_K"], float)
    i = T <= 50
    for lab, name in (("Y1", "without AlN"), ("Y2", "with AlN")):
        p = d[name]["density, 50 to 200 K"]
        w, sp = s.w_of(p * 1e13, 0.8 if lab == "Y2" else 0.17)
        for m in ("Hall", "TLM"):
            o["%s %s" % (lab, m)] = (T[i], np.array(d[name][m])[i] * 1e3, p * 1e13, s.ef_of(p), w, sp)
    w, sp = s.w_of(1e13, 0.8)
    o["L"] = (np.array([2.0, 50.0]), np.array([18920.0, 20030.0]), 1e13, s.ef_of(1.0), w, sp)
    return o


def rates(kind, q, a, gd):
    _, _, _, ef, w, sp = q
    y = (sp / (2 * ef / gd)) ** 2 * np.array([1.0, 0.5, 0.5])
    if kind == "all":
        return np.full(3, a)
    w = np.sort(w)
    return np.array([max(w[0], a * w[2]), w[1], w[2]]) + y


def model(kind, q, F, a, gd):
    return np.array([ch.H / t.g_theory(x, q[3], gd, F, rates(kind, q, a, gd))[0] + ch.resistance(q[2], x) for x in q[0]])


def fit(D, names, kind, F=None, a=None):
    """a: w (kind all) or the share along the axis; None: free"""
    free = [v is None for v in (F, a)]

    def un(x):
        x = list(x)
        FF = x.pop(0) if free[0] else F
        aa = np.exp(x.pop(0)) if free[1] else a
        return FF, aa, dict(zip(names, np.exp(x)))

    def res(x):
        FF, aa, gd = un(x)
        return np.concatenate([np.log(model(kind, D[k], FF, aa, gd[k]) / D[k][1]) for k in names])
    x0 = ([-0.4] if free[0] else []) + ([np.log(0.05)] if free[1] else []) + [np.log(1.35 * ch.H / D[k][1].min()) for k in names]
    lo = ([-0.74] if free[0] else []) + ([np.log(1e-4)] if free[1] else []) + [-3.0] * len(names)
    hi = ([0.29] if free[0] else []) + ([np.log(3.0)] if free[1] else []) + [3.4] * len(names)
    f = least_squares(res, x0, bounds=(lo, hi), diff_step=1e-3)
    FF, aa, gd = un(f.x)
    o = {"F": r3(FF), "a": r3(aa), "rms (%)": r3(100 * np.sqrt(np.mean(f.fun ** 2))), "readings": int(f.fun.size)}
    if free[1]:
        c = np.linalg.pinv(f.jac.T @ f.jac) * np.sum(f.fun ** 2) / max(f.fun.size - len(f.x), 1)
        i = 1 if free[0] else 0
        o["a, one sigma"] = [r3(np.exp(f.x[i] - np.sqrt(c[i, i]))), r3(np.exp(f.x[i] + np.sqrt(c[i, i])))]
    o["rms of each gas (%)"], j = {}, 0
    for k in names:
        m = len(D[k][0])
        o["rms of each gas (%)"][k] = r3(100 * np.sqrt(np.mean(f.fun[j:j + m] ** 2)))
        j += m
    if "P2" in names:
        r = model(kind, D["P2"], FF, aa, gd["P2"]) - ch.resistance(D["P2"][2], D["P2"][0])
        g = ch.H / r
        o["P2, g(4.4 K) - g(16 K), calculated"] = r3(g[np.argmin(abs(D["P2"][0] - 4.4))] - g[np.argmin(abs(D["P2"][0] - 16))])
    return o


def main():
    D = readings()
    six = list(rm.MET)
    out, nine = {}, list(D)
    for lab, names in (("six", six), ("nine", nine)):
        for kind, a in (("axis", 0.0), ("axis", None), ("all", None)):
            k = "%s, %s" % (lab, "calculated rates" if a == 0.0 else "axis free" if kind == "axis" else "all directions")
            out[k] = fit(D, names, kind, a=a)
            print(k, json.dumps(out[k]), flush=True)
    for kind, a in (("axis", 0.0), ("all", out["six, all directions"]["a"])):
        F = out["six, calculated rates" if kind == "axis" else "six, all directions"]["F"]
        def own(k):                                                                  # only the g_D of the gas is free
            m = lambda v: np.log(model(kind, D[k], F, a, v) / D[k][1])  # noqa: B023,E731
            return min((100 * np.sqrt(np.mean(m(v) ** 2)), v) for v in np.linspace(1.2, 5.0, 191))  # noqa: B023
        lab = "calculated rates" if kind == "axis" else "all directions"
        out["Y1, Y2 and L with F and rates of the six gases, %s: misfit (%%), g_D" % lab] = {k: [r3(v) for v in own(k)] for k in nine if k not in six}
    out["scatter of the readings of Y1, Y2 and L by themselves: misfit of a level g without heat (%)"] = {}
    for k in nine:
        if k not in six:
            r, h = D[k][1], ch.resistance(D[k][2], D[k][0])
            g = np.linspace(0.8, 4, 1601)
            out["scatter of the readings of Y1, Y2 and L by themselves: misfit of a level g without heat (%)"][k] = r3(min(100 * np.sqrt(np.mean(np.log((ch.H / v + h) / r) ** 2)) for v in g))
    json.dump(out, open(os.path.join(R, "spin_all_ways.json"), "w"), indent=1)
    return out


if __name__ == "__main__":
    print(json.dumps(main(), indent=1)[-700:])
