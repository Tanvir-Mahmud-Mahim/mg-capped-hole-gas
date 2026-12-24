"""What the published strength of the lattice vibrations (phonons.py) changes.

1. strength: the six gases above g = 1 fitted with 0 to 4 times the published strength, spin-orbit strength inside the calculated range (at most 0.26 meV nm). Is the published strength preferred by the data?
2. own F: each gas with its own F, alpha held at 0.26 meV nm.
3. edge: the energy edge of B and C with the phonon resistance added (g_D matched at 100 K, fitted from 100 to 30 K, as run_mobility_edge.py).
4. minimum: g at which the resistance of a gas like E is lowest at T, from the theory with the fitted F, against the temperatures of the lowest resistance (spacer_series.json).
usage: python3 scripts/run_phonons.py -> results/phonons.json (about 20 min)"""
import json
import os
import sys
from multiprocessing import Pool

import numpy as np
from scipy.optimize import brentq, minimize_scalar

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import phonons  # noqa: E402
import run_full_interaction as fi  # noqa: E402
import run_microscopic as rm  # noqa: E402
import run_scaling_theory as st  # noqa: E402

OUT = os.path.join(HERE, "..", "results", "phonons.json")
r3 = fi.r3
CUR = st.curves((10.0, 70.0), 56.0)
RT = json.load(open(os.path.join(HERE, "..", "data", "zhang2026_fig3b_RT_digitized.json")))


def change(n, gd, F, a):
    T = np.sort(CUR[n][:, 0])
    R = fi.model_R(n, [T[0], T[-1]], gd, F, a)
    return round(100 * (R[1] / R[0] - 1))


def strength(s):
    phonons.STRENGTH = s
    best = None
    for a in (None, 0.26):
        o, (F, al, _, gd) = fi.fit(CUR, fi.MET, alpha=a)
        if al <= 0.2601 and (best is None or o["rms_lnR"] < best["rms"]):
            best = {"F": o["F"], "alpha": r3(al), "rms": o["rms_lnR"], "g_D": o["g_D"], "change on cooling (%)": {n: change(n, gd[n], F, al) for n in fi.MET}}
    phonons.STRENGTH = 1.0                                            # the worker is used again
    return "%g" % s, best


def own(n):
    o, (F, _, _, gd) = fi.fit({n: CUR[n]}, [n], alpha=0.26)
    return n, {"F": o["F"], "rms": o["rms_lnR"], "g_D": r3(gd[n])}


def edge(n, strength_):
    """(kl)_c with g_D matched at 100 K; holes below the edge do not move; phonon resistance added"""
    phonons.STRENGTH = strength_
    c = np.array(RT[n])
    ef, p = rm.EF[n], rm.PDEN[n]
    kB = rm.KB
    ph = lambda T: phonons.resistance(p, T)  # noqa: E731

    def g(T, gd, klc):
        kT = kB * T
        mu = kT * np.log(np.expm1(ef / kT))
        E = np.linspace(1e-4, ef + 40 * kT, 6000)
        x = np.clip((E - mu) / kT, -300, 300)
        w = np.exp(x) / (kT * (1 + np.exp(x)) ** 2)
        return gd / ef * np.trapezoid(np.where(gd * E / ef >= klc, E, 0) * w, E)
    R100 = float(np.interp(100, c[:, 0], c[:, 1]))
    g100 = fi.H_E2 / (R100 - ph(100.0))
    sel = (c[:, 0] >= 30) & (c[:, 0] <= 100)

    def model(klc):
        gd = brentq(lambda v: g(100.0, v, klc) - g100, 0.2, 20)
        return gd, lambda T: fi.H_E2 / g(T, gd, klc) + ph(T)

    def cost(klc):
        _, R = model(klc)
        return np.mean([np.log(R(T) / r) ** 2 for T, r in c[sel]])
    k = min((minimize_scalar(cost, bounds=b, method="bounded") for b in ((0.3, 1.2), (1.0, 2.6))), key=lambda v: v.fun)
    gd, R = model(k.x)
    r20 = float(np.interp(20, c[:, 0], c[:, 1]))
    phonons.STRENGTH = 1.0
    return {"klc": r3(k.x), "g_D": r3(gd), "rms": r3(np.sqrt(k.fun)), "R(20 K) over measured": r3(R(20.0) / r20), "phonon share at 100 K": r3(strength_ * ph(100.0) / R100)}


def minimum(T, F, a):
    """g at which dR/dT = 0 at T for the density of E"""
    R = lambda gd, t: fi.model_R("E", [t], gd, F, a)[0]  # noqa: E731
    d = lambda gd: R(gd, 1.03 * T) - R(gd, 0.97 * T)  # noqa: E731
    gs = np.geomspace(1.2, 6, 25)
    v = [d(x) for x in gs]
    r = [brentq(d, gs[i], gs[i + 1]) for i in range(24) if v[i] * v[i + 1] < 0]
    return T, [r3(fi.H_E2 / R(x, T)) for x in r]


if __name__ == "__main__":
    out = {}
    with Pool(2) as pool:
        out["strength"] = dict(pool.map(strength, (0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0), chunksize=1))
        out["own F"] = dict(pool.map(own, fi.MET, chunksize=1))
        b = out["strength"]["1"]
        out["edge"] = {n: {"without phonons": edge(n, 0.0), "with": edge(n, 1.0)} for n in "BC"}
        out["minimum, density of E"] = {"%g" % T: v for T, v in pool.starmap(minimum, [(T, b["F"], b["alpha"]) for T in (15.0, 20.0, 30.0, 40.0, 50.0, 60.0)])}
    json.dump(out, open(OUT, "w"), indent=1)
    print(json.dumps(out, indent=0))
