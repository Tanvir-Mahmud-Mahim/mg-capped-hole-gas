"""Is the loss of conductance in the cold only the ordinary warming of the holes, and is it a logarithm?

rates: the loss is read from 16 to 130 K, but the holes of P1 to P4 fill energies of only 8 to 11 meV (92 to 124 K). A warm gas holds slow and fast holes. If fast holes are scattered less, the gas conducts better when warm, without any quantum effect.
   Scattering rate of the neutral Mg against the speed of the hole, from the exact phase shifts of run_neutral_2d.py in the hole profiles of P3, D (AlN below) and E.
warm: Drude conductance of P1 to P4, D and E, averaged over the energies of the holes at temperature T and fixed density. Rates in the shares of results/budget_xc.json (middle of the ranges): neutral Mg as above,
   alloy and what is not explained the same at every energy (small centres), charges as 1/energy. This is the most they can do: a gas also hides charges less well when warm, which works the other way and is left out.
   Then the fit of run_clean_heat.py cold (a = 1, one k) again with this warming taken into account, and the change of g from 16 to 130 K that warming gives next to the loss.
shapes: the same fit with the loss as ln T, sqrt(T) and T, one number c for all, g = g_1 + c f(T), f = ln(T/100), sqrt(T/10) - sqrt(10), (T - 100)/50. Then the turning points of eight gases from their largest g and density with each shape (as run_clean_heat.py turning and turntest).
usage: python3 scripts/run_warm_gas.py [rates warm shapes] -> results/warm_gas.json (rates about 15 min, the rest under 1 min)"""
import json
import os
import sys

import numpy as np
from scipy.optimize import brentq, least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "src")]
import run_clean_heat as ch  # noqa: E402

R = os.path.join(HERE, "..", "results")
OUT = os.path.join(R, "warm_gas.json")
r3, H, QE = ch.r3, ch.H, ch.QE
KEY = {"P1": "Patelli 860C", "P2": "Patelli 860C", "P3": "Patelli 860C", "P4": "Patelli 860C", "D": "Zheng D AlN below", "E": "Zheng E / Ng"}
MASS = 1.87
KS = (0.05, 0.12, 0.2, 0.3, 0.4, 0.5, 0.6, 0.75, 0.9, 1.1, 1.4, 1.8, 2.3)                       # wave numbers (1/nm)
load = lambda f: json.load(open(os.path.join(R, f)))  # noqa: E731


def rates():
    import run_neutral_2d as n2
    from holegas.prb.constants import HBAR, M0
    d, o = load("neutral_2d.json"), {"k (1/nm)": list(KS)}
    for key in sorted(set(KEY.values())):
        q = d[key]
        z, w, n0 = (np.array(q[k]) for k in ("z_nm", "psi2_per_nm", "neutral_Mg_per_nm3"))
        s = (n0 > 1e-6) & (z > (0.0 if "Patelli" in key else -3)) & (z < 5)
        z0, n = z[s][::4], n0[s][::4]
        for lab, a in n2.A_STAR.items():
            if "0.41" in lab and "Patelli" not in key:
                continue
            ha = HBAR ** 2 / (n2.M_H * M0 * (a * 1e-9) ** 2)
            v = [HBAR * k * 1e9 / (MASS * M0) * sum(b * 1e27 * 0.4e-9 * n2.sigma_centre(k * 1e9, MASS * M0, z, w, x, a, ha) for x, b in zip(z0, n)) for k in KS]
            o["%s, %s" % (key, lab)] = [r3(x) for x in v]
            print(key, lab, o["%s, %s" % (key, lab)], flush=True)
    return o


KB, HB, M = 1.380649e-23, 1.0545718e-34, MASS * 9.1093837e-31


def factor(p, T, rate):
    """Drude conductance at T over that at T = 0; rate(k in 1/nm) relative to the value at the Fermi level"""
    EF = np.pi * HB ** 2 * p * 1e4 / M
    kT = KB * T
    x = EF / kT
    mu = EF + kT * np.log1p(-np.exp(-x)) if x > 1e-3 else kT * np.log(x)
    E = np.linspace(1e-4, max(mu, 0) / kT + 25, 4000) * kT
    f = 1 / (4 * np.cosh(np.clip((E - mu) / (2 * kT), -300, 300)) ** 2) / kT
    k = np.sqrt(2 * M * E) / HB * 1e-9
    return float(np.trapezoid(E * f / rate(k, E / EF), E) / EF)


def warming(n, T, old):
    """factor for gas n, both ends of its charged share"""
    b, p = load("budget_xc.json")["D, AlN below" if n == "D" else n], ch.PD[n]
    m = lambda k: float(np.mean(b[k]))  # noqa: E731
    gd = m("g_Drude")
    sn, sc = min(gd / m("g_neutral"), 0.9), gd / m("g_charged")
    sr = max(1 - sn - sc, 0.0)
    kf = np.sqrt(2 * np.pi * p * 1e4) * 1e-9
    out = []
    for lab in [q for q in old if q.startswith(KEY[n])]:
        v = np.array(old[lab])
        nt = lambda k: np.interp(k, KS, v) / np.interp(kf, KS, v)  # noqa: E731
        out.append([factor(p, t, lambda k, e: (sn * nt(k) + sr + sc / np.maximum(e, 1e-3)) / (sn + sr + sc)) for t in np.atleast_1d(T)])
    return np.array(out), [r3(sn), r3(sc), r3(sr)]


def warm():
    old = json.load(open(OUT))["rates"]
    C, o = ch.curves(), {}
    D = {n: C[n][0][(C[n][0][:, 0] >= 16) & (C[n][0][:, 0] <= 130)] for n in ch.SIX}
    F = {}
    for n in ch.SIX:
        T = np.array([16, 30, 60, 100, 130.0])
        w, s = warming(n, T, old)
        gd = float(np.mean(load("budget_xc.json")["D, AlN below" if n == "D" else n]["g_Drude"]))
        o[n] = {"Fermi temperature (K)": r3(np.pi * HB ** 2 * ch.PD[n] * 1e4 / M / KB), "shares: neutral Mg, charges, the same at every energy": s, "conductance at 16, 30, 60, 100, 130 K over that at 0 K": [[r3(x) for x in v] for v in w],
                "change of g from 16 to 130 K by warming": [r3(gd * (v[-1] - v[0])) for v in w], "by the loss, k = 0.82": r3(0.82 / np.pi * np.log(130 / 16))}
        F[n] = warming(n, D[n][:, 0], old)[0].mean(0) / warming(n, 100.0, old)[0].mean(0)

    def res(q):
        return np.concatenate([np.log((H / (q[1 + i] * F[n] + q[0] / np.pi * np.log(D[n][:, 0] / 100)) + ch.rate(D[n][:, 0]) / (QE * C[n][1])) / D[n][:, 1]) / np.sqrt(len(D[n])) for i, n in enumerate(ch.SIX)])
    s = least_squares(res, [0.8] + [1.1 * H / np.median(D[n][:, 1]) for n in ch.SIX])
    c = np.linalg.pinv(s.jac.T @ s.jac) * 2 * s.cost / (len(s.fun) - len(s.x))
    o["loss k with the warming taken into account, rms (%)"] = [r3(s.x[0]), r3(np.sqrt(c[0, 0])), r3(100 * np.sqrt(2 * s.cost / 6))]
    # only the cold half of the readings, below half the Fermi temperature
    o["loss k below 0.5 of the Fermi temperature, no warming"] = cold_only(C)
    return o


def cold_only(C):
    D = {}
    for n in ch.SIX:
        a = C[n][0]
        D[n] = a[(a[:, 0] >= 16) & (a[:, 0] <= 0.5 * np.pi * HB ** 2 * ch.PD[n] * 1e4 / M / KB)]

    def res(q):
        return np.concatenate([np.log((H / (q[1 + i] + q[0] / np.pi * np.log(D[n][:, 0] / 100)) + ch.rate(D[n][:, 0]) / (QE * C[n][1])) / D[n][:, 1]) / np.sqrt(len(D[n])) for i, n in enumerate(ch.SIX)])
    s = least_squares(res, [0.8] + [1.1 * H / np.median(D[n][:, 1]) for n in ch.SIX])
    c = np.linalg.pinv(s.jac.T @ s.jac) * 2 * s.cost / (len(s.fun) - len(s.x))
    return {"k": [r3(s.x[0]), r3(np.sqrt(c[0, 0]))], "rms (%)": r3(100 * np.sqrt(2 * s.cost / 6)), "readings": {n: len(v) for n, v in D.items()}}


SHAPE = {"ln T": lambda T: np.log(T / 100), "sqrt T": lambda T: np.sqrt(T / 10) - np.sqrt(10), "T": lambda T: (T - 100) / 50}


def shapes():
    C, o = ch.curves(), {}
    low = load("spacer_series.json")["data"]["lowest resistance"]
    N = ("C", "B", "Wa", "X1", "D", "P2", "P4", "E")
    y = np.array([np.mean(low[n]["within 1.5 %"]) for n in N])
    T = np.arange(3, 281, 0.5)
    heat = np.where(T < 30, ch.rate(30.0) * (T / 30) ** 1.7, ch.rate(T))

    def fit(names, lo, hi, f, a=1.0):
        D, j = {n: C[n][0][(C[n][0][:, 0] >= lo) & (C[n][0][:, 0] <= hi)] for n in names}, int(a is None)

        def res(q):
            return np.concatenate([np.log((H / np.maximum(q[j + 1 + i] + q[j] * f(D[n][:, 0]), 0.02) + (q[0] if j else a) * ch.rate(D[n][:, 0]) / (QE * C[n][1])) / D[n][:, 1]) / np.sqrt(len(D[n])) for i, n in enumerate(names)])
        s = least_squares(res, [1.0] * j + [0.25] + [1.1 * H / np.median(D[n][:, 1]) for n in names])
        return s.x[j], r3(100 * np.sqrt(2 * s.cost / len(names)))

    def turn(g, p, c, f):
        def Rs(x):
            v = x + c * f(T)
            return np.where(v > 0.03, H / np.maximum(v, 0.03), 1e9) + heat / (QE * p)
        return float(T[Rs(brentq(lambda x: H / Rs(x).min() - g, -5, 60)).argmin()])
    for lab, f in SHAPE.items():
        q = {"rms (%), six gases, 16 to 130, 16 to 60, 40 to 130 K": [fit(ch.SIX, *w, f)[1] for w in ((16, 130), (16, 60), (40, 130))], "the same with the size of the heat part free": [fit(ch.SIX, *w, f, None)[1] for w in ((16, 130), (16, 60), (40, 130))]}
        for who, names in (("six gases", ch.SIX), ("P1 and P3 alone", ("P1", "P3"))):
            c = fit(names, 16, 130, f)[0]
            t = np.array([turn(low[n]["g"], ch.PD[n], c, f) for n in N]) / y
            q["loss from " + who] = {"c": r3(c), "turning points over measured": dict(zip(N, [r3(v) for v in t])), "typical factor": r3(np.exp(np.sqrt(np.mean(np.log(t) ** 2)))), "within 25 %": int(np.sum(abs(t - 1) <= 0.25)), "P1 and P3 turn at (K)": [r3(turn(low[n]["g"], ch.PD[n], c, f)) for n in ("P1", "P3")]}
        q["each of ten gases alone, heat part free, c"] = {n: r3(fit((n,), 16, 216, f, None)[0]) for n in ("P1", "P2", "P3", "P4", "D", "E", "X1", "Wa", "B", "C")}
        o[lab] = q
    return o


if __name__ == "__main__":
    out = json.load(open(OUT)) if os.path.exists(OUT) else {}
    for part in sys.argv[1:] or ("rates", "warm", "shapes"):
        out[part] = {"rates": rates, "warm": warm, "shapes": shapes}[part]()
        json.dump(out, open(OUT, "w"), indent=1)
        print(part, json.dumps(out[part])[:5000], flush=True)
