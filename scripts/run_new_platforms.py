"""Two more Mg-capped gases, read after all rules were fixed, as an outside test (X. Zhang et al., ISPSD 2026, data/gan_platforms_zhangxm2026.json).
Q1: plain stack, Mg-doped GaN on AlGaN. Q2: 5 nm undoped GaN between cap and barrier and 2 nm AlN right below the holes, like X3.
heat: R(T) from 100 K up to where the Hall density starts to rise (225 K), ONE number per gas, by (1) heat part of the clean gases without a loss, (2) with k = 0.88, (3) the rule of the seven GaN/AlN gases. Hall density at 100 K, or the lowest one (225 to 250 K), or the calculated one.
density: what the density model gives for both stacks with 0 to as much Mg in the barrier as in the cap.
second: is the second heat part (in proportion to the cold resistance) tied to AlN at the holes or to many holes. All gases with readings from 60 to 226 K.
turning: does it also explain why Wa turns at a lower temperature than the clean heat part says.
usage: python3 scripts/run_new_platforms.py [heat density second turning] -> results/new_platforms.json"""
import json
import os
import sys

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "src"))
import run_clean_heat as ch  # noqa: E402
OUT = os.path.join(HERE, "..", "results", "new_platforms.json")
r3 = ch.r3
D = ch.js("gan_platforms_zhangxm2026.json")
NAME = {"Q1": "conventional", "Q2": "proposed"}


def rule():
    d, t, A, B = ch.dense(), (60, 100, 150, 200, 260, 300), [0.0], [0.0]
    for T in t:
        b, a = np.polyfit(*np.array(d["%d K" % T]["points"]).T, 1)
        A.append(a)
        B.append(b)
    return PchipInterpolator((10,) + t, A), PchipInterpolator((10,) + t, B)


def heat():
    A, B = rule()
    o = {}
    for q, n in NAME.items():
        w = D[n + " data"]
        R, pH = np.array(w["T, R_sh (kOhm)"]), np.array(w["T, density (1e13 cm^-2)"])
        for hi in (225, 300):
            T, r = R[R[:, 0] <= hi + 2].T
            r = r * 1e3
            for lab, p in (("Hall density at 100 K", pH[0, 1] * 1e13), ("lowest Hall density", pH[:, 1].min() * 1e13), ("half of the first", pH[0, 1] * 5e12)):
                M = {"clean heat, no loss": lambda x: np.exp(x[0]) + ch.resistance(p, T), "clean heat, k = 0.88": lambda x: ch.H / (ch.H / np.exp(x[0]) + 0.88 / np.pi * np.log(T / 100)) + ch.resistance(p, T),  # noqa: B023
                     "rule of the GaN/AlN gases": lambda x: np.exp(x[0]) * (1 + B(T)) + A(T) * 5e13 / p,  # noqa: B023
                     "clean heat, own k": lambda x: ch.H / (ch.H / np.exp(x[0]) + x[1] / np.pi * np.log(T / 100)) + ch.resistance(p, T),  # noqa: B023
                     "rule of the GaN/AlN gases and own k": lambda x: ch.H / (ch.H / np.exp(x[0]) + x[1] / np.pi * np.log(T / 100)) * (1 + B(T)) + A(T) * 5e13 / p}  # noqa: B023
                e = {}
                for m, f in M.items():
                    s = least_squares(lambda x: np.log(f(x) / r), [np.log(0.7 * r[0]), 0.5][:1 + ("own" in m)])  # noqa: B023
                    e[m] = {"rms (%)": r3(100 * np.sqrt(np.mean(s.fun ** 2))), "R0 (kohm)": r3(np.exp(s.x[0]) / 1e3), "misfit at both ends (%)": [r3(100 * s.fun[0]), r3(100 * s.fun[-1])], **({"k": r3(s.x[1])} if len(s.x) > 1 else {})}
                o["%s, 100 to %d K, %s" % (q, hi, lab)] = e
    return o


def density():
    from holegas import build
    o = {}
    for q, a in (("Q1", dict(t_uid=0.0)), ("Q2", dict(t_uid=5.0, x_interlayer=1.0, t_interlayer=2.0))):
        for nb in (0.0, 5e18, 1e19, 3e19):
            s = build.stack(0.2, 15.0, 70.0, 3e19, Na_bar=nb, T=150.0, t_pp=10.0, Na_pp=1e20, **a)
            r = s.solve(tol=3e-5, max_outer=300, hook=build.field_lowered_levels(s) if nb else None)
            o["%s, %.0e Mg in the barrier" % (q, nb)] = v = r3(build.sheets(s, r)["p2DHG"] / 1e13)
            print(q, nb, v, flush=True)
    for q, nb in (("Wa", 0.0), ("Wa", 1e19), ("Wa", 4e19)):                      # 95 nm cap with 4e19, 14.5 nm Al0.23GaN, 1 nm AlN below; Hall 1.5e13
        s = build.stack(0.23, 14.5, 95.0, 4e19, Na_bar=nb, T=150.0, x_interlayer=1.0, t_interlayer=1.0, interlayer_below=True)
        r = s.solve(tol=3e-5, max_outer=300, hook=build.field_lowered_levels(s) if nb else None)
        o["%s, %.0e Mg in the barrier" % (q, nb)] = v = r3(build.sheets(s, r)["p2DHG"] / 1e13)
        print(q, nb, v, flush=True)
    return o


AT_ALN = ("X2", "X3", "X4", "X5", "Q2", "G1", "G2", "G3", "Ch", "CA", "CB", "CC")                     # holes against AlN
LO, HI = 60, 226


def all_gases():
    """name: (T, R), density (Hall, cold)"""
    import run_heat_law as hl
    C, G = ch.curves(), hl.gases()
    for n in ("P3, printed resistance", "E"):
        C.pop(n)
    C["E"] = C.pop("E, warm")
    C["X2"], C["X3"] = (C["X2"][0], ch.HALL["X2"]), (C["X3"][0], ch.HALL["X3"])
    for q, n in NAME.items():
        w = D[n + " data"]
        C[q] = (np.array(w["T, R_sh (kOhm)"]) * [1, 1e3], w["T, density (1e13 cm^-2)"][0][1] * 1e13)
    for n in ch.NAMES:
        C["Yu " + n] = (np.c_[ch.TY, np.array(ch._y[n]["R_ohm"], float)], ch._y[n]["p"][0] * 1e13)
    for k in ("Ch", "G1", "G2", "G3"):
        C[k] = (np.array(G[k][0], float), G[k][1])
    c = ch.js("gan_heat_curves.json")["Chaudhuri 2021"]
    for k in "ABC":
        C["C" + k] = (np.array(c[k]["T, R"], float), 5e13)
    o = {}
    for n, (a, p) in C.items():
        m = (a[:, 0] >= LO) & (a[:, 0] <= HI)
        if m.sum() >= 3:
            o[n] = (a[m, 0], a[m, 1], p if np.ndim(p) == 0 else p[m])
    return o


def share(T, R, p, B, k=0.88, heat=1.0, f=ch.rate, R0=None):
    """b in R = (h/e^2) / (g + k ln(T/100 K) / pi) (1 + b B(T)) + heat f(T) / (e p), b = 1: second part as in the GaN/AlN gases"""
    h = heat * f(T) / (ch.QE * p)
    s = least_squares(lambda x: np.log(np.maximum(ch.H / np.maximum(x[0] + k / np.pi * np.log(T / 100), 0.02) * (1 + x[1] * B(T)) + h, 1) / R), [1.2 * ch.H / R.min(), 0.1])
    return s.x[1], 100 * np.sqrt(np.mean(s.fun ** 2)), ch.H / s.x[0]


def second():
    """does the second heat part come with AlN at the holes or with many holes. One gas at a time, 60 to 226 K, two numbers (cold g and b).
    Error of b: 300 artificial variations, density 15 %, heat part 10 % and any of the three clean curves, loss k = 0.88 +- 0.34 (its scatter), readings 1 % slope"""
    _, B = rule()
    G, o, rng = all_gases(), {}, np.random.default_rng(1)
    for n, (T, R, p) in G.items():
        b, m, r0 = share(T, R, p, B)
        v = []
        for _ in range(300):
            i = rng.integers(3)
            x = share(T, R * (1 + 0.01 * rng.normal() * np.linspace(-1, 1, len(T))), p * np.exp(0.15 * rng.normal()), B, 0.88 + 0.34 * rng.normal(), np.exp(0.1 * rng.normal()), lambda t: ch.rate(t, i))  # noqa: B023
            v.append(x[0])
        q = np.percentile(v, [16, 84])
        o[n] = {"p (1e13)": r3(np.mean(p) / 1e13), "at AlN": n in AT_ALN, "readings": len(T), "cold resistance (kohm)": r3(r0 / 1e3), "b": r3(b), "error": r3((q[1] - q[0]) / 2), "misfit (%)": r3(m), "b without a loss": r3(share(T, R, p, B, 0.0)[0]), "b with half the density": r3(share(T, R, p / 2, B)[0])}
        print(n, o[n], flush=True)
    s = {}
    for lab, f in {"at AlN, fewer than 1.45e13": lambda n, d: d["at AlN"] and d["p (1e13)"] <= 1.46, "at AlN, more": lambda n, d: d["at AlN"] and d["p (1e13)"] > 1.46,
                   "not at AlN, fewer": lambda n, d: not d["at AlN"] and d["p (1e13)"] <= 1.46, "not at AlN, more": lambda n, d: not d["at AlN"] and d["p (1e13)"] > 1.46}.items():
        v = [(d["b"], d["error"]) for n, d in o.items() if f(n, d) and d["error"] < 1]
        if v:
            v = np.array(v)
            w = 1 / (v[:, 1] ** 2 + 0.2 ** 2)
            s[lab] = {"gases with an error below 1": len(v), "weighted mean of b": r3((w * v[:, 0]).sum() / w.sum()), "error": r3(w.sum() ** -0.5), "smallest, largest": [r3(v[:, 0].min()), r3(v[:, 0].max())]}
    v = np.array([(d["b"], (d["error"] ** 2 + 0.2 ** 2) ** 0.5, d["p (1e13)"] > 1.46, d["at AlN"]) for n, d in o.items() if d["error"] < 1])
    s["sum of squared errors, %d gases" % len(v)] = {"b = 1 above 1.46e13, 0 below": r3((((v[:, 0] - v[:, 2]) / v[:, 1]) ** 2).sum()), "b = 1 at AlN, 0 elsewhere": r3((((v[:, 0] - v[:, 3]) / v[:, 1]) ** 2).sum()), "b = 0": r3(((v[:, 0] / v[:, 1]) ** 2).sum()), "b = 1": r3((((v[:, 0] - 1) / v[:, 1]) ** 2).sum())}
    return {"gases": o, "groups": s}


def turning():
    """temperature of the lowest resistance of the dense gas Wa (measured 85 to 100 K), without and with the second part, from its largest g and density; also what Q1, Q2 should do below 100 K"""
    from scipy.optimize import brentq
    _, B = rule()
    T, o = np.arange(12, 281, 1.0), {}
    for n, g, p in (("Wa", 0.65, 1.5e13), ("Q1", None, 1.96e13), ("Q2", None, 4.1e13), ("X4", None, 2.12e13), ("X3", None, 4.3e13)):
        for k in (0.6, 0.88, 1.2):
            for b in (0.0, 0.75, 1.0):
                R = lambda x: ch.H / np.maximum(x + k / np.pi * np.log(T / 100), 0.02) * (1 + b * B(T)) + ch.resistance(p, T)  # noqa: B023
                if g is None:
                    t, r, q = all_gases()[n]
                    f = least_squares(lambda x: np.log(np.interp(t, T, R(x[0])) / r), [1.2 * ch.H / r.min()]).x[0]  # noqa: B023
                else:
                    f = brentq(lambda x: ch.H / R(x).min() - g, 0.3, 6)  # noqa: B023
                y = R(f)
                w = T[y < 1.015 * y.min()]
                o["%s, k = %.2g, b = %.2g" % (n, k, b)] = {"lowest resistance at (K)": float(T[y.argmin()]), "within 1.5 % (K)": [float(w[0]), float(w[-1])], "g there": r3(ch.H / y.min())}
    # the eight turning points of run_clean_heat.py (turntest) again, Wa (more than 1.45e13 holes) with the second part
    from itertools import permutations
    d, N = json.load(open(os.path.join(HERE, "..", "results", "spacer_series.json")))["data"]["lowest resistance"], ("C", "B", "Wa", "X1", "D", "P2", "P4", "E")
    y = np.log([np.mean(d[n]["within 1.5 %"]) for n in N])
    for k in (0.757, 0.88):
        c = np.array([ch.turning_point(d[n]["g"], ch.PD[n], 1.0, k)[0] for n in N], float)
        R = lambda x: ch.H / np.maximum(x + k / np.pi * np.log(T / 100), 0.02) * (1 + B(T)) + ch.resistance(1.5e13, T)  # noqa: B023
        c[2] = T[R(brentq(lambda x: ch.H / R(x).min() - d["Wa"]["g"], 0.3, 6)).argmin()]  # noqa: B023
        c = np.log(c)
        o["eight turning points, k = %g" % k] = {"over measured": dict(zip(N, [r3(v) for v in np.exp(c - y)])), "typical factor": r3(np.exp(np.sqrt(np.mean((c - y) ** 2)))), "within 25 %": int(np.sum(np.abs(np.exp(c - y) - 1) <= 0.25)),
                                                  "chance": r3(np.mean([np.sum((c - y[list(q)]) ** 2) <= np.sum((c - y) ** 2) + 1e-9 for q in permutations(range(8))]))}
    # all readings of Wa with one loss 0.83 and the second part
    t, r = ch.curves()["Wa"][0].T
    m = (t >= 20) & (t <= 216)
    for b, k in ((0.0, 0.83), (1.0, 0.83), (1.0, None)):
        f = lambda x: np.log((ch.H / np.maximum(x[0] + (k or x[-1]) / np.pi * np.log(t[m] / 100), 0.02) * (1 + b * B(t[m])) + ch.resistance(1.5e13, t[m])) / r[m])  # noqa: B023
        s = least_squares(f, [0.8] if k else [0.8, 0.8])
        o["Wa, 20 to 216 K, b = %g, k = %s" % (b, k or "free")] = {"rms (%)": r3(100 * np.sqrt(np.mean(s.fun ** 2))), "fitted": [r3(v) for v in s.x]}
    return o


if __name__ == "__main__":
    out = json.load(open(OUT)) if os.path.exists(OUT) else {}
    for part in sys.argv[1:] or ("heat", "density", "second", "turning"):
        out[part] = {"heat": heat, "density": density, "second": second, "turning": turning}[part]()
        json.dump(out, open(OUT, "w"), indent=1)
