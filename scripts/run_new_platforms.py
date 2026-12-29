"""Two more Mg-capped gases, read after all rules were fixed, as an outside test (X. Zhang et al., ISPSD 2026, data/gan_platforms_zhangxm2026.json).
Q1: plain stack, Mg-doped GaN on AlGaN. Q2: 5 nm undoped GaN between cap and barrier and 2 nm AlN right below the holes, like X3.
heat: R(T) from 100 K up to where the Hall density starts to rise (225 K), ONE number per gas, by (1) heat part of the clean gases without a loss, (2) with k = 0.88, (3) the rule of the seven GaN/AlN gases. Hall density at 100 K, or the lowest one (225 to 250 K), or the calculated one.
density: what the density model gives for both stacks with 0 to as much Mg in the barrier as in the cap.
second: is the second heat part (in proportion to the cold resistance) tied to AlN at the holes or to many holes. All gases with readings from 60 to 226 K.
turning: does it also explain why Wa turns at a lower temperature than the clean heat part says.
strength: the simpler rule with one factor at all temperatures, and the strength of the heat part in 28 gases.
two_kinds: could two kinds of holes sharing the current give this rule. no_mg: does a poor gas without Mg lose conductance in the cold. light: checks of what the one factor can mean (PdCoO2, terahertz light, piezoelectric vibrations, part of the area). real_holes: the same with measured heavy and light holes, and an outside check of the law.
usage: python3 scripts/run_new_platforms.py [heat density second turning strength two_kinds no_mg light real_holes] -> results/new_platforms.json"""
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


def factor():
    """the simpler form of the rule, dR = A(T) (1 + R0 / R*) with one R* (ohm): A(T) in ohm at 5e13 holes, and R*"""
    d, t = ch.dense(), (60, 100, 150, 200, 260, 300)
    q = np.array([(x, y, i) for i, T in enumerate(t) for x, y in d["%d K" % T]["points"]])
    i, s = q[:, 2].astype(int), None
    s = least_squares(lambda v: v[:6][i] + np.log(1 + q[:, 0] / 1e3 * np.exp(v[6])) - np.log(q[:, 1] / 1e3), np.r_[np.log([0.6 * q[i == j, 1].mean() / 1e3 for j in range(6)]), -1.3])
    return PchipInterpolator((10,) + t, np.r_[0, np.exp(s.x[:6]) * 1e3]), 1e3 * np.exp(-s.x[6])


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
    # the eight turning points of run_clean_heat.py (turntest) again, Wa (more than 1.45e13 holes, strongly disordered) with the rule of factor()
    P, Rs = factor()
    from itertools import permutations
    d, N = json.load(open(os.path.join(HERE, "..", "results", "spacer_series.json")))["data"]["lowest resistance"], ("C", "B", "Wa", "X1", "D", "P2", "P4", "E")
    y = np.log([np.mean(d[n]["within 1.5 %"]) for n in N])
    for k in (0.757, 0.88):
        c = np.array([ch.turning_point(d[n]["g"], ch.PD[n], 1.0, k)[0] for n in N], float)
        R = lambda x: ch.H / np.maximum(x + k / np.pi * np.log(T / 100), 0.02) * (1 + P(T) / Rs) + P(T) * 5e13 / 1.5e13  # noqa: B023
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


def strength():
    """a simpler form of the rule. dR = A(T) (1 + R0 / R*) with ONE number R* for all temperatures, against six slopes B(T), and against defects that scatter more in proportion to T or T^2.
    With the density, R0 / R* = mu* / mu0 (mu0 mobility of the cold gas, mu* = 1 / (e 5e13 R*)): heat acts as in a clean gas times f0 (1 + mu* / mu0).
    Then the strength f of the heat part of every gas alone (60 to 226 K, loss k = 0.88 +- 0.34, errors as in second), against 1 / mu0, and the five dense Mg-capped gases with the rule and one number each."""
    d, X, Y, I, o = ch.dense(), [], [], [], {}
    order, t = list(d["cold resistance (ohm)"]), (60, 100, 150, 200, 260, 300)
    N = []
    for i, T in enumerate(t):
        here = [n for n in order if not ((T >= 260 and n == "G2") or (T >= 300 and n == "G3"))]
        for n, (x, y) in zip(here, d["%d K" % T]["points"]):
            X.append(x / 1e3), Y.append(y / 1e3), I.append(i), N.append(n)
    X, Y, I, N, tt = np.array(X), np.array(Y), np.array(I), np.array(N), np.array(t) / 100.0
    M = {"one factor at all T": (lambda q: np.exp(q[:6])[I] * (1 + X * np.exp(q[6])), [-1.3]), "six slopes": (lambda q: np.exp(q[:6])[I] + X * np.exp(q[6:])[I], [-3, -1.8, -1.1, -0.6, -0.2, 0.0]),
         "defects, as T": (lambda q: np.exp(q[:6])[I] + X * np.exp(q[6]) * tt[I], [-1.2]), "defects, as T^2": (lambda q: np.exp(q[:6])[I] + X * np.exp(q[6]) * tt[I] ** 2, [-2.0]), "no effect of disorder": (lambda q: np.exp(q[:6])[I], [])}
    A0 = [np.log(0.6 * Y[I == i].mean()) for i in range(6)]

    def fit(m, w):
        f, q0 = M[m]
        return least_squares(lambda q: np.log(f(q) / Y)[w], A0 + q0)
    a = np.ones(len(Y), bool)
    for m in M:
        s = fit(m, a)
        o["GaN/AlN, " + m] = {"numbers": len(s.x), "readings": len(Y), "rms (%)": r3(100 * np.sqrt(np.mean(s.fun ** 2)))}
    s = fit("one factor at all T", a)
    A, Rs = np.exp(s.x[:6]), np.exp(-s.x[6])
    left = {n: r3(np.exp(-fit("one factor at all T", N != n).x[6])) for n in order}
    o["R* (kohm)"], o["R*, one gas left out"], o["mu* (cm2/Vs)"] = r3(Rs), left, r3(1 / (ch.QE * 5e13 * Rs * 1e3))
    o["A (kohm) at 60, 100, 150, 200, 260, 300 K, over the clean heat part of the low density gases"] = [[r3(v) for v in A], [r3(v * 1e3 / ch.resistance(5e13, min(T, 290))) for v, T in zip(A, t)]]
    P = PchipInterpolator((10,) + t, np.r_[0, A * 1e3])
    G = all_gases()
    for n in ("X2", "X3", "X4", "X5", "Q1", "Q2", "X1"):
        T, R, p = G[n]
        q = least_squares(lambda x: np.log((np.exp(x[0]) + P(T) * 5e13 / p * (1 + np.exp(x[0]) * p / 5e13 / Rs / 1e3)) / R), [np.log(0.7 * R[0])])  # noqa: B023
        o["%s, one number, rms (%%)" % n] = r3(100 * np.sqrt(np.mean(q.fun ** 2)))
    # the turn of the dense gas Wa (measured 85 to 100 K) with this rule and the loss, from its largest g and number of holes
    from scipy.optimize import brentq
    t2 = np.arange(12, 281, 1.0)
    for k in (0.6, 0.88, 1.2):
        R = lambda x: ch.H / np.maximum(x + k / np.pi * np.log(t2 / 100), 0.02) * (1 + P(t2) / Rs / 1e3) + P(t2) * 5e13 / 1.5e13  # noqa: B023
        y = R(brentq(lambda x: ch.H / R(x).min() - 0.65, 0.3, 6))  # noqa: B023
        w = t2[y < 1.015 * y.min()]
        o["Wa, lowest resistance at (K), k = %g" % k] = [float(t2[y.argmin()]), float(w[0]), float(w[-1])]
    rng = np.random.default_rng(2)

    def one(T, R, p, k, i=None):
        h = (ch.rate(T) if i is None else ch.rate(T, i)) / (ch.QE * p)
        q = least_squares(lambda x: np.log(np.maximum(ch.H / np.maximum(x[0] + k / np.pi * np.log(T / 100), 0.02) + x[1] * h, 1) / R), [1.2 * ch.H / R.min(), 1.0])
        return q.x[1], ch.QE * np.mean(p) * ch.H / q.x[0], 100 * np.sqrt(np.mean(q.fun ** 2))
    g = {}
    for n, (T, R, p) in G.items():
        f, u, m = one(T, R, p, 0.88)
        v = [one(T, R * (1 + 0.01 * rng.normal() * np.linspace(-1, 1, len(T))), p * np.exp(0.15 * rng.normal()), 0.88 + 0.34 * rng.normal(), rng.integers(3))[0] for _ in range(300)]
        q = np.percentile(v, [16, 84])
        g[n] = {"p (1e13)": r3(np.mean(p) / 1e13), "at AlN": n in AT_ALN, "cold mobility (cm2/Vs)": r3(1 / u), "strength of the heat part": r3(f), "error": r3((q[1] - q[0]) / 2), "misfit (%)": r3(m), "without a loss": r3(one(T, R, p, 0.0)[0])}
        print(n, g[n], flush=True)
    o["gases"] = g
    # the strength is proportional to the density used: with the calculated instead of the Hall density (ratios of the density model, Supplement)
    o["strength with the calculated density"] = {n: r3(g[n]["strength of the heat part"] / q) for n, q in (("X2", 2.7), ("X3", 2.2), ("Q1", 2.3), ("Q2", 1.5), ("Wa", 1.5))}
    # what orders the strength: nothing, the cold mobility, or the cold mobility in dense gases and nothing in the others
    f, e, mu, de = (np.array([v[k] for v in g.values()]) for k in ("strength of the heat part", "error", "cold mobility (cm2/Vs)", "p (1e13)"))
    for lab, h, q0 in (("one strength for all", lambda q: q[0] + 0 * mu, [1.0]), ("f0 (1 + mu* / mu0) for all", lambda q: q[0] * (1 + q[1] / mu), [0.8, 20.0]), ("f0 (1 + mu* / mu0) above 1.46e13, one strength below", lambda q: np.where(de > 1.46, q[0] * (1 + q[1] / mu), q[2]), [0.7, 37.0, 1.0])):
        q = least_squares(lambda x: (h(x) - f) / e, q0)  # noqa: B023
        o["order of %d gases, %s" % (len(f), lab)] = {"sum of squared errors": r3(2 * q.cost), "fitted": [r3(v) for v in q.x]}
    w = 1 / e ** 2
    for lab, m in (("up to 1.46e13 holes", de <= 1.46), ("more holes, cold mobility below 45", (de > 1.46) & (mu < 45)), ("more holes, cold mobility above 45", (de > 1.46) & (mu >= 45)), ("up to 1.46e13 holes, cold mobility below 45", (de <= 1.46) & (mu < 45))):
        o["mean strength, " + lab] = {"gases": int(m.sum()), "mean, error": [r3(np.sum((w * f)[m]) / w[m].sum()), r3(w[m].sum() ** -0.5)], "range": [r3(f[m].min()), r3(f[m].max())]}
    return o


def two_kinds():
    """could two kinds of holes that share the current give the law of the dense gases without Mg (the usual reason why heat adds more in a dirty sample). Share c of the holes meets u times the disorder and v times the heat scattering of the others. Nine numbers, best of 60 starts, against the one factor of strength (seven numbers)"""
    d, t = ch.dense(), (60, 100, 150, 200, 260, 300)
    q = np.array([(x / 1e3, y / 1e3, i) for i, T in enumerate(t) for x, y in d["%d K" % T]["points"]])
    X, Y, I, rng, best = q[:, 0], q[:, 1], q[:, 2].astype(int), np.random.default_rng(0), []

    def f(z):
        c, u, v, A = 1 / (1 + np.exp(-z[0])), np.exp(z[1]), np.exp(z[2]), np.exp(z[3:])[I]
        rho = X * (c / u + 1 - c)
        return np.log(np.maximum(1 / (c / (rho * u + A * v) + (1 - c) / (rho + A)) - X, 1e-9) / Y)
    for _ in range(60):
        s = least_squares(f, np.r_[np.clip(rng.normal(0, 2, 3), -6, 6), np.log([0.3, 0.7, 1.3, 2, 2.8, 3.6]) + rng.normal(0, 0.5, 6)], bounds=(np.r_[-8, -7, -7, [-8] * 6], np.r_[8, 7, 7, [6] * 6]))
        best.append(100 * np.sqrt(np.mean(s.fun ** 2)))
    return {"rms (%), nine numbers": r3(min(best)), "rms (%), one factor, seven numbers": json.load(open(OUT))["strength"]["GaN/AlN, one factor at all T"]["rms (%)"]}


def no_mg():
    """does a gas without Mg that conducts as poorly as the best Mg-capped ones lose conductance in the cold: GaN/AlN with Si and O at the interface (Chaudhuri 2021 A, g = 2.6 at 20 K, 20 to 300 K).
    R = (h/e^2) / (g_1 + (k/pi) ln(T/100 K)) + f * heat, g_1, k, f free. Heat: curve above 20 K of each of the six other GaN/AlN gases and of the three clean gases; readings up to 100, 140, 220 K. Misfit with k held at 0 and 0.88.
    theory: interference and repulsion (run_full_interaction.g_full, no spin-orbit coupling) with F = -0.414 of the Mg-capped gases, and F from r_s, g at 20 K given: k from 20 to 100 K. Density 2.3e13 (Hall, 20 K) and 5e13 (300 K and calculated)."""
    import run_full_interaction as rf
    import run_heat_law as hl
    from scipy.optimize import brentq
    G, C = hl.gases(), ch.js("gan_heat_curves.json")["Chaudhuri 2021"]
    D = {k: np.array(G[k][0], float) for k in ("Ch", "G1", "G2", "G3")}
    D.update({"C21 " + k: np.array(C[k]["T, R"], float) for k in "ABC"})
    D = {k: v[np.argsort(v[:, 0])] for k, v in D.items()}
    v = D.pop("C21 A")
    S = {k: (lambda T, w=w: np.interp(T, *w.T) - np.interp(20, *w.T)) for k, w in D.items()}
    S.update({"Yu %d" % i: (lambda T, i=i: (ch.rate(np.maximum(T, 20), i) - ch.rate(20, i)) / (ch.QE * 5e13)) for i in range(3)})
    o, rows = {"g at 20 K": r3(ch.H / v[0, 1]), "fits": {}}, []
    for hi in (100, 140, 220):
        T, R = v[v[:, 0] <= hi].T
        for n, s in S.items():
            if n in D and D[n][-1, 0] < hi:
                continue
            F = lambda x, k=None: np.log(np.maximum(ch.H / np.maximum(x[0] + (x[2] if k is None else k) / np.pi * np.log(T / 100), 0.02) + x[1] * s(T), 1) / R)  # noqa: B023
            m = lambda q: 100 * np.sqrt(np.mean(q.fun ** 2))  # noqa: E731
            a = least_squares(F, [2.7, 3.0, 0.2])
            rows.append([a.x[2], m(a), m(least_squares(lambda y: F(y, 0.0), [2.7, 3.0])), m(least_squares(lambda y: F(y, 0.88), [2.7, 3.0]))])  # noqa: B023
            o["fits"]["%s, up to %d K" % (n, hi)] = [r3(q) for q in rows[-1]]
    q = np.array(rows)
    q = q[q[:, 1] < 0.5]
    o["fits: k, misfit (%), misfit with k = 0, with k = 0.88"] = "order of the four numbers"
    o["fits within 0.5 %"] = {"number": len(q), "k, lowest, middle, highest": [r3(x) for x in (q[:, 0].min(), np.median(q[:, 0]), q[:, 0].max())], "misfit, middle, own k, k = 0, k = 0.88": [r3(x) for x in np.median(q[:, 1:], 0)]}
    o["theory"] = {}
    for p in (2.3e13, 5e13):
        ef, rs = 2.3948e-12 * p / 1.9, 1e8 / np.sqrt(np.pi * p) / (0.529177 * 9.5 / 1.9)
        for lab, F in (("F = -0.414", -0.414), ("F from r_s", -0.5 * rs / (rs + 2 ** 0.5))):
            f = lambda gd, x: rf.g_full(x, ef, gd, F)[0]  # noqa: B023,E731
            gd, T = brentq(lambda g: f(g, 20.0) - ch.H / v[0, 1], 1.3, 9), np.array([20, 30, 40, 60, 80, 100.0])  # noqa: B023
            o["theory"]["%.2g holes, %s" % (p, lab)] = {"F": r3(F), "r_s": r3(rs), "Drude g": r3(gd), "k, 20 to 100 K": r3(np.pi * np.polyfit(np.log(T), [f(gd, x) for x in T], 1)[0])}
    return o


def light():
    """checks of what the one factor of strength can mean.
    PdCoO2: resistivity at 250 and 5 K of six films (Barbalas et al., PRB 106, 115113 (2022), Table I, micro-ohm cm): heat part against the cold resistivity.
    GaN: holes seen by terahertz light at room temperature in two AlN/GaN/AlN samples (Condori Quispe et al., arXiv:1708.04752: hole conductivity 0.11 +- 0.05 and 0.19 +- 0.04 mS; heavy and light holes 5.51 +- 2.41 and 1.07 +- 0.38, 3.67 +- 0.79 and 0.71 +- 0.15e13; their calculated 4.0 and 0.7e13).
       If the current were carried by fewer or heavier holes, light would see 1 / factor of the calculated number, factor = 1 + R0 / R*, R0 from the resistance with the law of the dense gases at 300 K.
    piezo: vibrations acting through the piezoelectric field together with defects, Sergeev, Reizer, Mitin, PRB 69, 075310 (2004), Eq. (1.2), 1 C/m^2, transverse 4130 m/s, 5e13 holes, over the cold resistance at 100 K (upper estimate)
    area: loss k of Wa with the strength of its heat part fitted at the same time (results/common_loss.json). If only a part 1 / a of the area carried current, k would shrink by the same factor, so that the true k were a k."""
    o, r = {}, np.array([[8.24, 6.56, 4.8, 4.75, 4.52, 4.34], [3.88, 2.40, 1.07, 0.95, 0.87, 0.70]])
    d = r[0] - r[1]
    q = np.polyfit(r[1], d, 1)
    o["PdCoO2, heat part at 250 K, most over least disordered film"] = r3(d[0] / d[-1])
    o["PdCoO2, A, resistivity that doubles it, misfit (micro-ohm cm)"] = [r3(q[1]), r3(q[1] / q[0]), r3(np.std(d - np.polyval(q, r[1]), ddof=2))]
    A, Rs = factor()
    for n, G, p, e in (("S1c", 0.11e-3, 5.51 + 1.07, 2.41 + 0.38), ("S1d", 0.19e-3, 3.67 + 0.71, 0.79 + 0.15)):
        a = A(300) * 5e13 / 4.7e13
        R0 = max((1 / G - a) / (1 + a / Rs), 0)
        o["%s, moving holes seen over calculated, error, expected with the factor" % n] = [r3(p / 4.7), r3(e / 4.7), r3(1 / (1 + R0 / Rs))]
    hb, kb, m = 1.054571817e-34, 1.380649e-23, 1.9 * 9.1093837e-31
    vF = hb * np.sqrt(2 * np.pi * 5e17) / m
    o["piezo, 100 K"] = r3((ch.QE / (8.8541878e-12 * 9.5)) ** 2 * (kb * 100) ** 2 / (4 * 6150 * 4130.0 ** 3 * (2 / 0.29e-9 * vF) ** 2 * hb ** 3))
    c = json.load(open(os.path.join(HERE, "..", "results", "common_loss.json")))
    k, a, e = c["data"]["logarithm"]["loss c"]["Wa"], c["data"]["logarithm"]["heat part a"]["Wa"], c["errors"]["logarithm"]["error of single gases (half of 16 to 84 %)"]["Wa"]
    o["Wa: k, error, strength of heat, k if only part of the area carried current"] = [k, e, a, r3(k * a)]
    return o


def real_holes():
    """heavy and light holes as measured by terahertz light in a clean GaN/AlN gas at 8 K (Wang et al., APL 126, 213102 (2025), Table I: 4.6 +- 0.2 and 0.65 +- 0.03e13, masses 2.6 +- 0.2 and 0.57 +- 0.01, scattering times 3.9 +- 0.2 and 4.0 +- 0.2e-13 s, mobilities 262 +- 30 and 1242 +- 80).
    Total number, sheet resistance, and the number that a Hall voltage in a small field would show, (sum p mu)^2 / sum p mu^2, which is never larger than the true one.
    Then two_kinds again with this share of light holes and this ratio of resistances per hole to disorder; free: how much more strongly heat scatters one kind (0.05 to 20 times), and six A(T)."""
    p, mu, o = np.array([4.6, 0.65]), np.array([262.0, 1242.0]), {}
    o["holes in all (1e13)"], o["sheet resistance (ohm)"] = r3(p.sum()), r3(1 / (ch.QE * 1e13 * (p @ mu)))
    o["Hall count (1e13)"] = r3((p @ mu) ** 2 / (p @ mu ** 2))
    d, t = ch.dense(), (60, 100, 150, 200, 260, 300)
    q = np.array([(x / 1e3, y / 1e3, i) for i, T in enumerate(t) for x, y in d["%d K" % T]["points"]])
    X, Y, I, c, u = q[:, 0], q[:, 1], q[:, 2].astype(int), p[1] / p.sum(), mu[0] / mu[1]

    def f(z):
        v, A = np.exp(z[0]), np.exp(z[1:])[I]
        rho = X * (c / u + 1 - c)
        return np.log(np.maximum(1 / (c / (rho * u + A * v) + (1 - c) / (rho + A)) - X, 1e-9) / Y)
    b = [least_squares(f, np.r_[z, np.log([0.3, 0.7, 1.3, 2, 2.8, 3.6])], bounds=(np.r_[-3, [-8] * 6], np.r_[3, [6] * 6])) for z in (-2, -1, 0.0, 1, 2)]
    b = min(b, key=lambda s: s.cost)
    o["two kinds with these numbers, rms (%), heat on light over heavy holes"] = [r3(100 * np.sqrt(np.mean(b.fun ** 2))), r3(np.exp(b.x[0]))]
    # two gases of Dill et al., JAP 137, 025702 (2025), Fig. 3 and Supplement Fig. S2: light over heavy mobility 3.7 to 6.1 when cold (disorder), 2.9 to 4.0 at 50 to 170 K (vibrations), share of light holes 10 to 20 %
    # range of the factor by which heat can then act more strongly in a very dirty gas than in a clean one
    m = lambda c, u, v: (c * v / u ** 2 + 1 - c) / (c / u + 1 - c) ** 2 * (c / v + 1 - c)  # noqa: E731
    w = [m(a, 1 / b, 1 / z) for a in np.linspace(0.10, 0.20, 11) for b in np.linspace(3.7, 6.1, 25) for z in np.linspace(2.9, 4.0, 12)]
    o["factor from two kinds, measured numbers, lowest and highest"] = [r3(min(w)), r3(max(w))]
    # outside check of the law, nothing fitted: both gases, resistance read from the minima of Fig. 4 (iv) and S3 (iv) (within 1 ohm) and 5.1 kohm at room temperature (text), calculated numbers of holes 4.2 and 5.3e13 (Fig. 3(a), S2(b))
    A, Rs = factor()
    for n, R0, P, h in (("first", 333.0, ((60, 703.0), (150, 1865.0), (295, 5100.0)), 4.2), ("with a Mg-doped cap", 191.5, ((50, 359.4), (130, 1073.3)), 5.3)):
        o["%s gas of Dill et al., T (K), heat part measured (ohm), law over measured" % n] = [[T, r3(R - R0), r3(float(A(T)) * 5 / h * (1 + R0 / Rs) / (R - R0))] for T, R in P]
    G = ch.js("gan_heat_curves.json")["Chaudhuri 2021"]["A"]
    o["Chaudhuri 2021 A, Hall count at 20 K (1e13)"] = r3(1e-13 / (ch.QE * np.array(G["T, R"], float)[:, 1].min() * dict(map(tuple, G["T, mobility"]))[20]))
    return o


if __name__ == "__main__":
    out = json.load(open(OUT)) if os.path.exists(OUT) else {}
    for part in sys.argv[1:] or ("heat", "density", "second", "turning", "strength", "two_kinds", "no_mg", "light", "real_holes"):
        out[part] = {"heat": heat, "density": density, "second": second, "turning": turning, "strength": strength, "two_kinds": two_kinds, "no_mg": no_mg, "light": light, "real_holes": real_holes}[part]()
        json.dump(out, open(OUT, "w"), indent=1)
