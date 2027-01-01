"""Why does a gas turn near 65 K / g?

The heat part grows with temperature as a power, R_h ~ T^n / p. At the lowest resistance the rise of the heat part equals the fall of the rest,
   n R_h / (h/e^2) = k / (pi g_d^2),     g_d the conductance that the disorder alone would give,     1/g = 1/g_d + R_h / (h/e^2),
so the turning temperature follows from g and p alone. This script gives n, the power of g and of p that the balance expects, and the powers that the eight gases show.
usage: python3 scripts/run_turn_law.py -> results/turn_law.json"""
import json
import os
import sys

import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_clean_heat as ch  # noqa: E402

R = os.path.join(HERE, "..", "results")
N = ("C", "B", "Wa", "X1", "D", "P2", "P4", "E")
K = 0.82
r3 = lambda v: float("%.3g" % v)  # noqa: E731


def heat_power(lo=30, hi=165):
    T = np.geomspace(lo, hi, 200)
    return np.polyfit(np.log(T), np.log(ch.rate(T)), 1)


def closed(g, p, n, c, k=K):
    gd = brentq(lambda x: 1 / x + k / (np.pi * n * x * x) - 1 / g, 0.05, 20)
    rate = k / (np.pi * n * gd ** 2) * ch.H * ch.QE * p
    return float(np.exp((np.log(rate) - c) / n))


def power(g, T, seed=1, m=10000):
    """power of g, its error from resampling the gases, and its range with one gas left out"""
    x, y, rng = np.log(g), np.log(T), np.random.default_rng(seed)
    b = []
    while len(b) < m:
        i = rng.integers(0, len(x), len(x))
        if len(set(i)) > 3:
            b.append(np.polyfit(x[i], y[i], 1)[0])
    one = [np.polyfit(np.delete(x, i), np.delete(y, i), 1)[0] for i in range(len(x))]
    return {"power of g": r3(np.polyfit(x, y, 1)[0]), "68 % range, gases drawn at random": [r3(v) for v in np.percentile(b, [16, 84])], "one gas left out": [r3(min(one)), r3(max(one))]}


def both(names, g, p, T):
    """powers of g and p fitted together, standard errors"""
    X, y = np.c_[np.ones(len(g)), np.log(g), np.log(p / 1e13)], np.log(T)
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    s = np.sqrt(np.sum((y - X @ b) ** 2) / (len(y) - 3) * np.diag(np.linalg.inv(X.T @ X)))
    return {"gases": list(names), "power of g": [r3(b[1]), r3(s[1])], "power of p": [r3(b[2]), r3(s[2])]}


def pairs(g, p, T):
    """power of p for each of the 28 ways to leave out two gases, largest first"""
    from itertools import combinations
    o = []
    for q in combinations(range(len(N)), 2):
        i = np.array([k for k in range(len(N)) if k not in q])
        o.append((both([N[k] for k in i], g[i], p[i], T[i])["power of p"][0], [N[k] for k in q]))
    return sorted(o, reverse=True)


def other_materials():
    """power of g of the turning temperature in single gated samples, measured and from the balance (heat part of a curve that does not turn, k = 0.82, nothing fitted).
    MoSe2 holes with their printed densities and five heat parts. ReS2 and WSe2 have no printed density here, so it is taken as constant, as g^0.35 (as in MoSe2) and as g"""
    def powers(ref, pr, c, dens):
        v = [x for x in ch.predict(ref, pr, c, dens).values() if "ratio" in x]
        x = np.log([a["largest g"] for a in v])
        return [len(v)] + [r3(np.polyfit(x, np.log([a[y] for a in v]), 1)[0]) for y in ("measured (K)", "calculated (K)")]
    d, o = ch.js("mose2_kim2026.json"), {}
    K_ = lambda c: {n: [[T, 1e3 * v] for T, v in q] for n, q in c.items()}  # noqa: E731
    c, best = K_(d["holes"]), K_(d["best curves"]["holes"])
    p = {n: float(n) * 1e12 for n in c}
    refs = {**{n: c[n] for n in c if np.array(c[n])[:, 1].argmin() == 0}, **best}
    o["MoSe2 holes"] = {"heat part of the curve at " + n: powers(v, float(n) * 1e12, c, p) for n, v in refs.items()}
    res, wse = ch.js("res2_pradhan2015.json")["curves"], ch.js("wse2_stanley2020.json")["curves"]
    for name, c in (("ReS2", {k: [[T, ch.H / g] for T, g in v if g > 0] for k, v in res.items()}), ("WSe2", {str(k): [[T, ch.H / g] for T, g in v if T < 100] for k, v in enumerate(wse)})):
        gm = {k: max(ch.H / np.array(v)[:, 1]) for k, v in c.items()}
        b = max(gm, key=gm.get)
        rest = {k: sorted(v) for k, v in c.items() if k != b}
        o[name] = {"density as g^%g" % q: powers(np.array(sorted(c[b]), float), gm[b] ** q, rest, {k: gm[k] ** q for k in rest}) for q in (0, 0.35, 1)}
    return o


def main():
    low = json.load(open(os.path.join(R, "spacer_series.json")))["data"]["lowest resistance"]
    g, p = np.array([low[k]["g"] for k in N]), np.array([ch.PD[k] for k in N])
    T = np.array([np.mean(low[k]["within 1.5 %"]) for k in N])
    n, c = heat_power()
    G = np.geomspace(g.min(), g.max(), 25)
    num = lambda q: np.array([ch.turning_point(x, q)[0] for x in G])  # noqa: E731
    i, j = np.array([k != "B" for k in N]), np.array([k not in ("B", "Wa") for k in N])
    o = {"power of T of the heat part, 30 to 165 K": r3(n),
         "the same over 30-90, 50-165 K": [r3(heat_power(30, 90)[0]), r3(heat_power(50, 165)[0])],
         "measured, eight gases": power(g, T), "measured T g (K)": dict(zip(N, [r3(v) for v in T * g])),
         "balance, full calculation, power of g at p = 0.6, 1, 1.4e13": [r3(np.polyfit(np.log(G), np.log(num(q)), 1)[0]) for q in (6e12, 1e13, 1.4e13)],
         "balance, closed form, power of g at p = 1e13": r3(np.polyfit(np.log(G), np.log([closed(x, 1e13, n, c) for x in G]), 1)[0]),
         "balance, closed form, power of p": r3(1 / n),
         "closed form (K), heat as in clean gases": dict(zip(N, [r3(closed(a, b, n, c)) for a, b in zip(g, p)])), "measured (K)": dict(zip(N, [r3(v) for v in T])),
         "powers of g and p together": [both(N, g, p, T), both([k for k in N if k != "B"], g[i], p[i], T[i]), both([k for k in N if k not in ("B", "Wa")], g[j], p[j], T[j])],
         "power of p with two gases left out, largest first": pairs(g, p, T)[:5],
         "other materials: curves, power of g measured, calculated": other_materials()}
    json.dump(o, open(os.path.join(R, "turn_law.json"), "w"), indent=1)
    return o


if __name__ == "__main__":
    print(json.dumps(main(), indent=1))
