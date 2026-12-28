"""Does the loss of conductance in the cold differ between the gases, and what does theory expect.

data: each of the ten gases alone, R = (h/e^2) / (g_1 + c f(T)) + a heat / (e p), with g_1, c and a free, for three shapes of the loss f = ln(T/100 K) / pi (then c = k), sqrt(T/10 K) - sqrt(10), and (T - 100 K) / 50 K.
errors: the scatter of c that errors alone give. Artificial sets of the ten gases with the same loss and the same heat part in all, the measured temperatures, and errors that we ASSUME (one standard deviation):
   readings at random 1 % (printed tables of P1, P2, P4; X1), 2 % (P3, where the printed numbers differ by up to 8 %), 3 % (B to E, Wa, read from figures), a slope of 1 % over the range, heat part 10 % and the curve of any one of the three clean gases, density 15 %, size of the device 10 %.
   "1 % everywhere" repeats the assumption of run_clean_heat.py errors, which is too small for the curves read from figures.
true: the same with a true scatter of k added (logarithm). How much can hide in the data, and how much is excluded.
weighted: as errors, but each gas weighted with its own error, sum of ((c - common) / error)^2. This is the stricter test, since E and P3, which are badly known, no longer hide the others.
laws: all readings together, with one law for the slope of the loss, dg / d ln T = k / pi, g_1 free and the heat part of each gas held to 1 +- 0.21 (its errors). k the same in all, k that depends on g, on the density or on the temperature, and an own k for each gas.
   Sum of squares over the reading errors (READ). Then how well one k for all and an own k match each gas, in per cent.
groups: do the gases with the largest g (E, P1, P3, g above 1.67) lose less. Weighted means of both groups, the difference in artificial sets with one loss for all, and the share of all other groups of three with a loss as small. The limit was chosen after the turning points, and a gas that loses less is less likely to turn, so this is a hint only.
order: what the full theory of run_full_interaction.py (interference and repulsion at any temperature, large g) expects for P1 to P4, D and E from 16 to 60 K. It gets one F for all and, of each gas, only its density and its g at one temperature, not its curve. Rank correlation with the fitted losses for several F, two temperatures at which g is taken and two ranges.
theory: size of the logarithm for a good metal in the cold, interference (1) plus repulsion 1 + 3 (1 - ln(1 + F) / F) (Zala, Narozhny and Aleiner 2001, Eq. 1.1; short-range centres, one valley). The second is zero at F = -0.454, so that interference alone is left.
   F from the strength of the repulsion, F = -(r_s / 2) / (r_s + sqrt 2) (same paper, below Eq. 2.16; the authors say that the relation is not known for r_s > 1), r_s of each gas, and F of the fit to the curves (results/clean_heat.json, theory).
usage: python3 scripts/run_common_loss.py [data errors weighted true laws groups order theory] -> results/common_loss.json (about 20 min)"""
import json
import os
import sys

import numpy as np
from scipy.optimize import brentq, least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_clean_heat as ch  # noqa: E402

OUT = os.path.join(HERE, "..", "results", "common_loss.json")
r3, H, QE = ch.r3, ch.H, ch.QE
N = ("P1", "P2", "P3", "P4", "D", "E", "X1", "Wa", "B", "C")
READ = {"P1": 0.01, "P2": 0.01, "P3": 0.02, "P4": 0.01, "D": 0.03, "E": 0.03, "X1": 0.01, "Wa": 0.03, "B": 0.03, "C": 0.03}
SHAPE = {"logarithm": lambda T: np.log(T / 100) / np.pi, "square root": lambda T: np.sqrt(T / 10) - np.sqrt(10), "straight line": lambda T: (T - 100) / 50}


def readings():
    C, o = ch.curves(), {}
    for n in N:
        (lo, hi), (a, p) = ch.WINDOW[n], C[n]
        a = a[(a[:, 0] >= lo) & (a[:, 0] <= hi)]
        o[n] = (a[:, 0], a[:, 1], float(np.mean(p)))
    return o


D = readings()


def fit(T, R, p, f, a=None):
    """g_1, c and a (if a is None)"""
    x, h = f(T), ch.rate(T) / (QE * p)

    def res(q):
        return np.log((H / np.maximum(q[0] + q[1] * x, 0.02) + (q[2] if a is None else a) * h) / R)
    s = min((least_squares(res, [m * H / np.median(R), c] + ([1.0] if a is None else [])) for m, c in ((1.05, 0.3), (1.4, 0.9))), key=lambda v: v.cost)
    return s.x


def data():
    o = {}
    for lab, f in SHAPE.items():
        q = {n: fit(*D[n], f) for n in N}
        c = np.array([q[n][1] for n in N])
        o[lab] = {"loss c": {n: r3(q[n][1]) for n in N}, "heat part a": {n: r3(q[n][2]) for n in N}, "mean and scatter of c": [r3(c.mean()), r3(c.std(ddof=1))], "scatter over mean": r3(c.std(ddof=1) / c.mean())}
    return o


def sets(number, lab, read, true=0.0, seed=1):
    """fitted c of artificial sets; the loss of all gases is the mean of the data"""
    f, rng = SHAPE[lab], np.random.default_rng(seed)
    c0 = json.load(open(OUT))["data"][lab]["mean and scatter of c"][0]
    start = {}
    for n in N:
        T, R, p = D[n]
        g = np.linspace(0.05, 6, 3000)[:, None]
        start[n] = float(g[np.argmin(((np.log((H / np.maximum(g + c0 * f(T), 0.02) + ch.rate(T) / (QE * p)) / R)) ** 2).sum(1)), 0])
    out = np.zeros((number, len(N)))
    for i in range(number):
        for j, n in enumerate(N):
            T, _, p = D[n]
            c = max(c0 + true * rng.normal(), 0.0)
            heat = np.exp(0.1 * rng.normal()) * ch.rate(T, int(rng.integers(3))) / (QE * p * np.exp(0.15 * rng.normal()))
            u = np.log(T / T.min()) / np.log(T.max() / T.min())
            R = (H / np.maximum(start[n] + c * f(T), 0.02) + heat) * np.exp(0.1 * rng.normal() + read[n] * rng.normal(size=len(T)) + 0.01 * rng.normal() * (2 * u - 1))
            out[i, j] = fit(T, R, p, f)[1]
    return out


def errors(number=600):
    d, o = json.load(open(OUT))["data"], {}
    for lab, read, who in [(k, READ, k) for k in SHAPE] + [("logarithm", dict.fromkeys(N, 0.01), "logarithm, 1 % everywhere")]:
        q, v = sets(number, lab, read), np.array([d[lab]["loss c"][n] for n in N])
        s, m = q.std(1, ddof=1), v.mean()
        w = 1 / q.std(0) ** 2
        o[who] = {"scatter over mean, data": r3(v.std(ddof=1) / m), "from errors, median, 10 and 90 %": [r3(x / m) for x in np.percentile(s, [50, 10, 90])], "sets with a scatter as large as the data": r3((s >= v.std(ddof=1)).mean()),
                  "error of single gases (half of 16 to 84 %)": {n: r3(x) for n, x in zip(N, (np.percentile(q, 84, axis=0) - np.percentile(q, 16, axis=0)) / 2)},
                  "common value, weighted, and its error": [r3((w * v).sum() / w.sum()), r3(np.std((q * w).sum(1) / w.sum()))], "mean and its error": [r3(m), r3(q.mean(1).std())]}
        print(who, o[who], flush=True)
    return o


def weighted(number=600):
    d, o = json.load(open(OUT))["data"], {}
    for lab in SHAPE:
        q, v = sets(number, lab, READ, 0.0, 5), np.array([d[lab]["loss c"][n] for n in N])
        sd = (np.percentile(q, 84, axis=0) - np.percentile(q, 16, axis=0)) / 2

        def chi(x, i):
            w = 1 / sd[i] ** 2
            return (((x[i] - (w * x[i]).sum() / w.sum()) / sd[i]) ** 2).sum()
        o[lab] = {"distance from the common value over the error": {n: r3(x) for n, x in zip(N, (v - (v / sd ** 2).sum() / (1 / sd ** 2).sum()) / sd)}}
        for who, names in (("ten gases", N), ("without B", tuple(n for n in N if n != "B")), ("P1 to P4", N[:4]), ("P1 to P4, D, E", N[:6])):
            i = [N.index(n) for n in names]
            z = np.array([chi(x, i) for x in q])
            o[lab][who] = {"sum of squares": r3(chi(v, i)), "median from errors": r3(np.median(z)), "chance": r3((z >= chi(v, i)).mean())}
        print(lab, o[lab], flush=True)
    return o


def laws():
    TF = {n: np.pi * 1.0546e-34 ** 2 * D[n][2] * 1e4 / (1.87 * 9.109e-31) / 1.3807e-23 for n in N}

    def curve(n, law, q, g0):
        T, x, out = D[n][0], np.log(D[n][0]), np.empty(len(D[n][0]))
        for sg in (1, -1):
            i = np.where((x - np.log(100)) * sg >= 0)[0]
            g, cur = g0, np.log(100)
            for j in i[np.argsort(sg * x[i])]:
                m = int(abs(x[j] - cur) / 0.08) + 1
                dx = (x[j] - cur) / m
                for _ in range(m):
                    a = law(g, np.exp(cur), n, q) / np.pi
                    g = max(g + dx * law(max(g + dx * a / 2, 0.01), np.exp(cur + dx / 2), n, q) / np.pi, 0.01)
                    cur += dx
                out[j] = g
        return out

    def solve(names, law, q0):
        j = len(q0)

        def res(v, only=None):
            r = []
            for i, n in enumerate(names):
                T, R, p = D[n]
                e = np.log((H / curve(n, law, v[:j], v[j + 2 * i]) + v[j + 2 * i + 1] * ch.rate(T) / (QE * p)) / R)
                if only is not None:
                    r.append(100 * np.sqrt(np.mean(e ** 2)))
                else:
                    r += [e / np.hypot(READ[n], 0.005), [(v[j + 2 * i + 1] - 1) / 0.21]]
            return r if only is not None else np.concatenate(r)
        v0 = list(q0)
        for n in names:
            v0 += [1.15 * H / np.median(D[n][1]), 1.0]
        s = least_squares(res, v0, x_scale="jac", max_nfev=80)
        return 2 * s.cost, s.x[:j], dict(zip(names, res(s.x, 1))), {n: s.x[j + 2 * i + 1] for i, n in enumerate(names)}
    L = {"one k for all": (lambda g, T, n, q: q[0], [0.86]), "k with ln g": (lambda g, T, n, q: q[0] + q[1] * np.log(g), [0.86, -0.1]), "k with ln of the density": (lambda g, T, n, q: q[0] + q[1] * np.log(D[n][2] / 8e12), [0.86, 0.1]),
         "k with ln T": (lambda g, T, n, q: q[0] + q[1] * np.log(T / 60), [0.86, 0.1]), "k with T over the Fermi temperature": (lambda g, T, n, q: q[0] + q[1] * T / TF[n], [0.8, 0.1]),
         "another k for E, P1, P3": (lambda g, T, n, q: q[1] if n in ("E", "P1", "P3") else q[0], [0.86, 0.6])}
    o = {}
    for who, names in (("ten gases", N), ("without B and Wa", tuple(n for n in N if n not in ("B", "Wa")))):
        o[who] = {"readings": int(sum(len(D[n][0]) for n in names))}
        own = [solve((n,), L["one k for all"][0], [0.86]) for n in names]
        for lab, (f, q0) in L.items():
            c, q, m, a = solve(names, f, q0)
            o[who][lab] = {"sum of squares": r3(c), "numbers of the law": [r3(x) for x in q]}
            if lab == "one k for all":
                o[who][lab].update({"misfit (%)": {n: r3(x) for n, x in m.items()}, "heat part": {n: r3(x) for n, x in a.items()}})
        o[who]["own k for each gas"] = {"sum of squares": r3(sum(x[0] for x in own)), "misfit (%)": {n: r3(x[2][n]) for n, x in zip(names, own)}, "k": {n: r3(x[1][0]) for n, x in zip(names, own)}}
        print(who, o[who], flush=True)
    return o


def true(number=400):
    v = json.load(open(OUT))["data"]["logarithm"]["mean and scatter of c"][1]
    o = {}
    for s in (0.0, 0.1, 0.2, 0.3, 0.4, 0.5):
        q = sets(number, "logarithm", READ, s, 2).std(1, ddof=1)
        o["true scatter of k %.1f" % s] = {"median scatter seen": r3(np.median(q)), "sets with less scatter than the data": r3((q <= v).mean())}
        print(s, o["true scatter of k %.1f" % s], flush=True)
    return o


def groups():
    from itertools import combinations
    d = json.load(open(OUT))["data"]
    g = np.array([low()[n]["g"] for n in N])
    hi, o = g > 1.67, {}
    for lab in SHAPE:
        q, v = sets(600, lab, READ, 0.0, 9), np.array([d[lab]["loss c"][n] for n in N])
        sd = (np.percentile(q, 84, axis=0) - np.percentile(q, 16, axis=0)) / 2
        m = lambda x, i: float((x[i] / sd[i] ** 2).sum() / (1 / sd[i] ** 2).sum())  # noqa: E731
        t = np.array([m(x, ~hi) - m(x, hi) for x in q])
        o[lab] = {"other seven, E P1 P3": [r3(m(v, ~hi)), r3(m(v, hi))], "difference and its error": [r3(m(v, ~hi) - m(v, hi)), r3(t.std())], "chance": r3((t >= m(v, ~hi) - m(v, hi)).mean()),
                  "share of all groups of three with a mean as small": r3(np.mean([v[list(i)].mean() <= v[hi].mean() + 1e-12 for i in combinations(range(len(N)), 3)]))}
        print(lab, o[lab], flush=True)
    return o


def low():
    return json.load(open(os.path.join(HERE, "..", "results", "spacer_series.json")))["data"]["lowest resistance"]


def order():
    from itertools import permutations
    from scipy.stats import spearmanr
    import run_full_interaction as rf
    S = N[:6]
    k = [json.load(open(OUT))["data"]["logarithm"]["loss c"][n] for n in S]
    o, was = {"fitted, each gas alone": dict(zip(S, k))}, rf.HEAT
    rf.HEAT = lambda n, T: 0.0

    def expected(n, F, T0, T1):
        T, R, p = D[n]
        g = H / (float(np.interp(T0, T, R)) - float(ch.resistance(p, T0)))
        f = lambda gd: H / float(rf.model_R(n, [T0], gd, F, 0.26, mode="full")[0]) - g  # noqa: E731
        t = np.geomspace(max(16, T.min()), T1, 20)
        return np.pi * np.polyfit(np.log(t), H / rf.model_R(n, t, brentq(f, max(0.6 * g, 0.4), g + 3), F, 0.26, mode="full"), 1)[0]
    try:
        for F in (-0.35, -0.414, -0.43, -0.45):
            for T0 in (60, 100):
                for T1 in (60, 130):
                    v = [expected(n, F, T0, T1) for n in S]
                    r = spearmanr(v, k)[0]
                    o["F = %g, g at %d K, 16 to %d K" % (F, T0, T1)] = {"k": {n: r3(x) for n, x in zip(S, v)}, "rank correlation": r3(r), "chance": r3(np.mean([spearmanr(v, [k[i] for i in q])[0] >= r - 1e-9 for q in permutations(range(6))]))}
    finally:
        rf.HEAT = was
    return o


def size(F):
    """k of a good metal in the cold: interference plus repulsion"""
    return 1 + 1 + 3 * (1 - np.log1p(F) / F)


def theory():
    o = {"F at which the repulsion leaves no logarithm": r3(brentq(lambda F: size(F) - 1, -0.7, -0.2))}
    aB = 0.0529177 * 10.4 / 1.9                                                   # nm, as in the Supplement (0.29 nm)
    rs = {n: 1 / (np.sqrt(np.pi * D[n][2] * 1e-14) * aB) for n in N}
    F = {n: -0.5 * x / (x + np.sqrt(2)) for n, x in rs.items()}
    o["r_s"], o["F from r_s"], o["k from it"] = ({n: r3(x) for n, x in d.items()} for d in (rs, F, {n: size(x) for n, x in F.items()}))
    o["k for F of the fit to the curves, -0.41, and for -0.35, -0.43"] = [r3(size(x)) for x in (-0.41, -0.35, -0.43)]
    o["k_B T tau / hbar at 16 and 130 K, g_D of 2 and 3, Fermi temperature 100 K"] = [[r3(g * T / 200) for T in (16, 130)] for g in (2, 3)]
    return o


if __name__ == "__main__":
    out = json.load(open(OUT)) if os.path.exists(OUT) else {}
    for part in sys.argv[1:] or ("data", "errors", "weighted", "true", "laws", "groups", "order", "theory"):
        out[part] = {"data": data, "errors": errors, "weighted": weighted, "true": true, "laws": laws, "groups": groups, "order": order, "theory": theory}[part]()
        json.dump(out, open(OUT, "w"), indent=1)
        print(part, json.dumps(out[part])[:2500], flush=True)
