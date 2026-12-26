"""Can the turning point of one gas be calculated from the other curves of its material? And do B and C turn more resistive than usual?

g is the conductance over e^2/h. Two measured pieces are used.
warm part: how much the first curve without a turning point (or the best curve, as a check) loses on warming, h(T) = ln(g_max/g).
cold part: with the warm part taken out, u = ln g + h(T), the slope b = d u / d ln T is read between neighbouring readings below a fraction of the turning temperature. For each material it is fitted as a
   function of g alone, b = a ln(1 + c/g), two numbers. The curve that is to be calculated is left out of this fit.
turning point: start at the coldest reading of the left-out curve, follow du = b d ln T upwards and find the highest g = exp(u - h). Only this one reading of the curve is used.
checks: other cut-offs of the cold readings and of g; the warm part of another material; two guesses without any curve shape (mean of the turning temperatures of the other curves; straight line in log T against log g through them);
   three other forms of b, one of them, b = k ln[(1 + g_c/g)/2], with one number k per material.
scaling: the scaling theory of a two-dimensional metal-insulator transition (Dobrosavljevic et al., Phys. Rev. Lett. 79, 455 (1997)) expects d ln g / d ln L = ln(g/g_c)/nu near g_c, and a logarithm of g again far below it. With
   L ~ T^(-1/z) the slope is b ln(g_c/g), b = 1/(z nu), one number per material. b for each material from its readings below half of the turning temperature and g > 0.02; error: curves drawn again at random and g_c anywhere in its range.
   For comparison, b = 0.83 in Si MOSFETs, and 1.25 to 1.6 in older work on Si and p-SiGe (Kravchenko, Pudalov, Shashkin, arXiv:2611.08677, Fig. 7 and Sec. 3.4).
B and C: the same slope as a function of g/g_c, fitted to MoSe2 holes, ReS2, WSe2 or the other GaN gases, carried over to B and C. Start at their reading at 100 K, with the warm part of GaN.
It is not a theory: both pieces come from measured curves.
usage: python3 scripts/run_turning_predict.py -> results/turning_predict.json (about 1 min)"""
import json
import os
import warnings

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import least_squares

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "..", "results")
Q = 25812.807
r3 = lambda v: float("%.3g" % v)  # noqa: E731
GC = {"MoSe2, holes": (1.88, 2.32), "WSe2": (0.479, 0.606), "ReS2": (4.05, 4.53), "MoS2, two layers": (3.05, 6.77), "MoS2, one layer": (1.31, 1.43), "GaN": (1.65, 1.89)}      # g at which the turning point vanishes (run_turning.py)
gm = lambda n: float(np.sqrt(np.prod(GC[n])))  # noqa: E731
GAN = ("B", "C", "D", "Wa", "X1", "P1", "P2", "P3", "P4")


def curve(p):
    p = np.array([v[:2] for v in p if v[1]], float)
    p = p[np.argsort(p[:, 0])]
    return p[:, 0], p[:, 1]


def load():
    d = lambda n: json.load(open(os.path.join(HERE, "..", "data", n)))  # noqa: E731
    b, z, s = d("mos2_baugher2013.json"), d("zhang2026_fig3b_RT_digitized.json"), d("samples.json")
    w, h = json.load(open(os.path.join(R, "wang_check.json")))["trace_20_100K"], s["Patelli_SI_hall_vs_T"]
    S = {"MoSe2, holes": [curve([(p[0], 1e-3 * Q / p[1]) for p in c]) for c in d("mose2_kim2026.json")["holes"].values()],
         "WSe2": [curve(c) for c in d("wse2_stanley2020.json")["curves"]], "ReS2": [curve(c) for c in d("res2_pradhan2015.json")["curves"].values()],
         "MoS2, two layers": [curve([(p[0], Q / p[1]) for p in c]) for c in b["two layers"].values()], "MoS2, one layer": [curve([(p[0], Q / p[1]) for p in c]) for c in b["one layer"].values()]}
    res = lambda c: curve([(p[0], Q / p[1]) for p in c if p[1]])  # noqa: E731
    g = {n: res(z[n]) for n in "BCD"}
    g["Wa"], g["X1"] = res(list(zip(*w))), res(s["Zhang T 2025"]["X1"]["T_R_p_mu"])
    g.update({n: res(h[k]) for n, k in (("P1", "pristine"), ("P2", "780C"), ("P3", "860C"), ("P4", "900C"))})
    S["GaN"] = [g[n] for n in GAN]
    return S


def turn(T, g):
    """middle of the readings within 1.5 % of the largest g, and whether this is a true turning point"""
    k = T[g > g.max() / 1.015]
    return float(np.sqrt(k.min() * k.max())), 0 < int(g.argmax()) < len(T) - 1


def warm(cs, gc, rule=min):
    """h(T) of the first curve above g_c (rule = min) or of the best curve (max); beyond its warmest reading the last slope is continued"""
    T, g = rule([c for c in cs if c[1].max() >= 0.999 * gc], key=lambda c: c[1].max())
    y = np.maximum.accumulate(np.log(g.max() / g) * (np.arange(len(T)) >= g.argmax()))
    f, m = PchipInterpolator(np.log(T), y), (y[-1] - y[-3]) / np.log(T[-1] / T[-3])
    return lambda t: np.where(np.asarray(t) <= T[-1], f(np.log(np.clip(t, T[0], T[-1]))), y[-1] + m * np.log(np.maximum(t, T[-1]) / T[-1]))


def slopes(cs, h, gmin=0.05, frac=0.6):
    """rows: number of the curve, u in the middle, slope, for neighbouring readings below frac times the turning temperature"""
    o = []
    for j, (T, g) in enumerate(cs):
        if g.argmax() == 0:
            continue
        u, t = np.log(np.maximum(g, 1e-9)) + h(T), turn(T, g)[0]
        o += [(j, (u[a] + u[a + 1]) / 2, (u[a + 1] - u[a]) / np.log(T[a + 1] / T[a])) for a in range(len(T) - 1) if T[a + 1] <= frac * t and g[a] > gmin]
    return np.array(o)


FORMS = {"a ln(1 + c/g)": (lambda p, u: p[0] * np.log1p(np.exp(p[1] - u)), 2), "k ln[(1 + g_c/g)/2]": (lambda p, u: np.maximum(p[0] * (np.log1p(np.exp(-u)) - np.log(2)), 0), 1),
         "b ln(g_c/g)": (lambda p, u: np.maximum(-p[0] * u, 0), 1), "A g^-n": (lambda p, u: np.exp(p[0] - p[1] * u), 2)}


def fit(form, x, y):
    f, n = FORMS[form]
    return least_squares(lambda p: f(p, x) - y, [1.0, 0.0][:n], loss="soft_l1", f_scale=0.2).x


def predict(cs, gc, form="a ln(1 + c/g)", rule=min, gmin=0.05, frac=0.6, h=None):
    """rows: largest g, coldest reading used (K), measured and calculated turning temperature"""
    h, o = h or warm(cs, gc, rule), []
    s = slopes(cs, h, gmin, frac)
    for j, (T, g) in enumerate(cs):
        t, ok = turn(T, g)
        a = int(np.argmax(g >= gmin))
        m = s[:, 0] != j
        if not ok or T[a] > 0.6 * t or m.sum() < 4:
            continue
        p, f = fit(form, s[m, 1] - np.log(gc), s[m, 2]), FORMS[form][0]
        lt, u, best = np.log(T[a]), float(np.log(g[a]) + h(T[a])), (-9.0, 0.0)
        while lt < np.log(T[a]) + 3.5:
            v = u - float(h(np.exp(lt)))
            best = max(best, (v, np.exp(lt)))
            u += 0.01 * float(f(p, u - np.log(gc)))
            lt += 0.01
        o.append([r3(g.max()), r3(T[a]), r3(t), r3(best[1])])
    return o


def score(a):
    k = np.log([v[3] / v[2] for v in a])
    return {"curves": len(a), "typical factor off (rms)": r3(np.exp(np.sqrt((k ** 2).mean()))), "half of them within a factor of": r3(np.exp(np.median(abs(k)))), "within 25 %": int((abs(k) < np.log(1.25)).sum())}


def guess(cs, used, line):
    """the turning temperature without any curve shape: mean of the other curves, or a straight line through them"""
    q, o = [(float(g.max()), turn(T, g)[0]) for T, g in cs if turn(T, g)[1]], []
    for i, v in enumerate(q):
        l_ = np.log([w for j, w in enumerate(q) if j != i])
        if r3(v[0]) in used and len(l_) > 1:
            o.append([v[0], 0, v[1], np.exp(np.polyval(np.polyfit(l_[:, 0], l_[:, 1], 1), np.log(v[0])) if line else l_[:, 1].mean())])
    return o


def follow(T, g, p, f, gc, h, start):
    a, o = int(np.argmin(abs(T - start))), np.full(len(T), np.nan)
    o[a] = g[a]
    for step in (-1, 1):
        u, lt, i = float(np.log(g[a]) + h(T[a])), np.log(T[a]), a
        while 0 <= i + step < len(T):
            i += step
            d = (np.log(T[i]) - lt) / 200
            for _ in range(200):
                u += d * float(f(p, u - np.log(gc)))
            lt, o[i] = np.log(T[i]), np.exp(u - float(h(T[i])))
    return o


def b_and_c(S):
    o, cs = {"raw": {}}, S["GaN"]
    hG = warm(cs, gm("GaN"))
    for form in ("a ln(1 + c/g)", "k ln[(1 + g_c/g)/2]", "b ln(g_c/g)"):
        laws = {}
        s = slopes(cs, hG, 0.02)
        s = s[~np.isin(s[:, 0], [0, 1])]
        laws["other GaN gases"] = fit(form, s[:, 1] - np.log(gm("GaN")), s[:, 2])
        for m in ("MoSe2, holes", "ReS2", "WSe2"):
            s = slopes(S[m], warm(S[m], gm(m)), 0.02)
            laws[m] = fit(form, s[:, 1] - np.log(gm(m)), s[:, 2])
        o["raw"][form] = laws
        o[form] = {"numbers": {m: [r3(v) for v in p] for m, p in laws.items()}, "gases": {}}
        for n in ("B", "C", "Wa"):
            T, g = cs[GAN.index(n)]
            row = {"T_K": [r3(v) for v in T], "measured g": [r3(v) for v in g]}
            for m, p in laws.items():
                e = [follow(T, g, p, FORMS[form][0], gc, hG, 100.0) for gc in (gm("GaN"),) + GC["GaN"]]
                w = [i for i in range(len(T)) if 30 <= T[i] <= 140]
                x = [v[i] / g[i] for v in e[:1] for i in w]
                row["slope of " + m] = {"g": [r3(v) for v in e[0]], "calculated over measured, 30 to 140 K": [r3(min(x)), r3(max(x))], "with g_c at both ends": [r3(min(v[i] / g[i] for v in e for i in w)), r3(max(v[i] / g[i] for v in e for i in w))]}
            o[form]["gases"][n] = row
    env = {}
    for n in ("B", "C", "Wa"):                                                # all together: the three forms, g_c at its middle and both ends
        T, g = cs[GAN.index(n)]
        w = (T >= 30) & (T <= 140)
        env[n] = {"T_K": [r3(v) for v in T], "measured g": [r3(v) for v in g]}
        for m in ("MoSe2, holes", "ReS2", "WSe2"):
            e = np.array([follow(T, g, o["raw"][f][m], FORMS[f][0], gc, hG, 100.0) for f in o["raw"] for gc in (gm("GaN"),) + GC["GaN"]])
            env[n][m] = {"lowest g": [r3(v) for v in e.min(0)], "highest g": [r3(v) for v in e.max(0)], "over measured, 30 to 140 K": [r3((e.min(0) / g)[w].min()), r3((e.max(0) / g)[w].max())]}
    del o["raw"]
    o["all forms and the whole range of g_c"] = env
    return o


def scaling(S):
    rng, o = np.random.default_rng(1), {}
    one = lambda x, y: float(fit("b ln(g_c/g)", x, y)[0])  # noqa: E731
    for n in S:
        s = slopes(S[n], warm(S[n], gm(n)), 0.02, 0.5)
        for lab, sel in ((n, None),) + ((("GaN, B and C only", (0, 1)), ("GaN without B and C", tuple(range(2, 9)))) if n == "GaN" else ()):
            q = s if sel is None else s[np.isin(s[:, 0], sel)]
            js, bs = np.unique(q[:, 0]), []
            for _ in range(300):
                k = np.concatenate([np.where(q[:, 0] == j)[0] for j in rng.choice(js, len(js))])
                bs.append(one(q[k, 1] - np.log(rng.uniform(*GC[n])), q[k, 2]))
            b = one(q[:, 1] - np.log(gm(n)), q[:, 2])
            o[lab] = {"b": r3(b), "68 %": [r3(v) for v in np.percentile(bs, [16, 84])], "slopes": len(q), "curves": len(js), "rms difference": r3(np.sqrt(np.mean((np.maximum(-b * (q[:, 1] - np.log(gm(n))), 0) - q[:, 2]) ** 2)))}
    return o


def main():
    S = load()
    out, pr = {}, {n: predict(S[n], gm(n)) for n in S}
    all_ = lambda d: sum(d.values(), [])  # noqa: E731
    three = ("MoSe2, holes", "ReS2", "GaN")
    out["calculated"] = {"columns": "largest g, coldest reading used (K), turning temperature measured, calculated (K)", **pr, "score": {**{n: score(v) for n, v in pr.items()}, "all": score(all_(pr))}}
    out["other settings, typical factor off"] = {"below %g T*, g above %g%s" % (fr, g0, ", warm part of the best curve" if rule is max else ""): {n: score(predict(S[n], gm(n), rule=rule, gmin=g0, frac=fr))["typical factor off (rms)"] for n in S}
                                                 for rule in (min, max) for fr in (0.5, 0.6, 0.7) for g0 in (0.03, 0.05, 0.1)}
    out["other forms of the slope"] = {f: score(all_({n: predict(S[n], gm(n), form=f) for n in S})) for f in FORMS}
    W = {n: warm(S[n], gm(n)) for n in S}
    out["warm part of another material, typical factor off"] = {n: {m: score(predict(S[n], gm(n), h=W[m]))["typical factor off (rms)"] for m in S} for n in S}
    for k, line in (("guess, mean of the other curves", False), ("guess, line through the other curves", True)):
        g_ = {n: guess(S[n], {v[0] for v in pr[n]}, line) for n in S}
        out[k] = {**{n: score(v)["typical factor off (rms)"] for n, v in g_.items() if v}, "all": score(all_(g_)), "MoSe2 holes, ReS2 and GaN": score(sum((g_[n] for n in three), []))}
    out["calculated"]["score"]["MoSe2 holes, ReS2 and GaN"] = score(sum((pr[n] for n in three), []))
    out["scaling, b = 1/(z nu)"] = scaling(S)
    out["B and C with the slope of other materials"] = b_and_c(S)
    json.dump(out, open(os.path.join(R, "turning_predict.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
