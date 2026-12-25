"""Does theory give the temperature at which a gas conducts best?

The data (spacer_series.json, 'lowest resistance') show that this temperature falls steadily as g grows. Three checks:
1. order: rank correlation of the temperature with g over the ten gases measured cold enough, with the chance that a random order does as well (P1 and P3, which only give an upper limit, are tied);
2. interference: the theory of the six gases above g = 1 (run_full_interaction.py, one F and alpha, several strengths of the lattice vibrations, and each gas with its own F): local minimum of the
   resistance below 56 K, the range where it was fitted (warmer, k_B T comes close to the Fermi energy and the theory fails);
3. edge: holes below an energy edge do not move (run_mobility_edge.py), g_D set by the largest measured g, (kl)_c of B and of C, lattice vibrations with 1 and 2 times the published strength.
4. gate: the same temperature in one sample whose number of carriers is set by a gate, electrons in MoS2 one and two layers thick, measured without the contacts (Baugher et al., Nano Lett. 13, 4212 (2013),
   data/mos2_baugher2013.json). 'limit' says that the resistance is lowest at the warmest or the coldest point.
5. samples: two more one-layer MoS2 samples with a gate (Castillo Arvelo et al., Nanotechnology 34, 335202 (2023), data/mos2_castillo2023.json). Do samples of one material share one line? Difference between the
   samples of the g at which the best temperature steps to the next measured one; and is the Fermi energy the scale (at the crossover of M1, against the GaN gases)?
6. WSe2: holes in one gated sample of another material, measured with four contacts at 21 gate voltages (Stanley et al., arXiv:2012.02873, data/wse2_stanley2020.json).
7. ReS2 and WS2: electrons in one gated sample each (Pradhan et al., Nano Lett. 15, 8377 (2015), data/res2_pradhan2015.json; Ovchinnikov et al., arXiv:1408.4906, data/ws2_ovchinnikov2014.json, 50 to 250 K only).
8. MoSe2: electrons and holes in one gated two-layer sample, measured without contacts (Kim et al., arXiv:2610.09036, data/mose2_kim2026.json, 2 to 20 K), and g at the critical densities of the authors.
9. repulsion: the ratio of repulsion to kinetic energy r_s of the ten GaN gases (mass 1.9 m0, permittivity 10.4) and the rank correlation of the turning temperature with the density.
10. steepness: how many times the resistance rises between the turning temperature T* (middle of the points within 1.5 % of the lowest resistance) and T*/4, in all samples measured cold enough. Does stronger repulsion
   (fewer carriers) go with a steeper rise at the same g, as in the pair B and Wa?
11. scale: does the warm side set the scale of the turning temperature? For five gated samples: the temperature at which the resistance of a curve without a turning point (the best curve, or the first one above g_c) has risen to
   1.25, 1.5 or 2 times its lowest value, against the turning temperature at 0.3, 0.5 and 0.7 g_c, with g_c the g at which the turning point vanishes. For GaN the curves without a turning point are those of two GaN/AlN hole gases without Mg at the interface (Chaudhuri et al. 2019, data/gan_undoped_rt.json), other samples than the gases that turn.
12. warm rise: rise of the resistance of the GaN gases above their turning point against the published strength of the lattice vibrations (phonons.py), and an upper bound for vibrations in the MoSe2 holes (parameters of
   Babbar and Das Sarma, arXiv:2610.29260: 3.5 eV, 4.1e5 cm/s, 9.7e-7 g/cm^2, without screening; mass 1.26 m0 of Kim et al.).
   The electrons of MoSe2 are an exception: their best curve (46 in g) has risen 1.5 times by 11 K, but the curves at half g_c turn above 19 K, the warmest reading.
13. combine: can the turning temperature be calculated from the warm rise of the best curve and the cold rise of a poorer one, fitted below 0.55 T* only? For four usual laws of the cold rise. It cannot (factor 2 or more off).
14. bands: the g at which the turning point vanishes against the usual rule k_F l = 1, which depends on the number of spins and valleys.
usage: python3 scripts/run_turning.py -> results/turning.json (about 5 min)"""
import json
import os
import sys

import numpy as np
from scipy.optimize import brentq
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import phonons  # noqa: E402
import run_full_interaction as fi  # noqa: E402
import run_microscopic as rm  # noqa: E402
import run_mobility_edge as me  # noqa: E402

R = os.path.join(HERE, "..", "results")
r3 = lambda v: float("%.3g" % v)  # noqa: E731
COLD = ("B", "C", "D", "E", "P1", "P2", "P3", "P4", "Wa", "X1")


def order(low, n=200000, seed=1):
    g = np.array([low[k]["g"] for k in COLD])
    T = np.array([np.mean(low[k]["within 1.5 %"]) for k in COLD])
    T[[COLD.index("P1"), COLD.index("P3")]] = 10.0                        # still falling at the lowest temperature: lowest rank, tied
    r = spearmanr(g, T)[0]
    from scipy.stats import rankdata
    a, b = rankdata(g) - 5.5, rankdata(T) - 5.5
    rng, k = np.random.default_rng(seed), 0
    for _ in range(n):
        k += (rng.permutation(a) @ b) / np.sqrt(a @ a * (b @ b)) <= r + 1e-12
    low4 = [COLD.index(k) for k in ("C", "B", "X1", "Wa", "D")]
    return {"gases": len(COLD), "rank correlation": r3(r), "random orders that do as well": "%d of %d" % (k, n), "rank correlation, the five below g = 1.1": r3(spearmanr(g[low4], T[low4])[0])}


def local_minimum(n, gd, F, a, T=np.arange(5.0, 57.0, 1.5)):
    v = np.array(fi.model_R(n, T, gd, F, a))
    i = [j for j in range(1, len(T) - 1) if v[j] < v[j - 1] and v[j] <= v[j + 1]]
    return T[i[0]] if i else None


def interference():
    ph, out = json.load(open(os.path.join(R, "phonons.json"))), {}
    for s in ("0", "1", "2"):
        q = ph["strength"][s]
        phonons.STRENGTH = float(s)
        out["one F, vibrations x " + s] = {"F": q["F"], **{n: local_minimum(n, q["g_D"][n], q["F"], q["alpha"]) for n in fi.MET}}
    phonons.STRENGTH = 1.0
    out["own F"] = {n: local_minimum(n, v["g_D"], v["F"], 0.26) for n, v in ph["own F"].items()}
    return out


def edge(low):
    ef3, p3 = me.EXTRA["Patelli 860C"]["subbands"]["EF_heavy_at_measured_p_meV"], 9.1e12          # heavy-hole Fermi energy for X1, Wa: that of P3 scaled with the density
    ph = json.load(open(os.path.join(R, "phonons.json")))["edge"]
    T, out = np.arange(20.0, 401.0, 4.0), {}
    for n, p in (("B", None), ("C", None), ("X1", 8.9e12), ("Wa", 1.5e13), ("D", None)):
        ef, p = (rm.EF[n], rm.PDEN[n]) if p is None else (ef3 * p / p3, p)
        for k in "BC":
            klc = ph[k]["with"]["klc"]
            for s in (1.0, 2.0):
                def curve(gd):
                    return np.array([fi.H_E2 / (gd * me.frac(t, ef, klc * ef / gd)) + s * phonons.resistance(p, t) for t in T])
                gd = brentq(lambda v: fi.H_E2 / curve(v).min() - low[n]["g"], 0.2, 8)
                i = int(curve(gd).argmin())
                out.setdefault(n, {})["edge of %s, vibrations x %g" % (k, s)] = T[i] if i else None        # None: still falling at 20 K
    return out


def gate():
    d, out = json.load(open(os.path.join(HERE, "..", "data", "mos2_baugher2013.json"))), {}
    for s in ("one layer", "two layers"):
        for v, c in sorted(d[s].items(), key=lambda q: float(q[0])):
            c = np.array(c)
            i = int(c[:, 1].argmin())
            near = c[c[:, 1] < 1.015 * c[i, 1], 0]
            out.setdefault(s, {})[v + " V"] = {"g": r3(fi.H_E2 / c[i, 1]), "T_K": r3(c[i, 0]), "within 1.5 %": [r3(near.min()), r3(near.max())],
                                               "limit": "warmest" if near.max() > 290 and near.min() > 150 else "coldest" if near.min() < 6 else None, "rise to the coldest point": r3(c[0, 1] / c[i, 1])}
    return out


def samples():
    d = json.load(open(os.path.join(HERE, "..", "data", "mos2_castillo2023.json")))
    step = {n: {"%d to %d K" % (a[0], b[0]): r3((a[2] + b[1]) / 2) for a, b in zip(d[n], d[n][1:])} for n in ("M1", "M2")}
    both = [k for k in step["M1"] if k in step["M2"]]
    n, m, deg = d["printed"]["electron density at the crossing (cm^-2)"] * 1e-14, d["printed"]["effective mass"], d["printed"]["spin and valley"]
    ef = 2 * np.pi * 76.1996 * n / (deg * m)                               # hbar^2/m0 = 76.2 meV nm^2
    return {"g at which the best temperature steps": step, "largest difference between M1 and M2": r3(max(abs(step["M1"][k] - step["M2"][k]) for k in both)), "steps compared": both,
            "best temperature, range of g": {n_: d[n_] for n_ in ("M1", "M2")}, "Fermi energy (meV)": {"M1 at the crossover, g = 1.4": r3(ef), **{k: r3(rm.EF[k]) for k in ("D", "P2", "P4", "P1")}}}


def wse2():
    rows = []
    for c in json.load(open(os.path.join(HERE, "..", "data", "wse2_stanley2020.json")))["curves"]:
        c = np.array(c)
        i = int(c[:, 1].argmax())
        near = c[c[:, 1] > c[i, 1] / 1.015, 0]
        rows.append({"g": r3(c[i, 1]), "T_K": c[i, 0], "within 1.5 %": [near.min(), near.max()], "limit": "coldest" if i == 0 else None, "g at the coldest point over the largest": r3(c[0, 1] / c[i, 1])})
    return rows


def curves(cs, f, cold, warm):
    """best temperature of curves [[T, g], ...]; f: how close to the largest g counts as equal; cold, warm: ends of the data"""
    rows = []
    for c in cs:
        c = np.array(c, float)
        i = int(c[:, 1].argmax())
        near = c[c[:, 1] > c[i, 1] / f, 0]
        rows.append({"g": r3(c[i, 1]), "T_K": c[i, 0], "within the reading error": [near.min(), near.max()], "limit": "coldest" if near.min() <= cold else "warmest" if near.max() >= warm else None})
    return sorted(rows, key=lambda v: v["g"])


def more():
    a = json.load(open(os.path.join(HERE, "..", "data", "res2_pradhan2015.json")))["curves"]
    b = json.load(open(os.path.join(HERE, "..", "data", "ws2_ovchinnikov2014.json")))["curves"]
    return {"ReS2": curves(a.values(), 1.015, 20, 350), "WS2": curves(b, 1.025, 54, 248)}


def activated():
    """R = A T exp(D / T), used for insulators by Babbar and Das Sarma (arXiv:2610.29260), is lowest at T = D: D of B and C from the readings between 20 K and 0.62 times the turning temperature"""
    z = json.load(open(os.path.join(HERE, "..", "data", "zhang2026_fig3b_RT_digitized.json")))
    o = {}
    for n, top in (("B", 60), ("C", 80)):
        a = np.array([q for q in z[n] if 20 <= q[0] <= top])
        o[n] = {"D_K": r3(np.polyfit(1 / a[:, 0], np.log(a[:, 1] / a[:, 0]), 1)[0]), "readings": len(a), "up to (K)": top}
    return o


def mose2():
    d = json.load(open(os.path.join(HERE, "..", "data", "mose2_kim2026.json")))
    o = {}
    for k in ("holes", "electrons"):
        c = [[[T, 25.812807 / R] for T, R in v] for v in d[k].values()]
        o[k] = [dict(v, **{"density (1e12 cm^-2)": float(n)}) for n, v in zip(d[k], curves(c, 1.01, 2.15, 19.3))]      # both rise with the density
        n, mu = d["critical density of the authors (10^12 cm^-2)"][k], d["mobility there at 2 K (cm^2/Vs), their Sec. 6"][k]
        o["g at the critical density of the authors, %s, 2 K" % k] = r3(n * 1e12 * mu * 1.602177e-19 * 25812.807)
    return o


def repulsion(low):
    s = {"B": 2.9, "C": 4.7, "D": 9.6, "E": 12.0, "P1": 6.8, "P2": 7.0, "P3": 9.1, "P4": 7.4, "Wa": 15.0, "X1": 8.9}         # 1e12 cm^-2, Table S1
    aB = 0.0529177 * 10.4 / 1.9
    n = list(s)
    T = [low[k]["coldest point"] if low[k]["still falling"] else np.mean(low[k]["within 1.5 %"]) for k in n]
    q = spearmanr([s[k] for k in n], T)
    return {"r_s": {k: r3(1 / np.sqrt(np.pi * s[k] * 1e-2) / aB) for k in n}, "rank correlation of the turning temperature with the density": r3(q[0]), "chance of a random order this far from zero": r3(q[1])}


def steepness(low, f=4.0):
    d = lambda n: json.load(open(os.path.join(HERE, "..", "data", n)))  # noqa: E731

    def rise(T, g, t=None):
        T, g = np.array(T, float), np.array(g, float)
        T, g = T[np.argsort(T)], g[np.argsort(T)]
        if t is None:
            k = T[g > g.max() / 1.015]
            t = np.sqrt(k.min() * k.max())
            if k.max() >= 0.999 * T.max():
                return None
        if t / f < 0.97 * T.min() or g.min() <= 0:
            return None
        return {"g": r3(g.max()), "T*_K": r3(t), "rise": r3(g.max() / np.exp(np.interp(np.log(t / f), np.log(T), np.log(g))))}
    q = 25812.807
    b, w = np.array(d("zhang2026_fig3b_RT_digitized.json")["B"]), json.load(open(os.path.join(R, "wang_check.json")))["trace_20_100K"]
    o = {"B": rise(b[:, 0], q / b[:, 1]), "Wa": rise(w[0], [q / v for v in w[1]], np.sqrt(np.prod(low["Wa"]["within 1.5 %"])))}         # Wa: our trace ends at 100 K, so its turning range is taken from spacer_series.json
    o["MoSe2, holes"] = [v for v in (rise([p[0] for p in c], [1e-3 * q / p[1] for p in c]) for c in d("mose2_kim2026.json")["holes"].values()) if v]
    o["ReS2"] = [v for v in (rise(*zip(*c)) for c in d("res2_pradhan2015.json")["curves"].values()) if v]
    o["WSe2"] = [v for v in (rise(*zip(*c)) for c in d("wse2_stanley2020.json")["curves"]) if v]
    return o


def curve(T, g):
    T, g = np.array(T, float), np.array(g, float)
    return T[np.argsort(T)], g[np.argsort(T)]


def scale(low, m1):
    q = 25812.807
    d = lambda n: json.load(open(os.path.join(HERE, "..", "data", n)))  # noqa: E731
    b = d("mos2_baugher2013.json")
    S = {"MoSe2, holes": ([curve([p[0] for p in c], [1e-3 * q / p[1] for p in c]) for c in d("mose2_kim2026.json")["holes"].values()], (1.88, 2.32)),
         "WSe2": ([curve(*zip(*c)) for c in d("wse2_stanley2020.json")["curves"]], (0.479, 0.606)),
         "MoS2, two layers": ([curve([p[0] for p in c], [q / p[1] for p in c]) for c in b["two layers"].values()], (3.05, 6.77)),
         "ReS2": ([curve(*zip(*c)) for c in d("res2_pradhan2015.json")["curves"].values()], (4.05, 4.53)),
         "MoS2, one layer": ([curve([p[0] for p in c], [q / p[1] for p in c]) for c in b["one layer"].values()], (1.31, 1.43))}

    def warm(T, g, f):
        i = int(g.argmax())
        for a in range(i, len(T) - 1):
            if g[i] / g[a + 1] >= f:
                return r3(np.exp(np.interp(np.log(f), np.log(g[i] / g[a:a + 2]), np.log(T[a:a + 2]))))

    def turn(n, f):
        cs, gc = S[n]
        t = []
        if n == "MoS2, one layer":                     # the steps of sample M1 of Castillo et al., which are finer
            t = [((a + b_) / 2, T) for T, a, b_ in m1 if T not in (20, 300)]
        else:
            for T, g in cs:
                i = int(g.argmax())
                if 0 < i < len(T) - 1:
                    k = T[g > g[i] / 1.015]
                    t.append((g[i], np.sqrt(k.min() * k.max())))
        t = np.array(sorted(t))
        return r3(np.exp(np.interp(np.log(f * np.sqrt(gc[0] * gc[1])), np.log(t[:, 0]), np.log(t[:, 1]))))
    s, u = d("samples.json"), d("gan_undoped_rt.json")
    p3 = np.array(s["Patelli_SI_tables"]["860C"])
    five = [(low[n]["g"], np.sqrt(np.prod(low[n]["within 1.5 %"]))) for n in ("B", "C", "D", "P2", "P4", "Wa", "X1")]
    c = np.polyfit(np.log([v[0] for v in five]), np.log([v[1] for v in five]), 1)
    o = {"GaN": {"P3, R at 80 K over its lowest": r3(p3[-1, 1] / p3[:, 1].min()),
                "turning temperature at 0.3, 0.5, 0.7 g_c, line through seven gases": [r3(np.exp(np.polyval(c, np.log(f * np.sqrt(1.65 * 1.89))))) for f in (0.3, 0.5, 0.7)],
                "gases without Mg at the interface: g, temperatures at which R has risen to 1.25, 1.5, 2 times": {n: [r3(q / min(v[1] for v in u[n]))] + [warm(*curve([v[0] for v in u[n]], [q / v[1] for v in u[n]]), f) for f in (1.25, 1.5, 2.0)] for n in ("A", "B", "C2026")}}}
    tT = {n: [turn(n, f) for f in (0.3, 0.5, 0.7)] for n in S}
    tT["GaN"] = o["GaN"]["turning temperature at 0.3, 0.5, 0.7 g_c, line through seven gases"]
    o["turning temperature at 0.3, 0.5, 0.7 g_c"] = tT
    for rule, pick in (("best curve", max), ("first curve above g_c", min)):
        ref = {n: pick([c for c in S[n][0] if c[1].max() >= 0.999 * S[n][1][1]], key=lambda c: c[1].max()) for n in S}
        ref["GaN"] = curve([v[0] for v in u["A" if pick is max else "B"]], [q / v[1] for v in u["A" if pick is max else "B"]])
        for f in (1.25, 1.5, 2.0):
            w = {n: warm(*ref[n], f) for n in ref}
            k = [n for n in ref if w[n]]
            o["%s, risen to %g times" % (rule, f)] = {"T_K": w, "rank correlation with the turning temperature at 0.3, 0.5, 0.7 g_c": [r3(spearmanr([w[n] for n in k], [tT[n][j] for n in k])[0]) for j in range(3)]}
    # the electrons of MoSe2 as a seventh case: their curves at half g_c still improve at the warmest reading, so the turning temperature is a lower bound
    m = d("mose2_kim2026.json")
    best = {k: curve(*zip(*[(T, 1e-3 * q / R_) for T, R_ in list(m["best curves"][k].values())[0]])) for k in ("electrons", "holes")}
    half = [c for c in m["electrons"].values() if 1e-3 * q / min(v[1] for v in c) <= 0.55 * np.sqrt(3.23 * 4.13) + 0.01]
    w = {k: warm(*best[k], 1.5) for k in best}
    lo = min(min(half, key=lambda c: abs(1e-3 * q / min(v[1] for v in c) - 0.5 * np.sqrt(3.23 * 4.13))), key=lambda v: v[1])[0]
    o["best curves of MoSe2, 46 and 50 in g"] = {"g": {k: r3(best[k][1].max()) for k in best}, "risen to 1.5 times (K)": w, "electrons at half g_c turn at or above (K)": lo, "ratio, electrons, at least": r3(lo / w["electrons"])}
    return o


def bands():
    """the usual rule for the crossover, k_F l = 1 (Das Sarma and Hwang, Phys. Rev. B 89, 235423 (2014), Eqs. 1 to 5), means g = (spins x valleys) / 2; the g at which the turning point vanishes, divided by this.
    Counts: heavy holes in GaN 2; WSe2 2 (Stanley et al., supporting information, 12 layers); one-layer MoS2 4 (Castillo et al.); MoSe2 holes 2, electrons 12 (Kim et al.). Not known to us for the ReS2 and the two-layer MoS2 samples."""
    c = {"GaN": (2, (1.65, 1.89)), "WSe2": (2, (0.479, 0.606)), "MoS2, one layer": (4, (1.31, 1.43)), "MoSe2, holes": (2, (1.88, 2.32)), "MoSe2, electrons": (12, (3.23, 4.13))}
    o = {n: {"spins x valleys": k, "vanishes at g": list(g), "over the rule k_F l = 1": [r3(2 * v / k) for v in g]} for n, (k, g) in c.items()}
    m = np.array([np.sqrt(np.prod(v["over the rule k_F l = 1"])) for v in o.values()])
    o["mean (geometric) over the rule, typical factor off"] = [r3(np.exp(np.log(m).mean())), r3(np.exp(np.sqrt((np.log(m) ** 2).mean())))]
    n = [n for n, q in json.load(open(os.path.join(HERE, "..", "data", "mose2_kim2026.json")))["electrons"].items() if 25.812807 / min(v[1] for v in q) < 2.1]
    o["MoSe2 electrons at half g_c, Fermi temperature (K), from 5 K at 0.53e12 cm^-2 (Kim et al.)"] = [r3(5 * float(v) / 0.53) for v in n]
    return o


def combine():
    """can the turning temperature be calculated: warm factor of the best curve times the cold rise of a poorer curve, fitted to its readings below 0.55 of its turning temperature only"""
    from scipy.interpolate import PchipInterpolator
    q = 25812.807
    d = lambda n: json.load(open(os.path.join(HERE, "..", "data", n)))  # noqa: E731
    b, z, w, u, pt = d("mos2_baugher2013.json"), d("zhang2026_fig3b_RT_digitized.json"), json.load(open(os.path.join(R, "wang_check.json")))["trace_20_100K"], d("gan_undoped_rt.json"), d("samples.json")["Patelli_SI_tables"]
    S = {"MoSe2, holes": [curve([p[0] for p in c], [1e-3 * q / p[1] for p in c]) for c in d("mose2_kim2026.json")["holes"].values()],
         "WSe2": [curve(*zip(*c)) for c in d("wse2_stanley2020.json")["curves"]], "ReS2": [curve(*zip(*c)) for c in d("res2_pradhan2015.json")["curves"].values()],
         "MoS2, one layer": [curve([p[0] for p in c], [q / p[1] for p in c]) for c in b["one layer"].values()], "MoS2, two layers": [curve([p[0] for p in c], [q / p[1] for p in c]) for c in b["two layers"].values()],
         "GaN": [curve([p[0] for p in c], [q / p[1] for p in c]) for c in (z["B"], z["C"], z["D"], pt["780C"], pt["900C"])] + [curve(w[0], [q / v for v in w[1]])]}
    best = {n: max(S[n], key=lambda c: c[1].max()) for n in S}
    best["GaN"] = curve([p[0] for p in u["B"]], [q / p[1] for p in u["B"]])
    laws = {"power of T": (lambda T: np.log(T), None), "exp(E/T)": (lambda T: 1 / T, None), "ln T in g": (lambda T: np.log(T), "g"), "exp((E/T)^(1/3))": (lambda T: T ** (-1 / 3), None)}
    o = {}
    for law, (x, kind) in laws.items():
        a = []
        for n, cs in S.items():
            T, g = best[n]
            f = PchipInterpolator(np.log(T), np.maximum.accumulate(np.log(g.max() / g) * (np.arange(len(T)) >= g.argmax())))
            h = lambda t: f(np.log(np.clip(t, T.min(), T.max())))  # noqa: E731, B023
            for t, y in cs:
                k = y > y.max() / 1.015
                wa = n == "GaN" and len(t) == len(w[0])                                # Wa: scatter hides the turning point, middle of its range from "order" is used
                To = 92.2 if wa else np.sqrt(t[k].min() * t[k].max())
                if y.argmax() in (0, len(t) - 1) and not wa:
                    continue
                c = (t <= 0.55 * To) & (y > 0)                                    # a reading of 0 in ReS2 is below the resolution of the plot
                if c.sum() < 3:
                    continue
                r = -np.log(y[c]) - h(t[c])
                tt = np.geomspace(t.min(), min(T.max(), 3 * t.max()), 600)
                p = np.polyfit(x(t[c]), np.exp(-r) if kind else r, 1)
                v = np.polyval(p, x(tt))
                a.append((n, round(float(y.max()), 2), To, tt[((-np.log(np.maximum(v, 1e-9)) if kind else v) + h(tt)).argmin()]))
        l_ = np.log([v[3] / v[2] for v in a])
        o[law] = {"curves": len(a), "median, calculated over measured": r3(np.exp(np.median(l_))), "typical factor off (rms)": r3(np.exp(np.sqrt((l_ ** 2).mean()))), "within a factor of 1.5": int((abs(l_) < np.log(1.5)).sum())}
    return o


def warm_rise():
    d = lambda n: json.load(open(os.path.join(HERE, "..", "data", n)))  # noqa: E731
    z, s, o = d("zhang2026_fig3b_RT_digitized.json"), d("samples.json"), {}
    x, t = s["Zhang T 2025"], s["Patelli_SI_tables"]
    for n, p, v, a, b in (("B", 2.9e12, z["B"], 120, 140), ("D", 9.6e12, z["D"], 80, 140), ("E", 1.2e13, z["E"], 60, 100), ("P1", 6.8e12, t["pristine"], 48, 80), ("P2", 7.0e12, t["780C"], 48, 80), ("P3", 9.1e12, t["860C"], 48, 80),
                          ("P4", 7.4e12, t["900C"], 48, 80), ("X1", 8.9e12, x["X1"]["T_R_p_mu"], 138, 198), ("X4", 2.1e13, x["X4"]["T_R_p_mu"], 90, 198), ("X5", 8.1e12, x["X5"]["T_R_p_mu"], 90, 198)):
        v = np.array([q[:2] for q in v], float)
        m = float(np.interp(b, v[:, 0], v[:, 1]) - np.interp(a, v[:, 0], v[:, 1]))
        o[n] = {"from, to (K)": [a, b], "measured (ohm)": r3(m), "vibrations (ohm)": r3(phonons.resistance(p, b) - phonons.resistance(p, a)), "ratio": r3(m / (phonons.resistance(p, b) - phonons.resistance(p, a)))}
    c = np.array(d("mose2_kim2026.json")["holes"]["1.99"])
    hb, kB, e, M = 1.0545718e-34, 1.380649e-23, 1.602177e-19, 1.26 * 9.1093837e-31
    lam = (3.5 * e) ** 2 * M / (2 * np.pi * hb ** 2 * 9.7e-6 * 4.1e3 ** 2)
    i = int(c[:, 1].argmin())
    o["MoSe2 holes, 1.99e12 cm^-2"] = {"from, to (K)": [c[i, 0], c[-1, 0]], "measured (ohm)": r3(1e3 * (c[-1, 1] - c[i, 1])), "vibrations at most (ohm)": r3(M / (1.99e16 * e ** 2) * 2 * np.pi * lam * kB * (c[-1, 0] - c[i, 0]) / hb)}
    return o


if __name__ == "__main__":
    low = json.load(open(os.path.join(R, "spacer_series.json")))["data"]["lowest resistance"]
    o = {"order": order(low), "measured (K)": {n: low[n]["within 1.5 %"] for n in COLD}, "interference and interaction": interference(), "energy edge": edge(low), "one sample with a gate (MoS2)": gate(), "two more one-layer MoS2 samples": samples(), "one WSe2 sample with a gate": wse2(), "one sample each of ReS2 and WS2 with a gate": more(), "activated form, turning temperature": activated(), "electrons and holes of one MoSe2 sample": mose2(), "repulsion": repulsion(low), "rise of the resistance down to a quarter of the turning temperature": steepness(low), "warm rise of the resistance": warm_rise()}
    o["scale of the turning temperature"] = scale(low, o["two more one-layer MoS2 samples"]["best temperature, range of g"]["M1"])
    o["the usual rule for the crossover and the number of bands"] = bands()
    o["turning temperature calculated from the warm rise of the best curve and the cold rise of a poorer one"] = combine()
    json.dump(o, open(os.path.join(R, "turning.json"), "w"), indent=1)
    print(json.dumps(o, indent=0))
