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


if __name__ == "__main__":
    low = json.load(open(os.path.join(R, "spacer_series.json")))["data"]["lowest resistance"]
    o = {"order": order(low), "measured (K)": {n: low[n]["within 1.5 %"] for n in COLD}, "interference and interaction": interference(), "energy edge": edge(low), "one sample with a gate (MoS2)": gate(), "two more one-layer MoS2 samples": samples(), "one WSe2 sample with a gate": wse2(), "one sample each of ReS2 and WS2 with a gate": more(), "activated form, turning temperature": activated(), "electrons and holes of one MoSe2 sample": mose2(), "repulsion": repulsion(low), "rise of the resistance down to a quarter of the turning temperature": steepness(low)}
    json.dump(o, open(os.path.join(R, "turning.json"), "w"), indent=1)
    print(json.dumps(o, indent=0))
