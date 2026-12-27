"""SUPERSEDED since 1.76.0 by run_clean_heat.py for gases of low density: the curves of Yu et al. (2024) do not follow this law. Kept because its tables were cited in 1.73.0 to 1.75.0 and its helpers are used.
How much resistance does heat add to hole gases in GaN? One law for gases with and without Mg.

R(T) = R0 (1 + c T^2) + R_ph(T): R0 is the resistance of the cold gas (disorder), R_ph the lattice vibrations with the published strength (phonons.py, nothing fitted) and c ONE number for all gases.
gases: 12 gases of seven papers that are read warm enough: G1, G2 (Chaudhuri 2019), G3 (Z. Zhang 2021), Ch (Chang 2026) without Mg; P1 to P4 (Patelli 2026), X2 to X5 (T. Zhang 2025) with a Mg-doped cap. R0 from 0.16 to 14 kOhm, density 6e12 to 5e13 cm^-2.
models: the same data with other laws, each with one R0 per gas: vibrations alone, vibrations with one stronger strength, the same extra scattering rate in all gases, and the law; also with both powers free.
each: c of each gas alone. sensitivity: c for other windows, vibrations 0.7 and 1.3 times as strong, and without X2 and X3, whose Hall density is not understood.
new: gases that were not used (data/warm_gases_digitized.json): E at 100 to 200 K, Shao A and B, Pardon. R0 from the coldest point only, then the rest is predicted. Shao: the density rises by 14 % up to 180 K, so R p is compared.
cold: R0 from the warm part only (from 80 K up, E from 70 K), the law continued to the coldest point and compared with the resistance measured there. 1 means that heat explains the whole curve; more than 1 is extra resistance in the cold.
cold with stronger vibrations: the same if heat were vibrations with a strength fitted to each gas.
edge: gases with g < 1, energy edge of run_mobility_edge.py plus the law. patches: B and C with an uneven density as in run_hall_patches.py plus the law (R and Hall density together).
theory: fit of run_full_interaction.py to D, E, P1 to P4 up to 56 or 60 K plus the law. The theory holds only for T well below the Fermi energy, about 30 to 50 K here, so it is not used warmer than that. (Results/heat_part.json, 1.72.0, used it up to 104 K; that was wrong.)
share: heat at the temperature at which g is read in results/budget_xc.json, and the Drude g of B and C without it.
Not known: why the law holds. Interference between scattering at lattice vibrations and at disorder gives R0 T^2 (Reizer and Sergeev; Sergeev et al., cond-mat/0302278) and the right size at low density, but falls with density as 1/p, unlike c.
usage: python3 scripts/run_heat_law.py [fits cold edge patches theory share] -> results/heat_law.json (about 20 min)"""
import json
import os
import sys

import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import phonons  # noqa: E402

R, DATA = os.path.join(HERE, "..", "results"), os.path.join(HERE, "..", "data")
OUT = os.path.join(R, "heat_law.json")
H, QE = 25812.807, 1.602177e-19
C0, C1 = 2.0e-5, 2.4e-5                                     # 1/K^2: all 12 gases, and without X2 and X3
r3 = lambda v: float("%.3g" % v)  # noqa: E731
js = lambda f: json.load(open(os.path.join(DATA, f)))  # noqa: E731
ph = lambda p, t, k=1.0: k * np.array([phonons.resistance(p, x) for x in np.atleast_1d(t)])  # noqa: E731


def gases():
    """name: (T, R), density"""
    import make_figures as mf
    import run_scaling_theory as st
    u, z, s, G = js("gan_undoped_rt.json"), js("gan_aln_zhang2021.json"), js("samples.json")["Zhang T 2025"], {}
    G["Ch"], G["G1"], G["G2"] = (np.array(u["C2026"], float), 4e13), (np.array(u["A"], float), 5e13), (np.array(u["B"], float), 5e13)
    T, n, mu = (np.array(z[k], float) for k in ("T_K", "Hall density (1e13 cm^-2)", "Hall mobility (cm^2/Vs)"))
    G["G3"] = (np.stack([T, 1 / (QE * n * 1e13 * mu)], 1), 4.7e13)
    for k, key, p in (("P1", "pristine", 6.3e12), ("P2", "780C", 6.4e12), ("P3", "860C", 8.5e12), ("P4", "900C", 6.9e12)):
        G[k] = (np.array([[r[0], r[1]] for r in st.SAMP["Patelli_SI_hall_vs_T"][key] if r[1]], float), p)
    for k, p in (("X2", 1.9e13), ("X3", 2.0e13), ("X4", 2.12e13), ("X5", 8.07e12)):
        G[k] = (np.array([r[:2] for r in s[k]["T_R_p_mu"] if r[1]], float), p)
    c = mf.low_t_curves(210.0, 80.0)
    for k, p in (("D", 9.6e12), ("E", 1.2e13)):
        G[k] = (np.array(c[k][0], float), p)
    return {k: (a[np.argsort(a[:, 0])], p) for k, (a, p) in G.items()}


FIT = ("G1", "G2", "G3", "Ch", "P1", "P2", "P3", "P4", "X2", "X3", "X4", "X5")
MODELS = {"vibrations alone": (lambda q, R0, p, t, v: v, []), "one stronger strength of the vibrations": (lambda q, R0, p, t, v: q[0] * v, [3.0]),
          "same extra rate in all gases, T^n": (lambda q, R0, p, t, v: v + q[0] * 1e16 / p * (t / 100) ** q[1], [2.0, 2.0]),
          "c T^2 R0 without vibrations": (lambda q, R0, p, t, v: R0 * q[0] * (t / 100) ** 2, [0.2]), "c T^2 R0": (lambda q, R0, p, t, v: v + R0 * q[0] * (t / 100) ** 2, [0.2]),
          "c T^n R0^m": (lambda q, R0, p, t, v: v + 1e4 * q[0] * (R0 / 1e4) ** q[2] * (t / 100) ** q[1], [0.2, 2.0, 1.0])}


def fit(G, names, model, lo, hi, k=1.0):
    ex, k0 = MODELS[model]
    D = {n: G[n][0][(G[n][0][:, 0] >= lo) & (G[n][0][:, 0] <= hi)] for n in names}
    V = {n: ph(G[n][1], D[n][:, 0], k) for n in names}
    m = lambda q, i, n: np.exp(q[len(k0) + i]) + ex(q[:len(k0)], np.exp(q[len(k0) + i]), G[n][1], D[n][:, 0], V[n])  # noqa: E731
    f = lambda q: np.concatenate([np.log(m(q, i, n) / D[n][:, 1]) for i, n in enumerate(names)])  # noqa: E731
    s = least_squares(f, list(k0) + [np.log(D[n][0, 1] * 0.8) for n in names])
    return {"fitted": [r3(v) for v in s.x[:len(k0)]], "rms (%)": r3(100 * np.sqrt(np.mean(s.fun ** 2))), "R0 (kOhm)": {n: r3(np.exp(s.x[len(k0) + i]) / 1e3) for i, n in enumerate(names)}}


def fits(G):
    no = [n for n in FIT if n not in ("X2", "X3")]
    o = {"models, 12 gases, 90 to 205 K": {k: fit(G, FIT, k, 90, 205) for k in MODELS}, "models, without X2 and X3": {k: fit(G, no, k, 90, 205) for k in MODELS}}
    law = lambda *a, **b: (lambda r: {"c (1e-5/K^2)": r3(10 * r["fitted"][0]), "rms (%)": r["rms (%)"]})(fit(G, *a, **b))  # noqa: E731
    o["c, sensitivity"] = {"%s, %g to %g K, vibrations x %g" % (l, a, b, k): law(n, "c T^2 R0", a, b, k=k) for l, n in (("12 gases", FIT), ("without X2, X3", no)) for a, b, k in ((90, 205, 1), (60, 205, 1), (90, 160, 1), (90, 205, 0.7), (90, 205, 1.3))}
    o["c of each gas alone, 90 to 160 K"] = {n: law([n], "c T^2 R0", 90, 160) for n in FIT}
    w, new = js("warm_gases_digitized.json"), {}
    s = w["Shao A and B"]
    for n, T, Rm, p in (("E, 100 to 200 K", w["E, warm"]["T_K"], w["E, warm"]["R_ohm"], 1.2e13), ("Shao A", s["T_K"], s["A"]["R_ohm"], np.array(s["A"]["p_1e13"]) * 1e13), ("Shao B", s["T_K"], s["B"]["R_ohm"], np.array(s["B"]["p_1e13"]) * 1e13), ("Pardon", w["Pardon"]["T_K"], w["Pardon"]["R_ohm"], 5e12)):
        T, Rm, p = np.array(T, float), np.array(Rm, float), np.broadcast_to(p, len(T)).astype(float)
        y, v = Rm * p / p[0], np.array([phonons.resistance(q, t) * q / p[0] for q, t in zip(p, T)])
        new[n] = {"law over measured, c = %.1e" % c: [r3(u) for u in ((y[0] - v[0]) / (1 + c * T[0] ** 2) * (1 + c * T ** 2) + v) / y] for c in (C0, C1)}
        new[n]["vibrations alone over measured"] = [r3(u) for u in (y[0] - v[0] + v) / y]
        if len(T) > 2:
            a = least_squares(lambda q: (np.exp(q[0]) * (1 + q[1] * 1e-5 * T ** 2) + v) / y - 1, [np.log(y[0]), 2.0])
            new[n]["own c (1e-5/K^2)"], new[n]["rms (%)"] = r3(a.x[1]), r3(100 * np.sqrt(np.mean(a.fun ** 2)))
    o["new gases, R0 from the coldest point"] = new
    return o


def cold(G):
    import run_scaling_theory as st
    G, o = dict(G), {}
    G["P3, density times mobility"] = (np.array([[r[0], 1 / (QE * r[3] * 1e-5 * r[2])] for r in st.SAMP["Patelli_SI_hall_vs_T"]["860C"] if r[2] and r[3]]), 8.5e12)
    for n in ("Ch", "G3", "G1", "G2", "P3", "P3, density times mobility", "P1", "E", "P4", "P2", "D"):
        a, p = G[n]
        a = a[np.argsort(a[:, 0])]
        b = a[(a[:, 0] >= (70 if n == "E" else 80)) & (a[:, 0] <= (128 if n[0] == "P" else 104 if n in "DE" else 205))]
        d = {"largest g": r3(H / a[:, 1].min()), "coldest (K)": r3(a[0, 0]), "warm points": len(b)}
        cs = {}
        for c in (C0, C1):
            R0 = np.exp(np.mean(np.log((b[:, 1] - ph(p, b[:, 0])) / (1 + c * b[:, 0] ** 2))))
            cs[c] = a[:, 1] / (R0 * (1 + c * a[:, 0] ** 2) + ph(p, a[:, 0]))
        d["measured over law, coldest"] = [r3(cs[c][0]) for c in (C0, C1)]
        d["curve: T, measured over law with both c"] = [[r3(v) for v in a[:, 0]], [r3(v) for v in cs[C0]], [r3(v) for v in cs[C1]]]
        d["share of vibrations at the warm end"] = r3(ph(p, b[-1, 0])[0] / b[-1, 1])
        s = np.linalg.lstsq(np.c_[np.ones(len(b)), ph(p, b[:, 0])] / b[:, 1:2], np.ones(len(b)), rcond=None)[0]
        d["stronger vibrations: strength, measured over calculated, coldest"] = [r3(s[1]), r3(a[0, 1] / (s[0] + s[1] * ph(p, a[0, 0])[0]))]
        o[n] = d
    return o


def edge_gases():
    import make_figures as mf
    import run_microscopic as rm
    import run_mobility_edge as me
    s, o = js("samples.json"), {}
    ef3 = me.EXTRA["Patelli 860C"]["subbands"]["EF_heavy_at_measured_p_meV"] / 9.1e12                  # E_F per density, as for P3
    for n in "BC":
        a = np.array(mf.low_t_curves(150.0, 80.0)[n][0], float)
        a = a[np.argsort(a[:, 0])]
        o[n] = (a[a[:, 0] >= 30], rm.EF[n], rm.PDEN[n])
    o["X1"] = (np.array([r[:2] for r in s["Zhang T 2025"]["X1"]["T_R_p_mu"] if r[1]], float), ef3 * 8.9e12, 8.9e12)
    o["Wa"] = (np.array(s["Wang 2026"]["RT_20_100K_every_5K"], float), ef3 * 1.5e13, 1.5e13)
    return o


def edge():
    import run_mobility_edge as me
    T, o = np.arange(20, 401, 2.0), {}
    for n, (a, ef, p) in edge_gases().items():
        o[n] = {"measured, lowest resistance at (K)": r3(a[a[:, 1].argmin(), 0])}
        for lab, c in (("published vibrations", 0.0), ("law, c = 2.0e-5", C0), ("law, c = 2.4e-5", C1)):
            mod = lambda x, t: np.array([H / np.exp(x[0]) * (1 / me.frac(v, ef, x[1] * ef / np.exp(x[0])) + c * v * v) for v in t]) + ph(p, t)  # noqa: E731, B023
            f = min((least_squares(lambda x: np.log(mod(x, a[:, 0]) / a[:, 1]), [np.log(g), k], diff_step=1e-3) for g in (0.6, 1.0, 1.6) for k in (0.8, 1.5, 2.2)), key=lambda r: r.cost)  # noqa: B023
            m = mod(f.x, T)
            near = T[m < 1.015 * m.min()]
            o[n][lab] = {"g_D": r3(np.exp(f.x[0])), "(kl)_c": r3(f.x[1]), "rms (%)": r3(100 * np.sqrt(np.mean(f.fun ** 2))), "lowest resistance at (K)": r3(T[m.argmin()]), "within 1.5 % (K)": [r3(near.min()), r3(near.max())]}
        print(n, o[n], flush=True)
    return o


def patches():
    """B and C, R and Hall density together from 30 K up: uneven gas with an energy edge, R = R_network + c T^2 R_network(no edge) + vibrations"""
    import run_hall_patches as hp
    import run_microscopic as rm
    o = {}
    raw = {n: dict(map(tuple, v)) for n, v in js("zhang2026_fig3b_RT_digitized.json").items() if n in ("B", "C")}
    for n in "BC":
        EF = hp.EX[hp.KEY[n]]["subbands"]["EF_heavy_at_measured_p_meV"]
        for lab, c in (("published vibrations", 0.0), ("law, c = 2.0e-5", C0)):
            def run(x, Ts, seeds, L=128):
                gd, k, s = np.exp(x)
                Rn, P = hp.patchy_edge_gas(gd, k, s, EF, Ts, L=L, seeds=seeds)  # noqa: B023
                R0 = hp.patchy_edge_gas(gd, 1e-6, s, EF, [30.0], L=L, seeds=seeds)[0][0] if c else 0.0  # noqa: B023
                return Rn + c * np.array(Ts) ** 2 * R0 + ph(rm.PDEN[n], Ts), P  # noqa: B023
            Ts = [T for T in hp.PH[n] if 30 <= T <= 100]
            Rm, pm = np.array([raw[n][T] for T in Ts]), np.array([hp.PH[n][T] / hp.PH[n][100] for T in Ts])

            def res(x):
                Rc, P = run(x, Ts, range(1, 4))  # noqa: B023
                return np.concatenate([np.log(Rc / Rm), np.log(P / P[-1] / pm)[:-1]])  # noqa: B023
            f = least_squares(res, np.log([0.85 if n == "B" else 0.65, 1.8, 0.8]), diff_step=1e-2, max_nfev=12)
            Rc, P = run(f.x, [20.0, 100.0], range(1, 4))
            o["%s, %s" % (n, lab)] = {"g_D, (kl)_c, s": [r3(v) for v in np.exp(f.x)], "rms (%)": r3(100 * np.sqrt(np.mean(f.fun ** 2))), "points": len(f.fun), "Hall density at 20 K over 100 K, not fitted": r3(P[0] / P[1]),
                                      "measured": r3(hp.PH[n][20] / hp.PH[n][100]), "R at 20 K over measured": r3(Rc[0] / raw[n][20])}
            print(n, lab, o["%s, %s" % (n, lab)], flush=True)
    return o


def theory():
    import run_full_interaction as rf
    import run_microscopic as rm
    import run_scaling_theory as st
    old, o = rf.model_R, {}
    cur = {k: v.copy() for k, v in st.curves().items()}
    pm = {r[0]: 1 / (QE * r[3] * 1e-5 * r[2]) for r in st.SAMP["Patelli_SI_hall_vs_T"]["860C"] if r[2] and r[3]}
    try:
        for c in (0.0, C0, C1):
            rf.model_R = lambda n, Ts, gd, F, alpha, klc=None, **kw: old(n, Ts, gd, F, alpha, klc, **kw) + c * np.asarray(Ts, float) ** 2 * H / gd  # noqa: B023
            for P3 in ("P3 by resistance", "P3 by density times mobility"):
                if "density" in P3:
                    cur["P3"] = np.array([[t, pm[t]] for t in cur["P3"][:, 0]])
                for al in (0.26, 0.05):
                    f, p = rf.fit(cur, rm.MET, alpha=al, mode="full")
                    d = {}
                    for n in rm.MET:
                        a = cur[n][cur[n][:, 0] <= 60]
                        m = rf.model_R(n, a[:, 0], p[3][n], p[0], p[1], mode="full")
                        d[n] = [r3(100 * (m[-1] / m[0] - 1)), r3(100 * (a[-1, 1] / a[0, 1] - 1))]
                    o["c = %.1e, alpha = %g, %s" % (c, al, P3)] = {"F": f["F"], "rms": f["rms_lnR"], "g_D": f["g_D"], "change of g on cooling (%), calculated and measured": d}
            cur["P3"] = st.curves()["P3"].copy()
    finally:
        rf.model_R = old
    return o


def share():
    """heat at the temperature at which g is read, share of the measured resistance; for B and C the Drude g without it"""
    import run_budget_xc as bx
    b, P, o = json.load(open(os.path.join(R, "budget_xc.json"))), {"B": 2.9, "C": 4.7, "D": 9.6, "E": 12.0, "P1": 6.3, "P2": 6.4, "P3": 8.5, "P4": 6.9}, {}
    th = json.load(open(OUT)).get("theory", {}).get("c = 2.0e-05, alpha = 0.26, P3 by resistance", {}).get("g_D", {})
    for n, p in P.items():
        k, T = {"D": "D, AlN below"}.get(n, n), bx.TREAD[n]
        gm = b[k]["g_measured"]
        v = phonons.resistance(p * 1e12, T) / H * gm
        if n in "BC":
            lat = (1 - v) * C0 * T * T / (1 + C0 * T * T)                       # share of c T^2 R0, all of the rest taken as R0
            g = gm / (1 - v - lat)
            d = [g + 0.51, g + 0.95]
            a = b[n]["g_all"]
            o[n] = {"T (K)": T, "share of heat": r3(v + lat), "Drude g": [r3(q) for q in d], "calculated over Drude g": [r3(a[0] / d[1]), r3(a[1] / d[0])],
                    "missing small centres (1e12 cm^-2)": [r3(max(np.pi * p / 2 * (1 / d[1] - 1 / a[0]), 0)), r3(max(np.pi * p / 2 * (1 / d[0] - 1 / a[1]), 0))]}
        else:
            o[n] = {"T (K)": T, "share of heat": r3(v + C0 * T * T * gm / th[n]), "Drude g": th[n]}
    return o


if __name__ == "__main__":
    o, G = json.load(open(OUT)) if os.path.exists(OUT) else {}, gases()
    for k in sys.argv[1:] or ("fits", "cold", "edge", "patches", "theory", "share"):
        o[k] = {"fits": lambda: fits(G), "cold": lambda: cold(G), "edge": edge, "patches": patches, "theory": theory, "share": share}[k]()
        json.dump(o, open(OUT, "w"), indent=1)
        print(k, json.dumps(o[k])[:9000], flush=True)
