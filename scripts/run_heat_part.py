"""SUPERSEDED since 1.73.0 by run_heat_law.py. Part (own strength for D, E, P1 to P4) used the interference and interaction theory up to 104 K, where it does not hold (T must stay below about 30 to 50 K).
Kept for the record and for the check of the printed table of P3.

How much resistance does heat add in the Mg-capped gases, and what does this change?

(1) P3. Patelli et al. print resistance, Hall mobility and density. 1/(e p mu) should give the resistance. It does within 0.1 % for P1, P2 and P4, but not for P3: from 56 to 24 K its g rises by 16 % by the resistance and by 9 % by p times mu.
(2) warm rise. For each of the six gases above g = 1 the strength of the lattice vibrations (1 = published for undoped GaN/AlN, phonons.py) that gives its measured rise from 56 (P1 to P4) or 60 K (D, E) to 104 K, together with the theory of
    run_full_interaction.py. This is repeated with the fit below 60 K (F, and alpha free or held at the largest calculated value) until both agree. P3 from p mu. Out: strengths, change of g on cooling, calculated and measured.
(4) control. The same number for gases without Mg at the interface (undoped GaN on AlN, data/gan_undoped_rt.json, data/gan_aln_zhang2021.json): measured rise from 60 to 104 K over the published one, and for X4 and X5 (90 to 160 K, no colder data).
    cold: resistance at the lowest temperature. It orders the numbers, so heat adds more the more disordered a gas is.
(3) edge. X1 and Wa (g < 1) with the simple energy edge of run_mobility_edge.py and a free strength: misfit and temperature of the lowest resistance, against strength 1. B and C the same way.
usage: python3 scripts/run_heat_part.py -> results/heat_part.json (about 10 min)"""
import json
import os
import sys

import numpy as np
from scipy.optimize import brentq, least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import make_figures as mf  # noqa: E402
import phonons  # noqa: E402
import run_full_interaction as rf  # noqa: E402
import run_microscopic as rm  # noqa: E402
import run_microscopic_ext as x  # noqa: E402
import run_mobility_edge as me  # noqa: E402
import run_scaling_theory as st  # noqa: E402

OUT = os.path.join(HERE, "..", "results", "heat_part.json")
KEY = dict(P1="pristine", P2="780C", P3="860C", P4="900C")
TAB = st.SAMP["Patelli_SI_hall_vs_T"]
r3 = lambda v: float("%.3g" % v)  # noqa: E731


def from_p_mu(rows):
    """T, 1/(e p mu) (Ohm); density in cm^-3 of a 100 nm cap"""
    return np.array([[r[0], 1 / (1.602177e-19 * r[3] * 1e-5 * r[2])] for r in rows if r[2] and r[3]])


def warm(n):
    if n[0] == "P":
        a = from_p_mu(TAB[KEY[n]]) if n == "P3" else np.array([[r[0], r[1]] for r in TAB[KEY[n]] if r[1]], float)
        return a[(a[:, 0] >= 56) & (a[:, 0] <= 104)]
    a = np.array(mf.low_t_curves(150.0, 80.0)[n][0], float)
    a = a[np.argsort(a[:, 0])]
    return a[(a[:, 0] >= 60) & (a[:, 0] <= 104)]


def own_strength(alpha):
    cur = {n: v.copy() for n, v in st.curves().items()}
    q = dict(map(tuple, from_p_mu(TAB["860C"])))
    cur["P3"][:, 1] = [q[t] for t in cur["P3"][:, 0]]
    s, old = {n: 1.0 for n in rm.MET}, x.r_phonon
    x.r_phonon = lambda n, T: s[n] * phonons.resistance(rm.PDEN[n], T)
    for _ in range(6):
        o, p = rf.fit(cur, rm.MET, alpha=alpha, mode="full")
        for n in rm.MET:
            W = warm(n)
            T, target = np.array([W[0, 0], W[-1, 0]]), np.log(W[-1, 1] / W[0, 1])

            def f(v):
                s[n] = v
                r = rf.model_R(n, T, p[3][n], p[0], p[1], mode="full")
                return np.log(r[1] / r[0]) - target
            s[n] = brentq(f, -1, 15, xtol=0.02)
    ch = {}
    for n in rm.MET:
        c = cur[n][cur[n][:, 0] <= 60]
        m = rf.model_R(n, c[:, 0], p[3][n], p[0], p[1], mode="full")
        ch[n] = {"calculated (%)": r3(100 * (m[-1] / m[0] - 1)), "measured (%)": r3(100 * (c[-1, 1] / c[0, 1] - 1))}
    x.r_phonon = old
    return {"F": o["F"], "alpha (meV nm)": o["alpha_meV_nm"], "rms": o["rms_lnR"], "g_D": o["g_D"], "strength of the vibrations": {n: r3(v) for n, v in s.items()}, "change of g on cooling": ch}


def edge():
    d, ef3 = json.load(open(os.path.join(HERE, "..", "data", "samples.json"))), me.EXTRA["Patelli 860C"]["subbands"]["EF_heavy_at_measured_p_meV"] / 9.1e12
    c, D = mf.low_t_curves(150.0, 80.0), {}
    for n in "BC":
        a = np.array(c[n][0], float)
        a = a[np.argsort(a[:, 0])]
        D[n] = (a[a[:, 0] >= 30], rm.EF[n], rm.PDEN[n])
    D["X1"] = (np.array([[r[0], r[1]] for r in d["Zhang T 2025"]["X1"]["T_R_p_mu"] if r[1]], float), ef3 * 8.9e12, 8.9e12)
    D["Wa"] = (np.array(d["Wang 2026"]["RT_20_100K_every_5K"], float), ef3 * 1.5e13, 1.5e13)
    out = {}
    for n, (a, ef, p) in D.items():
        for lab, s0 in (("published strength", 1.0), ("strength free", None)):
            def model(q, T):
                g, k, s = np.exp(q[0]), q[1], s0 or np.exp(q[2])
                return np.array([25812.807 / (g * me.frac(t, ef, k * ef / g)) + s * phonons.resistance(p, t) for t in T])
            best = min((least_squares(lambda q: np.log(model(q, a[:, 0]) / a[:, 1]), [np.log(g0), k0] + ([] if s0 else [np.log(z)]), diff_step=1e-3)
                        for g0 in (0.6, 1.0, 1.6) for k0 in (0.8, 1.5, 2.2) for z in ((1,) if s0 else (1.5, 4.0))), key=lambda r: r.cost)
            T = np.arange(20.0, 401.0, 2.0)
            i = int(model(best.x, T).argmin())
            out.setdefault(n, {})[lab] = {"strength": r3(s0 or np.exp(best.x[2])), "(kl)_c": r3(best.x[1]), "rms (%)": r3(100 * np.sqrt(np.mean(best.fun ** 2))), "lowest resistance at (K)": r3(T[i])}
        out[n]["measured, lowest resistance at (K)"] = r3(a[a[:, 1].argmin(), 0])
    return out


def turning(q):
    """temperature of the lowest resistance of the six gases with these numbers (range within 1.5 %)"""
    T, old, out = np.arange(4.0, 101.0, 4.0), x.r_phonon, {}
    x.r_phonon = lambda n, t: q["strength of the vibrations"][n] * phonons.resistance(rm.PDEN[n], t)
    for n in rm.MET:
        R = rf.model_R(n, T, q["g_D"][n], q["F"], q["alpha (meV nm)"], mode="full")
        near = T[R < 1.015 * R.min()]
        out[n] = [r3(T[int(R.argmin())]), r3(near.min()), r3(near.max())]
    x.r_phonon = old
    return out


def control():
    D = lambda f: json.load(open(os.path.join(HERE, "..", "data", f)))  # noqa: E731
    u, z, X = D("gan_undoped_rt.json"), D("gan_aln_zhang2021.json"), D("samples.json")["Zhang T 2025"]
    T, n, mu = (np.array(z[k], float) for k in ("T_K", "Hall density (1e13 cm^-2)", "Hall mobility (cm^2/Vs)"))
    c = {"clean GaN/AlN (Chang et al.)": (np.array(u["C2026"], float), 4e13, 60, 104), "G3": (np.stack([T, 1 / (1.602177e-19 * n * 1e13 * mu)], 1), 4.7e13, 60, 104),
         "G1": (np.array(u["A"], float), 5e13, 60, 104), "G2": (np.array(u["B"], float), 5e13, 60, 104)}
    for k, p in (("X4", 2.12e13), ("X5", 8.07e12)):
        c[k] = (np.array([[r[0], r[1]] for r in X[k]["T_R_p_mu"] if r[1]], float), p, 90, 160)
    out = {}
    for k, (a, p, lo, hi) in c.items():
        q = np.interp([lo, hi], a[:, 0], a[:, 1])
        out[k] = {"from, to (K)": [lo, hi], "measured over published rise": r3((q[1] - q[0]) / (phonons.resistance(p, hi) - phonons.resistance(p, lo))), "cold": [r3(a[0, 0]), r3(a[0, 1])]}
    return out


if __name__ == "__main__":
    o = {"control": control(), "P1 to P4, g from p mu over g from R": {n: {"%g K" % r[0]: r3(r[1] * 1.602177e-19 * r[3] * 1e-5 * r[2]) for r in TAB[k] if r[1] and r[2] and r[3] and r[0] <= 80} for n, k in KEY.items()}, "edge": edge()}
    print(o["edge"], flush=True)
    for lab, a in (("alpha at the largest calculated value", 0.26), ("alpha at the smallest calculated value", 0.05), ("alpha free", None)):
        o[lab] = own_strength(a)
        o[lab]["lowest resistance at (K), range within 1.5 %"] = turning(o[lab])
        print(lab, o[lab], flush=True)
        json.dump(o, open(OUT, "w"), indent=1)
