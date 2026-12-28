"""Do clean gases lose conductance in the cold too? The loss k (g falls as (k/pi) ln T when heat is taken out) of gases that conduct better than the Mg-capped ones.

own: three clean gases of Yu et al. 2024 (g = 3.9, 8.4, 9.8 at 10 K; data/gan_heat_curves.json). A loss changes the resistance by about -(k/pi) R^2 ln T e^2/h, seven times more at the same scattering in the most resistive gas than in the best one, while heat adds the same scattering to each.
   So their three curves together fix k, without any input from the Mg-capped gases: R = (h/e^2) / (g_10 + (k/pi) ln(T/10 K)) + s H(T) w(T, p) / (e p), H free at each T, k the same in all three.
   s: 10 % for errors of density and size (one standard deviation, 5 and 30 % too); readings 1 %; w: heat part of the same shape in all (1), or with the share of vibrations that the holes can use when cold (phonons.bg, depends on the density; published sound velocity, 7963 m/s, and 5000 m/s).
chance: the same fit for 300 artificial sets made with k = 0, 0.47 and 0.88, 1 % random errors and 10 % scale errors: how often does a true 0.88 give a k as low as the measured one.
aln: seven GaN/AlN gases, R(T) - R(cold) = A(T) + B(T) R(cold) - (k/pi) R(cold)^2 ln(T/T_cold) e^2/h: is there a bend against R(cold), and which k does it ask for. Only the gas with Si and O (R = 9.9 kOhm) tells.
back: what a loss in the clean gases themselves (k = 0, 0.44, 0.88) would do to the heat part and with it to the k of the six Mg-capped gases with g > 1.
theory: loss that interference and repulsion give (run_full_interaction.g_full, F = -0.35 to -0.45) between 10 and 130 K in the three clean gases, as a straight line of g against ln T, and k_B T tau / hbar in them and in P1.
full: the full theory (interference with spin-orbit coupling 0.26 meV nm, repulsion with one constant F) in place of the logarithm, for the three clean gases alone: which F do they ask for. The heat part stays free at each T and the same in all three.
   Other settings: T up to 50, 90, 130 K, vibrations, the other reading of the formula, scale errors 5 and 30 %, density at each T, hole masses, one gas left out. The six Mg-capped gases give F = -0.414 (-0.376 with the other reading; run_clean_heat.py theory).
sets: can this fit tell F. 40 artificial sets each with F = -0.25, -0.33 and -0.41.
joint: the heat part that goes with F in the clean gases put into the fit of the six Mg-capped gases, until both agree.
usage: python3 scripts/run_clean_loss.py [own chance aln back theory full sets joint] -> results/clean_loss.json (about 15 min)"""
import json
import os
import sys

import numpy as np
from scipy.optimize import brentq, least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import phonons as ph  # noqa: E402
import run_clean_heat as ch  # noqa: E402

OUT = os.path.join(HERE, "..", "results", "clean_loss.json")
H, r3 = 25812.807, lambda v: float("%.3g" % v)
T, NAMES = ch.TY, ch.NAMES
R = np.array([ch._y[n]["R_ohm"] for n in NAMES], float)
P0 = np.array([ch._y[n]["p"][0] for n in NAMES])                              # 1e13 cm^-2, at 10 K
VAR = {"same shape": None, "vibrations, 7963 m/s": 7963.0, "vibrations, 5000 m/s": 5000.0}


def shape(t, v):
    if v is None:
        return np.ones((3, len(t)))
    return np.array([[ph.bg(q * 1e13, x, v) / ph.bg(7.5e12, x, v) for x in t] for q in P0])


def fit(r, hi, v=None, k=None, scale=0.10, read=0.01, keep=(0, 1, 2)):
    """r: resistances of the three gases at all T; k None: fitted. -> k, its error, chi^2"""
    m = T <= hi
    t, r, w, L, keep = T[m], r[:, m], shape(T[m], v), np.log(T[m] / 10) / np.pi, list(keep)

    def res(x):
        kk = x[-1] if k is None else k
        heat = np.exp(np.r_[x[6] - 3 * np.log(3), x[6:6 + len(t) - 1]])          # below 30 K as T^3
        q = H / np.maximum(np.exp(x[:3])[:, None] + kk * L, 0.05) + np.exp(x[3:6])[:, None] * w * heat * 1e3 / P0[:, None]
        return np.r_[(np.log(q / r) / read)[keep].ravel(), x[3:6] / scale]
    h0 = np.maximum(((r - r[:, :1]) * P0[:, None] / 1e3).mean(0), 0.02)[1:]
    s = least_squares(res, np.r_[np.log(H / r[:, 0]), 0, 0, 0, np.log(h0), [0.2] * (k is None)], x_scale="jac", max_nfev=300)
    if k is not None:
        return k, 0.0, 2 * s.cost
    return s.x[-1], np.sqrt(np.linalg.pinv(s.jac.T @ s.jac)[-1, -1]), 2 * s.cost


def own():
    o = {"g at 10 K": {n: r3(H / x[0]) for n, x in zip(NAMES, R)}}
    for lab, v in VAR.items():
        for hi in (90, 130, 170):
            for sc in (0.05, 0.10, 0.30):
                k, e, c = fit(R, hi, v, scale=sc)
                o["%s, up to %d K, scale %g %%" % (lab, hi, 100 * sc)] = {"k": [r3(k), r3(e)], "chi2": r3(c), "more for k = 0, 0.47, 0.88": [r3(fit(R, hi, v, q, sc)[2] - c) for q in (0, 0.47, 0.88)]}
    a = [w["k"][0] for q, w in o.items() if "scale" in q]
    o["k over all"] = [r3(min(a)), r3(np.median(a)), r3(max(a))]
    o["k without one gas (up to 130 K)"] = {lab: {n: [r3(x) for x in fit(R, 130, v, keep=[j for j in range(3) if j != i])[:2]] for i, n in enumerate(NAMES)} for lab, v in VAR.items()}
    return o


def chance(sets=300, seed=1):
    rng, o = np.random.default_rng(seed), {}
    for lab, v in VAR.items():
        real = fit(R, 130, v)[0]
        base = ch.MEAN * 1e3                                                   # heat part (1e-3 V s/cm^2)
        for k in (0, 0.47, 0.88):
            got = []
            for _ in range(sets):
                q = H / (H / R[:, :1] + k / np.pi * np.log(T / 10)) + np.exp(0.10 * rng.standard_normal((3, 1))) * shape(T, v) * base * 1e-3 / (ch.QE * P0[:, None] * 1e13)
                got.append(fit(q * np.exp(0.01 * rng.standard_normal(q.shape)), 130, v)[0])
            o["%s, true k = %g" % (lab, k)] = {"k found": [r3(np.mean(got)), r3(np.std(got))], "as low as measured (%.2f)" % real: r3(np.mean(np.array(got) <= real)), "as high as measured": r3(np.mean(np.array(got) >= real))}
    return o


def aln():
    import run_heat_law as hl
    G, c, o = hl.gases(), ch.js("gan_heat_curves.json")["Chaudhuri 2021"], {}
    D = {k: np.array(G[k][0], float) for k in ("Ch", "G1", "G2", "G3")}
    D.update({"C21 " + k: np.array(c[k]["T, R"], float) for k in "ABC"})
    cold = {k: v[v[:, 0] <= 21][np.argmin(v[v[:, 0] <= 21, 1])] for k, v in D.items()}
    for lab, names in {"all seven": list(D), "without the gas with Si and O": [k for k in D if k != "C21 A"]}.items():
        A, y, x0, Ts = [], [], [], (40, 60, 80, 100, 120, 140, 160, 180, 200)
        for i, t in enumerate(Ts):
            for n in names:
                if D[n][-1, 0] < t - 1:
                    continue
                v = np.zeros(2 * len(Ts) + 1)
                v[2 * i], v[2 * i + 1], v[-1] = 1, cold[n][1], -cold[n][1] ** 2 / H * np.log(t / cold[n][0]) / np.pi
                w = 1 / (0.03 * np.interp(t, *D[n].T))
                A.append(v * w), y.append((np.interp(t, *D[n].T) - cold[n][1]) * w)
        A, y = np.array(A), np.array(y)
        s = np.linalg.lstsq(A, y, rcond=None)[0]
        e = y - A @ s
        cov = np.linalg.inv(A.T @ A) * (e @ e) / (len(y) - len(s))
        s0 = np.linalg.lstsq(A[:, :-1], y, rcond=None)[0]
        o[lab] = {"k": [r3(s[-1]), r3(np.sqrt(cov[-1, -1]))], "misfit (%)": [r3(3 * np.sqrt(np.mean(e ** 2))), "without a bend", r3(3 * np.sqrt(np.mean((y - A[:, :-1] @ s0) ** 2)))]}
    o["g of the gas with Si and O at 20 K"] = r3(H / cold["C21 A"][1])
    return o


def back():
    C, was, o = ch.curves(), ch.MEAN.copy(), {}
    try:
        for k in (0, 0.44, 0.88):
            add = [ch.QE * q * 1e13 * (r - H / (H / r[0] + k / np.pi * np.log(T / 10))) for q, r in zip(P0, R)]
            ch.MEAN[:] = np.mean(add, 0)
            o["clean gases with k = %g" % k] = {"heat part at 50, 90, 130 K over the one used": [r3(ch.MEAN[i] / was[i]) for i in (2, 4, 6)],
                                                "six gases, a = 1": ch.fit(C, ch.SIX, 16, 130, a=1.0)["k"], "six gases, a free": {q: ch.fit(C, ch.SIX, 16, 130)[q] for q in ("a", "k")}}
    finally:
        ch.MEAN[:] = was
    return o


def theory():
    import run_full_interaction as rf
    o, m = {}, 1.9 * 9.1093837015e-31
    tau = {n: m / (ch.QE * ch.QE) / (q * 1e17) / r[0] for n, q, r in zip(NAMES, P0, R)}
    c = ch.curves()["P1"][0]
    tau["P1"] = m / ch.QE ** 2 / (ch.PD["P1"] * 1e4) / c[0, 1]
    o["k_B T tau / hbar at 10, 30, 100 K"] = {n: [r3(1.380649e-23 * t * x / 1.054571817e-34) for t in (10, 30, 100)] for n, x in tau.items()}
    ef = {n: 1.054571817e-34 ** 2 * np.pi * q * 1e17 / m / ch.QE * 1e3 for n, q in zip(NAMES, P0)}
    o["Fermi temperature (K)"] = {n: r3(e / 0.0861733) for n, e in ef.items()}
    t = np.geomspace(10, 130, 24)
    unit = ef["46 nm"] / rf.EF["P1"]
    o["check, unit of EF over meV"] = r3(unit)
    for F in (-0.35, -0.414, -0.45):
        d = {}
        for n in NAMES:
            f = lambda gd, x: rf.g_full(x, ef[n], gd, F, so=np.inf)[0]  # noqa: B023,E731
            g10 = H / R[NAMES.index(n), 0]
            gd = brentq(lambda q: f(q, 10.0) - g10, 0.5 * g10, 3 * g10)
            g = np.array([f(gd, x) for x in t])
            d[n] = {"Drude g": r3(gd), "k, 10 to 40 K": r3(np.pi * np.polyfit(np.log(t[t < 41]), g[t < 41], 1)[0]), "k, 10 to 130 K": r3(np.pi * np.polyfit(np.log(t), g, 1)[0])}
        o["F = %g" % F] = d
    return o


def surfaces(F, t, r, so=True, tvar="t_int", mass=1.9):
    """conductance of the three gases without heat, as a function of the Drude g and T"""
    import run_full_interaction as rf
    import run_microscopic as rm
    from scipy.interpolate import RectBivariateSpline
    S = []
    for i, n in enumerate(NAMES):
        rm.EF[n] = 1.054571817e-34 ** 2 * np.pi * P0[i] * 1e17 / (mass * 9.1093837015e-31) / ch.QE * 1e3
        rm.KF[n] = np.sqrt(2 * np.pi * P0[i] * 0.1)
        G = np.linspace(0.8 * H / r[i, 0], 1.7 * H / r[i, 0] + 1.6, 8)
        S.append(RectBivariateSpline(G, t, np.array([[rf.g_full(x, rm.EF[n], gd, F, so=rm.tau_so_ratio(n, gd, 0.26) if so else np.inf, tvar=tvar)[0] for x in t] for gd in G]), kx=3, ky=1))
    return S


def match(r, S, t, v=None, scale=0.10, keep=(0, 1, 2), warm=False):
    """-> chi^2, parameters, heat part (V s/cm^2)"""
    w, keep = shape(t, v), list(keep)
    P = np.array([ch._y[n]["p"] for n in NAMES])[:, :len(t)] if warm else P0[:, None]

    def parts(x):
        heat = np.exp(np.clip(np.r_[x[6] - 3 * np.log(3), x[6:]], -12, 8))        # 10 K tied to 30 K as T^3
        return np.array([S[i](np.exp(x[i]), t)[0] for i in range(3)]), np.exp(x[3:6])[:, None] * w * heat * 1e3 / P, heat

    def res(x):
        g, h, _ = parts(x)
        return np.r_[(np.log((H / np.maximum(g, 0.05) + h) / r) / 0.01)[keep].ravel(), x[3:6] / scale]
    h0 = np.maximum(((r - r[:, :1]) * P0[:, None] / 1e3).mean(0), 0.02)[1:]
    s = least_squares(res, np.r_[np.log(1.1 * H / r[:, 0]), 0, 0, 0, np.log(h0)], x_scale="jac", max_nfev=200)
    return 2 * s.cost, s.x, parts(s.x)[2] * 1e3 * ch.QE * 1e13


FS = np.arange(-0.48, -0.255, 0.01)


def scan(hi=130, v=None, scale=0.10, keep=(0, 1, 2), warm=False, **kw):
    t = T[T <= hi]
    c = np.array([match(R[:, T <= hi], surfaces(F, t, R[:, T <= hi], **kw), t, v, scale, keep, warm)[0] for F in FS])
    i = min(max(int(c.argmin()), 1), len(FS) - 2)
    a = np.polyfit(FS[i - 1:i + 2], c[i - 1:i + 2], 2)
    dof = len(keep) * len(t) - len(keep) - (len(t) - 1)
    near = FS[c <= c.min() + max(1, c.min() / dof)]
    return {"F": r3(-a[1] / 2 / a[0]), "range": [r3(near.min() - 0.005), r3(near.max() + 0.005)], "chi2 and degrees of freedom": [r3(c.min()), dof]}


def full():
    o = {"up to %d K, %s" % (hi, lab): scan(hi, v) for hi in (50, 90, 130) for lab, v in VAR.items()}
    o["other reading of the formula, up to 50 K"], o["other reading of the formula"] = scan(50, tvar="t_f"), scan(tvar="t_f")
    o["scale 5 %"], o["scale 30 %"], o["density at each T"], o["no spin-orbit coupling"] = scan(scale=0.05), scan(scale=0.30), scan(warm=True), scan(so=False)
    for m in (2.6, 1.61):
        o["mass %g" % m] = scan(mass=m)
    for i, n in enumerate(NAMES):
        o["without " + n] = scan(keep=[j for j in range(3) if j != i])
    x = match(R[:, T <= 130], surfaces(-0.414, T[T <= 130], R[:, T <= 130]), T[T <= 130])
    o["F = -0.414"] = {"chi2": r3(x[0]), "scale": [r3(q) for q in np.exp(x[1][3:6])], "heat part over the one used, 30 to 130 K": [r3(q) for q in x[2][1:] / ch.MEAN[1:7]]}
    o["no loss and no repulsion at all, chi2"] = r3(fit(R, 130, None, 0.0)[2])
    o["k = 0.88, chi2"] = r3(fit(R, 130, None, 0.88)[2])
    return o


def sets(number=40, seed=2):
    rng, t, o = np.random.default_rng(seed), T[T <= 130], {}
    S = {r3(F): surfaces(F, t, R[:, T <= 130]) for F in np.arange(-0.47, -0.24, 0.02)}
    for F0 in (-0.25, -0.33, -0.41):
        got = []
        for _ in range(number):
            r = np.array([H / S[F0][i](1.13 * H / R[i, 0], t)[0] + np.exp(0.1 * rng.standard_normal()) * ch.MEAN[T <= 130] / (ch.QE * P0[i] * 1e13) for i in range(3)])
            r = r * np.exp(0.01 * rng.standard_normal(r.shape))
            got.append(list(S)[int(np.argmin([match(r, s, t)[0] for s in S.values()]))])
        o["true F = %g" % F0] = {"found": [r3(np.mean(got)), r3(np.std(got))]}
    return o


def joint():
    import run_full_interaction as rf
    import run_microscopic as rm
    import run_scaling_theory as st
    cur, C, was, o = {k: v.copy() for k, v in st.curves().items()}, ch.curves(), ch.MEAN.copy(), {}
    cur["P3"] = C["P3"][0][C["P3"][0][:, 0] <= 56]
    rf.HEAT = lambda n, t: ch.resistance(ch.PD[n], t)
    try:
        for tvar in ("t_int", "t_f"):
            ch.MEAN[:] = was
            F, L = rf.fit(cur, rm.MET, alpha=0.26, mode="full", tvar=tvar)[0]["F"], []
            for _ in range(3):
                L.append(F)
                t = T[T <= 170]
                x = match(R[:, T <= 170], surfaces(F, t, R[:, T <= 170], tvar=tvar), t)
                ch.MEAN[:len(t)] = x[2]
                f = rf.fit(cur, rm.MET, alpha=0.26, mode="full", tvar=tvar)[0]
                F = f["F"]
            o[tvar] = {"F of the six gases, step by step": L + [F], "rms": f["rms_lnR"]}
    finally:
        rf.HEAT, ch.MEAN[:] = None, was
    return o


if __name__ == "__main__":
    out = json.load(open(OUT)) if os.path.exists(OUT) else {}
    F_ = {"own": own, "chance": chance, "aln": aln, "back": back, "theory": theory, "full": full, "sets": sets, "joint": joint}
    for part in sys.argv[1:] or F_:
        out[part] = F_[part]()
        json.dump(out, open(OUT, "w"), indent=1)
        print(part, json.dumps(out[part], indent=0)[:6000], flush=True)
