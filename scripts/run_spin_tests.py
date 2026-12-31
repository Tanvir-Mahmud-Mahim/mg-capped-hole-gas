"""How firm is the theory with the computed spin rates (run_spin_mixing.py, run_spin_theory.py).

well: spin rates against the density of the gas, from a simple self-consistent well (field e p / epsilon at a barrier of 0.17 eV, weaker inside the gas as the holes hide it), checked against the rates from the full profiles
   of the samples; then for the three clean gases of Yu et al. and the poor gas without Mg (GaN on AlN, step 0.8 eV, 5e13 or 2.3e13 holes).
transport: the collision rate of the model against the rate that enters the resistance (1 - cos of the turn), for point scatterers and for charges.
vary: F and misfit of the six gases, without and with spin turning: one gas left out, 0.75 and 1.25 times the heat, masses 1.61 and 2.6, the other reading of the repulsion formula , the repulsion not weaker at low conductance, P2 only from 16 K.
clean: which F the three clean gases ask for (as run_clean_loss.py full), with spin turning.
poor: the loss k of the poor gas without Mg.
fade: does the theory expect a smaller loss in better conductors.
turn: where the theory puts the turns of P1 and P3.
p1: P1 at 8 K, from its printed Hall mobility and density, a reading that no fit used.
field: change of g in a field at 4.4 K in P2 and P3.
usage: python3 scripts/run_spin_tests.py [well transport vary clean poor fade turn p1 field] -> results/spin_tests.json"""
import json
import os
import sys

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq
from scipy.special import digamma

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_clean_heat as ch  # noqa: E402
import run_microscopic as rm  # noqa: E402
import run_spin_mixing as sm  # noqa: E402
import run_spin_theory as t  # noqa: E402

OUT = os.path.join(HERE, "..", "results", "spin_tests.json")
r3 = t.r3
FS = t.fit


def simple(p, step=0.17, eps=9.5, lo=-6.0, hi=10.0, dz=0.1):
    """valence band edge of a self-consistent well for p holes (cm^-2), one heavy band, mass 1.9 along z"""
    z = np.arange(lo, hi + 1e-9, dz)
    N, p = len(z), p * 1e-14                                     # nm^-2
    c = 0.0380998 / 1.9
    K = c * (2 * np.eye(N) - np.eye(N, k=1) - np.eye(N, k=-1)) / dz ** 2
    n = np.where(z > 0, np.exp(-z / 1.0), 0)
    e_eps = 18.0951 / eps                                         # e/eps0 in V nm
    U = None
    for _ in range(200):
        n = n / (n.sum() * dz)
        F = e_eps * p * (1 - np.cumsum(n) * dz)                    # field left after the holes nearer to the barrier
        V = np.cumsum(F) * dz
        V -= np.interp(0, z, V)
        new = np.where(z < 0, step, 0) + np.where(z > 0, V, 0)
        U = new if U is None else 0.7 * U + 0.3 * new
        _, v = eigh(K + np.diag(U), subset_by_index=[0, 0])
        n = v[:, 0] ** 2 / dz
    return z, -U, n


def w_of(p, step=0.17, k=None):
    z, Ev, _ = simple(p, step)
    sm.PROF["_"] = (z, Ev, None)
    kf = np.sqrt(2 * np.pi * p * 1e-14) if k is None else k
    psi, zz, e = sm.gas("_", k=kf)
    return np.sort(np.array([v.real for v in sm.rates(psi, np.ones(len(zz)))[1:4]])), e[1] - e[0]


def well():
    o = {"samples: simple well, full profile": {}}
    for n in rm.MET:
        a = w_of(rm.PDEN[n])
        o["samples: simple well, full profile"][n] = [[r3(v) for v in a[0]], [r3(v) for v in sorted(t.W[n])]]
    o["against density (1e13)"] = {}
    for p in (0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5, 0.6, 0.75, 0.9, 1.0, 1.25, 1.5, 2.0, 3.0, 5.0):
        a = w_of(p * 1e13)
        o["against density (1e13)"]["%g" % p] = [r3(v) for v in a[0]] + [r3(a[1])]
    for lab, p in (("clean 46 nm", ch._y["46 nm"]["p"][0]), ("clean 26 nm", ch._y["26 nm"]["p"][0]), ("clean 16 nm", ch._y["16 nm"]["p"][0])):
        a = w_of(p * 1e13, 0.2)
        o[lab] = {"p (1e13)": p, "rates": [r3(v) for v in a[0]], "splitting (meV)": r3(a[1])}
    for p in (2.3, 5.0):
        a = w_of(p * 1e13, 0.8)
        o["GaN on AlN, %g" % p] = {"p (1e13)": p, "rates": [r3(v) for v in a[0]], "splitting (meV)": r3(a[1])}
    return o


def transport():
    o = {}
    for n in ("E", "P2", "P3"):
        psi, zz, _ = sm.gas(n)
        N = len(psi)
        th = 2 * np.pi * np.arange(N) / N
        M = np.einsum("ambz,cnbz->acmnz", psi.conj(), psi, optimize=True)
        S = (abs(M) ** 2).sum((2, 3, 4))[:, 0] / 2                       # probability to turn by th
        q = 2 * rm.KF[n] * np.abs(np.sin(th / 2))
        r = {}
        for lab, f in (("points", np.ones(N)), ("charges, hidden over 1 / nm", 1 / (q + 1.0) ** 2), ("charges, hidden over 3 / nm", 1 / (q + 3.0) ** 2)):
            tr = (S * f * (1 - np.cos(th))).sum() / (S * f).sum()
            a = sm.rates(psi, np.ones(len(zz)), vq=lambda x: np.interp(np.mod(x, 2 * np.pi), np.r_[th, 2 * np.pi], np.r_[f, f[0]]))
            r[lab] = {"transport over all collisions": r3(tr), "spin rates over transport rate": [r3(v.real / tr) for v in a[1:4]]}
        o[n] = r
    return o


def vary():
    import zna_full as z
    six, low = t.curves()
    o = {}

    def two(lab, cur=six, names=None):
        names = names or [n for n in rm.MET if n in cur]
        a, b = FS(cur, names, m=0.0), FS(cur, names)
        o[lab] = {"F": [a["F"], b["F"]], "rms (%)": [a["rms (%)"], b["rms (%)"]]}
        print(lab, o[lab], flush=True)
    two("as in the papers")
    for n in rm.MET:
        two("without " + n, names=[m for m in rm.MET if m != n])
    s = dict(six)
    s["P2"] = s["P2"][s["P2"][:, 0] >= 12]
    two("P2 from 16 K", s)
    was, ef, W0, z0 = ch.MEAN.copy(), dict(rm.EF), {k: v.copy() for k, v in t.W.items()}, z.delta_g
    try:
        for a in (0.75, 1.25):
            ch.MEAN[:] = was * a
            two("heat x %g" % a)
        ch.MEAN[:] = was
        for m in (1.61, 2.6):
            rm.EF.update({k: v * 1.9 / m for k, v in ef.items()})
            two("mass %g" % m)
        rm.EF.update(ef)
        z.delta_g = lambda *a, **k: z0(*a, tvar="t_f", **k)
        two("other reading of the formula")
        for lab in ("cap", "barrier", "interface"):
            z.delta_g = z0
            t.W.update({n: np.array(t.MIX[n][lab]["three spin rates, collisions only"]) for n in rm.MET})
            two("scatterers in the " + lab)
        t.W.update(W0)
        t.LAW = False
        two("logarithm of the repulsion not weaker")
    finally:
        ch.MEAN[:], z.delta_g, t.LAW = was, z0, True
        rm.EF.update(ef)
        t.W.update(W0)
    b = [v["F"][1] for k, v in o.items() if "not weaker" not in k]
    o["F with spin turning, lowest and highest"] = [min(b), max(b)]
    return o


def rates_for(o, lab, ef, gd):
    v = o[lab]
    return np.array(v["rates"]) + (v["splitting (meV)"] / (2 * ef / gd)) ** 2 * np.array([1, 0.5, 0.5])


def ef_of(p, m=1.9):
    return 2.3948e-12 * p * 1e13 / m


def clean():
    """the scan of run_clean_loss.py, its conductance from g_theory"""
    import run_clean_loss as cl
    from scipy.interpolate import RectBivariateSpline
    d, o = json.load(open(OUT))["well"], {}

    def surfaces(F, tt, r, spin=True):
        S = []
        for i, n in enumerate(cl.NAMES):
            e, G = ef_of(cl.P0[i]), np.linspace(0.8 * ch.H / r[i, 0], 1.7 * ch.H / r[i, 0] + 1.6, 8)
            w = lambda gd: rates_for(d, "clean " + n, e, gd) if spin else np.zeros(3)  # noqa: B023,E731
            S.append(RectBivariateSpline(G, tt, np.array([[t.g_theory(x, e, gd, F, w(gd))[0] for x in tt] for gd in G]), kx=3, ky=1))
        return S
    was, cl.surfaces, cl.FS = cl.surfaces, surfaces, np.arange(-0.48, -0.255, 0.02)
    try:
        for spin in (False, True):
            for hi in (50, 90, 130):
                o["%s spin turning, up to %d K" % ("with" if spin else "without", hi)] = cl.scan(hi, spin=spin)
    finally:
        cl.surfaces = was
    return o


H_OVER = ch.H


def poor():
    d = json.load(open(OUT))["well"]
    G = np.array(ch.js("gan_heat_curves.json")["Chaudhuri 2021"]["A"]["T, R"], float)
    G = G[np.argsort(G[:, 0])]
    q = json.load(open(os.path.join(HERE, "..", "results", "spin_theory.json")))
    F6, F0 = q["six gases, computed"]["F"], q["six gases, no link"]["F"]
    o, TT = {"F": F6}, np.array([20, 30, 40, 60, 80, 100.0])
    for p in (2.3, 5.0):
        e = ef_of(p)
        for lab, on, F in (("without", 0, F0), ("with", 1, F6)):
            f = lambda gd, x: t.g_theory(x, e, gd, F, on * rates_for(d, "GaN on AlN, %g" % p, e, gd))[0]  # noqa: B023,E731
            gd = brentq(lambda g: f(g, 20.0) - H_OVER / G[0, 1], 1.3, 9)  # noqa: B023
            o["%g, %s spin turning" % (p, lab)] = {"Drude g": r3(gd), "k, 20 to 100 K": r3(np.pi * np.polyfit(np.log(TT), [f(gd, x) for x in TT], 1)[0])}
    return o


def fade():
    """size of the loss, slope of g against ln T from 16 to 60 K (times pi), that the theory expects of ten gases above g = 1, one F for all; each gas gets its density and its g without heat at 40 K"""
    import run_clean_loss as cl
    import run_common_loss as c
    from scipy.stats import spearmanr
    d = json.load(open(OUT))["well"]
    fits = json.load(open(os.path.join(HERE, "..", "results", "spin_theory.json")))
    k_own = json.load(open(os.path.join(HERE, "..", "results", "common_loss.json")))["data"]["logarithm"]["loss c"]
    TT, o = np.geomspace(16, 60, 12), {}
    for lab, on in (("six gases, no link", 0), ("six gases, computed", 1)):
        F, r = fits[lab]["F"], {}
        for n in ("D", "P2", "P4", "P1", "E", "P3", "poor, no Mg") + cl.NAMES[::-1]:
            if n in rm.MET:
                T, R, p = c.D[n]
                g40, e, w = ch.H / (np.interp(40, T, R) - ch.resistance(p, 40)), rm.EF[n], lambda gd: on * t.spin_rates(n, gd)  # noqa: B023,E731
            elif n[0] == "p":
                A = np.array(ch.js("gan_heat_curves.json")["Chaudhuri 2021"]["A"]["T, R"], float)
                g40, e = ch.H / A[np.argsort(A[:, 0])][0, 1] + 0.3 / np.pi * np.log(2), ef_of(5.0)
                w = lambda gd: on * rates_for(d, "GaN on AlN, 5", e, gd)  # noqa: B023,E731
            else:
                i = cl.NAMES.index(n)
                g40, e = ch.H / cl.R[i, 0], ef_of(cl.P0[i])
                w = lambda gd: on * rates_for(d, "clean " + n, e, gd)  # noqa: B023,E731
            f = lambda gd, x: t.g_theory(x, e, gd, F, w(gd))[0]  # noqa: B023,E731
            gd = brentq(lambda q: f(q, 40.0) - g40, 0.6 * g40, g40 + 3)  # noqa: B023
            r[n] = {"g at 40 K": r3(g40), "k": r3(np.pi * np.polyfit(np.log(TT), [f(gd, x) for x in TT], 1)[0])}
        o[lab] = r
        o[lab + ", rank correlation of k with g"] = r3(spearmanr([v["g at 40 K"] for v in r.values()], [v["k"] for v in r.values()])[0])
        o[lab + ", rank correlation with the fitted k of six gases"] = r3(spearmanr([r[n]["k"] for n in rm.MET], [k_own[n] for n in rm.MET])[0])
    return o


def turn():
    a = json.load(open(os.path.join(HERE, "..", "results", "spin_theory.json")))
    o, TT = {}, np.r_[np.arange(1, 10, 0.5), np.arange(10, 60, 1.0)]
    for lab in ("six gases, no link", "six gases, computed"):
        f = a[lab]
        for n in ("P1", "P3", "P2", "P4", "E", "D"):
            w = t.spin_rates(n, f["g_D"][n], f["m"])
            r = [H_OVER / t.g_theory(x, rm.EF[n], f["g_D"][n], f["F"], w)[0] + ch.resistance(ch.PD[n], x) for x in TT]
            o["%s, %s, lowest resistance at (K)" % (lab, n)] = r3(TT[int(np.argmin(r))])
    return o


def p1():
    """g without heat at 8 K less that at 16 K. The 8 K resistance is 1/(e p mu) of their Hall table, which gives the printed resistance within 0.1 % at the other temperatures (run_spin_limit.py)"""
    import run_spin_limit as sl
    a = json.load(open(os.path.join(HERE, "..", "results", "spin_theory.json")))
    d = sl.data()["P1"]
    g = [ch.H / (np.interp(T, *d.T) - ch.resistance(ch.PD["P1"], T)) for T in (8.0, 16.0)]
    o = {"measured": r3(g[0] - g[1]), "error if each reading is known to 0.5 %": r3(0.005 * np.sqrt(2) * g[1])}
    for lab in ("six gases, no link", "six gases, computed"):
        f = a[lab]
        w = t.spin_rates("P1", f["g_D"]["P1"], f["m"]) * (1.0 if f["m"] else 0.0)
        h = [t.g_theory(T, rm.EF["P1"], f["g_D"]["P1"], f["F"], w)[0] for T in (8.0, 16.0)]
        o[lab] = r3(h[0] - h[1])
    return o


def field():
    a = json.load(open(os.path.join(HERE, "..", "results", "spin_theory.json")))
    o = {}
    for lab in ("six gases, no link", "six gases, computed"):
        f = a[lab]
        for n in ("P2", "P3"):
            gd = f["g_D"][n]
            w = t.spin_rates(n, gd, f["m"]) * (1.0 if f["m"] else 0.0)
            x = 1 / t.g_theory(4.4, rm.EF[n], gd, f["F"], w)[1]
            Btr = 1.054571817e-34 / (2 * 1.602177e-19 * (gd / rm.KF[n] * 1e-9) ** 2)
            L = lambda y, b: digamma(0.5 + (1 + y) / b) - digamma(0.5 + y / b)  # noqa: E731
            c0 = -(np.sum(np.log1p(1 / (x + w))) - np.log1p(1 / x)) / 2 / np.pi
            B = np.geomspace(0.005, 14, 500)
            dg = np.array([-(sum(L(x + v, b) for v in w) - L(x, b)) / 2 / np.pi - c0 for b in B / Btr])
            i = int(np.argmin(dg))
            o["%s, %s" % (lab, n)] = {"tau/tau_phi": r3(x), "spin rates": [r3(v) for v in w], "field of the lowest g (T)": r3(B[i]) if dg[i] < -1e-4 else None, "change there": r3(min(dg[i], 0)),
                                      "change of g at 0.3, 1, 3, 9 T": [r3(np.interp(b, B, dg)) for b in (0.3, 1, 3, 9)]}
    return o


if __name__ == "__main__":
    out = json.load(open(OUT)) if os.path.exists(OUT) else {}
    for part in sys.argv[1:] or ("well", "transport", "vary", "clean", "poor", "fade", "turn", "p1", "field"):
        out[part] = globals()[part]()
        json.dump(out, open(OUT, "w"), indent=1)
        print(part, json.dumps(out[part], indent=0)[:3500], flush=True)
