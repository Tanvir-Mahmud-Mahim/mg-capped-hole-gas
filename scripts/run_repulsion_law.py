"""The repulsion between holes at low conductance, taken from another hole gas.

Minkov et al., Phys. Rev. B 76, 165314 (2007), measured in gated InGaAs hole gases, with a magnetic field, how the logarithm of the repulsion changes when the gas conducts worse (data/ingaas_minkov2007.json).
Two changes: the whole logarithm gets a factor alpha_i = 1 - 4 G0/sigma0 = 1 - 4/(pi g_D) (their Eq. 5), and F falls from -0.38 to about -0.5. Our six gases above g = 1 have g_D = 2 to 3.2, inside their range.
Here the theory of run_spin_theory.py (spin rates computed) is fitted again
  full     alpha_i = 1, one F (as before)
  law      alpha_i from their Eq. (5), each gas with its own g_D, one F
  all      alpha_i and F(sigma0) both from InGaAs at the same conductance, only the Drude g of each gas free
  all + s  the same with one common shift s of F
The linear part of the repulsion (holes scattered by the ripples, important when k_B T tau/hbar is not small) is left as it is, since their rule is for the logarithm.
Each with and without spins that turn, with P2 from 4.4 K and from 16 K, one gas left out, 0.75 and 1.25 times the heat, the other form of t.
flow: does F change on cooling (their Eqs. 7 and 8, first order in 1/sigma), from 56 K down. Shown for P2 and P3. Minkov et al. find that this form changes F much too fast below sigma0 = 10 G0.
usage: python3 scripts/run_repulsion_law.py -> results/repulsion_law.json (a few minutes)"""
import json
import os
import sys

import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_clean_heat as ch  # noqa: E402
import run_microscopic as rm  # noqa: E402
import run_spin_theory as t  # noqa: E402
import zna_full as z  # noqa: E402

r3 = t.r3
OUT = os.path.join(HERE, "..", "results", "repulsion_law.json")
_d = np.array(json.load(open(os.path.join(HERE, "..", "data", "ingaas_minkov2007.json")))["F_0^sigma against the Drude conductance sigma0 (G0), Fig. 5, read from a 500 dpi image, error 0.003 of reading"])
FIT = np.polyfit(np.log(_d[:, 0]), _d[:, 1], 2)                        # smooth line through their points


def alpha_i(gd):
    return float(np.clip(1 - 4 / (np.pi * gd), 0, 1))


def f_ingaas(gd):
    return float(np.polyval(FIT, np.log(np.clip(np.pi * gd, 3.1, 30))))


def g_law(T, ef, gd, F, w, a, tvar="t_int", flow=False):
    """run_spin_theory.g_theory with the factor a on the logarithm of the repulsion; flow: F(T) of first order from 56 K"""
    import run_full_interaction as rf
    import run_microscopic_ext as x
    kT = rm.KB * T
    if flow and T < 56:
        g2, s = -F / (1 + F), np.pi * gd
        for _ in range(200):
            g2 += (1 + g2) ** 2 / 2 / s * np.log(56 / T) / 200
        F = max(-g2 / (1 + g2), -0.74)
    S = rf.SHAPE(kT / ef)
    lin = z.delta_g(kT, ef, gd, F, S=S, log=False, tvar=tvar)
    lg = -(1 / np.pi) * (np.log(ef / kT) + (1 - np.log1p(F) / F) * np.sum(np.log(ef / (kT + w * 2 * ef / gd))))
    dint = lin + a * lg
    mu = kT * np.log(np.expm1(ef / kT)) if ef / kT < 600 else ef
    E = np.linspace(1e-4, ef + 40 * kT, 3000)
    q = np.clip((E - mu) / kT, -300, 300)
    mdf = np.exp(q) / (kT * (1 + np.exp(q)) ** 2)
    mdf /= np.trapezoid(mdf, E)
    g0E, g = gd * E / ef, gd
    for _ in range(80):
        gg = max(g, 1e-9)
        tpt = max((2 * ef / gd) / (kT * np.log1p(gg / 2) / gg), 1.0)
        corr = -(1 / (2 * np.pi)) * (np.sum(np.log1p(1 / (1 / tpt + w))) - np.log1p(tpt))
        t_ = 1 / (np.pi * max(gg, 0.6))
        corr *= 1 + 6 * x.Z3 * t_ ** 3 - 6.75 * x.Z4 * t_ ** 4
        gE = np.where(g0E + corr > 0.5, g0E + corr, rm.flow(g0E, max(-corr * np.pi / 2, 0.0)))
        gn = max(np.trapezoid(gE * mdf, E) + dint, 1e-9)
        if abs(gn - g) < 1e-9 * g:
            break
        g = 0.5 * (g + gn)
    return gn


def fit(cur, names, how, m=1.0, tvar="t_int", flow=False):
    """how: full, law, all, all + s"""
    k = 0 if how == "all" else 1

    def par(gd, u):
        a = 1.0 if how == "full" else alpha_i(gd)
        return (u[0] if how in ("full", "law") else f_ingaas(gd) + (u[0] if k else 0.0)), a

    def model(n, T, u, gd):
        F, a = par(gd, u)
        w = t.spin_rates(n, gd, m) if m else np.zeros(3)
        return np.array([ch.H / g_law(q, rm.EF[n], gd, F, w, a, tvar, flow) + ch.resistance(ch.PD[n], q) for q in T])
    res = lambda p: np.concatenate([np.log(model(n, cur[n][:, 0], p, np.exp(p[k + i])) / cur[n][:, 1]) for i, n in enumerate(names)])  # noqa: E731
    p0 = ([-0.42] if how in ("full", "law") else [0.0] * k) + [np.log(1.35 * ch.H / cur[n][:, 1].min()) for n in names]
    s = least_squares(res, p0, diff_step=1e-3, bounds=([-0.74] * k + [np.log(0.6)] * len(names), [0.29] * k + [np.log(30)] * len(names)))
    gd = dict(zip(names, np.exp(s.x[k:])))
    o = {"F or shift": r3(s.x[0]) if k else None, "rms (%)": r3(100 * np.sqrt(np.mean(s.fun ** 2))), "g_D": {n: r3(v) for n, v in gd.items()}}
    if how != "full":
        o["alpha_i"] = {n: r3(alpha_i(v)) for n, v in gd.items()}
        o["F of InGaAs at the same conductance"] = {n: r3(f_ingaas(v)) for n, v in gd.items()}
    C = ch.curves()
    for n in ("P2", "P3"):
        if n in names:
            T = np.array([4.4, 16.0])
            a = C[n][0]
            g = [ch.H / (np.interp(q, *a.T) - ch.resistance(ch.PD[n], q)) for q in T]
            h = [ch.H / (v - ch.resistance(ch.PD[n], q)) for v, q in zip(model(n, T, s.x, gd[n]), T)]
            o["%s, g(4.4 K) - g(16 K), measured, calculated" % n] = [r3(g[0] - g[1]), r3(h[0] - h[1])]
    return o


def main():
    six, low = t.curves()
    out = {"smooth line through F of InGaAs at sigma0 = 30, 10, 8, 6.3 G0": [r3(f_ingaas(s / np.pi)) for s in (30, 10, 8, 6.3)]}
    for how in ("full", "law", "all", "all + s"):
        for m in (1.0, 0.0):
            out["%s, %s" % (how, "spins turn" if m else "spins fixed")] = fit(six, rm.MET, how, m)
            print(how, m, json.dumps(out["%s, %s" % (how, "spins turn" if m else "spins fixed")]), flush=True)
    v, s2 = {}, dict(six)
    s2["P2"] = s2["P2"][s2["P2"][:, 0] >= 12]
    v["P2 from 16 K"] = {("spins turn" if m else "spins fixed"): fit(s2, rm.MET, "law", m) for m in (1.0, 0.0)}
    for n in rm.MET:
        v["without " + n] = fit(six, [q for q in rm.MET if q != n], "law")
    was = ch.MEAN.copy()
    try:
        for a in (0.75, 1.25):
            ch.MEAN[:] = was * a
            v["heat x %g" % a] = fit(six, rm.MET, "law")
    finally:
        ch.MEAN[:] = was
    v["other form of t"] = fit(six, rm.MET, "law", tvar="t_f")
    out["law, variations"] = v
    for k, q in v.items():
        print(k, json.dumps(q)[:260], flush=True)
    lowsix = dict(six, P3=low["P3"])
    for how in ("full", "law"):
        out["F flows on cooling, %s, six gases with P3 to 4.4 K" % how] = fit(lowsix, rm.MET, how, flow=True)
        out["F fixed, %s, six gases with P3 to 4.4 K" % how] = fit(lowsix, rm.MET, how)
        print(how, json.dumps(out["F flows on cooling, %s, six gases with P3 to 4.4 K" % how]), json.dumps(out["F fixed, %s, six gases with P3 to 4.4 K" % how]), flush=True)
    json.dump(out, open(OUT, "w"), indent=1)


if __name__ == "__main__":
    main()
