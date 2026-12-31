"""The theory of the loss with the spin rates computed in run_spin_mixing.py, nothing fitted for the link between spin and motion.

Interference: delta g = -(1/2 pi)[sum over the three spin directions of ln(1 + 1/(x + w_i)) - ln(1 + 1/x)], x = tau/tau_phi. w_i: the computed rates of collisions, times m (m = 1 is the computed value),
plus (splitting tau/hbar)^2 times 1/2, 1/2, 1.
Repulsion: Zala, Narozhny and Aleiner (zna_full.py). A turning spin stops the part of the logarithm that belongs to that spin direction once k T falls below hbar/tau_spin (Altshuler and Aronov 1983; Minkov et
al., Phys. Rev. B 75, 193311 (2007), text at their Eq. (5)). So ln(E_F/kT) of direction i becomes ln[E_F/(k T + c hbar w_i/tau)], c = 1 (0 and 2 as checks). The linear part is not cut (same place).
Low conductance: the whole logarithm of the repulsion gets the factor 1 - 4/(pi g_D) that Minkov et al., Phys. Rev. B 76, 165314 (2007), Eq. (5), measured in InGaAs hole gases for g_D above 1.1 (LAW = True; False: factor 1 as in version 2.2.0). See run_repulsion_law.py.
Cases: the six gases above g = 1 as in the papers (P3 from 16 K), F free; P1 to P4 down to 4.4 K; with F held. The m that fits best is found as a test of the computed rates.
usage: python3 scripts/run_spin_theory.py -> results/spin_theory.json"""
import json
import os
import sys

import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_clean_heat as ch  # noqa: E402
import run_full_interaction as rf  # noqa: E402
import run_microscopic as rm  # noqa: E402
import run_microscopic_ext as x  # noqa: E402
import run_scaling_theory as st  # noqa: E402
import zna_full as z  # noqa: E402

R = os.path.join(HERE, "..", "results")
KB, r3 = rm.KB, rf.r3
LAW = True                                                    # factor on the logarithm of the repulsion, measured in InGaAs
REP = 1.0                                                     # factor on the whole repulsion term (run_spin_tests.py)
MIX = json.load(open(os.path.join(R, "spin_mixing.json")))
W = {n: np.array(MIX[n]["all depths"]["three spin rates, collisions only"]) for n in rm.MET}
SPLIT = {n: MIX[n]["all depths"]["splitting (meV)"] for n in rm.MET}


def spin_rates(n, gd, m=1.0):
    """z, in-plane, in-plane, in units of the collision rate"""
    y = (SPLIT[n] / (2 * rm.EF[n] / gd)) ** 2
    return m * W[n] + y * np.array([1.0, 0.5, 0.5])


def weaker(gd):
    return float(np.clip(1 - 4 / (np.pi * gd), 0, 1))


def g_theory(T, ef, gd, F, w, c=1.0, n_it=80):
    kT = KB * T
    S = rf.SHAPE(kT / ef)
    mu = kT * np.log(np.expm1(ef / kT)) if ef / kT < 600 else ef
    E = np.linspace(1e-4, ef + 40 * kT, 3000)
    q = np.clip((E - mu) / kT, -300, 300)
    mdf = np.exp(q) / (kT * (1 + np.exp(q)) ** 2)
    mdf /= np.trapezoid(mdf, E)
    g0E = gd * E / ef
    lin = z.delta_g(kT, ef, gd, F, S=S, log=False)
    lg = z.delta_g(kT, ef, gd, F, S=S) - lin + (1 / np.pi) * (1 - np.log1p(F) / F) * np.sum(np.log1p(c * w * 2 * ef / gd / kT))
    dint = lin + (weaker(gd) if LAW else 1.0) * lg
    dint *= REP
    g, tpt = gd, 1.0
    for _ in range(n_it):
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
    return gn, tpt


def fit(cur, names, F=None, m=1.0, c=1.0):
    k = (F is None) + (m is None)

    def unpack(p):
        i = 0
        FF = F
        if F is None:
            FF, i = p[0], 1
        mm = m if m is not None else np.exp(p[i])
        return FF, mm, dict(zip(names, np.exp(p[k:])))

    def model(n, T, FF, mm, gd):
        w = spin_rates(n, gd, mm)
        return np.array([ch.H / g_theory(t, rm.EF[n], gd, FF, w, c)[0] + ch.resistance(ch.PD[n], t) for t in T])

    def res(p):
        FF, mm, gd = unpack(p)
        return np.concatenate([np.log(model(n, cur[n][:, 0], FF, mm, gd[n]) / cur[n][:, 1]) for n in names])
    p0 = ([-0.42] if F is None else []) + ([0.0] if m is None else []) + [np.log(1.35 * ch.H / cur[n][:, 1].min()) for n in names]
    lb = ([-0.74] if F is None else []) + ([-6.0] if m is None else []) + [np.log(0.05)] * len(names)
    ub = ([0.29] if F is None else []) + ([4.0] if m is None else []) + [np.log(30.0)] * len(names)
    s = least_squares(res, p0, bounds=(lb, ub), diff_step=1e-3)
    FF, mm, gd = unpack(s.x)
    cov = np.linalg.pinv(s.jac.T @ s.jac) * np.sum(s.fun ** 2) / max(s.fun.size - len(s.x), 1)
    out = {"F": r3(FF), "error of F": r3(np.sqrt(cov[0, 0])) if F is None else None, "m": r3(mm), "rms (%)": r3(100 * np.sqrt(np.mean(s.fun ** 2))), "points": int(s.fun.size), "g_D": {n: r3(gd[n]) for n in names}}
    if m is None:
        i = 0 if F is not None else 1
        out["m, one sigma"] = [r3(np.exp(s.x[i] - np.sqrt(cov[i, i]))), r3(np.exp(s.x[i] + np.sqrt(cov[i, i])))]
    for n in names:
        T = cur[n][:, 0]
        if T.min() < 6 and n in ("P2", "P3"):
            i, j = np.argmin(abs(T - 4.4)), np.argmin(abs(T - 16))
            h = ch.resistance(ch.PD[n], T)
            g, gm = ch.H / (cur[n][:, 1] - h), ch.H / (model(n, T, FF, mm, gd[n]) - h)
            out["%s, g(4.4 K) - g(16 K), measured, calculated" % n] = [r3(g[i] - g[j]), r3(gm[i] - gm[j])]
    return out


def curves():
    C = ch.curves()
    low = {n: C[n][0][C[n][0][:, 0] <= 56] for n in ("P1", "P2", "P3", "P4")}
    six = {k: v.copy() for k, v in st.curves().items() if k in rm.MET}
    six["P3"] = low["P3"][low["P3"][:, 0] >= 12]
    return six, low


def main():
    six, low = curves()
    out = {}
    global LAW
    for lab, cur, kw in (("six gases, no link", six, dict(m=0.0)), ("six gases, computed", six, {}), ("six gases, computed, repulsion not cut", six, dict(c=0.0)), ("six gases, computed, cut at half T", six, dict(c=2.0)),
                         ("six gases, half the rates", six, dict(m=0.5)), ("six gases, twice the rates", six, dict(m=2.0)), ("six gases, m free", six, dict(m=None)),
                         ("P1 to P4 to 4.4 K, no link", low, dict(m=0.0)), ("P1 to P4 to 4.4 K, computed", low, {}), ("P1 to P4 to 4.4 K, computed, repulsion not cut", low, dict(c=0.0)),
                         ("P1 to P4 to 4.4 K, m free", low, dict(m=None)), ("P1 to P4 to 4.4 K, m free, repulsion not cut", low, dict(m=None, c=0.0))):
        out[lab] = fit(cur, [n for n in rm.MET if n in cur], **kw)
        print(lab, json.dumps(out[lab]), flush=True)
    LAW = False
    for lab, m in (("six gases, no link, repulsion not weaker", 0.0), ("six gases, computed, repulsion not weaker", 1.0)):
        out[lab] = fit(six, rm.MET, m=m)
        print(lab, json.dumps(out[lab]), flush=True)
    LAW = True
    json.dump(out, open(os.path.join(R, "spin_theory.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
