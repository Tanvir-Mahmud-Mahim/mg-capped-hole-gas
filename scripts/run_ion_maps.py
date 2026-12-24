"""Maps of the hole density of B and C above single Mg ions placed at random, with the holes' own interaction. Nothing about the
unevenness is fitted.

Every ionized barrier Mg, every ionized cap Mg and every donor within 40 nm sits at a random place at its calculated depth (24 slabs)
and pushes or pulls the holes with the response of run_ion_spread.py. The waves kept are cut at q = c k_F (c = 1, 2, or none), since
shorter patches than the hole wavelength cannot act as places with their own conductance. The response is taken at each temperature:
the resistance of a warm gas to compression, a_B/2, grows by 1/(1 - exp(-T_F/T)); the interaction part is kept (e^2/(4 pi eps a k_B T) is
4.8 and 6.2 at 100 K, so it stays strong). Where the sum gives less than nothing there are no holes.
g_D and (k l)_c are fitted to the resistance and the Hall density from 30 K up as in run_grouped_maps.py (3 % errors, 6 maps).
Cases: 'free' (holes that do not repel each other), 'full', 'thick' and 'thick pair' (as full, with the finite thickness of the gas in two ways), and groups of m ions in place of single ones.
The resistance fitted is that without lattice vibrations (run_mobility_edge.RT); the entries without 'thick' are older and still contain them.
usage: python3 scripts/run_ion_maps.py -> results/ion_maps.json (about 40 min)"""
import json
import os
import sys
from multiprocessing import Pool

import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_hall_patches as hp  # noqa: E402
import run_ion_spread as sp  # noqa: E402
import run_mobility_edge as me  # noqa: E402

L, A = 128, 1.5
Q = np.geomspace(1e-3, 60, 300)
NAMES = {True: "full", False: "free", "thick": "thick", "thick pair": "thick pair"}
NAME = {"B": "Zheng B", "C": "Zheng C"}


def kernels(n):
    """depth slabs and their charge, sheet density, E(q, slab), F(q) on a q table"""
    p = hp.EX[hp.KEY[n]]["p_cm2"] * 1e-14
    zg, wg, zz, nmg, rest = sp.charges(NAME[n], False, p)
    pr = sp.profile(NAME[n], False)
    near = np.abs(pr["z"]) < 40
    nd = np.clip(pr["nd"][near], 0, None) * pr["dz"]
    kF = np.sqrt(2 * np.pi * p)
    q = np.concatenate([[1e-4], np.linspace(5e-3, 3.2, 220)])
    E = np.array([[wg @ np.exp(-k * np.abs(z0 - zg)) for z0 in zz[::1]] for k in q])
    F = np.array([wg @ np.exp(-k * np.abs(zg[:, None] - zg[None, :])) @ wg for k in q])
    slabs = []
    for c, sgn in ((nmg, 1), (rest - nd, 1), (nd, -1)):
        c = np.clip(c, 0, None)
        if c.sum() <= 0:
            continue
        cum = np.minimum((np.cumsum(c) / c.sum() * 12).astype(int), 11)
        for b in range(12):
            i = cum == b
            if c[i].sum() > 0:
                slabs.append((sgn, float(c[i].sum()), E[:, i] @ c[i] / c[i].sum(), c is nmg or bool(sgn == 1 and zz[i].mean() < 0)))
    return {"p": p, "kF": kF, "q": q, "F": F, "slabs": slabs, "x": sp.xc_length(p)}


def ratio(K, T, TF, cut, full):
    q, kF = K["q"], K["kF"]
    G = (q * K["field"] if "field" in K else np.minimum(q, kF)) * K["x"] if full else 0
    return (q <= cut * kF) / (K["F"] + q * sp.AB / 2 / sp.stern(q, kF) / (1 - np.exp(-TF / T)) - G)


def maps(K, Ts, TF, cut, full, m, seed):
    """density over its mean, one map for each temperature, same ions"""
    rng = np.random.default_rng(seed)
    k = 2 * np.pi * np.fft.fftfreq(L, A)
    q = np.hypot(*np.meshgrid(k, k, indexing="ij"))
    area, f = (L * A) ** 2, 0
    for sgn, n, E, mg in K["slabs"]:
        g = m if mg else 1
        c = np.zeros((L, L))
        kk = rng.poisson(n * area / g)
        np.add.at(c, (rng.integers(0, L, kk), rng.integers(0, L, kk)), sgn * g / A ** 2)
        f = f + np.fft.fft2(c) * np.interp(q, K["q"], E)
    f[0, 0] = 0
    out = {}
    for T in Ts:
        u = np.maximum(1 + np.fft.ifft2(f * np.interp(q, K["q"], ratio(K, T, TF, cut, full))).real / K["p"], 1e-3)
        out[T] = u / u.mean()
    return out


def fit(job):
    n, full, cut, m = job
    EF, Ts, Rm, pm = hp.gas_info(n, 30)
    TF = EF / 0.0861733 if EF > 1 else EF / 8.61733e-5
    K = KS[n]
    if full in ("thick", "thick pair"):                                # finite thickness of the gas, in two ways (run_quantum_uneven.thick)
        from run_quantum_uneven import PAIR, thick
        K = {**K, "x": thick(K, PAIR if "pair" in full else 1.0)["x"], "field": sp.qmc_field(K["q"] / K["kF"], 1 / np.sqrt(np.pi * K["p"]) / sp.AB)[0]}
    allT = [20] + list(Ts)
    U = [maps(K, allT, TF, cut, full, m, s) for s in range(1, 7)]

    def model(x, Ts_):
        gd, klc = np.exp(x)
        X, Y = [], []
        F = {T: np.maximum([me.frac(T, EF * a, klc * EF / gd) for a in Q], 1e-12) for T in Ts_}
        for u_ in U:
            x_, y_ = [], []
            for T in Ts_:
                u = u_[T]
                g = np.maximum(gd * u * np.exp(np.interp(np.log(np.clip(u, Q[0], Q[-1])), np.log(Q), np.log(F[T]))), 1e-9)
                a, b = hp.network(lambda v: g, lambda v: g * g / u, u, L)  # noqa: B023
                x_.append(np.log(a))
                y_.append(np.log(a * a / b))
            X.append(x_)
            Y.append(y_)
        return hp.H_E2 / np.exp(np.mean(X, 0)), np.exp(np.mean(Y, 0))

    def res(x):
        R, P = model(x, Ts)
        return np.concatenate([np.log(R / Rm), np.log(P / P[-1] / pm)[:-1]]) / 0.03
    f = least_squares(res, [np.log({"B": 1.2, "C": 0.8}[n]), np.log(2.0)], diff_step=1e-2, max_nfev=8)
    R, P = model(f.x, allT)
    s = {T: hp.r3(np.mean([u[T].std() for u in U])) for T in (20, 60, 100) if T in allT}
    return "%s %s cut=%s m=%d" % (n, NAMES[full], cut, m), {
        "T_F": hp.r3(TF), "s_at_T": s, "empty_share": hp.r3(np.mean([(u[20] < 0.01).mean() for u in U])),
        "g_D": hp.r3(np.exp(f.x[0])), "klc": hp.r3(np.exp(f.x[1])), "rms_ln": hp.r3(np.sqrt(np.mean((0.03 * f.fun) ** 2))),
        "R_20K_over_measured": hp.r3(R[0] / hp.RT[n][20]),
        "Hall_over_100K": {str(t): hp.r3(v / P[-1]) for t, v in zip(allT, P)}, "Hall_measured": [hp.r3(v) for v in pm],
        "Hall_20K_measured": hp.r3(hp.PH[n][20] / hp.PH[n][100])}


KS = {n: kernels(n) for n in "BC"}
if __name__ == "__main__":
    OUT = os.path.join(hp.R, "ion_maps.json")
    out = json.load(open(OUT)) if os.path.exists(OUT) else {}
    jobs = [(n, fu, c, 1) for fu, c in ((True, 1), (True, 2), (True, 1.5), (False, 1), (False, 2)) for n in "BC"]
    jobs += [("C", True, 1, m) for m in (4, 8, 16, 32)] + [("B", True, 1, m) for m in (2, 4, 8)] + [("C", True, 2, m) for m in (2, 4, 8)] + [("B", True, 2, 2)]
    jobs += [(n, w, c, 1) for w in ("thick", "thick pair") for c in (1, 2, 1.5) for n in "BC"]
    jobs = [j for j in jobs if "%s %s cut=%s m=%d" % (j[0], NAMES[j[1]], j[2], j[3]) not in out]
    with Pool(2) as pool:
        for k, r in pool.imap(fit, jobs):
            out[k] = r
            print(k, json.dumps(r), flush=True)
            json.dump(out, open(OUT, "w"), indent=1)
