"""Density maps from Mg ions placed at random in groups, instead of an assumed distribution, for samples B and C.

The ionized barrier Mg of B and C is placed at random in the plane in groups of m ions (each group at one point, at the
mean distance d of results/grouped_mg.json; the other charged centres one by one), and the hole density follows it,
smoothed by exp(-q d) (perfect screening); where the sum gives less than nothing there are no holes. Each place then has
the energy edge and the Hall coefficient of run_hall_patches.py. For each m, g_D and (k l)_c are fitted to the resistance
and the Hall density from 30 K up (3 % errors) on resistor networks of 128 x 128 cells of 1.5 nm, averages over 6 maps.
usage: python3 scripts/run_grouped_maps.py -> results/grouped_maps.json (about 25 min)"""
import json
import os
import sys
from multiprocessing import Pool

import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_hall_patches as hp  # noqa: E402
import run_mobility_edge as me  # noqa: E402

L, A = 128, 1.5                                                   # cells, nm per cell
GM = json.load(open(os.path.join(hp.R, "grouped_mg.json")))
Q = np.geomspace(1e-3, 60, 300)


def density_map(n, m, seed):
    """p(r)/p of a random arrangement of the barrier Mg in groups of m."""
    g, p = GM[n], hp.EX[hp.KEY[n]]["p_cm2"] * 1e-14
    rng = np.random.default_rng(seed)
    k = 2 * np.pi * np.fft.fftfreq(L, A)
    q = np.hypot(*np.meshgrid(k, k, indexing="ij"))
    nmg, d = g["ionized_barrier_Mg_cm2"] * 1e-14, g["distance_nm"]
    s_rest = np.sqrt(max(g["s_random"] ** 2 - g["s_random_from_barrier_Mg_only"] ** 2, 0)) * p
    area = (L * A) ** 2
    c = np.zeros((L, L))
    k_g = rng.poisson(nmg * area / m)
    np.add.at(c, (rng.integers(0, L, k_g), rng.integers(0, L, k_g)), m / A ** 2)
    f = np.fft.fft2(c) * np.exp(-q * d)
    w = np.fft.fft2(rng.normal(size=(L, L))) * np.exp(-q * d)      # the other centres: same smoothing, own rms
    f[0, 0] = w[0, 0] = 0
    a, b = np.fft.ifft2(f).real, np.fft.ifft2(w).real
    u = np.maximum(1 + (a + b / b.std() * s_rest) / p, 1e-3)
    return u / u.mean()


def fit(job):
    n, m = job
    EF, Ts, Rm, pm = hp.gas_info(n, 30)
    U = [density_map(n, m, s) for s in range(1, 7)]

    def model(x, Ts_):
        gd, klc = np.exp(x)
        X, Y = [], []
        F = {T: np.maximum([me.frac(T, EF * a, klc * EF / gd) for a in Q], 1e-12) for T in Ts_}
        for u in U:
            lu = np.log(np.clip(u, Q[0], Q[-1]))
            x_, y_ = [], []
            for T in Ts_:
                g = np.maximum(gd * u * np.exp(np.interp(lu, np.log(Q), np.log(F[T]))), 1e-9)
                a, b = hp.network(lambda v: g, lambda v: g * g / u, u, L)  # noqa: B023
                x_.append(np.log(a))
                y_.append(np.log(a * a / b))
            X.append(x_)
            Y.append(y_)
        return hp.H_E2 / np.exp(np.mean(X, 0)), np.exp(np.mean(Y, 0))

    def res(x):
        R, P = model(x, Ts)
        return np.concatenate([np.log(R / Rm), np.log(P / P[-1] / pm)[:-1]]) / 0.03
    f = least_squares(res, [np.log({"B": 0.9, "C": 0.65}[n]), np.log(1.4)], diff_step=1e-2, max_nfev=7)
    R, P = model(f.x, [20] + Ts)
    return n, m, {"s": hp.r3(np.mean([u.std() for u in U])), "g_D": hp.r3(np.exp(f.x[0])), "klc": hp.r3(np.exp(f.x[1])),
                  "rms_ln": hp.r3(np.sqrt(np.mean((0.03 * f.fun) ** 2))), "chi2": hp.r3(2 * f.cost),
                  "Hall_20K_over_100K": hp.r3(P[0] / P[-1]), "Hall_20K_measured": hp.r3(hp.PH[n][20] / hp.PH[n][100])}


if __name__ == "__main__":
    OUT = os.path.join(hp.R, "grouped_maps.json")
    out = json.load(open(OUT)) if os.path.exists(OUT) else {"B": {}, "C": {}}     # cases already done are kept
    with Pool(os.cpu_count()) as pool:
        for n, m, r in pool.imap_unordered(fit, [(n, m) for m in (1, 2, 4, 8, 16, 32, 64) for n in "BC" if str(m) not in out[n]]):
            out[n][str(m)] = r
            print(n, m, json.dumps(r), flush=True)
            json.dump(out, open(OUT, "w"), indent=1)
