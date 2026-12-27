"""Does the Hall density rise on cooling when holes get stuck by exchange?

The settled sheets of run_screened_exchange.py (moving and stuck state) are put into a weak magnetic field. The field adds its phase to the hops between neighbouring places and, along the straight line, to the exchange between two places. The currents belong to the
whole Hamiltonian including the exchange, so that a clean sheet gives exactly the true density (checked, run with 'clean'). Kubo formula, damping 0.3 and 1 k_B T, mean of both directions of the field.
Hall density over the true one = s_xx^2 + s_xy^2 over s_xy, times the field per hole and flux quantum, from the conductances averaged over all sheets.
usage: python3 scripts/run_exchange_hall.py name:W:mode:L:sheets ... -> results/exchange_hall.json"""
import json
import os
import sys

import numpy as np
from scipy.linalg import eigh

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_exchange as X  # noqa: E402
import run_quantum_uneven as Q  # noqa: E402
import run_screened_exchange as SX  # noqa: E402

OUT = os.path.join(HERE, "..", "results", "exchange_hall.json")
CS = (0.3, 1.0)


def field(H, L, nphi):
    """real symmetric H on L x L places of a repeating sheet -> H with nphi flux quanta, and the currents -i dx H, -i dy H"""
    N = L * L
    x, y = np.divmod(np.arange(N), L)
    dx, dy = x[:, None] - x[None, :], y[:, None] - y[None, :]                  # from column j to row i
    wx, wy = (dx + L // 2) % L - L // 2, (dy + L // 2) % L - L // 2
    if L % 2 == 0:                                                             # places half a sheet apart: no direction, no current
        half = (np.abs(wx) == L // 2) | (np.abs(wy) == L // 2)
        H = np.where(half, 0, H)
    ph = 2 * np.pi * nphi / N
    u = x[None, :] + wx                                                       # unfolded x of the place reached
    a = ph * (x[None, :] + wx / 2) * wy - ph * L * np.floor_divide(u, L) * y[:, None]
    H = H * np.exp(1j * a)
    return H, -1j * wx * H, -1j * wy * H


def kubo(Hs, L, num, kT, nphi):
    ev, N = [], L * L
    for H in Hs:
        h, vx, vy = field(H, L, nphi)
        E, U = eigh(h, overwrite_a=True, check_finite=False)
        ev.append((E, U, vx, vy))
    mu = X.level([(e[0], None) for e in ev], kT, num)
    out = np.zeros((len(CS), 2))
    for E, U, vx, vy in ev:
        f = 1 / (1 + np.exp(np.clip((E - mu) / kT, -500, 500)))
        A, B = U.conj().T @ (vx @ U), U.conj().T @ (vy @ U)
        dE = E[:, None] - E[None, :]
        same = np.abs(dE) < 1e-9
        D = np.where(same, (f * (1 - f) / kT)[:, None], -(f[:, None] - f[None, :]) / np.where(same, 1, dE))
        diag, cross = (np.abs(A) ** 2 + np.abs(B) ** 2) / 2, A * B.T
        for b, c in enumerate(CS):
            G = 1 / (c * kT - 1j * dE)
            out[b] += 2 * np.pi * np.array([np.sum(D * diag * G.real), np.sum(D * cross * G).real]) / N
    return out


def job(a):
    name, W, seed, mode, L, Ts, nphi = a
    K, out = Q.kernel(name), []
    if mode == "clean":
        S = Q.Sheet({**K, "slabs": []}, L, 0.53 / K["kF"], 0, 0, True)
        states = [([S.H0, S.H0], T) for T in Ts]
    else:
        states = SX.sheet((name, W, seed, 0.5, Ts, L, mode + " hamiltonians"))
        S = Q.Sheet(K, L, 0.53 / K["kF"], W, seed, True)
    for Hs, T in states:
        r = [kubo(Hs, L, S.num, Q.KB * T, s * nphi) for s in (1, -1)]
        out.append(np.stack([(r[0][:, 0] + r[1][:, 0]) / 2, (r[0][:, 1] - r[1][:, 1]) / 2], 1))
    return np.array(out)


def ratio(m, num, nphi):
    """Hall density over the true one"""
    return (m[..., 0] ** 2 + m[..., 1] ** 2) / np.abs(m[..., 1]) * nphi / num


def main(key):
    from multiprocessing import Pool
    n, W, mode, L, ns = key.split(":")
    L, ns, nphi = int(L), int(ns), 2
    Ts = (20.0, 40.0, 60.0, 100.0) if mode == "stopped" else (100.0, 60.0, 40.0, 20.0)
    with Pool(2) as pool:
        r = np.array(pool.map(job, [(n, float(W), 40 + s, mode, L, Ts, nphi) for s in range(ns if mode != "clean" else 1)], chunksize=1))
    K = Q.kernel(n)
    num = K["p"] * (L * 0.53 / K["kF"]) ** 2
    b = np.array([ratio(r[np.random.default_rng(k).integers(0, len(r), len(r))].mean(0), num, nphi) for k in range(300)])
    v = {"T_K": list(Ts), "g": [[X.r3(q) for q in t] for t in r.mean(0)[:, :, 0]], "Hall density over the true one": [[X.r3(q) for q in t] for t in ratio(r.mean(0), num, nphi)],
         "error": [[X.r3(q) for q in t] for t in np.percentile(b, 84, 0) / 2 - np.percentile(b, 16, 0) / 2]}
    o = json.load(open(OUT)) if os.path.exists(OUT) else {}
    o[key] = v
    json.dump(o, open(OUT, "w"), indent=1)
    print(key, json.dumps(v), flush=True)


if __name__ == "__main__":
    for k in sys.argv[1:]:
        main(k)
