"""What stops the holes on cooling: random disorder and the repulsion between the holes together, with the exchange between them.

The sheets of run_quantum_uneven.py (waves on a periodic lattice, ions at random places at their calculated depths, random site energies of width W for all other disorder) are solved for spin up and spin down separately, with
 - the average repulsion of all holes (v(q) with the finite thickness of the gas), and
 - the exchange, -A v(r - r') rho_s(r, r'), taken in full range between places r and r', times one number A. A = 1 is the Hartree-Fock approximation, which leaves out that holes also avoid each other in other ways and so overstates the
   exchange. A = 0 has no exchange. The local density treatment of run_spin_sheets.py has no exchange over distances.
All states, the filling at temperature T and both density matrices are iterated until they agree, from warm to cold. g from the Kubo formula without field, damping 0.3 and 1 k_B T, its share taken out with a clean sheet.
One A for all gases, one W for each curve. unpaired: sum over the sites of |up - down| over the number of holes.
NOTE (version 1.71.0): the exchange here uses the repulsion of the repeating sheet, which leaves out its average. That makes it too weak by a part that falls as one over the size, so A came out larger on small sheets (0.5, 0.45, 0.4).
run_screened_exchange.py corrects this (A = 0.3 at every size) and is used in the papers.
Known limits: A is fitted; Hartree-Fock on small lattices overstates how much interactions localize (Vojta, Epperlein, Schreiber, Phys. Rev. Lett. 81, 4212 (1998), arXiv:cond-mat/9806194); sheets of 18 x 18 sites hold 15 holes. size: a smaller A on sheets of 24 x 24 sites (26 holes), where
the fall is steeper; big: 30 x 30 sites (41 holes).
usage: python3 scripts/run_exchange.py map|check|weak|size|big -> results/exchange.json (map about 1 h, check 20 min, weak 20 min)"""
import json
import os
import sys

import numpy as np
from scipy.linalg import eigh

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_quantum_uneven as Q  # noqa: E402

OUT = os.path.join(HERE, "..", "results", "exchange.json")
TS = (140.0, 100.0, 80.0, 60.0, 40.0, 30.0, 20.0)
CS = (0.3, 1.0)
A0 = 0.5
r3 = lambda v: float("%.3g" % v)  # noqa: E731


def conductance(ev, mu, kT, vel, N):
    g = 0
    for E, U in ev:
        f, dE = 1 / (1 + np.exp(np.clip((E - mu) / kT, -500, 500))), E[:, None] - E[None, :]
        same = np.abs(dE) < 1e-9
        D = np.where(same, (f * (1 - f) / kT)[:, None], -(f[:, None] - f[None, :]) / np.where(same, 1, dE))
        M = sum(np.abs(U.T @ Q.apply_v(dv, U)) ** 2 / 2 for dv in vel)
        g = g + 2 * np.pi * np.array([np.sum(D * M * c * kT / ((c * kT) ** 2 + dE ** 2)) for c in CS]) / N
    return g


def level(ev, kT, num):
    e = np.concatenate([v[0] for v in ev])
    lo, hi = e.min() - 50, e.max()
    for _ in range(60):
        mu = 0.5 * (lo + hi)
        lo, hi = (mu, hi) if np.sum(1 / (1 + np.exp(np.clip((e - mu) / kT, -500, 500)))) < num else (lo, mu)
    return mu


def sheet(job):
    """rows of T: g for both dampings, misfit of the potential (meV) and of the density matrices, unpaired share"""
    name, W, seed, A, Ts, L = job
    K = Q.kernel(name)
    S = Q.Sheet(K, L, 0.53 / K["kF"], W, seed, True)
    N, num, vel = L * L, S.num, Q.hamiltonian(L, 0, S.t)[1:]
    x, y = np.divmod(np.arange(N), L)
    VM = (np.fft.ifft2(S.v).real / S.A ** 2)[(x[:, None] - x[None, :]) % L, (y[:, None] - y[None, :]) % L]
    H0, q = S.H0 + np.diag((S.ext + S.W).ravel()), np.where(S.q > 0, S.q, 1.0)
    V, R, out = np.zeros(N), None, []
    for T in Ts:
        kT = Q.KB * T
        eps = 1 + 1.5 * S.v * Q.sp.stern(q, S.kF) * (1 - np.exp(-np.pi * Q.HB2M * K["p"] / kT)) / (np.pi * Q.HB2M)
        for it in range(200):
            ev = [eigh(H0 + np.diag(V) - (A * VM * r if R is not None else 0), overwrite_a=True, check_finite=False) for r in (R or (0, 0))]
            mu = level(ev, kT, num)
            new = [(U / (1 + np.exp(np.clip((E - mu) / kT, -500, 500)))) @ U.T for E, U in ev]
            if R is None:                                                     # a small random start for the spins
                b = np.random.default_rng(seed + 9).normal(0, 0.05, N)
                new = [new[0] + np.diag(b * np.diag(new[0])), new[1] - np.diag(b * np.diag(new[1]))]
                R = [0 * new[0], 0 * new[1]]
            d = (VM @ (np.diag(new[0]) + np.diag(new[1]) - num / N) - V).reshape(L, L)
            d = np.fft.ifft2(np.where(S.q > 0, np.fft.fft2(d) / eps, 0)).real.ravel()
            err, er = np.sqrt(np.mean(d ** 2)), max(np.abs(a - b).max() for a, b in zip(new, R)) if A else 0.0
            V, mix = V + 0.6 * d, 0.5 if it < 100 else 0.25
            R = [(1 - mix) * b + mix * a for a, b in zip(new, R)]
            if err < 0.15 and er < 4e-3:
                break
        out.append([*conductance(ev, mu, kT, vel, N), err, er, np.abs(np.diag(new[0]) - np.diag(new[1])).sum() / num])
    return out


def clean(name, L, Ts):
    K = Q.kernel(name)
    S = Q.Sheet({**K, "slabs": []}, L, 0.53 / K["kF"], 0, 0, True)
    e = eigh(S.H0)
    return np.array([conductance([e, e], level([e, e], Q.KB * T, S.num), Q.KB * T, Q.hamiltonian(L, 0, S.t)[1:], L * L) for T in Ts])


def curve(name, W, A=A0, L=18, ns=6, Ts=TS, first=0):
    from multiprocessing import Pool
    with Pool(2) as pool:
        r = np.array(pool.map(sheet, [(name, W, first + s, A, Ts, L) for s in range(ns)], chunksize=1))
    cl = clean(name, L, Ts)
    g = lambda m: 1 / (1 / m - 1 / cl)  # noqa: E731
    m = g(r[:, :, :2].mean(0))
    b = np.array([g(r[np.random.default_rng(k).integers(0, ns, ns)][:, :, :2].mean(0)) for k in range(300)])
    return {"T_K": list(Ts), "g, damping 0.3 and 1 k_B T": [[r3(v) for v in row] for row in m], "error": [[r3(v) for v in row] for row in b.std(0)], "unpaired": [r3(v) for v in r[:, :, 4].mean(0)],
            "worst misfit (meV, density matrix)": [r3(r[:, :, 2].max()), r3(r[:, :, 3].max())]}


MAP = {"B": (25, 35, 50), "C": (55, 75, 100, 130), "D, AlN below": (130, 160, 200), "E": (145, 165, 185, 220)}
RUNS = {"map": [(n, W, {}) for n, w in MAP.items() for W in w],
        "check": [("C", 130, dict(L=24, ns=4, first=40, Ts=(100.0, 60.0, 40.0, 20.0))), ("B", 50, dict(L=24, ns=4, first=40, Ts=(100.0, 60.0, 40.0, 20.0)))],
        "size": [(n, W, dict(A=a, L=24, ns=6, first=40, Ts=(100.0, 60.0, 40.0, 20.0))) for a in (0.4, 0.45) for n, W in (("C", 130), ("B", 50))],
        "big": [(n, W, dict(A=a, L=30, ns=4, first=60, Ts=(100.0, 60.0, 40.0, 20.0))) for a in (0.4, 0.35) for n, W in (("C", 130), ("B", 50))],
        "weak": [(n, W, dict(A=a, Ts=(100.0, 60.0, 40.0, 20.0))) for a, n, W in ((0.35, "C", 140), (0.35, "B", 65), (0.7, "C", 100), (0.0, "C", 150), (0.0, "B", 80))]}

if __name__ == "__main__":
    for part in sys.argv[1:] or RUNS:
        for n, W, kw in RUNS[part]:
            o = json.load(open(OUT)) if os.path.exists(OUT) else {}
            key = "%s, W = %g meV%s" % (n, W, "".join(", %s = %g" % (k, v) for k, v in kw.items() if k != "Ts"))
            if key in o.setdefault(part, {}):
                continue
            v = curve(n, W, **kw)
            o = json.load(open(OUT)) if os.path.exists(OUT) else {}
            o.setdefault(part, {})[key] = v
            json.dump(o, open(OUT, "w"), indent=1)
            print(part, key, json.dumps(v), flush=True)
