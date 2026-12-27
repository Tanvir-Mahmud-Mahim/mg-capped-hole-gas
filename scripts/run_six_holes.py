"""Exact solution of small sheets with more holes than in run_exact_sheets.py: does the conductance fall on cooling once there are more holes?

Same sheets, same repulsion, same Lanczos method and damping (1 k_B T), written for any number of holes: N/2 up and N/2 down, each set as one state of N/2 equal holes. Four holes on 4 x 4 and six on 5 x 5 sites have nearly the same number of holes per site (0.25 and 0.24),
so they show the effect of the size alone. The width W of the site energies is that of run_exact_sheets.py. Numbers in single precision to save memory (5.3 million states for six holes).
usage: python3 scripts/run_six_holes.py C:93:12:4 B:25:12:4 (gas : W : sheets with four holes : sheets with six) -> results/six_holes.json (about 10 min per sheet with six holes)"""
import json
import os
import sys
from itertools import combinations

import numpy as np
from scipy.sparse import csr_matrix

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_exact_sheets as ex  # noqa: E402
import run_quantum_uneven as Q  # noqa: E402

OUT = os.path.join(HERE, "..", "results", "six_holes.json")
r3 = lambda v: float("%.3g" % v)  # noqa: E731


def one(op, b, idx):
    """a one-hole operator without its diagonal, on the ordered states b of equal holes"""
    r, c, d, nz = [], [], [], [np.flatnonzero(np.abs(op[a]) > 1e-12) for a in range(len(op))]
    for s, st in enumerate(b):
        st = list(st)
        for q, a in enumerate(st):
            for x in nz[a]:
                if x == a or x in st:
                    continue
                new = st.copy()
                new[q] = x
                o = np.argsort(new)
                inv = sum(1 for u in range(len(o)) for w in range(u) if o[w] > o[u])
                r.append(idx[tuple(np.array(new)[o])])
                c.append(s)
                d.append((-1) ** inv * op[x, a])
    return csr_matrix((d, (r, c)), shape=(len(b),) * 2).astype(np.float32)


def lanczos(mv, q, m, n):
    nq = np.linalg.norm(q)
    B, a, b = np.zeros((m, q.size), np.float32), [], []
    q = (q.ravel() / nq).astype(np.float32)
    for k in range(m):
        B[k] = q
        w = mv(q.reshape(n, n)).ravel()
        a.append(float(w @ q))
        for _ in range(2):
            w -= (B[:k + 1] @ w) @ B[:k + 1]
        b.append(float(np.linalg.norm(w)))
        q = w / b[-1]
    e, y = np.linalg.eigh(np.diag(a) + np.diag(b[:-1], 1) + np.diag(b[:-1], -1))
    return e, y, B, nq


def exact(h, v, Ts, L, k, seeds=2, m=40, c=1.0):
    """g at each T, k holes of each spin"""
    b = np.array(list(combinations(range(L * L), k)))
    idx, n = {tuple(x): i for i, x in enumerate(b)}, len(b)
    Hop, O = one(h, b, idx), np.zeros((n, L * L))
    O[np.arange(n)[:, None], b] = 1
    e1 = O @ np.diag(h) + 0.5 * (np.einsum("si,ij,sj->s", O, v, O) - O @ np.diag(v))
    U = (O @ v @ O.T + e1[:, None] + e1[None, :]).astype(np.float32)
    both = lambda A, x: A @ x + (A @ x.T).T  # noqa: E731
    mv = lambda x: both(Hop, x) + U * x  # noqa: E731
    Ks, out, e0 = [one(q, b, idx) for q in ex.current(h, L)], np.zeros((len(Ts), 2)), None
    for s in range(seeds):
        e, y, B, _ = lanczos(mv, np.random.default_rng(100 + s).normal(size=(n, n)), m, n)
        e0 = e[0] if e0 is None else e0
        for t, T in enumerate(Ts):
            kT = Q.KB * T
            ci = y[0] * np.exp(-(e - e0) / 2 / kT)
            psi, g = ((y @ ci).astype(np.float32) @ B).reshape(n, n), 0.0
            for K in Ks:
                f, z, D, nq = lanczos(mv, both(K, psi), m, n)
                A = np.stack([D @ both(K, B[r].reshape(n, n)).ravel() for r in range(m)])
                A = y.T @ A @ z
                g += np.einsum("i,ij,j->", ci, A * c * kT / ((c * kT) ** 2 + (e[:, None] - f[None, :]) ** 2), nq * z[0]) / 2
                del D
            out[t] += [np.sum(ci ** 2), 2 * np.pi * g / kT / L ** 2]
        del B
    return out[:, 1] / out[:, 0]


if __name__ == "__main__":
    Ts = (20.0, 40.0, 100.0)
    for j in sys.argv[1:]:
        n, W, n4, n6 = j.split(":")
        for L, N, ns in ((4, 4, int(n4)), (5, 6, int(n6))):
            r = []
            for s in range(ns):
                S, h, v = ex.setup(n, float(W), 40 + s, L, N)
                r.append(exact(h, v, Ts, L, N // 2, seeds=3 if N == 4 else 1))
                a = np.array(r)
                o = json.load(open(OUT)) if os.path.exists(OUT) else {}
                o["%s, W = %s meV, %d holes on %d x %d" % (n, W, N, L, L)] = {"sheets": len(a), "T_K": Ts, "g": [r3(x) for x in a.mean(0)], "error": [r3(x) for x in a.std(0) / np.sqrt(len(a))]}
                json.dump(o, open(OUT, "w"), indent=1)
            print(j, N, o["%s, W = %s meV, %d holes on %d x %d" % (n, W, N, L, L)], flush=True)
