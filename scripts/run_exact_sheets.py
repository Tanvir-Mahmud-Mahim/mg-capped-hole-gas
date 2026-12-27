"""Which of the two states of run_screened_exchange.py is the real one? Small sheets with four holes, solved exactly.

The same random sheets (ions at their calculated depths, random site energies of width W, repulsion with the thickness of the gas, repeating sheet) with four holes on L x L sites, spacing chosen so that the density is that of the gas. The two spin-up and two
spin-down holes are written as a matrix over all pairs of places, H acts on it with the pair hopping and the full repulsion, and the lowest states follow from the Lanczos method. Nothing is averaged, fitted or left out (one band).
exact(): averages over all states at temperature T, from random starting states and exp(-H/2kT) (low-temperature Lanczos method), in the sector with as many spins up as down.
 g = conductance from the exact correlation of the current with itself (Kubo formula, damping 1 k_B T).
 unpaired share = <S^2>/2, 1 when every hole has a free spin of its own (four free spins in this sector give <S^2> = 2), 0 when all are paired.
one_body(): the same two numbers, with the same damping and number of holes, for the moving and the stuck state of run_screened_exchange.py on the same sheet.
usage: python3 scripts/run_exact_sheets.py -> results/exact_sheets.json"""
import json
import os
import sys

import numpy as np
from scipy.sparse import csr_matrix, lil_matrix
from scipy.sparse.linalg import LinearOperator, eigsh

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_quantum_uneven as Q  # noqa: E402

OUT = os.path.join(HERE, "..", "results", "exact_sheets.json")
r3 = lambda v: float("%.3g" % v)  # noqa: E731


def spacing(K, L, N=4):
    return np.sqrt(N / K["p"]) / L


def setup(name, W, seed, L, N=4):
    K = Q.kernel(name)
    S = Q.Sheet(K, L, spacing(K, L, N), W, seed, True)
    x, y = np.divmod(np.arange(L * L), L)
    VM = (np.fft.ifft2(S.v).real / S.A ** 2)[(x[:, None] - x[None, :]) % L, (y[:, None] - y[None, :]) % L]
    return S, S.H0 + np.diag((S.ext + S.W).ravel()), VM


def pairs(h, v):
    """two holes of the same spin: basis i < j, hopping with signs, repulsion of the pair"""
    n = len(h)
    i, j = np.triu_indices(n, 1)
    idx = -np.ones((n, n), int)
    idx[i, j] = np.arange(len(i))
    off = [np.flatnonzero(np.abs(h[a] - np.diag(np.diag(h))[a]) > 1e-12) for a in range(n)]
    r, c, d = [], [], []
    for k, (a, b) in enumerate(zip(i, j)):
        for x, y in [(m, b) for m in off[a]] + [(a, m) for m in off[b]]:
            if x == y:
                continue
            t = h[a, x] if y == b and x != a else h[b, y]
            s, (p, q) = (1, (x, y)) if x < y else (-1, (y, x))
            r.append(idx[p, q]); c.append(k); d.append(s * t)  # noqa: E702
    H = csr_matrix((d, (r, c)), shape=(len(i),) * 2)
    return i, j, H, h[i, i] + h[j, j] + v[i, j]


def solve(h, v, k=12, same=False, tol=1e-5):
    """lowest k states of 2 up + 2 down (or 3 up + 1 down is not needed: S^2 is measured in the Sz = 0 sector)"""
    i, j, H, e = pairs(h, v)
    n = len(i)
    U = v[np.ix_(i, i)] + v[np.ix_(i, j)] + v[np.ix_(j, i)] + v[np.ix_(j, j)] + e[:, None] + e[None, :]

    def mv(x):
        x = x.reshape(n, n)
        return (H @ x + (H @ x.T).T + U * x).ravel()
    E, X = eigsh(LinearOperator((n * n,) * 2, matvec=mv, dtype=float), k=k, which="SA", tol=tol, ncv=max(3 * k, 40))
    o = np.argsort(E)
    return E[o], X[:, o].T.reshape(-1, n, n), (i, j)


def spin2(X, ij, N):
    """<S^2> = N_down + sum over places of c+_a,up c_a,down c+_b,down c_b,up for Sz = 0; from the exchange of the places of an up and a down hole"""
    i, j = ij
    idx = np.zeros((N, N), int)
    idx[i, j] = np.arange(len(i))
    out = []
    sg = lambda a, b: np.where(a < b, 1, -1)  # noqa: E731
    lo, hi = np.minimum, np.maximum
    for x in X:
        t = 0.0
        I, J, Kk, Ll = i[:, None], j[:, None], i[None, :], j[None, :]
        # swap one up hole (p, other a) with one down hole (q, other b): new up {q, a}, new down {p, b}
        for p, a, s1 in ((I, J, 1), (J, I, -1)):
            for q, b, s2 in ((Kk, Ll, 1), (Ll, Kk, -1)):
                P, A, QQ, Bb = np.broadcast_arrays(p, a, q, b)
                ok = (QQ != A) & (P != Bb)
                y = x[idx[lo(QQ, A), hi(QQ, A)], idx[lo(P, Bb), hi(P, Bb)]] * sg(QQ, A) * sg(P, Bb) * s1 * s2
                t += np.sum(x * y * ok)
        # S^2 = N/2 - (sum of swaps) for Sz = 0: every same-place pair (double occupancy) is included as a swap onto itself
        out.append(2 - t)
    return np.array(out)


def free(hu, hd, T, N=2, m=16):
    """the same two numbers for holes without repulsion, from all ways to fill the lowest m states with two up and two down holes"""
    from itertools import combinations
    kT = Q.KB * T
    (eu, uu), (ed, ud) = np.linalg.eigh(hu), np.linalg.eigh(hd)
    o = (uu[:, :m].T @ ud[:, :m]) ** 2
    c = np.array(list(combinations(range(m), N)))
    Eu, Ed = eu[c].sum(1), ed[c].sum(1)
    e = Eu[:, None] + Ed[None, :]
    w = np.exp(-(e - e.min()) / kT)
    d = sum(o[c[:, a]][:, c[:, b]] for a in range(N) for b in range(N))         # doubly filled states
    return e.min() - kT * np.log(w.sum()), float(np.sum(w * (N - d)) / w.sum())


def current(h, L):
    """-[x, h] and -[y, h] (real, antisymmetric; the current is i times this)"""
    x, y = np.divmod(np.arange(L * L), L)
    out = []
    for q in (x, y):
        d = (q[:, None] - q[None, :] + L // 2) % L - L // 2
        d = np.where(np.abs(d) * 2 == L, 0, d)
        out.append(d * h)
    return out


def pair_op(k, n):
    """a one-hole operator (antisymmetric) on the basis of pairs i < j, dense"""
    i, j = np.triu_indices(n, 1)
    d = lambda a, b: (a[:, None] == b[None, :])  # noqa: E731
    K = lambda a, b: k[np.ix_(a, b)]  # noqa: E731
    return csr_matrix(K(i, i) * d(j, j) + K(j, j) * d(i, i) - K(i, j) * d(j, i) - K(j, i) * d(i, j))


def lanczos(mv, q, m):
    """basis with full orthogonalization, energies and vectors"""
    nq = np.linalg.norm(q)
    B, a, b = np.zeros((m, q.size)), [], []
    q = q.ravel() / nq
    for k in range(m):
        B[k] = q
        w = mv(q.reshape(-1, int(np.sqrt(q.size)))).ravel()
        a.append(w @ q)
        for _ in range(2):
            w -= (B[:k + 1] @ w) @ B[:k + 1]
        b.append(np.linalg.norm(w))
        q = w / b[-1]
    e, y = np.linalg.eigh(np.diag(a) + np.diag(b[:-1], 1) + np.diag(b[:-1], -1))
    return e, y, B, nq


def exact(h, v, Ts, L, seeds=3, m=60, c=1.0):
    """[g, unpaired share] at each T from all states, damping c k_B T (low-temperature Lanczos method, random starting states)"""
    i, j, H, e1 = pairs(h, v)
    n = len(i)
    U = v[np.ix_(i, i)] + v[np.ix_(i, j)] + v[np.ix_(j, i)] + v[np.ix_(j, j)] + e1[:, None] + e1[None, :]
    mv = lambda x: H @ x + (H @ x.T).T + U * x  # noqa: E731
    Ks = [pair_op(k, L * L) for k in current(h, L)]
    out, e0 = np.zeros((len(Ts), 3)), None
    for s in range(seeds):
        e, y, B, _ = lanczos(mv, np.random.default_rng(100 + s).normal(size=(n, n)), m)
        e0 = e[0] if e0 is None else e0
        KB = None
        for t, T in enumerate(Ts):
            kT = Q.KB * T
            ci = y[0] * np.exp(-(e - e0) / 2 / kT)
            psi = ((y @ ci) @ B).reshape(n, n)
            Z = np.sum(ci ** 2)
            g = 0.0
            for K in Ks:
                p = K @ psi + (K @ psi.T).T
                f, z, D, nq = lanczos(mv, p, m)
                # <K psi_i | phi_j>: psi_i = y_i B; K B is formed row by row
                A = np.zeros((m, m))
                for r in range(m):
                    x = B[r].reshape(n, n)
                    A[r] = D @ (K @ x + (K @ x.T).T).ravel()
                A = y.T @ A @ z
                g += np.einsum("i,ij,j->", ci, A * c * kT / ((c * kT) ** 2 + (e[:, None] - f[None, :]) ** 2), nq * z[0]) / 2
            out[t] += [Z, 2 * np.pi * g / kT / L ** 2, Z * spin2([psi / np.linalg.norm(psi)], (i, j), L * L)[0] / 2]
    return [[o[1] / o[0], o[2] / o[0]] for o in out]


def one_body(hu, hd, T, L, m=20, c=1.0):
    """the same two numbers for holes without repulsion in the potentials of a state"""
    from itertools import combinations
    kT, g = Q.KB * T, 0.0
    for h in (hu, hd):
        E, V = np.linalg.eigh(h)
        cb = np.array(list(combinations(range(m), 2)))
        w = np.exp(-(E[cb].sum(1) - E[:2].sum()) / kT)
        w /= w.sum()
        occ = np.zeros((len(cb), len(E)))
        occ[np.arange(len(cb))[:, None], cb] = 1
        P = np.einsum("s,sa,sb->ab", w, occ[:, :m], 1 - occ)
        for k in current(h, L):
            M = (V.T @ k @ V)[:m] ** 2
            g += np.sum(P * M * c * kT / ((c * kT) ** 2 + (E[:m, None] - E[None, :]) ** 2)) / 2
    return [2 * np.pi * g / kT / L ** 2, free(hu, hd, T, m=min(16, m))[1] / 2]


def compare(job):
    name, W, seed, L, Ts = job
    import run_screened_exchange as X
    if W < 0:                                                                 # clean sheet
        S, h, v = setup(name, 0, seed, L)
        h = S.H0
        return {"exact": exact(h, v, Ts, L), "moving": [one_body(h, h, T, L) for T in Ts], "stuck": [[np.nan] * 2 for T in Ts]}
    S, h, v = setup(name, W, seed, L)
    X.SPACING, res = S.A, {"exact": exact(h, v, Ts, L)}
    for lab, mode, ladder in (("moving", "screened hamiltonians", (100.0, 60.0, 40.0, 20.0)), ("stuck", "stopped hamiltonians", (20.0, 40.0, 60.0, 100.0))):
        H = {t: a for a, t in X.sheet((name, W, seed, 0.5, ladder, L, mode))}
        res[lab] = [one_body(*H[T], T, L) for T in Ts]
    return res


if __name__ == "__main__":
    from multiprocessing import Pool
    for j in sys.argv[1:]:                                                    # name:W:L:number of sheets (W < 0: clean)
        n, W, L, ns = j.split(":")
        Ts = (20.0, 100.0)
        with Pool(2) as pool:
            r = pool.map(compare, [(n, float(W), 40 + s, int(L), Ts) for s in range(int(ns))], chunksize=1)
        o = json.load(open(OUT)) if os.path.exists(OUT) else {}
        o[j] = {}
        for lab in r[0]:
            a = np.array([x[lab] for x in r])                                   # sheet, T, (g, unpaired)
            o[j][lab] = {"%g K" % T: {"g": r3(a[:, t, 0].mean()), "error": r3(a[:, t, 0].std() / np.sqrt(len(a))), "unpaired share": r3(a[:, t, 1].mean()), "error of it": r3(a[:, t, 1].std() / np.sqrt(len(a)))}
                         for t, T in enumerate(Ts)}
        json.dump(o, open(OUT, "w"), indent=1)
        print(j, json.dumps(o[j]), flush=True)
