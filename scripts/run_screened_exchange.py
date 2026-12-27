"""What stops the holes on cooling, second step: the exchange of run_exchange.py with (1) its size error removed and (2) its strength calculated.

(1) size. On a repeating sheet the average (q = 0) part of the repulsion is left out. The charge of the whole sheet does not need it, but the exchange between two places does: without it the exchange is too weak by a constant that falls only as
    one over the size of the sheet (3.90 e^2/(eps L) for a square). Here the exchange uses the repulsion v(r) of two holes at the distance r in an endless plane (nearest image).
(2) strength. Holes move and weaken the repulsion between two others. W = (1 + v chi)^-1 v with the response chi of the calculated states themselves (both spins, static, no average over places). The exchange is then -W rho_s and each place gets the
    energy (W - v)/2 that a hole gains from the polarization around itself. This is the static form of Hedin's theory (Coulomb hole plus screened exchange). There is no strength to fit. Known limits: static, response without the
    correlations between holes (they repel strongly here), one band, small sheets.
modes: fixed (exchange times A), screened (calculated strength, cooled from 100 K), stopped (calculated strength, started at the coldest point from the stopped state of the fixed strength A). compare: free energies of the two states.
usage: python3 scripts/run_screened_exchange.py job... -> results/screened_exchange.json"""
import json
import os
import sys

import numpy as np
from scipy.linalg import eigh, solve

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_exchange as X  # noqa: E402
import run_quantum_uneven as Q  # noqa: E402

OUT = os.path.join(HERE, "..", "results", "screened_exchange.json")
TS = (100.0, 60.0, 40.0, 20.0)
KICK = 0.8                                                                # size of the random start of the spins, share of the density
SPACING = None                                                            # nm between places, if not 0.53/k_F (run_exact_sheets.py)
SCALE = 50.0                                                              # meV
MADELUNG = 3.900265                                                      # potential at a point charge from its images and the background, square lattice, in e^2/L


def plane_v(K, L, a):
    """v(r) (meV) between two places of a lattice of spacing a in an endless plane, for the L x L displacements of the sheet"""
    M = 16 * L
    k = 2 * np.pi * np.fft.fftfreq(M, a)
    q = np.hypot(*np.meshgrid(k, k, indexing="ij"))
    v = np.where(q > 0, 2 * np.pi * Q.E2 / np.where(q > 0, q, 1), 0) * np.interp(q, K["q"], K["F"])
    v = np.fft.ifft2(v).real / a ** 2 + MADELUNG * Q.E2 / (M * a)
    i = np.fft.fftfreq(L, 1 / L).astype(int)
    return v[np.ix_(i, i)]


def response(ev, mu, kT):
    """static response of the density to a potential, both spins, from the calculated states (1/meV, positive)"""
    chi = 0
    for E, U in ev:
        f = 1 / (1 + np.exp(np.clip((E - mu) / kT, -500, 500)))
        occ = np.flatnonzero(f > 1e-5)
        df, dE = f[occ, None] - f[None, :], E[occ, None] - E[None, :]
        same = np.abs(dE) < 1e-7
        w = np.where(same, (f * (1 - f) / kT)[occ, None], -df / np.where(same, 1, dE))
        w[:, occ] *= 0.5                                                # pairs inside occ appear twice
        for a, i in enumerate(occ):
            B = U * U[:, i:i + 1]
            chi = chi + 2 * (B * w[a]) @ B.T
    return chi


def sheet(job):
    """rows of T: g for both dampings, misfits, unpaired share, W/v at the same place"""
    name, W, seed, A, Ts, L, mode = job
    keep, hams = mode in ("screened state", "stopped state"), mode.endswith("hamiltonians")
    mode = mode.split()[0]
    K = Q.kernel(name)
    S = Q.Sheet(K, L, SPACING or 0.53 / K["kF"], W, seed, True)
    N, num, vel = L * L, S.num, Q.hamiltonian(L, 0, S.t)[1:]
    x, y = np.divmod(np.arange(N), L)
    ix = ((x[:, None] - x[None, :]) % L, (y[:, None] - y[None, :]) % L)
    VM = (np.fft.ifft2(S.v).real / S.A ** 2)[ix]
    VX = plane_v(K, L, S.A)[ix]
    H0, q = S.H0 + np.diag((S.ext + S.W).ravel()), np.where(S.q > 0, S.q, 1.0)
    V, R, out = np.zeros(N), None, []
    WX, coh = (A * VX, np.zeros(N)) if mode == "fixed" else (0.4 * VX, np.zeros(N))
    if mode == "stopped":                                                     # start from the stopped state of a fixed strength A, colder first, and see whether it stays
        V, R = sheet((name, W, seed, A, (Ts[0],), L, "state"))
        WX = A * VX
    for T in Ts:
        kT = Q.KB * T
        eps = 1 + 1.5 * S.v * Q.sp.stern(q, S.kF) * (1 - np.exp(-np.pi * Q.HB2M * K["p"] / kT)) / (np.pi * Q.HB2M)
        steps, dw = 0, 0.0
        if R is not None and mode != "stopped":                                              # a new start for the spins at each temperature, otherwise a warm paired state is simply carried on
            b = np.random.default_rng(seed + 9).choice([-1, 1], N) * KICK
            R = [R[0] + np.diag(b * np.diag(R[0])), R[1] - np.diag(b * np.diag(R[1]))]
        for outer in range(25 if mode in ("screened", "stopped") else 1):                  # W is kept fixed until everything else agrees, then calculated again
            for it in range(150):
                steps += 1
                ev = [eigh(H0 + np.diag(V + coh) - (WX * r if R is not None else 0), overwrite_a=True, check_finite=False) for r in (R or (0, 0))]
                mu = X.level(ev, kT, num)
                new = [(U / (1 + np.exp(np.clip((E - mu) / kT, -500, 500)))) @ U.T for E, U in ev]
                if R is None:
                    b = np.random.default_rng(seed + 9).normal(0, 0.05, N)
                    new = [new[0] + np.diag(b * np.diag(new[0])), new[1] - np.diag(b * np.diag(new[1]))]
                    R = [0 * new[0], 0 * new[1]]
                d = (VM @ (np.diag(new[0]) + np.diag(new[1]) - num / N) - V).reshape(L, L)
                d = np.fft.ifft2(np.where(S.q > 0, np.fft.fft2(d) / eps, 0)).real.ravel()
                err, er = np.sqrt(np.mean(d ** 2)), max(np.abs(a - b).max() for a, b in zip(new, R))
                if err < 0.15 and er < 4e-3:
                    V, R = V + d, new
                    break
                # Anderson mixing of the potential (scaled to the size of the density matrix) and both density matrices
                xk = np.concatenate([V / SCALE, R[0].ravel(), R[1].ravel()])
                fk = np.concatenate([d / SCALE, (new[0] - R[0]).ravel(), (new[1] - R[1]).ravel()])
                if it % 40 == 0:
                    xs, fs = [], []
                xs, fs = (xs + [xk])[-8:], (fs + [fk])[-8:]
                step, base = fk, xk
                if len(xs) > 1:
                    dF = np.array([fs[i + 1] - fs[i] for i in range(len(fs) - 1)])
                    dX = np.array([xs[i + 1] - xs[i] for i in range(len(xs) - 1)])
                    M = dF @ dF.T
                    c0 = np.linalg.lstsq(M + 1e-8 * np.trace(M) * np.eye(len(M)), dF @ fk, rcond=None)[0]
                    step, base = fk - c0 @ dF, xk - c0 @ dX
                xn = base + 0.35 * step
                V, R = xn[:N] * SCALE, [xn[N:N + N * N].reshape(N, N), xn[N + N * N:].reshape(N, N)]
            if mode in ("fixed", "state"):
                break
            w = solve(np.eye(N) + VX @ response(ev, mu, kT), VX, check_finite=False)
            w = (w + w.T) / 2
            c = (np.diag(w) - np.diag(VX)) / 2
            dw = np.sqrt(np.mean((c - coh - np.mean(c - coh)) ** 2))
            if dw < 0.4 and outer:
                break
            m2 = 0.7 if outer < 6 else 0.4
            WX, coh = (1 - m2) * WX + m2 * w, (1 - m2) * coh + m2 * c
        if mode == "state":
            return V, R
        if hams:                                                               # for run_exchange_hall.py
            out.append(([H0 + np.diag(V + coh) - WX * r for r in R], T))
            continue
        out.append([*X.conductance(ev, mu, kT, vel, N), err, er, np.abs(np.diag(new[0]) - np.diag(new[1])).sum() / num, np.mean(np.diag(WX) / np.diag(VX)), steps, dw])
    if keep:
        return S, VM, VX, V, coh, WX, R, out[-1]
    return out


def free_energy(S, VM, VX, V, coh, WX, R, kT):
    """free energy (meV) of a settled state: orbitals and occupations of the state, kinetic and site energies, entropy, average repulsion, full exchange, and the correlation energy of the
    random phase approximation, kT/2 sum over n of Tr[ln(1 + v chi_n) - v chi_n]. Returns [F, energy without correlation part and entropy, -TS, correlation part]"""
    N = S.L * S.L
    H0 = S.H0 + np.diag((S.ext + S.W).ravel())
    ev = [eigh(H0 + np.diag(V + coh) - WX * r, check_finite=False) for r in R]
    mu = X.level(ev, kT, S.num)
    fs = [1 / (1 + np.exp(np.clip((E - mu) / kT, -500, 500))) for E, U in ev]
    rho = [(U * f) @ U.T for (E, U), f in zip(ev, fs)]
    n = np.diag(rho[0]) + np.diag(rho[1])
    e = sum(np.sum(H0 * r) for r in rho) + 0.5 * (n - S.num / N) @ VM @ (n - S.num / N) - 0.5 * sum(np.sum(VX * r * r) for r in rho)
    ts = kT * sum(np.sum(np.where((f > 1e-12) & (f < 1 - 1e-12), f * np.log(np.clip(f, 1e-300, 1)) + (1 - f) * np.log(np.clip(1 - f, 1e-300, 1)), 0)) for f in fs)
    pairs = []
    for (E, U), f in zip(ev, fs):
        for i in np.flatnonzero(f > 1e-5):
            j = np.arange(N) if f[i] < 1e-5 else np.flatnonzero((f <= 1e-5) | (np.arange(N) > i))
            pairs.append((U[:, i:i + 1] * U[:, j], (f[i] - f[j]) * (E[j] - E[i]), (E[j] - E[i]) ** 2))
    B, a, d = np.hstack([p[0] for p in pairs]), np.concatenate([p[1] for p in pairs]), np.concatenate([p[2] for p in pairs])
    L = np.linalg.cholesky(VX + 1e-9 * np.trace(VX) / N * np.eye(N))
    C = (L.T @ B).astype(np.float32)

    def term(m):
        if m == 0:
            M = L.T @ response(ev, mu, kT) @ L
        else:
            w = 2 * a / (d + (2 * np.pi * m * kT) ** 2)
            M = ((C * w.astype(np.float32)) @ C.T).astype(float)
        x = np.clip(np.linalg.eigvalsh((M + M.T) / 2), 0, None)
        return np.sum(np.log1p(x) - x)

    ms = np.unique(np.concatenate([np.arange(0, 9), np.round(np.geomspace(10, 6000 / (2 * np.pi * kT), 22)).astype(int)]))
    t = np.array([term(m) for m in ms])
    full = np.arange(1, ms[-1] + 1)
    tt = -np.exp(np.interp(np.log(full), np.log(ms[1:]), np.log(-t[1:])))
    tail = tt[-1] * ms[-1]                                                     # terms fall as 1/m^2 or faster
    ec = 0.5 * kT * (t[0] + 2 * (tt.sum() + tail))
    return [e + ts + ec, e, ts, ec]


def compare(job):
    """the conducting and the stopped state of one sheet at one temperature: free energies, g and unpaired share"""
    name, W, seed, A, T, L = job
    out = []
    for mode in ("screened", "stopped"):
        ladder = tuple(t for t in TS if t > T) + (T,) if mode == "screened" else (T,)      # cooled in steps from 100 K, or started from the stopped state of a fixed strength A
        S, VM, VX, V, coh, WX, R, row = sheet((name, W, seed, A, ladder, L, mode + " state"))
        out.append([*free_energy(S, VM, VX, V, coh, WX, R, Q.KB * T), *row])
    return out


def curve(name, W, A=0.0, L=18, ns=6, Ts=TS, first=0, mode="screened"):
    from multiprocessing import Pool
    with Pool(2) as pool:
        r = np.array(pool.map(sheet, [(name, W, first + s, A, Ts, L, mode) for s in range(ns)], chunksize=1))
    cl = X.clean(name, L, Ts)
    g = lambda m: 1 / (1 / m - 1 / cl)  # noqa: E731
    r3 = X.r3
    m = g(r[:, :, :2].mean(0))
    b = np.array([g(r[np.random.default_rng(k).integers(0, ns, ns)][:, :, :2].mean(0)) for k in range(300)])
    return {"T_K": list(Ts), "g, damping 0.3 and 1 k_B T": [[r3(v) for v in row] for row in m], "error": [[r3(v) for v in row] for row in b.std(0)], "unpaired": [r3(v) for v in r[:, :, 4].mean(0)],
            "W over v at the same place": [r3(v) for v in r[:, :, 5].mean(0)], "worst misfit (meV, density matrix, meV of W), most steps": [r3(r[:, :, 2].max()), r3(r[:, :, 3].max()), r3(r[:, :, 7].max()), int(r[:, :, 6].max())]}


if __name__ == "__main__":
    # jobs as name:W:mode:A:L:ns, with :all for seven temperatures from 140 to 20 K
    if sys.argv[1:] == ["energies"]:                                          # both states of B and C at 20 K, 18 x 18 sites, four sheets each
        from multiprocessing import Pool
        o = json.load(open(OUT)) if os.path.exists(OUT) else {}
        with Pool(2) as pool:
            for n, W in (("C", 130), ("B", 50)):
                r = pool.map(compare, [(n, W, seed, 0.5, 20.0, 18) for seed in range(40, 44)], chunksize=1)
                h = Q.kernel(n)["p"] * (18 * 0.53 / Q.kernel(n)["kF"]) ** 2
                o["energies, " + n] = {"holes per sheet": X.r3(h), "stopped minus conducting (meV per hole)": [X.r3((b[0] - a[0]) / h) for a, b in r], "unpaired share, stopped": [X.r3(b[8]) for a, b in r],
                                       "g, damping 0.3 k_B T, conducting and stopped": [[X.r3(a[4]), X.r3(b[4])] for a, b in r]}
                print(n, o["energies, " + n], flush=True)
        json.dump(o, open(OUT, "w"), indent=1)
        sys.exit()
    for j in sys.argv[1:]:
        n, W, mode, A, L, ns = j.split(":")[:6]
        o = json.load(open(OUT)) if os.path.exists(OUT) else {}
        if j in o:
            continue
        v = curve(n, float(W), float(A), int(L), int(ns), first=40, mode=mode, Ts=X.TS if j.endswith(":all") else TS[::-1] if mode == "stopped" else TS)
        o = json.load(open(OUT)) if os.path.exists(OUT) else {}
        o[j] = v
        json.dump(o, open(OUT, "w"), indent=1)
        print(j, json.dumps(v), flush=True)
