"""Do holes that repel each other get stuck above random Mg? Spin-up and spin-down holes settled separately (B and C).

run_quantum_uneven.py (mode hall) found that independent holes above the random Mg of B and C neither get stuck nor give the measured rise of the Hall density. Zhang, Foster and
Mueller (arXiv:2608.28739) find for electrons among random donors that the repulsion leaves unpaired spins, which make the gas insulating on cooling. Here the holes of B and C move on the
same sheets (40 x 40 sites, 1.25 nm; ions and donors at random places, random site energies of width W for the short-range centres), and at each temperature the potential, the density and the spin
density are made to agree: average repulsion plus exchange and correlation of the two-dimensional gas with spin (Tanatar and Ceperley 1989, unpolarized and fully polarized,
exchange scaled exactly with the polarization, correlation interpolated with the same weight). Such equations can have several solutions, so at
each temperature three starts are settled and the state of lowest free energy is kept; the state with equal spins is also kept for comparison. Kubo formula as before (6 flux quanta, both signs,
damping 0.3 and 1 k_B T). W = 70 (C), 60 meV (B) as in the mode hall; P3 with W = 73 meV on sites 0.70 nm apart, which alone gives g = 4.2, as neutral Mg and alloy do. Spins point up or down only; fluctuations in time, hopping and noncollinear spins are left out.
The unpaired share is int |n_up - n_down| / int n.
With 'thick' or 'thick pair' at the end exchange and correlation are reduced by the finite thickness of the gas (run_quantum_uneven.thick).
The widths W = 70 (C) and 60 meV (B) are NOT those of the known centres. They were chosen so that g at 100 K comes out near the measured one, so they also stand for the part of the resistance that is not
explained. With neutral Mg and alloy alone, W = 23.4 (C) and 22.5 meV (B) (run_together.width). donors=N puts N extra donors per cm^3 in the last 10 nm of the cap, each with one more ionized Mg in the barrier, as in
run_donor_limit.py: do they, in place of the strong site energies, give the measured rise of resistance and Hall density?
usage: python3 scripts/run_spin_sheets.py B|C|P3|E|"D, AlN below" W sheets [T1,T2,.. first_seed thick [pair] donors=N] -> results/spin_sheets.json (default 100, 40, 20, 12 K; 8 sheets about 1.5 h on two cores)"""
import json
import os
import sys

import numpy as np
from scipy.linalg import eigh

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_quantum_uneven as Q  # noqa: E402
from run_quantum_uneven import CS, E2, KB, NF, apply_v, fermi, hamiltonian, sp  # noqa: E402

OUT = os.path.join(HERE, "..", "results", "spin_sheets.json")
TS, S0_ = (100.0, 40.0, 20.0, 12.0), 0                               # temperatures and first seed, changed on the command line
r3 = lambda v: float("%.3g" % v)  # noqa: E731


def e_xc(n, z):
    """exchange and correlation energy per hole (Ry*), density n (nm^-2), polarization z"""
    rs = 1 / np.sqrt(np.pi * n) / sp.AB
    x = np.sqrt(rs)
    c = lambda a, b, d, e: a * (1 + b * x) / (1 + b * x + d * x ** 2 + e * x ** 3)  # noqa: E731
    w = ((1 + z) ** 1.5 + (1 - z) ** 1.5) / 2
    c0, c1 = c(-0.3568, 1.13, 0.9052, 0.4165), c(-0.0515, 340.5813, 75.2293, 37.0170)
    f = (w - 1) / (np.sqrt(2) - 1)
    return -8 * np.sqrt(2) / (3 * np.pi) / rs * w + c0 + f * (c1 - c0)


def table():
    """potentials of both spins on a grid of densities (n_up, n_down)"""
    s = np.concatenate([[0.0], np.geomspace(1e-5, 1.5, 260)])
    U, D = np.meshgrid(s, s, indexing="ij")
    F = lambda u, d: (u + d) * e_xc(np.maximum(u + d, 1e-9), np.clip((u - d) / np.maximum(u + d, 1e-9), -1, 1))  # noqa: E731
    h = 1e-3 * (U + 1e-5)
    return s, (F(U + h, D) - F(np.maximum(U - h, 0), D)) / (U + h - np.maximum(U - h, 0)) * E2 / (2 * sp.AB)


S_, V_ = table()
E_THIN, V_THIN = e_xc, V_.copy()


def amgb(rs, z):
    """correlation energy per hole (Ry*) of the uniform gas with polarization z, Attaccalite, Moroni, Gori-Giorgi and Bachelet, Phys. Rev. Lett. 88, 256601 (2002); checked against libxc"""
    a, b, c = (-0.1925, 0.117331, 0.0234188), (0.0863136, -3.394e-2, -0.037093), (0.057234, -7.66765e-3, 0.0163618)
    e, f, g, h = (1.0022, 0.4133, 1.424301), (-0.02069, 0, 0), (0.340, 6.68467e-2, 0), (1.747e-2, 7.799e-4, 1.163099)
    x = np.sqrt(rs)
    al = [a[i] + (b[i] * rs + c[i] * rs ** 2 - a[i] * h[i] * rs ** 3) * np.log1p(1 / (e[i] * rs + f[i] * rs * x + g[i] * rs ** 2 + h[i] * rs ** 3)) for i in range(3)]
    ex = -4 * np.sqrt(2) / (3 * np.pi) / rs
    full = ex * ((1 + z) ** 1.5 + (1 - z) ** 1.5) / 2
    ex6 = full - ex * (1 + 3 / 8 * z ** 2 + 3 / 128 * z ** 4)
    return 2 * ((np.exp(-1.3386 * rs) - 1) * ex6 + al[0] + al[1] * z ** 2 + al[2] * z ** 4)


def spin_field(y, rs):
    """G_-(q)/(A_- y), y = q/k_F: local field of the spin response, fit of Davoudi, Polini, Giuliani and Tosi, Phys. Rev. B 64, 233110 (2001) to quantum Monte Carlo data (r_s up to 10)"""
    rs, y = min(rs, 10.0), np.maximum(y, 1e-6)
    x, A, k = rs / 10, 1 / (np.pi + 1.4954 * rs + 0.3193 * np.sqrt(rs)), np.sqrt(1 + 0.0082 * rs ** 2)
    e = lambda r: amgb(r, 0.0)  # noqa: E731
    B, C = 0.5 / (1 + 1.372 * rs + 0.083 * rs ** 2), -rs / (2 * np.sqrt(2)) * (e(rs) + rs * (e(rs * 1.001) - e(rs * 0.999)) / (0.002 * rs))
    al, be = np.exp(-(0.2231 + 81.2115 * x) / (1 + 54.6665 * x + 50.7534 * x ** 2)), 0.8089 - 0.4025 * x ** 3 - 0.0941 * np.sqrt(x)
    P = (np.exp(-(12.6262 + 20.9673 * x) / (1 + 12.4002 * x)) * y ** 2 + (0.0531 * (1 - np.exp(-2.154 * rs ** 2)) - 0.4984 * x ** 1.5 + 0.4021 * x ** 2) * y ** 4
         + (-0.0076 * (1 - np.exp(-rs)) + 0.0977 * x ** 1.5 - 0.0726 * x ** 2) * y ** 6 - 0.0027 * x * y ** 8)
    return (A * y * (k / np.sqrt(1 + (A * k * y / B) ** 2) + (1 - k) * np.exp(-y ** 2 / 4)) + C * y * (1 - np.exp(-be * y ** 2)) + P * np.exp(-al * y ** 2)) / (A * y)


def thickness(K):
    """exchange energy of the gas of finite thickness over that of an infinitely thin sheet, at its mean density"""
    return float(np.interp(K["p"], Q._n, Q.thick(K)["ratio"]))


def set_xc(c=1.0, K=None):
    """exchange and correlation multiplied by the number c, or, for K from run_quantum_uneven.thick, the modern spin-dependent energies (amgb), all reduced by the
    thickness of the gas at the local density (exchange and correlation nearly cancel in the spin response, so reducing them by different factors would be wrong)"""
    global e_xc, V_
    e_xc = E_THIN
    if K is not None:
        r = lambda n: np.interp(n, Q._n, K["ratio"])  # noqa: E731

        def e_xc(n, z):
            rs = 1 / np.sqrt(np.pi * n) / sp.AB
            ex = -8 * np.sqrt(2) / (3 * np.pi) / rs
            return (ex / 2 * ((1 + z) ** 1.5 + (1 - z) ** 1.5) + amgb(rs, z)) * r(n)
        V_ = table()[1]
    else:
        e_xc = (lambda n, z: c * E_THIN(n, z)) if c != 1 else E_THIN
        V_ = c * V_THIN


def v_xc(u, d):
    from scipy.interpolate import RegularGridInterpolator
    f = RegularGridInterpolator((S_, S_), V_, bounds_error=False, fill_value=None)
    c = lambda a: np.clip(a, 1e-5, 1.5)  # noqa: E731
    return f(np.stack([c(u), c(d)], -1)), f(np.stack([c(d), c(u)], -1))


def smooth(S, a, spin=False):
    return np.fft.ifft2(np.fft.fft2(a) * (getattr(S, "sms", S.sm) if spin else S.sm)).real


def both(S, u, d):
    """sum and difference of two fields, each smoothed with its own range, back as up and down"""
    s, m = smooth(S, u + d), smooth(S, u - d, True)
    return (s + m) / 2, (s - m) / 2


def solve(S, T, V, spin, nmax=60, tol=0.02):
    """V: (up, down) potentials without the site energies; returns potentials, densities, mismatch"""
    chi, eps = S.linear(T)
    kT, L = KB * T, S.L
    Vs, Rs = [], []
    for it in range(nmax):
        E, U = zip(*[eigh(S.H0 + np.diag((v + S.W).ravel()), check_finite=False) for v in V])
        f = fermi(np.sort(np.concatenate(E)), kT, 2 * S.num)              # fermi() counts each level twice
        ev = np.sort(np.concatenate(E))
        n = [((u ** 2) @ np.interp(e, ev, f)).reshape(L, L) / S.A ** 2 for e, u in zip(E, U)]
        if not spin:
            n = [(n[0] + n[1]) / 2] * 2
        hart = S.ext + np.fft.ifft2(np.fft.fft2(n[0] + n[1]) * S.v).real
        x = v_xc(*[np.maximum(a, 0) for a in both(S, *n)])
        new = [hart + a for a in both(S, *x)]
        r = np.array([new[i] - V[i] for i in (0, 1)])
        mean, dif = (r[0] + r[1]) / 2, (r[0] - r[1]) / 2
        mean = np.fft.ifft2(np.where(S.q > 0, np.fft.fft2(mean) / np.maximum(eps, 0.5), 0)).real
        err = np.sqrt(np.mean(np.fft.ifft2(np.fft.fft2(mean) * chi).real ** 2) + np.mean((dif * chi[0, 1]) ** 2)) / S.K["p"]
        if err < tol:
            break
        step = np.array([mean + dif, mean - dif]).ravel()
        Vs, Rs = (Vs + [np.array(V).ravel()])[-6:], (Rs + [step])[-6:]
        dV = 0.4 * step
        if len(Rs) > 2:
            dR, dX = np.array([Rs[-1] - a for a in Rs[:-1]]).T, np.array([Vs[-1] - a for a in Vs[:-1]]).T
            g = np.linalg.lstsq(dR, Rs[-1], rcond=1e-4)[0]
            if np.abs(g).sum() < 6:
                dV = 0.4 * (Rs[-1] - dR @ g) - dX @ g
        V = np.array(V) + dV.reshape(2, L, L)
    return V, n, err


def free_energy(S, V, T):
    """free energy per hole (meV) of the mean-field state made by the potentials V: levels, less the double-counted repulsion, plus exchange and correlation, less T times entropy"""
    kT, L = KB * T, S.L
    E, U = zip(*[eigh(S.H0 + np.diag((v + S.W).ravel()), check_finite=False) for v in V])
    ev = np.sort(np.concatenate(E))
    f = fermi(ev, kT, 2 * S.num)
    n = [((u ** 2) @ np.interp(e, ev, f)).reshape(L, L) / S.A ** 2 for e, u in zip(E, U)]
    g = np.clip(f, 1e-14, 1 - 1e-14)
    ns, (a, b) = n[0] + n[1], [np.maximum(v, 1e-9) for v in both(S, *n)]
    hart = np.fft.ifft2(np.fft.fft2(ns) * S.v).real
    out = np.sum(f * ev) + kT * np.sum(g * np.log(g) + (1 - g) * np.log(1 - g)) - S.A ** 2 * np.sum(n[0] * V[0] + n[1] * V[1])
    out += S.A ** 2 * np.sum(ns * (S.ext + 0.5 * hart) + (a + b) * e_xc(a + b, (a - b) / (a + b)) * E2 / (2 * sp.AB))
    return out / S.num


def kubo(S, V, T):
    N, kT, out = S.L ** 2, KB * T, np.zeros((len(CS), 2))
    for s in (1, -1):
        H, vx, vy = hamiltonian(S.L, s * NF, S.t)
        st = [eigh(H + np.diag((v + S.W).ravel()), check_finite=False) for v in (V if not np.array_equal(V[0], V[1]) else V[:1])]
        ev = np.sort(np.concatenate([e for e, _ in st] * (3 - len(st))))
        fa = fermi(ev, kT, 2 * S.num)
        for E, U in st:
            Uc = U.conj().T
            Ax, Bm = Uc @ apply_v(vx, U), Uc @ apply_v(vy, U)
            diag, cross, dE = (np.abs(Ax) ** 2 + np.abs(Bm) ** 2) / 2, Ax * Bm.T, E[:, None] - E[None, :]
            f = np.interp(E, ev, fa)
            same = np.abs(dE) < 1e-9
            D = np.where(same, (f * (1 - f) / kT)[:, None], -(f[:, None] - f[None, :]) / np.where(same, 1, dE))
            for b, c in enumerate(CS):
                G = 1 / (c * kT - 1j * dE)
                out[b] += 0.5 * 2 * (3 - len(st)) * np.pi * np.array([np.sum(D * diag * G.real), s * np.sum(D * cross * G).real]) / N
    return out


def job(a):
    """at each temperature three starts (equal spins; the best state of the last temperature; strong random spin fields) are settled, and the one of lowest free energy is kept"""
    K, W, seed = a
    set_xc(K=K if "ratio" in K else None)
    S = Q.Sheet(K, 40, K["A"], W, seed)
    S.sms = np.sqrt(np.maximum(spin_field(S.q / S.kF, 1 / np.sqrt(np.pi * K["p"]) / sp.AB), 0)) if "ratio" in K else S.sm
    rng = np.random.default_rng(1000 + seed)
    V0 = np.fft.ifft2(np.fft.fft2(S.ext) / np.maximum(S.linear(TS[0])[1], 0.5)).real
    eq, best, out = np.array([V0, V0]), None, []
    for T in TS:
        V, n, err = solve(S, T, eq, False)
        eq = np.array([(V[0] + V[1]) / 2] * 2)
        cand = [(free_energy(S, eq, T), eq, n, err)]
        starts = []
        if best is not None:
            c = smooth(S, rng.normal(0, 2.0, (40, 40)))
            starts.append(best + np.array([c, -c]))
        c = smooth(S, rng.normal(0, 40.0, (40, 40)))
        starts.append(eq + np.array([c, -c]))
        for v in starts:
            V, n, err = solve(S, T, v, True)
            cand.append((free_energy(S, V, T), V, n, err))
        i = int(np.argmin([c[0] for c in cand]))
        F, best, n, err = cand[i]
        un = lambda m: float(np.abs(m[0] - m[1]).sum() / (m[0] + m[1]).sum())  # noqa: E731
        out.append({"free": kubo(S, best, T).tolist(), "equal": kubo(S, eq, T).tolist(), "unpaired": un(n), "moment": float(abs((n[0] - n[1]).sum()) / (n[0] + n[1]).sum()),
                    "F_minus_equal_K": [float((c[0] - cand[0][0]) / KB) for c in cand[1:]], "unpaired_all": [un(c[2]) for c in cand[1:]], "start": i, "mismatch": max(c[3] for c in cand),
                    "rms": float(np.std(n[0] + n[1]) / np.mean(n[0] + n[1]))})
        print(seed, T, {k: v for k, v in out[-1].items() if k not in ("free", "equal")}, np.round(np.array(out[-1]["free"])[:, 0], 3), np.round(np.array(out[-1]["equal"])[:, 0], 3), flush=True)
    return out


if __name__ == "__main__":
    from multiprocessing import Pool
    g, W, ns = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
    if len(sys.argv) > 4:
        TS = tuple(float(v) for v in sys.argv[4].split(","))
        S0_ = int(sys.argv[5]) if len(sys.argv) > 5 else 0
    thick = "thick" in sys.argv
    K = Q.kernel(g)
    K["A"] = 1.25 if g in "BC" else 0.53 / K["kF"]                       # site spacing (nm)
    N = next((float(a[7:]) for a in sys.argv if a.startswith("donors=")), 0.0)
    if N:
        import run_donor_limit
        K["slabs"] = run_donor_limit.with_donors(g, N)["slabs"]
    if thick:
        K = Q.thick(K, Q.PAIR if "pair" in sys.argv else 1.0)
    S0 = Q.Sheet({**K, "slabs": []}, 40, K["A"], 0.0, 0)
    dens = lambda k: k[..., 0] ** 2 / k[..., 1] + k[..., 1]  # noqa: E731
    clean = np.array([kubo(S0, np.zeros((2, 40, 40)), T) for T in TS])
    with Pool(2) as pool:
        r = pool.map(job, [(K, W, S0_ + s) for s in range(ns)], chunksize=1)
    m = lambda key: [r3(np.mean([a[i][key] for a in r])) for i in range(len(TS))]  # noqa: E731
    res = {"T_K": TS, "sheets": ns, "first seed": S0_, "unpaired share": m("unpaired"), "net moment": m("moment"), "rms density": m("rms"), "worst mismatch": r3(max(t["mismatch"] for a in r for t in a)),
           "free energy per hole below equal spins (K), lowest": [r3(np.mean([-min(t["F_minus_equal_K"] + [0]) for t in q])) for q in zip(*r)]}
    for key in ("free", "equal"):
        k = np.array([[t[key] for t in a] for a in r])
        rng = np.random.default_rng(1)
        bs = np.array([k[rng.integers(0, ns, ns)].mean(0) for _ in range(400)])
        h, hb = dens(k.mean(0)) / dens(clean), dens(bs) / dens(clean)
        res["spins " + key] = {"damping %g kT" % c: {"g": [r3(v) for v in k.mean(0)[:, i, 0]], "g error": [r3(v) for v in bs[:, :, i, 0].std(0)], "Hall over clean": [r3(v) for v in h[:, i]],
                                                    "error": [r3(v) for v in hb[:, :, i].std(0)]} for i, c in enumerate(CS)}
    res["per sheet"] = r
    print(g, W, json.dumps({k: v for k, v in res.items() if k != "per sheet"}), flush=True)
    o = json.load(open(OUT)) if os.path.exists(OUT) else {}
    o["%s W=%g" % (g, W) + (", seeds from %d" % S0_ if S0_ else "") + (", thick" + (" pair" if "pair" in sys.argv else "") if thick else "") + (", %g donors" % N if N else "")] = res
    json.dump(o, open(OUT, "w"), indent=1)
