"""Two quantum checks of the uneven density above random Mg ions (run_ion_spread.py, run_ion_maps.py).

The holes are waves on a periodic sheet of 40 x 40 sites above the ions of run_ion_maps.py, at the calculated depths and with the calculated hole profile.
density: all states are found exactly in the potential of the ions, of the other holes and of exchange and correlation (Tanatar and Ceperley; its range is
   limited so that its linear response is the G of run_ion_spread.py, constant beyond k_F), and filled at temperature T until density and potential agree
   (about 1 %). The rms variation for waves up to k_F, 2 k_F and for all is compared with the linear response used in run_ion_maps.py (same ions, places
   that would hold less than no holes set empty). Site spacing 0.53/k_F.
scatter: conductance g of the charged centres alone (barrier Mg, ionized cap Mg, donors) in the self-consistent potential, from the Kubo formula without
   field at 20 K, with and without exchange and correlation; damping 0.1 to 1 k_B T, its share taken out with a sheet without centres.
hall: Kubo formula as in run_hall_quantum.py (6 flux quanta, both signs, damping c k_B T, c = 0.3 and 1) for the screened potential of the ions (linear
   response) plus random site energies of width W (meV), which stand for the short-range centres. Spacing 1.25 nm. The Hall density is divided by that of a
   clean sheet of the same lattice. Holes below an edge, hopping and the holes' interaction beyond the average potential are not put in.
With 'thick' or 'thick pair' at the end (density, scatter) the finite thickness of the gas is put in, in two ways (thick()).
usage: python3 scripts/run_quantum_uneven.py density [sheets]      (all gases, about 25 min)
       python3 scripts/run_quantum_uneven.py scatter sheets [T] [B,C]   (all gases about 1 h)
       python3 scripts/run_quantum_uneven.py hall B|C W sheets     (about 10 s per sheet) -> results/quantum_uneven.json"""
import json
import os
import sys

import numpy as np
from scipy.linalg import eigh

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_ion_spread as sp  # noqa: E402

OUT = os.path.join(HERE, "..", "results", "quantum_uneven.json")
HB2M, E2, KB = 76.1996 / 1.9, 1439.96 / 10.4, 0.0861733      # hbar^2/m (meV nm^2), e^2/(4 pi eps) (meV nm), meV/K
NF, CS = 6, (0.3, 1.0)
GASES = {"B": ("Zheng B", False), "C": ("Zheng C", False), "D, AlN below": ("Zheng D", True), "D, AlN on top": ("Zheng D", False),
         "E": ("Zheng E / Ng", False), "P1": ("Patelli pristine", False), "P2": ("Patelli 780C", False), "P3": ("Patelli 860C", False),
         "P4": ("Patelli 900C", False)}


def hamiltonian(L, nphi, t):
    N = L * L
    x, y = np.divmod(np.arange(N), L)
    i, ph = np.arange(N), 2 * np.pi * nphi / N
    X, Y = np.zeros((N, N), complex), np.zeros((N, N), complex)
    Y[x * L + (y + 1) % L, i] += -t * np.exp(1j * ph * x)
    X[((x + 1) % L) * L + y, i] += -t * np.where(x == L - 1, np.exp(-1j * ph * L * y), 1.0)
    H = X + Y + (X + Y).conj().T + 4 * t * np.eye(N)
    return (H.real if nphi == 0 else H), -1j * (X - X.conj().T), -1j * (Y - Y.conj().T)


def fermi(E, kT, number):
    lo, hi = E[0] - 40 * kT - 1, E[-1] + 1
    for _ in range(60):
        m = 0.5 * (lo + hi)
        lo, hi = (m, hi) if 2 * np.sum(1 / (1 + np.exp(np.clip((E - m) / kT, -500, 500)))) < number else (lo, m)
    return 1 / (1 + np.exp(np.clip((E - m) / kT, -500, 500)))


_n = np.geomspace(1e-6, 2.0, 4000)
_f = _n * (np.array([sum(sp.e_xc(v)) for v in _n]))
_vxc = np.gradient(_f, _n) * E2 / (2 * sp.AB)                    # Ry* = e^2/(8 pi eps a_B)


PAIR = 1.35


def thick(K, c=1.0):
    """the same gas with its finite thickness. The exchange and correlation energy per hole at density n is multiplied by 1 - c (1 - r), r the ratio of the exchange energies with and without the
    form factor F(q) of the hole profile. c = 1: exchange only (too small a reduction, since correlation is reduced as well). c = PAIR = 1.35: the first-order change of the whole energy with the
    pair structure of the gas, as in De Palo et al., Phys. Rev. Lett. 94, 226405 (2005) (too large, since the first order is an upper bound of the energy); 1.35 fits all gases (run_thickness.py).
    'field': the response to a wave q then grows as in quantum Monte Carlo data (run_ion_spread.qmc_field) instead of staying constant beyond k_F."""
    x = (np.arange(2000) + 0.5) / 2000                                # q / 2 k_F
    o = np.arccos(x) - x * np.sqrt(1 - x ** 2)
    r = np.array([o @ np.interp(2 * np.sqrt(2 * np.pi * v) * x, K["q"], K["F"]) for v in _n]) / o.sum()
    ratio = 1 - c * (1 - r)
    v = np.gradient(_f * ratio, _n)
    slope = np.gradient(v, _n)
    return {**K, "ratio": ratio, "vxc": v * E2 / (2 * sp.AB), "x": float(-np.interp(K["p"], _n, slope) / (4 * np.pi * sp.AB)), "field": True}


class Sheet:
    def __init__(self, K, L, A, W, seed, xc=True):
        self.K, self.L, self.A, self.xc = K, L, A, xc
        rng = np.random.default_rng(seed)
        self.t = HB2M / 2 / A ** 2
        k = 2 * np.pi * np.fft.fftfreq(L, A)
        self.q = q = np.hypot(*np.meshgrid(k, k, indexing="ij"))
        self.num = K["p"] * (L * A) ** 2
        self.W = rng.uniform(-W / 2, W / 2, (L, L))
        self.kF = K["kF"]
        qs = np.where(q > 0, q, 1.0)
        self.v = np.where(q > 0, 2 * np.pi * E2 / qs, 0) * np.interp(q, K["q"], K["F"])
        self.sm = np.sqrt(np.maximum(sp.qmc_field(q / self.kF, 1 / np.sqrt(np.pi * K["p"]) / sp.AB)[0], 0) if K.get("field") else np.minimum(1, self.kF / qs))
        ext = np.zeros((L, L), complex)
        for sgn, nn, E, _ in K["slabs"]:
            c = np.zeros((L, L))
            m = rng.poisson(nn * (L * A) ** 2)
            np.add.at(c, (rng.integers(0, L, m), rng.integers(0, L, m)), sgn / A ** 2)
            ext += np.fft.fft2(c) * np.interp(q, K["q"], E) * np.where(q > 0, 2 * np.pi * E2 / qs, 0)
        self.ext = -np.fft.ifft2(ext).real
        self.H0 = hamiltonian(L, 0, self.t)[0]

    def linear(self, T):
        """response of free holes and the screening factor of the potential, as in run_ion_maps.py"""
        q, K = np.where(self.q > 0, self.q, 1.0), self.K
        chi = sp.stern(q, self.kF) * (1 - np.exp(-np.pi * HB2M * K["p"] / KB / T)) / (np.pi * HB2M)
        return chi, 1 + (self.v - 2 * np.pi * E2 * self.sm ** 2 * K["x"] * self.xc) * chi

    def potential(self, n):
        nt = np.fft.ifft2(np.fft.fft2(n) * self.sm).real
        x = np.fft.ifft2(np.fft.fft2(np.interp(np.clip(nt, 1e-6, None), _n, self.K.get("vxc", _vxc))) * self.sm).real
        return self.ext + np.fft.ifft2(np.fft.fft2(n) * self.v).real + x * self.xc

    def density(self, V, T):
        E, U = eigh(self.H0 + np.diag((V + self.W).ravel()), overwrite_a=True, check_finite=False)
        f = fermi(E, KB * T, self.num)
        return 2 * ((U ** 2) @ f).reshape(self.L, self.L) / self.A ** 2

    def solve(self, T, V=None, tol=1e-2, nmax=30):
        """self-consistent potential; steps preconditioned with the linear response, Anderson mixing"""
        K = self.K
        chi, eps = self.linear(T)
        if V is None:
            V = np.fft.ifft2(np.fft.fft2(self.ext) / eps).real
        Vs, Rs = [], []
        for it in range(nmax):
            n = self.density(V, T)
            r = self.potential(n) - V
            r = np.fft.ifft2(np.where(self.q > 0, np.fft.fft2(r) / np.maximum(eps, 0.5), 0)).real
            err = np.sqrt(np.mean(np.fft.ifft2(np.fft.fft2(r) * chi).real ** 2)) / K["p"]
            if err < tol:
                break
            Vs.append(V.ravel())
            Rs.append(r.ravel())
            Vs, Rs = Vs[-6:], Rs[-6:]
            dV = r.ravel() * 0.6
            if len(Rs) > 1:
                dR = np.array([Rs[-1] - x for x in Rs[:-1]]).T
                dX = np.array([Vs[-1] - x for x in Vs[:-1]]).T
                g = np.linalg.lstsq(dR, Rs[-1], rcond=1e-6)[0]
                dV = 0.6 * (Rs[-1] - dR @ g) - dX @ g
            V = V + dV.reshape(V.shape)
        return V, n, err

    def kubo(self, V, T):
        N, kT = self.L ** 2, KB * T
        out = np.zeros((len(CS), 2))
        for s in (1, -1):
            H, vx, vy = hamiltonian(self.L, s * NF, self.t)
            E, U = eigh(H + np.diag((V + self.W).ravel()), overwrite_a=True, check_finite=False)
            Uc = U.conj().T
            Ax, B = Uc @ apply_v(vx, U), Uc @ apply_v(vy, U)
            diag, cross, dE = (np.abs(Ax) ** 2 + np.abs(B) ** 2) / 2, Ax * B.T, E[:, None] - E[None, :]
            f = fermi(E, kT, self.num)
            same = np.abs(dE) < 1e-9
            D = np.where(same, (f * (1 - f) / kT)[:, None], -(f[:, None] - f[None, :]) / np.where(same, 1, dE))
            for b, c in enumerate(CS):
                G = 1 / (c * kT - 1j * dE)
                out[b] += 0.5 * 4 * np.pi * np.array([np.sum(D * diag * G.real), s * np.sum(D * cross * G).real]) / N
        return out


def apply_v(v, U):
    from scipy.sparse import csr_matrix
    return csr_matrix(v) @ U


def kernel(n):
    """run_ion_maps.kernels for any of the gases"""
    name, below = GASES[n]
    p = sp.SAMP[name]["p2DHG"] * 1e-14
    zg, wg, zz, nmg, rest = sp.charges(name, below, p)
    q = np.concatenate([[1e-4], np.linspace(5e-3, 6.0, 260)])
    E = np.array([[wg @ np.exp(-k * np.abs(z0 - zg)) for z0 in zz] for k in q])
    F = np.array([wg @ np.exp(-k * np.abs(zg[:, None] - zg[None, :])) @ wg for k in q])
    pr = sp.profile("Patelli 860C" if n[0] == "P" else name, below, **({"p_target": p * 1e14} if n in ("P1", "P2", "P4") else {}))
    near = np.abs(pr["z"]) < 40
    nd = np.clip(pr["nd"][near], 0, None) * pr["dz"]
    slabs = []
    for c, sgn in ((nmg, 1), (np.clip(rest - nd, 0, None), 1), (nd, -1)):
        if c.sum() <= 0:
            continue
        cum = np.minimum((np.cumsum(c) / c.sum() * 12).astype(int), 11)
        for b in range(12):
            i = cum == b
            if c[i].sum() > 0:
                slabs.append((sgn, float(c[i].sum()), E[:, i] @ c[i] / c[i].sum(), None))
    return {"p": p, "kF": np.sqrt(2 * np.pi * p), "q": q, "F": F, "slabs": slabs, "x": sp.xc_length(p)}


def density_job(job):
    K, T, seed = job
    S = Sheet(K, 40, 0.53 / K["kF"], 0.0, seed)
    V, d, err = S.solve(T)
    chi, eps = S.linear(T)
    f = -np.fft.fft2(S.ext) / eps * chi / K["p"]
    d = np.fft.fft2(d / d.mean() - 1)
    a, b = [], []
    for c in (1, 2, 99):
        sel = (S.q <= c * S.kF) & (S.q > 0)
        a.append(np.std(np.fft.ifft2(d * sel).real))
        u = np.maximum(1 + np.fft.ifft2(f * sel).real, 0)
        b.append(np.std(u / u.mean()))
    return a, b, err


def scatter_job(job):
    """g of the self-consistent potential of the charged centres alone, no magnetic field, damping c k_B T"""
    K, T, seed, xc = job
    S = Sheet(K, 40, 0.53 / K["kF"], 0.0, seed, xc)
    out = []
    V = S.solve(T)[0]
    for v in (V, np.zeros((40, 40))):
        E, U = eigh(S.H0 + np.diag(v.ravel()), overwrite_a=True, check_finite=False)
        kT, f = KB * T, fermi(E, KB * T, S.num)
        M = 0
        for dv in hamiltonian(40, 0, S.t)[1:]:
            M = M + np.abs(U.T @ apply_v(dv, U)) ** 2 / 2
        dE = E[:, None] - E[None, :]
        same = np.abs(dE) < 1e-9
        D = np.where(same, (f * (1 - f) / kT)[:, None], -(f[:, None] - f[None, :]) / np.where(same, 1, dE))
        out.append([4 * np.pi * np.sum(D * M * c * kT / ((c * kT) ** 2 + dE ** 2)) / 1600 for c in (0.1, 0.3, 1.0)])
    return out


def hall_job(job):
    K, W, seed, ions = job
    S = Sheet(K, 40, 1.25, W, seed)
    r = []
    for T in (20.0, 40.0, 100.0):
        V = np.fft.ifft2(np.fft.fft2(S.ext) / np.maximum(S.linear(T)[1], 0.3)).real if ions else np.zeros((40, 40))
        r.append(S.kubo(V, T))
    return r


def save(key, val):
    o = json.load(open(OUT)) if os.path.exists(OUT) else {}
    o[key] = val
    json.dump(o, open(OUT, "w"), indent=1)
    print(key, json.dumps(val), flush=True)


if __name__ == "__main__":
    from multiprocessing import Pool
    r3 = lambda v: float("%.3g" % v)  # noqa: E731
    TH = ", thick" + (" pair" if "pair" in sys.argv else "") if "thick" in sys.argv else ""
    if TH:
        kernel = lambda n, k=kernel, c=PAIR if "pair" in TH else 1.0: thick(k(n), c)  # noqa: E731
        sys.argv = [a for a in sys.argv if a not in ("thick", "pair")]
    if sys.argv[1] == "density":
        ns, out = int(sys.argv[2]) if len(sys.argv) > 2 else 6, {}
        for n in GASES:
            K, out[n] = kernel(n), {}
            for T in (20.0, 60.0):
                with Pool(2) as pool:
                    r = pool.map(density_job, [(K, T, s) for s in range(ns)])
                a, b = np.array([x[0] for x in r]), np.array([x[1] for x in r])
                out[n]["%g K" % T] = {"quantum, waves up to k_F, 2 k_F, all": [r3(v) for v in a.mean(0)], "linear, same": [r3(v) for v in b.mean(0)],
                                      "error": [r3(v) for v in a.std(0) / ns ** 0.5], "worst mismatch": r3(max(x[2] for x in r))}
            print(n, json.dumps(out[n]), flush=True)
            save("density" + TH, {"sheets": ns, **out})
    elif sys.argv[1] == "scatter":
        ns, T, out = int(sys.argv[2]), float(sys.argv[3]) if len(sys.argv) > 3 else 20.0, {}
        for n in (sys.argv[4].split(",") if len(sys.argv) > 4 else GASES):
            K, out[n] = kernel(n), {}
            for lab, xc in (("holes keep apart", True), ("average repulsion only", False))[:1 if TH else 2]:
                with Pool(2) as pool:
                    r = np.array(pool.map(scatter_job, [(K, T, s, xc) for s in range(ns)], chunksize=1))
                a, cl = r[:, 0].mean(0), r[:, 1].mean(0)
                g = 1 / (1 / a - 1 / cl)                              # the damping taken out
                out[n][lab] = {"g": [r3(v) for v in g], "error": [r3(v) for v in g * r[:, 0].std(0) / ns ** 0.5 / a * g / a], "g with damping": [r3(v) for v in a]}
            print(n, json.dumps(out[n]), flush=True)
            save("scatter" + ("" if T == 20 else " %g K" % T) + TH, {"sheets": ns, "T_K": T, "damping / k_B T": [0.1, 0.3, 1.0], **out})
    else:
        n, W, ns = sys.argv[2], float(sys.argv[3]), int(sys.argv[4])
        K = kernel(n)
        clean = np.array(hall_job((K, 0.0, 0, False)))
        dens = lambda k: k[..., 0] ** 2 / k[..., 1] + k[..., 1]  # noqa: E731
        with Pool(2) as pool:
            r = np.array(pool.map(hall_job, [(K, W, s, True) for s in range(ns)], chunksize=1))
        m = r.mean(0)
        h = dens(m) / dens(clean)
        rng = np.random.default_rng(1)
        bs = np.array([dens(r[rng.integers(0, ns, ns)].mean(0)) for _ in range(400)]) / dens(clean)
        save("hall %s W=%g" % (n, W), {"sheets": ns, "T_K": [20, 40, 100], "clean_over_true": [[r3(v) for v in q] for q in dens(clean) * NF / 2500 / K["p"]],
             **{"damping %.1f kT" % c: {"g": [r3(v) for v in m[:, i, 0]], "Hall_over_true": [r3(v) for v in h[:, i]], "error": [r3(v) for v in bs[:, :, i].std(0)],
                                        "rise 20 K over 100 K": [r3(h[0, i] / h[2, i]), r3((bs[:, 0, i] / bs[:, 2, i]).std())]} for i, c in enumerate(CS)}})
