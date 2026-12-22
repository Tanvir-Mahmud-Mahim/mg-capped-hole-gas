"""Do holes that cannot move still count in the Hall voltage? Exact calculation for particles without interaction.

A square lattice of L x L sites (hopping 1, L = 32) with random site energies (width W, short-range disorder like that of
neutral Mg), 0.04 particles per site (both spins), so that the lowest, nearly parabolic part of the band is filled. All
states are found exactly, with and without a weak magnetic field (6 flux quanta through the sheet, both signs), and the
conductances follow from the Kubo formula with a damping eta = c k_B T that stands for inelastic collisions (c = 0.1,
0.3, 1). Without disorder this gives the Drude result and a Hall density equal to the density (checked below).
With 'amp' > 0 a smooth random potential (rms amp x E_F, length 8 sites = 0.64 Fermi wavelengths) is added.
Output: g and Hall density over true density against T/T_F, averages over many random sheets with standard errors.
usage: python3 scripts/run_hall_quantum.py W number_of_sheets [amp]   (adds one case, about 7 s per sheet)
       python3 scripts/run_hall_quantum.py --clean                      (check without disorder)
-> results/hall_quantum.json"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "results", "hall_quantum.json")
DENS, NF, TF = 0.04, 6, 2 * np.pi * 0.04
TT, CS = np.array([0.25, 0.35, 0.5, 0.7, 1.0, 1.4, 2.0]) * TF, (0.1, 0.3, 1.0)


def hamiltonian(L, nphi):
    N = L * L
    x, y = np.divmod(np.arange(N), L)
    i, ph = np.arange(N), 2 * np.pi * nphi / N
    X, Y = np.zeros((N, N), complex), np.zeros((N, N), complex)
    Y[x * L + (y + 1) % L, i] += -np.exp(1j * ph * x)
    X[((x + 1) % L) * L + y, i] += -np.where(x == L - 1, np.exp(-1j * ph * L * y), 1.0)
    return X + Y + (X + Y).conj().T, -1j * (X - X.conj().T), -1j * (Y - Y.conj().T)   # H, v_x, v_y


def chemical_potential(E, kT, number):
    lo, hi = E[0] - 40 * kT - 1, E[-1] + 1
    for _ in range(60):
        m = 0.5 * (lo + hi)
        lo, hi = (m, hi) if 2 * np.sum(1 / (1 + np.exp(np.clip((E - m) / kT, -500, 500)))) < number else (lo, m)
    return m


def smooth(L, corr, rng):
    k = np.fft.fftfreq(L) * 2 * np.pi
    kx, ky = np.meshgrid(k, k, indexing="ij")
    z = np.fft.ifft2(np.fft.fft2(rng.normal(size=(L, L))) * np.exp(-(kx ** 2 + ky ** 2) * corr ** 2 / 4)).real
    z -= z.mean()
    return (z / z.std()).ravel()


def one_sheet(Hs, L, W, amp, corr, seed):
    """g and s_xy (units e^2/h, both spins, s_xy odd in the field) for all T and damping values."""
    N, rng = L * L, np.random.default_rng(seed)
    V = rng.uniform(-W / 2, W / 2, N)
    if amp:
        V = V + amp * TF * smooth(L, corr, rng)
    r = np.zeros((len(TT), len(CS), 2))
    for s, (H, vx, vy) in Hs.items():
        E, U = np.linalg.eigh(H + np.diag(V))
        A, B = U.conj().T @ (vx @ U), U.conj().T @ (vy @ U)
        diag, cross, dE = (np.abs(A) ** 2 + np.abs(B) ** 2) / 2, A * B.T, E[:, None] - E[None, :]
        same = np.abs(dE) < 1e-9
        for a, kT in enumerate(TT):
            f = 1 / (1 + np.exp(np.clip((E - chemical_potential(E, kT, DENS * N)) / kT, -500, 500)))
            D = np.where(same, (f * (1 - f) / kT)[:, None], -(f[:, None] - f[None, :]) / np.where(same, 1, dE))
            for b, c in enumerate(CS):
                G = 1 / (c * kT - 1j * dE)
                r[a, b, 0] += 0.5 * 4 * np.pi * np.sum(D * diag * G.real) / N
                r[a, b, 1] += 0.5 * s * 4 * np.pi * np.sum(D * cross * G).real / N
    return r


def summary(a, L):
    g, h, e = a[..., 0].mean(0), a[..., 1].mean(0), a[..., 1].std(0) / max(len(a), 1) ** 0.5
    pH = g ** 2 / h * (NF / L ** 2) / DENS * (1 + (h / g) ** 2)
    return {"sheets": len(a), "T_over_TF": [0.25, 0.35, 0.5, 0.7, 1.0, 1.4, 2.0],
            **{"damping %.1f kT" % c: {"g": np.round(g[:, b], 3).tolist(), "Hall_over_true_density": np.round(pH[:, b], 3).tolist(),
                                       "standard_error": np.round(np.abs(pH * e / h)[:, b], 3).tolist()} for b, c in enumerate(CS)}}


def save(key, val):
    o = json.load(open(OUT)) if os.path.exists(OUT) else {}
    o[key] = val
    json.dump(o, open(OUT, "w"), indent=1)


if __name__ == "__main__":
    if "--clean" in sys.argv:
        L, W, n, amp = 24, 0.0, 1, 0.0
    else:
        L, W, n, amp = 32, float(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]) if len(sys.argv) > 3 else 0.0
    Hs = {s: hamiltonian(L, s * NF) for s in (1, -1)}
    seed0 = 1000 if amp else {4.5: 100, 3.5: 300, 5.5: 500}.get(W, 0)
    key = "clean" if W == 0 else "W = %.1f" % W + (", smooth potential %.1f E_F" % amp if amp else "")
    acc = []
    for q in range(n):
        acc.append(one_sheet(Hs, L, W, amp, 8.0, seed0 + q))
        if q % 10 == 9 or q == n - 1:
            save(key, summary(np.array(acc), L))
            print(key, q + 1, flush=True)
