"""Spin turning with both levels of the thin gas, the heavy holes and the light holes a few meV above them.

run_spin_mixing.py lets collisions scatter holes only within the top level. But in these gases the light level is already filled by some holes, and collisions blur the energies by more than the distance of the two levels.
Here a collision can also take a hole from one level to the other and back. Kinetic equation as in run_spin_mixing.rates, with the 2x2 density matrices of both levels at the same energy E_F, each weighted with its density of states.
Interference between the two levels (coherence) is left out. Rates are in units of the collision rate of the heavy holes, averaged over the holes of both levels where stated.
wells: simple self-consistent well for the density of each gas (run_spin_tests.simple), scatterers at all depths without spin.
usage: python3 scripts/run_spin_two_levels.py -> results/spin_two_levels.json"""
import json
import os

import numpy as np
import run_hole_spin_orbit as so
import run_spin_mixing as sm
import run_spin_tests as s
from scipy.linalg import eigh
from scipy.optimize import brentq

r3, R = s.r3, sm.R
N, DZ = 12, 0.15
GAS = {"D": (0.96, 0.25), "P1": (0.68, 0.17), "P2": (0.70, 0.17), "P4": (0.74, 0.17), "P3": (0.91, 0.17), "E": (1.2, 0.2), "Y1": (1.5, 0.17), "Y2": (2.4, 0.8), "L": (1.0, 0.8)}


def levels(p, step):
    z0, Ev, _ = s.simple(p * 1e13, step)
    z = np.arange(-6.0, 10.0 + 1e-9, DZ)
    U = np.interp(z, z0, Ev)

    def states(k, th, n=4):
        return eigh(so.well_h(k * np.cos(th), k * np.sin(th), z, U, p=dict(so.P)), subset_by_index=[0, n - 1])
    ks = np.linspace(0.02, 2.4, 30)
    e = np.array([np.mean([states(k, t)[0] for t in (0.0, np.pi / 6)], 0) for k in ks]) * 1e3      # meV
    h, l_ = e[:, :2].mean(1), e[:, 2:4].mean(1)
    kh = lambda E: np.interp(E, h, ks) if E > h[0] else 0.0  # noqa: E731
    kl = lambda E: np.interp(E, l_, ks) if E > l_[0] else 0.0  # noqa: E731
    E = brentq(lambda E: (kh(E) ** 2 + kl(E) ** 2) / (2 * np.pi) - p * 0.1, h[0] + 1e-3, h[-1])
    return z, states, E, h[0], l_[0], kh, kl


def rates(bands, nu, z, n=7):
    """bands: list of psi (angle, state, 6, z); nu: density of states of each; returns eigenvalues over the collision rate of the first band, and the three spin modes sorted by overlap"""
    B, A = len(bands), N
    psi = np.array(bands)                                                   # band, angle, state, comp, z
    M = np.einsum("bamxz,dcnxz->bamdcnz", psi.conj(), psi, optimize=True)
    wt = np.ones(len(z)) / len(z)
    P = np.einsum("bamdcnz,bapdcqz,z->bampdcnq", M, M.conj(), wt, optimize=True) / A      # out <- in
    G = np.einsum("bamdcnz,bamdcqz,z,b->dcnq", M.conj(), M, wt, nu, optimize=True) / A
    G0 = np.trace(G[0], axis1=1, axis2=2).real.mean() / 2
    L = P * nu[None, None, None, None, :, None, None, None]                                # rho is per state; gain of (b,a) from (d,c) weighted with the states of (d,c)
    eye = np.eye(2)
    for d in range(B):
        for c in range(A):
            L[d, c, :, :, d, c, :, :] -= 0.5 * (np.einsum("mn,pq->mpnq", G[d, c], eye) + np.einsum("mn,qp->mpnq", eye, G[d, c]))
    ev = np.linalg.eigvals(L.reshape(4 * A * B, 4 * A * B)) / G0
    ev = -ev[np.argsort(-ev.real)].real
    return [r3(v) for v in ev[:n]], G0


def main():
    o = {}
    for nm, (p, step) in GAS.items():
        z, states, E, h0, l0, kh, kl = levels(p, step)
        th = 2 * np.pi * np.arange(N) / N
        kk = [kh(E)] + ([kl(E)] if kl(E) > 0.03 else [])
        B, nu = [], []
        for b, k in enumerate(kk):
            i = 2 * b
            B.append(np.array([states(k, t)[1][:, i:i + 2].T.reshape(2, 6, len(z)) for t in th]))
            f = kh if b == 0 else kl
            nu.append(max((f(E + 0.5) ** 2 - f(max(E - 0.5, 1e-9)) ** 2) / (4 * np.pi), 1e-6))
        nu = np.array(nu) / nu[0]
        one, _ = rates(B[:1], nu[:1], z)
        top = rates(B, nu, z)[0] if len(B) > 1 else one
        o[nm] = {"E_F of the heavy and of the light level (meV)": [r3(E - h0), r3(E - l0)], "holes in the light level (%)": r3(100 * kl(E) ** 2 / (kh(E) ** 2 + kl(E) ** 2)), "states of the light level over the heavy": r3(nu[1]) if len(nu) > 1 else 0,
                 "slow rates, top level alone": one, "both levels": top}
        print(nm, json.dumps(o[nm]), flush=True)
    json.dump(o, open(os.path.join(R, "spin_two_levels.json"), "w"), indent=1)
    return o


if __name__ == "__main__":
    main()
