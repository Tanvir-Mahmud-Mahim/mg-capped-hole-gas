"""Do ordinary collisions turn the spin of a hole.

The link between spin and motion used so far (run_hole_spin_orbit.py, run_spin_link.py) is the splitting of the hole band by the electric field: the spin turns between collisions
(D'yakonov and Perel). There is a second way, proposed for holes in GaAs by Averkiev, Golub, Pikus and Pedersen (Golub and Pedersen, Phys. Rev. B 65, 245311 (2002)): a moving hole is a mixture of the
heavy and the light band, the mixture depends on the direction of motion, so a collision that changes the direction also turns the spin, even if the scatterer has no spin.
In GaN the three hole bands lie within 22 meV, so the mixing could be large. Here it is computed.

Method. psi_s(theta; z), s = 1, 2: the two states of the top subband at k_F, direction theta, six components (or four in the check). A scatterer without spin at depth z0 couples them by the 2x2 matrix
M(theta', theta; z0) = psi(theta'; z0)^+ psi(theta; z0). The density matrix rho(theta) of the pair obeys d rho/dt = <M rho M^+> - (1/2){<M^+ M>, rho} - (i/hbar)[splitting, rho], averaged over
z0 and summed over theta. The rates of its slow modes, in units of the collision rate, are tau/tau_spin. One mode is the number of holes (rate zero, a check). The next three are the three spin
directions. They are the rates that enter the interference correction, because with time-reversal symmetry the Cooperon and the diffusion modes have the same rates:
delta g = -(1/2 pi)[ sum of 3 ln(1/(x + w_i)) - ln(1/x) ], x = tau/tau_phi. The result does not depend on the choice of basis at each theta.
Check: the isotropic Luttinger model of Golub and Pedersen (hard walls, m_l/m_h = 0.16, point scatterers): the rates must go as (p a^2)^2 and (p a^2)^3 at small p a^2 [their Eq. (11)],
and follow their Eqs. (7) and (8).
usage: python3 scripts/run_spin_mixing.py -> results/spin_mixing.json"""
import json
import os
import sys

import numpy as np
from scipy.linalg import eigh

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_hole_spin_orbit as so  # noqa: E402
import run_microscopic as rm  # noqa: E402

R = os.path.join(HERE, "..", "results")


def r3(v):
    return float("%.3g" % v)


def rates(psi, w, split=None, vq=None, n=5):
    """psi (angle, state, band, z), w(z0) weight of the scatterers, split: energy splitting over hbar/tau (rows are then the eigenstates), vq(theta) extra |V|^2 of the scatterer"""
    N = len(psi)
    M = np.einsum("ambz,cnbz->acmnz", psi.conj(), psi, optimize=True)                     # out a m, in c n
    wt = w / w.sum()
    f = np.ones((N, N)) if vq is None else vq(2 * np.pi * (np.arange(N)[:, None] - np.arange(N)[None]) / N)
    P = np.einsum("acmnz,acpqz,z,ac->ampcnq", M, M.conj(), wt, f, optimize=True) / N       # rho_out[m,p] = sum M[m,n] rho[n,q] M*[p,q]
    G = np.einsum("acmnz,acmqz,z,ac->cnq", M.conj(), M, wt, f, optimize=True) / N          # M^+ M at the incoming angle
    G0 = np.trace(G, axis1=1, axis2=2).real.mean() / 2
    L = np.zeros((N, 2, 2, N, 2, 2), complex)
    L += P
    I = np.eye(2)
    for c in range(N):
        L[c, :, :, c, :, :] -= 0.5 * (np.einsum("mn,pq->mpnq", G[c], I) + np.einsum("mn,qp->mpnq", I, G[c]))
        if split is not None:
            e = np.array([-0.5, 0.5]) * split * G0
            L[c, :, :, c, :, :] += -1j * (np.einsum("mn,pq->mpnq", np.diag(e), I) - np.einsum("mn,pq->mpnq", I, np.diag(e)))
    ev = np.linalg.eigvals(L.reshape(4 * N, 4 * N)) / G0
    ev = -ev[np.argsort(-ev.real)]
    return ev[:n]


def luttinger(pa2, ml=0.16, nz=121, N=24):
    """top subband of the isotropic Luttinger Hamiltonian between hard walls, width 1, at k_F = sqrt(2 pi p); returns psi and z"""
    J = 1.5
    m = np.arange(J, -J - 1, -1)
    Jz = np.diag(m)
    Jp = np.diag(np.sqrt(J * (J + 1) - m[1:] * (m[1:] + 1)), 1)
    Jx, Jy = (Jp + Jp.T) / 2, (Jp - Jp.T) / 2j
    g1, g2 = (1 / ml + 1) / 2, (1 / ml - 1) / 4                 # masses in units of m_h: 1/m_h = g1 - 2 g2, 1/m_l = g1 + 2 g2
    k = np.sqrt(2 * np.pi * pa2)
    z = np.linspace(0, 1, nz + 2)[1:-1]
    h = z[1] - z[0]
    D2 = (2 * np.eye(nz) - np.eye(nz, k=1) - np.eye(nz, k=-1)) / h ** 2
    D1 = -1j * (np.eye(nz, k=1) - np.eye(nz, k=-1)) / (2 * h)
    out = []
    for th in 2 * np.pi * np.arange(N) / N:
        Jk = Jx * np.cos(th) + Jy * np.sin(th)
        A = (g1 + 2.5 * g2) * np.eye(4)
        H = k * k * np.kron(A - 2 * g2 * Jk @ Jk, np.eye(nz)) + np.kron(A - 2 * g2 * Jz @ Jz, D2) - 2 * g2 * k * np.kron(Jk @ Jz + Jz @ Jk, D1)
        e, v = eigh(H, subset_by_index=[0, 1])
        out.append(v.T.reshape(2, 4, nz))
    return np.array(out), z


def check():
    out = {}
    for pa2 in (0.01, 0.02, 0.04, 0.1, 0.2, 0.4, 0.8, 1.2):
        psi, z = luttinger(pa2)
        ev = rates(psi, np.ones(len(z)))
        out["%g" % pa2] = {"rates": [r3(v.real) for v in ev]}
        print(pa2, out["%g" % pa2], flush=True)
    return out



def band_edge(name):
    """valence band edge (eV) against depth (nm, cap at z > 0) and the hole density"""
    if name == "E":
        d = json.load(open(os.path.join(R, "band_profile_E.json")))
        return tuple(np.array(d[k]) for k in ("z_nm", "Ev_eV", "p_cm3"))
    sys.path.insert(0, os.path.join(HERE, "..", "src"))
    from holegas import build as B
    sa = json.load(open(os.path.join(HERE, "..", "data", "samples.json")))
    if name == "D":                                             # AlN below the AlGaN, as in run_budget.py
        q = sa["Zheng D"]
        s = B.stack(x_bar=q["x"], t_bar=q["t_bar"], t_p=q["t_p"], Na_p=q["Na_p"], T=150.0, t_buf=250.0, Na_bar=q["nMg_bar"] / (q["t_bar"] * 1e-7), t_pint=10.0, Na_pint=q["N_Mg_interface"],
                    x_interlayer=q["x_il"], t_interlayer=q["t_il"], interlayer_below=True)
        r = s.solve(tol=1e-5, max_outer=400, hook=B.field_lowered_levels(s))
        z = r["z"] - s.z_top
        k = abs(z) < 20
        return z[k], r["Ev"][k], r["p_quantum"][k] * 1e-6
    n_int = sa["Patelli 860C"]["N_Mg_interface"]
    lo, hi = 1e18, 2e19
    for _ in range(18):                                        # as gas_profiles.py: barrier Mg set to give the measured number of holes
        nb = np.sqrt(lo * hi)
        s = B.stack(x_bar=0.2, t_bar=18.0, t_p=100.0, Na_p=2e19, Na_bar=nb, T=150.0, t_buf=250.0, t_pint=10.0, Na_pint=n_int)
        r = s.solve(tol=1e-5, max_outer=400, hook=B.field_lowered_levels(s))
        p = B.sheets(s, r)["p2DHG"]
        lo, hi = (nb, hi) if p < rm.PDEN[name] else (lo, nb)
        if abs(p / rm.PDEN[name] - 1) < 0.02:
            break
    z = r["z"] - s.z_top
    k = abs(z) < 20
    return z[k], r["Ev"][k], r["p_quantum"][k] * 1e-6


def gas(name, k=None, A7=0.0, dso=None, dz=0.1, N=16, lo=-6.0, hi=10.0, d1=None, het=None):
    if name not in PROF:
        PROF[name] = band_edge(name)
    z0, Ev0, _ = PROF[name]
    z = np.arange(lo, hi + 1e-9, dz)
    P = dict(so.P)
    if dso is not None:
        P["DSO"] = dso
    if d1 is not None:
        P["D1"] = d1
    k = k or rm.KF[name]
    psi, e = [], []
    for th in 2 * np.pi * np.arange(N) / N:
        q = (k * np.cos(th), k * np.sin(th), z, np.interp(z, z0, Ev0))
        w, v = eigh(so.well_h(*q, p=P, A7=A7) if het is None else so.well_h_het(*q, het, 0.0, 0.0), subset_by_index=[0, 3])
        psi.append(v[:, :2].T.reshape(2, 6, len(z)))
        e.append(w)
    return np.array(psi), z, np.mean(e, axis=0) * 1e3


PROF = {}


def one(name, gd, where="all depths", **kw):
    psi, z, e = gas(name, **kw)
    w = {"all depths": np.ones(len(z)), "cap": (z > 0) * 1.0, "barrier": (z < 0) * 1.0, "interface": (abs(z) < 0.06) * 1.0}[where]
    hbt = 2 * rm.EF[name] / gd                                 # hbar/tau in meV
    a, b = rates(psi, w), rates(psi, w, split=(e[1] - e[0]) / hbt)
    big = (abs(psi) ** 2).sum((1, 3)).mean(0) / 2                # share of x, y, z orbitals times spin
    return {"three spin rates, collisions only": [r3(v.real) for v in a[1:4]], "with the splitting": [r3(v.real) for v in b[1:4]], "splitting (meV)": r3(e[1] - e[0]),
            "next subband above the top one at k_F (meV)": r3(e[2] - e[0]), "hbar/tau (meV)": r3(hbt), "share of the z orbital": r3(big[4] + big[5])}


def main():
    out = {"check, hard-wall well of Golub and Pedersen, against p a^2": check()}
    GD = {"D": 2.15, "E": 2.9, "P1": 2.94, "P2": 2.62, "P3": 3.17, "P4": 2.78}
    for n in ("D", "E", "P1", "P2", "P3", "P4"):
        out[n] = {w: one(n, GD[n], w) for w in ("all depths", "cap", "barrier", "interface")}
        print(n, json.dumps(out[n], indent=1), flush=True)
    v = {}
    for lab, kw in {"dz 0.05": {"dz": 0.05}, "24 directions": {"N": 24}, "A7 = +0.046 eV A": {"A7": 0.046}, "A7 = -0.046 eV A": {"A7": -0.046}, "A7 = -0.19 eV A": {"A7": -0.19},
                    "spin-orbit 0.012 eV": {"dso": 0.012}, "spin-orbit 0.022 eV": {"dso": 0.022}, "crystal field 0.022 eV": {"d1": 0.022}, "crystal field 0.005 eV": {"d1": 0.005},
                    "barrier with the masses of Al0.25Ga0.75N": {"het": 0.25}, "k_F x 0.5": {"k": 0.5 * rm.KF["E"]}, "k_F x 0.75": {"k": 0.75 * rm.KF["E"]}, "k_F x 1.25": {"k": 1.25 * rm.KF["E"]}}.items():
        v[lab] = one("E", GD["E"], **kw)
        print(lab, v[lab], flush=True)
    out["E, variants, all depths"] = v
    json.dump(out, open(os.path.join(R, "spin_mixing.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
