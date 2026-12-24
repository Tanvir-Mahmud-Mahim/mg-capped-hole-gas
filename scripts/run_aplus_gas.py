"""Does a neutral Mg inside the hole gas hold a second hole? Energy balance in the gas.

run_aplus.py gives the binding of a second hole to a neutral Mg in the empty gas layer (E_b). In the filled gas two things change. (i) The hole that is bound was taken from the
Fermi level, not from the bottom of the band: mu = kT ln(exp(E_F/kT) - 1) + mu_xc. (ii) The Mg with two holes has the charge +e and pushes the other holes away. This is
calculated here (with the energy of the charge and its periodic images on the finite sheet taken out): a fixed charge with the in-plane shape of the bound hole and the depth profile of the gas on a clean periodic sheet, the other holes settled self-consistently (average
repulsion, exchange and correlation of Tanatar and Ceperley, as in run_spin_sheets.py), free energy with less without the charge = dF. The second hole stays when
E_b - (dF - mu) > 0. The 'thick' variant scales exchange and correlation by the effect of the finite thickness of the gas on the exchange energy.
captured(): share of the holes held as second holes at each temperature. 'hall': do captured holes count in the Hall density?
usage: python3 scripts/run_aplus_gas.py [sites] (or captured, from the stored balance); python3 scripts/run_aplus_gas.py hall -> results/aplus_gas.json"""
import json
import os
import sys
from functools import lru_cache

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.special import j0

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_aplus as A  # noqa: E402
import run_quantum_uneven as Q  # noqa: E402
import run_spin_sheets as ss  # noqa: E402
from run_quantum_uneven import E2, HB2M, KB, sp  # noqa: E402

GAS = {"B": "Zheng B", "C": "Zheng C", "D, AlN below": "Zheng D", "E": "Zheng E / Ng", "P3": "Patelli 860C"}


profile = lru_cache(None)(A.N.profile)


@lru_cache(None)
def bound(name, a, z0=None, m=1.89):
    """binding (meV) and in-plane density of the second hole, Mg at height z0 (default: centre of the gas)"""
    pr = profile(name)
    z, w = pr["z"], pr["w"]
    z0 = float(np.sum(z * w) * (z[1] - z[0])) if z0 is None else z0
    ha = A.HB ** 2 / (1.9 * A.M0 * (a * 1e-9) ** 2)
    dr = 0.01
    r = np.arange(dr / 2, 60, dr)
    V = np.where(r < A.RA * a, -A.N.v2d(np.minimum(r, A.RA * a * 0.999999), z, w, z0, A.U, A.RA * a) * ha, 0)
    c = A.HB ** 2 / (2 * m * A.M0 * (dr * 1e-9) ** 2)
    rp, rm, sb = r + dr / 2, np.clip(r - dr / 2, 0, None), np.sqrt(r)
    e, u = eigh_tridiagonal((c * (rp + rm) + r * V) / r, -c * rp[:-1] / (sb[:-1] * sb[1:]), select="i", select_range=(0, 0))
    n = u[:, 0] ** 2 / r                                          # u = sqrt(r) R
    return -e[0] / A.Q * 1e3, r, n / np.sum(2 * np.pi * r * n * dr), z0


def mu(p, T):
    ef = np.pi * HB2M * p
    h = 1e-4 * p
    f = lambda n: n * float(ss.e_xc(n, 0.0)) * E2 / (2 * sp.AB)  # noqa: E731
    return KB * T * np.log(np.expm1(ef / KB / T)), (f(p + h) - f(p - h)) / (2 * h)


def push(K, r, n, T, L=40, xc=True):
    """free energy (meV) to put the charge +e of shape n(r) into the gas, linear response and fully settled"""
    S = Q.Sheet({**K, "slabs": []}, L, K["A"], 0.0, 0)
    qt = np.linspace(0, S.q.max(), 600)
    dr = r[1] - r[0]
    fq = np.interp(S.q, qt, np.array([np.sum(2 * np.pi * r * n * j0(k * r)) * dr for k in qt]))
    rho = fq / S.A ** 2                                            # transform of one hole at the origin (sum over sites = 1/A^2)
    ext = np.fft.ifft2(rho * S.v).real
    chi, eps = S.linear(T)
    lin = -0.5 * np.sum(np.abs(rho * S.A ** 2 * S.v) ** 2 * np.where(S.q > 0, chi / eps, 0)) / (L * S.A) ** 2
    S.num -= 1
    F = []
    for on in (0, 1):
        S.ext = ext * on
        V0 = np.fft.ifft2(np.fft.fft2(S.ext) / np.maximum(eps, 0.5)).real
        V, dens, err = ss.solve(S, T, np.array([V0, V0]), False, tol=2e-3)
        F.append(ss.free_energy(S, V, T) * S.num)
    im = -1.950132 * E2 / (L * S.A)                               # the charge and its periodic images (square lattice, 1/r); the settled gas screens them, the bare charge does not
    return F[1] - F[0] + im, lin + im, float(dens[0][0, 0] + dens[1][0, 0]) / K["p"], err


def thickness(K):
    """exchange energy of the gas of finite thickness over that of a thin sheet; scales exchange and correlation in the 'thick' variant"""
    x = np.linspace(0, 1, 4001)[:-1] + 1 / 8000                       # q / 2 k_F
    o = np.arccos(x) - x * np.sqrt(1 - x ** 2)
    return float(np.sum(o * np.interp(2 * K["kF"] * x, K["q"], K["F"])) / np.sum(o))


E_THIN, V_THIN = ss.e_xc, ss.V_.copy()


def set_xc(c):
    ss.e_xc = lambda n, z: c * E_THIN(n, z)
    ss.V_ = c * V_THIN


def gas_job(a):
    g, thick, L = a
    K = Q.kernel(g)
    K["A"] = 0.53 / K["kF"]
    c = thickness(K) if thick else 1.0
    set_xc(c)
    K["x"] = K["x"] * c
    out = {}
    for lab, rad in A.RADII.items():
        eb, r, n, z0 = bound(GAS[g], rad)
        for T in (20.0, 100.0):
            d, lin, n0, err = push(K, r, n, T, L)
            m0, mx = mu(K["p"], T)
            out["a=%s, %g K" % (lab, T)] = {k: float("%.4g" % v) for k, v in {"binding in the empty layer (meV)": eb, "radius (nm)": float(np.sqrt(np.sum(2 * np.pi * r ** 3 * n) * (r[1] - r[0]))), "energy to push the gas away": d,
                                            "same, linear": lin, "density left at the centre": n0, "mu, kinetic": m0, "mu, exchange and correlation": mx, "net binding (meV)": eb - d + m0 + mx, "mismatch": err}.items()}
    print(g, "thick" if thick else "thin", round(c, 2), {k: v["net binding (meV)"] for k, v in out.items()}, flush=True)
    return "%s, %s" % (g, "thick" if thick else "thin"), {"scale of exchange and correlation": c, **out}


def captured(g, res, shift=0.0, Ts=(20.0, 60.0, 100.0, 150.0)):
    """share of the holes that sit as second holes on neutral Mg, from the net binding at each depth of the Mg (law of mass action, two spin states of the neutral Mg against one)"""
    pr = profile(GAS[g])
    z, n0, p = pr["z"], pr["n0"], Q.kernel(g)["p"]
    out = {}
    for lab, rad in A.RADII.items():
        zs = np.arange(-1.5, 4.01, 0.5)
        eb = np.array([bound(GAS[g], rad, z0)[0] for z0 in zs])
        N = np.interp(zs, z, n0) * 0.5                         # nm^-2 per slice
        c = [res["a=%s, %g K" % (lab, T)]["net binding (meV)"] - res["a=%s, %g K" % (lab, T)]["binding in the empty layer (meV)"] for T in (20.0, 100.0)]
        row = []
        for T in Ts:
            off = c[0] + (c[1] - c[0]) * (T - 20) / 80
            free = p
            for _ in range(200):                                       # the kinetic part of mu falls as holes are caught
                dm = mu(free, T)[0] - mu(p, T)[0]
                f = 1 / (1 + 2 * np.exp(-(eb + off + shift + dm) / KB / T))
                free = 0.8 * free + 0.2 * max(p - np.sum(N * f), 1e-4)
            row.append(1 - free / p)
        out["a=" + lab] = {"captured share at %s K" % ", ".join("%g" % T for T in Ts): [float("%.3g" % v) for v in row], "neutral Mg within reach / holes": float("%.3g" % (np.sum(N) / p)),
                           "Hall density at 20 K over that at 100 K": float("%.3g" % ((1 - row[0]) / (1 - row[2])))}
    return out


def hall_job(a):
    """independent holes on a sheet of 40 x 40 sites (1.25 nm) with nw wells that hold two holes each: conductance and Hall density at 20 K"""
    W, U, nw, seed = a
    S = Q.Sheet({**Q.kernel("B"), "slabs": []}, 40, 1.25, W, seed)
    V = np.zeros(1600)
    V[np.random.default_rng(500 + seed).choice(1600, nw, replace=False)] = -U
    return S.kubo(V.reshape(40, 40), 20.0)


if __name__ == "__main__":
    from multiprocessing import Pool
    OUT = os.path.join(HERE, "..", "results", "aplus_gas.json")
    o = json.load(open(OUT)) if os.path.exists(OUT) else {}
    with Pool(2) as pool:
        if sys.argv[1:] == ["hall"]:
            dens = lambda k: k[..., 0] ** 2 / k[..., 1] + k[..., 1]  # noqa: E731
            clean, o["Hall"] = dens(hall_job((0, 0, 0, 0))), []
            num = Q.kernel("B")["p"] * 2500
            for U in (55, 75):                                       # binds by 16 and 33 meV
                for W in (0, 40, 70):
                    for nw in (0, 8, 16):
                        k = np.array(pool.map(hall_job, [(W, U, nw, s) for s in range(8)]))
                        rng = np.random.default_rng(1)
                        err = np.array([dens(k[rng.integers(0, 8, 8)].mean(0)) for _ in range(300)]).std(0) / clean
                        o["Hall"].append({"well (meV)": U, "random site energies (meV)": W, "share of holes not captured": round(1 - 2 * nw / num, 3), "g": k.mean(0)[:, 0].round(3).tolist(),
                                          "Hall density over true density": (dens(k.mean(0)) / clean).round(3).tolist(), "error": err.round(3).tolist()})
                        print(o["Hall"][-1], flush=True)
        else:
            if sys.argv[1:] != ["captured"]:
                L = int(sys.argv[1]) if len(sys.argv) > 1 else 30
                o["balance"] = dict(pool.map(gas_job, [(g, t, L) for t in (False, True) for g in GAS], chunksize=1))
            o["captured"] = {k: captured(k.rsplit(", ", 1)[0], v) for k, v in o["balance"].items()}
            for sh in (-10.0, 10.0):                                       # effect of an error of 10 meV
                o["captured, net binding %+g meV" % sh] = {k: captured(k.rsplit(", ", 1)[0], v, sh) for k, v in o["balance"].items()}
            for k, v in o["captured"].items():
                print(k, v)
    old = json.load(open(OUT)) if os.path.exists(OUT) else {}             # the two modes may run side by side
    new = ["Hall"] if sys.argv[1:] == ["hall"] else [k for k in o if k != "Hall"]
    json.dump({**old, **{k: o[k] for k in new}}, open(OUT, "w"), indent=1)
