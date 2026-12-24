"""All known centres in one calculation, against adding their separate rates (the last columns of the table of scatterers in the Supplement).

The table adds the scattering rates of charged centres, neutral Mg and alloy disorder, and takes the quantum effects into account afterwards. Near g = 1 this need not hold. Here the holes move
on the sheets of run_quantum_uneven.py (mode scatter) in the settled potential of the charged centres AND, at the same time, among random site energies. The width of these is set so that,
in the weak-scattering limit, they give the g of neutral Mg and alloy together (middle of the ranges in results/budget_xc.json; alloy not hidden). All states exactly, Kubo formula, zero field, damping c k_B T.
A constant damping ends interference after a time hbar / (c k_B T). Collisions of holes give about 0.3 to 0.6 k_B T at g = 1 to 4, so c = 0.3 and 1 bracket it.
For each sheet g is found with both, with the charged centres alone, with the site energies alone, and with none. The share of the damping itself is taken out (1/g - 1/g_none).
expected = 1/(1/g_charged + 1/g_site): what adding the rates gives with the same sheets.
usage: python3 scripts/run_together.py sheets [thick|pair] [B,C,..] [T1,T2] -> results/together.json"""
import json
import os
import sys

import numpy as np
from scipy.linalg import eigh

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_quantum_uneven as Q  # noqa: E402

OUT = os.path.join(HERE, "..", "results", "together.json")
C = (0.3, 1.0)


def width(K, g, a):
    """width W (meV) of evenly spread site energies on sites a (nm) apart that give g in the weak-scattering limit: hbar/tau = (W^2/12) a^2 / (hbar^2/m), g = 2 pi (hbar^2/m) p tau/hbar"""
    return np.sqrt(12 * 2 * np.pi * K["p"] / g) * Q.HB2M / a


def g_of(S, v, T):
    E, U = eigh(S.H0 + np.diag(v.ravel()), overwrite_a=True, check_finite=False)
    kT = Q.KB * T
    f = Q.fermi(E, kT, S.num)
    M = 0
    for dv in S.vel:
        M = M + np.abs(U.T @ Q.apply_v(dv, U)) ** 2 / 2
    dE = E[:, None] - E[None, :]
    same = np.abs(dE) < 1e-9
    D = np.where(same, (f * (1 - f) / kT)[:, None], -(f[:, None] - f[None, :]) / np.where(same, 1, dE))
    return [4 * np.pi * np.sum(D * M * c * kT / ((c * kT) ** 2 + dE ** 2)) / S.L ** 2 for c in C]


def job(a):
    K, W, Ts, seed = a
    S = Q.Sheet(K, 40, 0.53 / K["kF"], 0.0, seed)
    S.vel = Q.hamiltonian(40, 0, S.t)[1:]
    site = np.random.default_rng(5000 + seed).uniform(-W / 2, W / 2, (40, 40))
    out = []
    for T in Ts:
        V = S.solve(T)[0]
        out.append([g_of(S, v, T) for v in (V + site, V, site, 0 * site)])
    return out


if __name__ == "__main__":
    from multiprocessing import Pool
    ns, how = int(sys.argv[1]), sys.argv[2]
    names = sys.argv[3].split(",") if len(sys.argv) > 3 else ["B", "C", "Db", "Dt", "E", "P1", "P2", "P3", "P4"]
    Ts = [float(v) for v in sys.argv[4].split(",")] if len(sys.argv) > 4 else [20.0]
    full = {"Db": "D, AlN below", "Dt": "D, AlN on top"}
    B = json.load(open(os.path.join(HERE, "..", "results", "budget_xc.json")))
    r3 = lambda v: float("%.3g" % v)  # noqa: E731
    for n in names:
        n = full.get(n, n)
        inv = np.mean([1 / v for v in B[n]["g_neutral"]]) + (np.mean([1 / v for v in B[n]["g_alloy"]]) if B[n]["g_alloy"][0] else 0)
        K = Q.thick(Q.kernel(n), Q.PAIR if how == "pair" else 1.0)
        W = width(K, 1 / inv, 0.53 / K["kF"])
        with Pool(2) as pool:
            r = np.array(pool.map(job, [(K, W, Ts, s) for s in range(ns)], chunksize=1))      # sheet, T, potential, damping
        res = {"sheets": ns, "T_K": Ts, "site energies (meV)": r3(W), "g aimed at for neutral Mg and alloy": r3(1 / inv), "damping / k_B T": list(C)}
        m = r.mean(0)
        inv_ = lambda m, i: 1 / (1 / m[:, i] - 1 / m[:, 3])  # noqa: E731
        ratio = lambda m: inv_(m, 0) * (1 / inv_(m, 1) + 1 / inv_(m, 2))  # noqa: E731
        rng = np.random.default_rng(1)
        bs = np.array([r[rng.integers(0, ns, ns)].mean(0) for _ in range(300)])
        for i, lab in enumerate(("together", "charged alone", "site energies alone")):
            res["g " + lab] = np.vectorize(r3)(inv_(m, i)).tolist()
        res["g together, error"] = np.vectorize(r3)(np.std([inv_(b, 0) for b in bs], axis=0)).tolist()
        res["g together over adding the rates"] = np.vectorize(r3)(ratio(m)).tolist()
        res["error of that"] = np.vectorize(r3)(np.std([ratio(b) for b in bs], axis=0)).tolist()
        print(n, how, json.dumps(res), flush=True)
        o = json.load(open(OUT)) if os.path.exists(OUT) else {}
        o[n + (", thick pair" if how == "pair" else ", thick") + (", %g K" % Ts[0] if Ts != [20.0] else "")] = res
        json.dump(o, open(OUT, "w"), indent=1)
