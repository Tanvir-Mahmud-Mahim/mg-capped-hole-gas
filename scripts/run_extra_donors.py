"""How well do the holes hide a charge? Two checks.

theory: the part 'holes keep apart' from the self-consistent theory of Singwi, Tosi, Land and Sjolander (STLS) for a gas of the calculated thickness, against the
   form used here (run_ion_spread.thick_field, two ways) and the older one (thin gas, slope up to k_F, constant beyond); Born rate of the charged centres with both.
GaN/AlN: gases without and with impurity-blocking layers (Chaudhuri et al., arXiv:2106.15952): 5.48e13 and 4.86e13 cm^-2, 19.1 and 54.2 cm^2/Vs at 77 K; Si and O
   at the interface 1.6e19 against 1e18 cm^-3, peak about 3 nm wide. Mobility that these donors alone would allow, in the three ways, and the measured difference.
Extra donors near the holes of B to E: run_donor_limit.py.
usage: python3 scripts/run_extra_donors.py -> results/extra_donors.json (about 3 min)"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_quantum_uneven as Q  # noqa: E402
import run_steps as st  # noqa: E402
from run_steps import B, E2, H2, PI, TH, r3, sp, waves  # noqa: E402

R = os.path.join(HERE, "..", "results")
OUT = os.path.join(R, "extra_donors.json")


def stls(rs, F, kmax=8.0, n=160):
    """local field G(q/k_F) of the unpolarized gas at T = 0, form factor F(q/k_F); units hbar = m = k_F = 1"""
    k = (np.arange(n) + 0.5) / n * kmax
    t = (np.arange(200) + 0.5) / 200
    w, dw = 2 * t / (1 - t), 2 / (1 - t) ** 2 / 200
    X0 = np.empty((n, 200))
    for i, q in enumerate(k):                                      # response at imaginary frequency over the density of states
        u = [q / 2 + 1j * w / q, q / 2 - 1j * w / q]
        X0[i] = (1 - sum(np.where(a.real >= 0, 1, -1) * np.sqrt(a * a - 1 + 0j) for a in u) / q).real
    v, G, c = np.sqrt(2) * rs * F(k) / k, np.zeros(n), np.cos((np.arange(96) + 0.5) / 96 * PI)
    for _ in range(100):
        S = (X0 / (1 + (v * (1 - G))[:, None] * X0)) @ dw * 2 / PI
        new = np.array([-np.sum(k * k[1] / 3 * 2 * (k / q) * (v / v[i]) * (2 * PI / 96 * (np.interp(np.sqrt(q * q + k[:, None] ** 2 - 2 * q * k[:, None] * c), k, S, right=1.0) - 1) @ c)) / (2 * PI) for i, q in enumerate(k)])
        if np.abs(new - G).max() < 1e-4:
            break
        G = 0.6 * G + 0.4 * new
    return k, G, S


def factors(zg, wg, p):
    """hidden fraction of a fixed potential at the waves of TH, three ways; and the two terms at 0.5, 1, 1.5, 2 k_F"""
    kF, x, q = np.sqrt(2 * PI * p), sp.xc_length(p), waves(p)
    kk = np.linspace(0, 8, 60)
    Ft = np.array([wg @ np.exp(-a * kF * np.abs(zg[:, None] - zg[None, :])) @ wg for a in kk])
    k, G, _ = stls(1 / np.sqrt(PI * p) / sp.AB, lambda y: np.interp(y, kk, Ft))
    F, kin, y = np.interp(q / kF, kk, Ft), q * sp.AB / 2 / sp.stern(q, kF), np.array([0.5, 1, 1.5, 2])
    f = {"average repulsion only": kin / (F + kin), "as used": kin / (F + kin - sp.thick_field(zg, wg, p)(q)), "pair structure": kin / (F + kin - sp.thick_field(zg, wg, p, Q.PAIR)(q)), "thin gas, constant beyond k_F": kin / (F + kin - np.minimum(q, kF) * x), "STLS with thickness": kin / (F * (1 - np.interp(q / kF, k, G)) + kin)}
    return q, f, {"as used": [r3(a) for a in sp.thick_field(zg, wg, p)(y * kF)], "STLS": [r3(a) for a in np.interp(y, k, G) * np.interp(y, kk, Ft)]}


def born(q, f, zg, wg, zz, n, p, m):
    E = np.array([[wg @ np.exp(-k * np.abs(a - zg)) for a in zz] for k in q])
    v = 2 * PI * E2 / q[:, None] * E * f[:, None]
    return 2 * PI * H2 / m * p / (m / H2 * np.mean((1 - np.cos(TH)) * (v ** 2 @ n)))


def main():
    out = json.load(open(OUT)) if os.path.exists(OUT) else {}
    # check of the STLS code: the free gas has S(q) = (2/pi)[asin(q/2) + (q/2) sqrt(1 - q^2/4)]
    k, _, S = stls(1e-4, lambda y: 1 + 0 * y)
    y = np.array([0.5, 1.0, 1.5])
    out["STLS check, S of the free gas at 0.5, 1, 1.5 k_F"] = {"code": [r3(v) for v in np.interp(y, k, S)], "exact": [r3(v) for v in 2 / PI * (np.arcsin(y / 2) + y / 2 * np.sqrt(1 - y * y / 4))]}
    out["theory"] = {}
    for lab, name, below in st.GASES[:5] + (st.GASES[7],):
        p = sp.SAMP[name]["p2DHG"] * 1e-14
        zg, wg, zz, nmg, rest = sp.charges(name, below, p)
        q, f, terms = factors(zg, wg, p)
        g = {w: born(q, v, zg, wg, zz, nmg + rest, p, 1.85) for w, v in f.items()}
        out["theory"][lab] = {"term at 0.5, 1, 1.5, 2 k_F": terms, "Born rate over that used": {w: r3(g["as used"] / v) for w, v in g.items()}}
        print(lab, out["theory"][lab], flush=True)
    S = B.gan_on_aln(15.0, phi_B=2.2, consts="BFV", T=100.0)
    r = S.solve(tol=1e-5, max_outer=150)
    z = r["z"] - S.z_top + S.dz / 2
    c = (z > -5) & (z < 14)
    w = r["p_quantum"][c] / r["p_quantum"][c].sum()
    zz = np.arange(0.05, 3, 0.1)
    q, f, _ = factors(z[c], w, 0.548)
    out["GaN/AlN, donors 1.6e19 in 3 nm"] = {**{k: r3(born(q, v, z[c], w, zz, np.full(len(zz), 1.6e-3), 0.548, 1.9) * 2.41799 / 0.548) for k, v in f.items()},
                                            "measured, 1/(1/mu_without - 1/mu_with)": [r3(1 / (1 / 19.1 - 1 / v)) for v in (54.2, 48.0)]}
    print(out["GaN/AlN, donors 1.6e19 in 3 nm"], flush=True)
    json.dump(out, open(OUT, "w"), indent=1)


if __name__ == "__main__":
    main()
