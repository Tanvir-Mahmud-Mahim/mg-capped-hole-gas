"""Could extra donors near the interface supply the missing resistance of C, D and E? And three checks of how well the holes hide a charge.

sheets: g of the charged centres (exact states, run_quantum_uneven.py scatter) with N extra donors per cm^3 in the last 10 nm of the cap, each with one more ionized
   Mg, both at random places; the N that closes the gap between the known centres and the Drude g (budget_xc.json).
density: the calculated hole density with these donors (150 K, version (4) of the Supplement).
theory: the part 'holes keep apart' from the self-consistent theory of Singwi, Tosi, Land and Sjolander (STLS) for a gas of the calculated thickness, against the
   form used here (run_ion_spread.thick_field, two ways) and the older one (thin gas, slope up to k_F, constant beyond); Born rate of the charged centres with both.
GaN/AlN: gases without and with impurity-blocking layers (Chaudhuri et al., arXiv:2106.15952): 5.48e13 and 4.86e13 cm^-2, 19.1 and 54.2 cm^2/Vs at 77 K; Si and O
   at the interface 1.6e19 against 1e18 cm^-3, peak about 3 nm wide. Mobility that these donors alone would allow, in the three ways, and the measured difference.
double: the same for Mg between the lattice sites, a donor with two charges (Miceli and Pasquarello, Phys. Rev. B 93, 165207 (2016)), each with two more ionized Mg: the N that closes the gap (its smallest and largest value; a value above the last N is only extrapolated), its share of the Mg measured in the last 10 nm of
   the cap, and the calculated hole density with it. Each such Mg needs two ionized ones, so the share cannot exceed one third, which is the last N.
usage: python3 scripts/run_extra_donors.py [sheets] [double] -> results/extra_donors.json (about 3 min; with sheets or double about 30 min each)"""
import json
import os
import sys
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_quantum_uneven as Q  # noqa: E402
import run_steps as st  # noqa: E402
from run_steps import B, E2, H2, PI, TH, r3, sp, waves  # noqa: E402

R = os.path.join(HERE, "..", "results")
OUT = os.path.join(R, "extra_donors.json")


def with_donors(lab, N, charge=1):
    K, (name, below) = Q.kernel(lab), Q.GASES[lab]
    zg, wg, zz, _, _ = sp.charges(name, below, K["p"])
    for a in range(5):
        i = (zz > 2 * a) & (zz <= 2 * a + 2)
        E = np.array([np.mean([wg @ np.exp(-k * np.abs(z0 - zg)) for z0 in zz[i][::4]]) for k in K["q"]])
        for sign, n in ((charge, N), (-1, charge * N)):
            K["slabs"].append((sign, n * 1e-21 * 2.0, E, None))
    return Q.thick(K)


def density(name, below, N):
    s = sp.SAMP[name]
    kw = dict(x_bar=s["x"], t_bar=s["t_bar"], t_p=s["t_p"], Na_p=s["Na_p"], T=150.0, t_buf=250.0, Na_bar=s["nMg_bar"] / (s["t_bar"] * 1e-7), t_pint=10.0, Na_pint=s["N_Mg_interface"])
    if s.get("x_il"):
        kw.update(x_interlayer=s["x_il"], t_interlayer=s["t_il"], interlayer_below=below)
    S = B.stack(**kw)
    i = (S.z > S.z_top) & (S.z < S.z_top + 10)
    S.Nd[i] = S.Nd[i] + N * 1e6
    return B.sheets(S, S.solve(tol=1e-5, max_outer=400, hook=B.field_lowered_levels(S)))["p2DHG"]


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


def closing(b, row, Ns):
    """smallest and largest N (over the three dampings) that closes the gap; a straight line in 1/g beyond the last point"""
    need = [max(1 / max(b["g_Drude"]) - 1 / b["g_all"][0], 0), max(1 / min(b["g_Drude"]) - 1 / b["g_all"][1], 0)]
    N3 = []
    for i in range(3):
        y = np.array([1 / row["%g" % N][i] for N in Ns]) - 1 / row["%g" % Ns[0]][i]
        N3.append([np.interp(v, y, Ns) if v < y[-1] else Ns[-1] + (v - y[-1]) * (Ns[-1] - Ns[-2]) / (y[-1] - y[-2]) for v in need])
    return [r3(min(v[0] for v in N3)), r3(max(v[1] for v in N3))]


def main():
    out = json.load(open(OUT)) if os.path.exists(OUT) else {}
    bud = json.load(open(os.path.join(R, "budget_xc.json")))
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
    out["density_cm2"] = {lab: {"%g" % N: r3(density(name, below, N)) for N in (0, 2e18, 4e18)} for lab, name, below in st.GASES[1:5]}
    print(out["density_cm2"], flush=True)
    json.dump(out, open(OUT, "w"), indent=1)
    if "sheets" in sys.argv:
        ns = 8
        out["sheets"] = {}
        for lab, T, Ns in (("C", 100.0, (0, 1e18, 2e18, 4e18)), ("E", 20.0, (0, 2e18, 4e18, 6e18)), ("D, AlN below", 20.0, (0, 2e18, 4e18, 6e18)), ("D, AlN on top", 20.0, (0, 3e18, 6e18, 9e18))):
            row = {}
            for N in Ns:
                K = with_donors(lab, N)
                with Pool(2) as pool:
                    a = np.array(pool.map(Q.scatter_job, [(K, T, s, True) for s in range(ns)], chunksize=1))
                m, cl = a[:, 0].mean(0), a[:, 1].mean(0)
                g = 1 / (1 / m - 1 / cl)
                row["%g" % N] = [r3(v) for v in g]
                print(lab, N, row["%g" % N], flush=True)
            row["donors that close the gap, cm^-3"] = closing(bud[lab], row, Ns)
            out["sheets"][lab] = {"T_K": T, "sheets": ns, "g for N extra donors, damping 0.1, 0.3, 1 k_B T": row}
            print(lab, row["donors that close the gap, cm^-3"], flush=True)
            json.dump(out, open(OUT, "w"), indent=1)

    if "double" in sys.argv:
        out["double donors (Mg between the lattice sites)"] = o = {}
        for lab, T, Ns in (("C", 100.0, (0, 0.5e18, 1e18, 1.5e18, 2e18)), ("E", 20.0, (0, 1e18, 2e18, 3e18, 4e18)), ("D, AlN below", 20.0, (0, 0.7e18, 1.4e18, 2.8e18, 14e18 / 3)), ("D, AlN on top", 20.0, (0, 1e18, 2e18, 3e18, 14e18 / 3))):
            row = {}
            for N in Ns:
                K = with_donors(lab, N, 2)
                with Pool(2) as pool:
                    a = np.array(pool.map(Q.scatter_job, [(K, T, s, True) for s in range(8)], chunksize=1))
                row["%g" % N] = [r3(v) for v in 1 / (1 / a[:, 0].mean(0) - 1 / a[:, 1].mean(0))]
            c, (name, below) = closing(bud[lab], row, Ns), Q.GASES[lab]
            o[lab] = {"g for N double donors, damping 0.1, 0.3, 1 k_B T": row, "double donors that close the gap, cm^-3": c, "share of the measured Mg": [r3(v / sp.SAMP[name]["N_Mg_interface"]) for v in c],
                      "density without and with them (at most a third of the Mg), cm^-2": [r3(density(name, below, 2 * v)) for v in (0, c[0], min(c[1], sp.SAMP[name]["N_Mg_interface"] / 3))]}
            print(lab, o[lab], flush=True)
            json.dump(out, open(OUT, "w"), indent=1)


if __name__ == "__main__":
    main()
