"""SUPERSEDED in part since 1.76.0, see run_clean_heat.py.
Where does the heat law of run_heat_law.py come from? What is known, and how much of it calculations give.

gases: strength of the law in 16 gases one by one (12 fitted ones, E at 100 to 200 K, Shao A and B, Pardon): R0 and the extra resistance at 100 K beyond the published vibrations, then the powers m, n of extra = A R0^m p^n over the gases.
rates: the same without the density, which enters both resistances: scattering added by heat at 100 K, 1/(e p extra), against that of the cold gas, 1/(e p R0). In proportion means a slope of 1, the same added scattering in all gases (usual rule) a slope of 0.
one lab: three GaN/AlN samples of one laboratory with nearly the same density and different impurities at the interface (data/gan_warm_mobility.json): ratio of the resistances at 77 and 300 K, and what it would be if heat added the same scattering to each.
clean: gases with cold mobilities of 179 to 273 cm^2/Vs (Yu et al. 2024) at room temperature against the law.
own c: extra resistance in the cold as in run_heat_law.py (cold), with the strength c of each gas alone.
metals: the same law in thin films of metals, Ptitsina et al., Phys. Rev. B 56, 10089 (1997), Table I: dR/R0 = B T^2.
theory: interference of scattering at lattice vibrations and at defects for a layer of holes with a deformation potential, Sergeev, Reizer, Mitin, Phys. Rev. B 69, 075310 (2004), Eqs. (4.21) and (4.22), with the numbers of phonons.py and a_B = 0.29 nm.
   The theory needs vibrations that are long against the wavelength of the holes; at 100 K the usual wave number k_B T / hbar u is 1.6 per nm, larger than k_F in all but the densest gases.
frozen: no such limit. At 100 and 150 K the vibrations are slow (quanta below k_B T), so the strained lattice is put on the sheets of run_quantum_uneven.py as a fixed random potential whose strength gives the published resistance, with random site energies as disorder, each alone
   and both together (exact states, Kubo formula, damping 0.3 and 1 k_B T). extra = R(both) - R(disorder) - R(vibrations) + R(neither), strain with both signs.
smear: do warm holes scatter more at neutral Mg just because they are faster? Exact 2D rate against energy (run_neutral_2d.py), averaged over the holes at fixed density.
usage: python3 scripts/run_heat_origin.py [gases rates theory smear frozen] -> results/heat_origin.json (about 15 min; set OMP_NUM_THREADS=1)"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "src"))
import phonons  # noqa: E402

OUT = os.path.join(HERE, "..", "results", "heat_origin.json")
H = 25812.807
HB, KB, E, M0 = 1.054571817e-34, 1.380649e-23, 1.602176634e-19, 9.1093837e-31
r3 = lambda v: float("%.3g" % v)  # noqa: E731
METALS = {"Al": 1.1, "Be": 0.3, "NbC": 1.5, "Nb": 15.0, "Au": 2.7}                       # B (1e-6 / K^2)


def gases():
    import run_heat_law as hl
    G, w = hl.gases(), hl.js("warm_gases_digitized.json")
    s = w["Shao A and B"]
    G["E"] = (np.array([w["E, warm"]["T_K"], w["E, warm"]["R_ohm"]], float).T, 1.2e13)
    for n in "AB":
        p = np.array(s[n]["p_1e13"]) * 1e13
        G["Shao " + n] = (np.array([s["T_K"], np.array(s[n]["R_ohm"]) * p / p[0]], float).T, p[0])
    G["Pardon"] = (np.array([w["Pardon"]["T_K"], w["Pardon"]["R_ohm"]], float).T, 5e12)
    del G["D"]                                                                             # turns in this range
    out, rows = {}, []
    for n, (a, p) in G.items():
        lo, hi = {"Pardon": (75, 305), "Shao A": (79, 185), "Shao B": (79, 185)}.get(n, (90, 205))
        b = a[(a[:, 0] >= lo) & (a[:, 0] <= hi)]
        x = np.linalg.lstsq(np.c_[np.ones(len(b)), (b[:, 0] / 100) ** 2] / b[:, 1:2], 1 - hl.ph(p, b[:, 0]) / b[:, 1], rcond=None)[0]
        out[n] = {"p (cm^-2)": r3(p), "R0 (kOhm)": r3(x[0] / 1e3), "extra at 100 K (kOhm)": r3(x[1] / 1e3), "c (1e-5/K^2)": r3(10 * x[1] / x[0])}
        rows.append((n, p, x[0], x[1]))
    sets = {"all 16": lambda n: True, "without X2, X3 (density unclear) and Ch (vibrations dominate)": lambda n: n not in ("X2", "X3", "Ch"), "gases with a Mg-doped cap": lambda n: n[0] not in "GC"}
    fits = {}
    for lab, ok in sets.items():
        r = [q for q in rows if ok(q[0])]
        y, R0, P = (np.log([q[i] for q in r]) for i in (3, 2, 1))
        f = {"gases": len(r), "scatter if proportional to R0": r3(np.std(y - R0, ddof=1))}
        for l, X in (("R0^m", [R0]), ("R0^m p^n", [R0, P])):
            A = np.stack([np.ones(len(r))] + X, 1)
            b = np.linalg.lstsq(A, y, rcond=None)[0]
            s2 = np.sum((y - A @ b) ** 2) / (len(r) - A.shape[1])
            f[l] = {"powers": [r3(v) for v in b[1:]], "errors": [r3(v) for v in np.sqrt(np.diag(np.linalg.inv(A.T @ A)) * s2)[1:]], "scatter": r3(np.sqrt(s2))}
        fits[lab] = f
    return {"each": out, "powers": fits}


def rates():
    import run_heat_law as hl
    e = json.load(open(OUT))["gases"]["each"]
    q = lambda v, k: 1e-3 / (E * v["p (cm^-2)"] * v[k])  # noqa: E731
    o = {"cold mobility, mobility of the scattering that heat adds at 100 K (cm^2/Vs)": {n: [r3(q(v, "R0 (kOhm)")), r3(q(v, "extra at 100 K (kOhm)"))] for n, v in e.items()}}
    rng = np.random.default_rng(1)
    for lab, no in (("16 gases", ()), ("without the cleanest", ("Ch",)), ("without the cleanest and X2, X3", ("Ch", "X2", "X3")), ("only gases with a Mg-doped cap", ("Ch", "G1", "G2", "G3"))):
        v = np.log([w for n, w in o["cold mobility, mobility of the scattering that heat adds at 100 K (cm^2/Vs)"].items() if n not in no])
        x, y = v.T
        b, a = np.polyfit(x, y, 1)
        i = rng.integers(0, len(x), (4000, len(x)))
        o["slope, " + lab] = {"gases": len(x), "slope": r3(b), "error": r3(np.sqrt(np.sum((y - a - b * x) ** 2) / (len(x) - 2) / np.sum((x - x.mean()) ** 2))), "5 to 95 % (gases drawn at random)": [r3(t) for t in np.percentile([np.polyfit(x[j], y[j], 1)[0] for j in i if np.ptp(x[j]) > 0.2], [5, 95])],
                              "correlation": r3(np.corrcoef(x, y)[0, 1]), "scatter if in proportion, if the same in all": [r3(np.std(y - x, ddof=1)), r3(np.std(y, ddof=1))]}
    d = hl.js("gan_warm_mobility.json")
    a, o["one lab"] = d["one lab, one density, three interfaces"], {}
    for n in "BC":
        r = lambda T: a[n][T] * a[n]["p 300 K"] / a["A"][T] / a["A"]["p 300 K"]  # noqa: E731, B023
        same = 1 / (1 / a["A"]["77 K"] + 1 / a[n]["300 K"] - 1 / a[n]["77 K"])
        o["one lab"]["resistance of A over " + n] = {"77 K": r3(r("77 K")), "300 K": r3(r("300 K")), "300 K, if heat added the same scattering": r3(a[n]["300 K"] * a[n]["p 300 K"] / same / a["A"]["p 300 K"])}
    o["clean gases, mobility at 300 K by the law over measured"] = {n: r3(1 / ((1 / v["10 K"]) * (1 + 2.0e-5 * 9e4) + E * 1e13 * phonons.resistance(1e13, 300.0)) / v["300 K"]) for n, v in d["clean gases of low density"].items() if isinstance(v, dict)}
    G, c = hl.gases(), {}
    for n in ("G1", "G2", "G3", "P3", "P1", "P4", "P2"):
        g, p = G[n]
        b = g[(g[:, 0] >= 80) & (g[:, 0] <= (128 if n[0] == "P" else 205))]
        R0, k = np.linalg.lstsq(np.c_[np.ones(len(b)), b[:, 0] ** 2] / b[:, 1:2], 1 - hl.ph(p, b[:, 0]) / b[:, 1], rcond=None)[0]
        c[n] = {"c (1e-5/K^2)": r3(1e5 * k / R0), "measured over law, coldest": r3(g[0, 1] / (R0 + k * g[0, 0] ** 2 + hl.ph(p, g[0, 0])[0]))}
    b = np.array([hl.js("warm_gases_digitized.json")["E, warm"][k] for k in ("T_K", "R_ohm")], float).T
    R0, k = np.linalg.lstsq(np.c_[np.ones(len(b)), b[:, 0] ** 2] / b[:, 1:2], 1 - hl.ph(1.2e13, b[:, 0]) / b[:, 1], rcond=None)[0]
    c["E, warm part of Ng et al."] = {"c (1e-5/K^2)": r3(1e5 * k / R0), "measured over law, coldest": r3(G["E"][0][0, 1] / (R0 + k * G["E"][0][0, 0] ** 2 + hl.ph(1.2e13, G["E"][0][0, 0])[0]))}
    o["cold, with the c of each gas alone"] = c
    return o


def theory():
    D, u, rho, m, k2, T = phonons.D * E, phonons.V, phonons.RHO, 1.9 * M0, 2 / 0.29e-9, 100.0
    o = {"temperature between the two forms (K)": r3(HB * u * k2 / KB), "usual wave number of vibrations at 100 K (1/nm)": r3(KB * T / HB / u * 1e-9), "metals, B (1e-6/K^2)": METALS}
    need = json.load(open(OUT))["gases"]["each"]
    for n, v in need.items():
        kF = np.sqrt(2 * np.pi * v["p (cm^-2)"] * 1e4)
        vF = HB * kF / m
        low = 2 * np.pi ** 2 * D ** 2 * (KB * T) ** 4 / (5 * rho * vF ** 2 * u ** 5 * k2 ** 2 * HB ** 5)
        high = D ** 2 * (KB * T) ** 2 / (3 * rho * vF ** 2 * u ** 3 * HB ** 3)
        nd = v["c (1e-5/K^2)"] / 10
        o[n] = {"k_F (1/nm)": r3(kF * 1e-9), "extra over R0 at 100 K, Eq. (4.21), prefactor of (4.22), measured": [r3(low), r3(high), r3(nd)], "at most, share of measured": r3(max(low, high) / nd)}
    return o


def smear():
    from gas_profiles import profile
    import run_neutral_2d as nd
    pr, m = profile("Patelli 860C"), 1.87 * M0
    z, w, n0 = pr["z"], pr["w"], pr["n0"]
    ks, z0s, out = np.linspace(0.1, 3.2, 14) * 1e9, np.arange(-1.5, 3.6, 0.5), {}
    for a in (0.29, 0.41):
        ha = HB ** 2 / (nd.M_H * M0 * (a * 1e-9) ** 2)
        s = np.array([[nd.sigma_centre(k, m, z, w, z0, a, ha) * k / 4 for z0 in z0s] for k in ks]) @ np.interp(z0s, z, n0)
        e = np.linspace(1e-3, 150, 6000)
        rate = np.interp(np.sqrt(2 * m * e * 1.602e-22) / HB, ks, s)
        for p in (6.3e12, 1.2e13):
            Ef, r = np.pi * HB ** 2 * p * 1e4 / m / 1.602e-22, []
            for T in (20.0, 100.0, 150.0, 200.0):
                kT = 0.0861733 * T
                f = 1 / (np.exp((e - kT * np.log(np.expm1(Ef / kT))) / kT) + 1)
                r.append(np.trapezoid(f * (1 - f) * e, e) / np.trapezoid(f * (1 - f) * e / rate, e))
            out["a = %g nm, p = %.1e" % (a, p)] = {"R at 100, 150, 200 K over 20 K": [r3(v / r[0]) for v in r[1:]]}
    return out


def job(a):
    import run_quantum_uneven as Q
    import run_together as tg
    K, Wd, Wp, T, seed, L = a
    S = Q.Sheet(K, L, 0.53 / K["kF"], 0.0, seed)
    S.vel = Q.hamiltonian(L, 0, S.t)[1:]
    r = np.random.default_rng(9000 + seed)
    d, f = r.uniform(-Wd / 2, Wd / 2, (L, L)), r.normal(0, Wp / np.sqrt(12), (L, L))
    return [tg.g_of(S, v, T) for v in (d + f, d - f, d, f, -f, 0 * d)]


def frozen(ns=6, L=40):
    import run_quantum_uneven as Q
    import run_together as tg
    from multiprocessing import Pool
    o = {}
    for n, g0 in (("P1", 2.6), ("E", 2.8), ("P1", 5.0)):
        K = Q.thick(Q.kernel(n), 1.0)
        for T in (100.0, 150.0):
            gp, a = H / phonons.resistance(K["p"] * 1e14, T), 0.53 / K["kF"]
            with Pool(2) as P:
                R = 1 / np.array(P.map(job, [(K, tg.width(K, g0, a), tg.width(K, gp, a), T, s, L) for s in range(ns)]))
            R0 = R[:, 2] - R[:, 5]
            x = (R[:, 0] + R[:, 1]) / 2 - R[:, 2] - (R[:, 3] + R[:, 4]) / 2 + R[:, 5]
            o["%s, g_D = %g, %g K" % (n, g0, T)] = {"g of the disorder alone, damping 0.3 and 1 k_B T": [r3(v) for v in 1 / R0.mean(0)], "g of the published vibrations": r3(gp), "extra over R0": [r3(v) for v in x.mean(0) / R0.mean(0)],
                                      "error": [r3(v) for v in x.std(0) / np.sqrt(ns) / R0.mean(0)], "heat law, 2.0 to 2.4e-5 T^2": [r3(c * T * T) for c in (2.0e-5, 2.4e-5)]}
            print(n, T, o["%s, g_D = %g, %g K" % (n, g0, T)], flush=True)
    return o


if __name__ == "__main__":
    o = json.load(open(OUT)) if os.path.exists(OUT) else {}
    for k in sys.argv[1:] or ("gases", "rates", "theory", "smear", "frozen"):
        o[k] = {"gases": gases, "rates": rates, "theory": theory, "smear": smear, "frozen": frozen}[k]()
        json.dump(o, open(OUT, "w"), indent=1)
        print(k, json.dumps(o[k])[:6000], flush=True)
