"""Donors near the holes: what if they do not fall with the Mg, and how many can there be at most?

The other scripts take the donors as 7 % of the Mg at the same depth. The Mg falls 2.5 to 6 times over the last 10 nm of the cap (SIMS), so the donors there fall too. Hall data of thick Mg-doped GaN say otherwise: 1.3, 2.6 and
5.2e18 donors per cm^3 for V/III ratios of 8000, 2000 and 200, the same for all Mg from 3e18 to 9e19 (Quinones et al., J. Appl. Phys. 140, 125704 (2026), Table S1, Figs. S1 and S2). Zhang et al. (Appl. Phys. Lett. 128, 202106 (2026))
find donors of about 5 to 10 % of the Mg in the bulk of the caps of B to E.
density: calculated over measured hole density of B to E (150 K, version (4) of the Supplement) with a constant donor density of 5, 7 and 10 % of the Mg in the main part of the cap.
constant: g of the charged centres (exact states, run_quantum_uneven.py scatter, both ways for the thickness of the gas) with these donors, and the total with neutral Mg and alloy disorder (budget_xc.json). The barrier Mg is raised
   by the factor BAR, so that the model holds about the measured density.
limit: a donor takes a hole, and only more ionized Mg in the barrier can give it back. SIMS allows 30 % more barrier Mg. So at most that many extra donors (or half as many Mg between the lattice sites, which carry two charges) can sit
   in the last 10 nm. g of the charged centres and the total at this limit.
   The charged Mg that goes with an extra donor is NOT next to the holes: within 10 nm of the interface almost all cap Mg stays neutral (part 'partners'). Versions 1.45.0 to 1.65.0 put it there, and so made extra donors scatter too much.
maps: maps of B and C above single ions as in run_ion_maps.py (waves up to k_F and 2 k_F), with 10 % constant donors: spread of the density and Hall density on cooling.
usage: python3 scripts/run_donor_limit.py -> results/donor_limit.json (about 1 h)"""
import json
import os
import sys
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_quantum_uneven as Q  # noqa: E402
import run_steps as st  # noqa: E402
from run_steps import sp  # noqa: E402
from holegas import build as B  # noqa: E402

R = os.path.join(HERE, "..", "results")
OUT = os.path.join(R, "donor_limit.json")
r3 = lambda v: float("%.3g" % v)  # noqa: E731
MAPS = {"C": 1.42, "B": 1.47}                                              # the same factor for 10 % donors, for the maps
BAR = {("B", 0.05): 1.22, ("B", 0.07): 1.34, ("C", 0.05): 1.22, ("C", 0.10): 1.42, ("D, AlN on top", 0.05): 1.08}
CFG, _stack = {}, B.stack


def stack(**kw):
    """build.stack with a constant donor density in the cap and more Mg in the barrier"""
    if CFG and kw.get("t_pint"):
        kw["Nd_cap"], kw["Na_bar"] = CFG["f"] * kw["Na_p"], CFG["bar"] * kw["Na_bar"]
    return _stack(**kw)


B.stack = stack


def total(b, g):
    """smallest and largest g of charged centres, neutral Mg and alloy disorder together, as in run_budget_xc.py"""
    ga = [v or np.inf for v in b["g_alloy"]]
    return [r3(1 / (1 / min(g) + 1 / b["g_neutral"][0] + 1 / ga[0])), r3(1 / (1 / max(g) + 1 / b["g_neutral"][1] + b["alloy_rate_left_if_hidden"] / ga[1]))]


def with_donors(lab, N, charge=1):
    """charged centres with N extra donors per cm^3 in the last 10 nm of the cap; the ionized Mg of the barrier is raised by the same charge"""
    K, (name, below) = Q.kernel(lab), Q.GASES[lab]
    zg, wg, zz, nmg, _ = sp.charges(name, below, K["p"])
    x = 1 + charge * N * 1e-20 / nmg.sum()
    K["slabs"] = [(s[0], s[1] * x, s[2], s[3]) if j < 12 else s for j, s in enumerate(K["slabs"])]              # the first twelve hold the barrier Mg
    for a in range(5):
        i = (zz > 2 * a) & (zz <= 2 * a + 2)
        E = np.array([np.mean([wg @ np.exp(-k * np.abs(z0 - zg)) for z0 in zz[i][::4]]) for k in K["q"]])
        K["slabs"].append((-charge, N * 1e-21 * 2.0, E, None))
    return K


def g_charged(K0, T, ns=8):
    g = []
    for w in (1.0, Q.PAIR):
        with Pool(2) as pool:
            a = np.array(pool.map(Q.scatter_job, [(Q.thick(K0, w), T, s, True) for s in range(ns)], chunksize=1))
        g += [r3(v) for v in 1 / (1 / a[:, 0].mean(0) - 1 / a[:, 1].mean(0))]
    return g


def main():
    bud, out = json.load(open(os.path.join(R, "budget_xc.json"))), json.load(open(OUT)) if os.path.exists(OUT) else {}

    def row(lab, g, **k):
        d, t = bud[lab]["g_Drude"], total(bud[lab], g)
        return {**k, "g of the charged centres": g, "g of all known centres": t, "Drude g of the data": d, "over the Drude g": [r3(t[0] / max(d)), r3(t[1] / min(d))]}

    def save(key, lab, val):
        out.setdefault(key, {})[lab] = val
        print(key, lab, json.dumps(val), flush=True)
        json.dump(out, open(OUT, "w"), indent=1)
    for lab, name, below in st.GASES[:5]:
        v, p = {}, sp.SAMP[name]["p2DHG"]
        for f in (0.05, 0.07, 0.10):
            CFG.update(f=f, bar=1.0)
            v["%g" % f] = r3(sp.profile(name, below)["p_model"] / p)
        save("density over measured, constant donors", lab, v)
    for (lab, f), bar in BAR.items():
        CFG.update(f=f, bar=bar)
        save("constant donors", "%s, %g" % (lab, f), row(lab, g_charged(Q.kernel(lab), 100.0 if lab in "BC" else 20.0), **{"barrier Mg over SIMS": bar}))
    CFG.update(f=0.10, bar=1.42)
    pr = sp.profile("Zheng C", False)
    s = lambda a, lo, hi: r3(a[(pr["z"] >= lo) & (pr["z"] < hi)].sum() * pr["dz"] * 100)  # noqa: E731
    save("partners", "C, 0.1, ionized Mg and donors (1e12 cm^-2) from, to (nm)", {"%g-%g" % v: [s(pr["na_ion"], *v), s(pr["nd"], *v)] for v in ((0, 6), (6, 10), (10, 25))})
    CFG.clear()
    for lab in ("C", "E", "D, AlN below", "D, AlN on top", "B"):
        for charge in ((1, 2) if lab not in ("B", "D, AlN on top") else (1,)):
            N = r3(0.3 * sp.SAMP[Q.GASES[lab][0]]["nMg_bar"] * 1e6 / charge)
            save("limit", "%s, charge %d" % (lab, charge), row(lab, g_charged(with_donors(lab, N, charge), 100.0 if lab in "BC" else 20.0), **{"donors in the last 10 nm (cm^-3)": N}))
    import run_ion_maps as im
    for n, bar in MAPS.items():
        CFG.update(f=0.10, bar=bar)
        im.KS[n] = im.kernels(n)
        for w in ("thick", "thick pair"):
            for c in (1, 2):
                save("maps with 10 % constant donors, only g_D and (kl)_c fitted (run_ion_maps.py)", *im.fit((n, w, c, 1)))


if __name__ == "__main__":
    main()
