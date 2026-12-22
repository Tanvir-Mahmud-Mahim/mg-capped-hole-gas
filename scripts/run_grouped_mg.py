"""What could make the hole density uneven? Mg ions that sit in groups instead of one by one.

The holes above the barrier follow the ionized Mg below them, smoothed over the distance d between the two. Charged
centres placed at random, one by one, give a mean-square variation of the density of sum n_j/(8 pi d_j^2)
(Fogler, Phys. Rev. B 69, 121409 (2004); run_extra_checks.py). If the ionized barrier Mg sits in groups of m, each
closer together than d, its part of the sum grows m times (for groups of different size, m is <m^2>/<m>).
1. m needed for the spread of the density found from the resistance and the Hall density: B, C (hall_patches.json,
   lognormal and gamma) and D, E, P1 to P4 (uneven_all.json, all cases within 20 of the lowest chi^2).
2. How much of the random spread is on lengths longer than half the hole wavelength (wave numbers below k_F/... ), where
   the local picture applies: 1 - (1 + 2 q d) exp(-2 q d) at q = k_F and k_F/2.
3. Mg collected at threading dislocations (Nakano et al., arXiv:2004.06876: over 1e19 cm^-3 within a region less than
   10 nm wide) counts as one group per dislocation: m for 1e19 and 1e20 cm^-3 and 1e9 and 1e10 dislocations per cm^2.
4. ('scatter') What the groups do to the resistance: exact scattering (partial waves, linear screening, holegas transport as in
   run_charged_sc.py) of one point charge of m units in place of m single ones, for B, C and D (AlN below), as the ratio
   of the scattering of grouped to single ions. An upper estimate, as real groups are spread over a few nm.
usage: python3 scripts/run_grouped_mg.py [scatter] -> results/grouped_mg.json (about 10 min each)"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from gas_profiles import SAMP, profile  # noqa: E402

R = os.path.join(HERE, "..", "results")
PI = np.pi


def r3(v):
    return float("%.3g" % v)


def load(n):
    return json.load(open(os.path.join(R, n)))


def main():
    hp, ua = load("hall_patches.json")["patches"], load("uneven_all.json")
    good = [r for r in ua["grid"] if r["alpha"] == 0.208 and r["uneven"]["chi2"] < ua["tests"]["uneven"]["chi2"] + 20]
    s = {"B": [hp["B gamma"]["s"], hp["B"]["s"]], "C": [hp["C gamma"]["s"], hp["C"]["s"]]}
    for n in ("D", "E", "P1", "P2", "P3", "P4"):
        v = [r["uneven"]["gases"][n]["s"] for r in good]
        s[n] = [min(v), max(v)]
    pat = {"P1": "Patelli pristine", "P2": "Patelli 780C", "P4": "Patelli 900C"}
    out = {}
    for lab, n, name, below in (("B", "B", "Zheng B", False), ("C", "C", "Zheng C", False), ("D, AlN on top", "D", "Zheng D", False),
                                ("D, AlN below", "D", "Zheng D", True), ("E", "E", "Zheng E / Ng", False), ("P3", "P3", "Patelli 860C", False),
                                ("P1", "P1", "Patelli 860C", False), ("P2", "P2", "Patelli 860C", False), ("P4", "P4", "Patelli 860C", False)):
        p = SAMP[pat.get(n, name)]["p2DHG"] * 1e-14                                  # nm^-2
        pr = profile(name, below, **({"p_target": p * 1e14} if n in pat else {}))
        z, w, dz = pr["z"], pr["w"], pr["dz"]
        zc = float(np.sum(z * w) * dz)
        d = np.sqrt((z - zc) ** 2 + 0.25)
        near = np.abs(z) < 40
        bar = near & (z < 0)
        k = lambda n_, sel: float(np.sum(np.clip(n_[sel], 0, None) * dz / (8 * PI * d[sel] ** 2)))  # noqa: B023, E731
        mg, rest = k(pr["na_ion"], bar), k(pr["na_ion"], near & (z >= 0)) + k(pr["nd"], near)
        nmg = float(np.sum(np.clip(pr["na_ion"][bar], 0, None)) * dz)
        deff = float(np.sqrt(nmg / (8 * PI * mg)))
        kF = np.sqrt(2 * PI * p)
        m = [max((v * p) ** 2 - rest, 0) / mg for v in s[n]]
        t = float(z[bar][pr["na_ion"][bar] > 1e-7].max() - z[bar][pr["na_ion"][bar] > 1e-7].min())
        row = {"ionized_barrier_Mg_cm2": r3(nmg * 1e14), "distance_nm": r3(deff), "s_random": r3(np.sqrt(mg + rest) / p),
               "s_random_from_barrier_Mg_only": r3(np.sqrt(mg) / p), "s_found": s[n], "group_size_needed": [r3(v) for v in m],
               "share_long_waves": {"q<kF": r3(1 - (1 + 2 * kF * deff) * np.exp(-2 * kF * deff)), "q<kF/2": r3(1 - (1 + kF * deff) * np.exp(-kF * deff))},
               "wavelength_nm": r3(2 * PI / kF)}
        dis = {}
        for nd in (1e9, 1e10):
            for c in (1e19, 1e20):
                M = PI * 25 * c * 1e-21 * t
                dis["%.0e per cm2, Mg %.0e" % (nd, c)] = {"Mg_per_dislocation": r3(M), "m": r3(1 + nd * 1e-14 * M ** 2 / nmg)}
        row["dislocations"] = dis
        out[lab] = row
        print(lab, json.dumps(row), flush=True)
        json.dump(out, open(os.path.join(R, "grouped_mg.json"), "w"), indent=1)


def scatter():
    sys.path.insert(0, os.path.join(HERE, "..", "src"))
    from holegas import transport as T
    f = os.path.join(R, "grouped_mg.json")
    out, sh_ = json.load(open(f)), load("sixband_shares.json")
    bud = load("budget.json")
    for lab, name, below, ms in (("B", "Zheng B", False, (1, 8, 16)), ("C", "Zheng C", False, (1, 16, 32)), ("D, AlN below", "Zheng D", True, (1, 10))):
        p, sh = SAMP[name]["p2DHG"], sh_[name]
        lh = sh["light_share"]
        gas = T.Gas([((1 - lh) * p, sh["m_heavy"])] + ([(lh * p, sh["m_light"])] if lh > 1e-3 else []))
        pr = profile(name, below)
        z = pr["z"]
        sel = pr["barrier"] & (z < 0) & (pr["na_ion"] > 1e-8)
        zz, nn = z[sel], pr["na_ion"][sel] * pr["dz"] * 1e14
        planes = [(float(nn[i].sum()), float(-(zz[i] * nn[i]).sum() / nn[i].sum())) for i in np.array_split(np.arange(len(zz)), 8)]
        g = {m: T.conductance(gas, [(-m, N / m, d) for N, d in planes])["g"] for m in ms}
        b = bud[name + (" AlN below" if below else "")]
        out[lab]["scattering_grouped_over_single"] = {str(m): r3(g[1] / g[m]) for m in ms[1:]}
        out[lab]["g_known"] = [r3(b["g_known_lo"]), r3(b["g_known_hi"])]
        x = max(g[1] / g[m] for m in ms[1:])
        out[lab]["g_known_with_groups"] = [r3(1 / (1 / b[k] + (x - 1) / b["g_barrier"])) for k in ("g_known_lo", "g_known_hi")]
        out[lab]["g_measured"] = r3(b["g_meas"])
        print(lab, {m: r3(v) for m, v in g.items()}, r3(b["g_barrier"]), {k: out[lab][k] for k in ("scattering_grouped_over_single", "g_known", "g_known_with_groups", "g_measured")}, flush=True)
        json.dump(out, open(f, "w"), indent=1)


if __name__ == "__main__":
    scatter() if "scatter" in sys.argv else main()
