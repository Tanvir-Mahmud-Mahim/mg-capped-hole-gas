"""Charged dislocations in the hole gas, and all known causes taken at their strongest.

Kamiyama et al., J. Appl. Phys. 139, 075706 (2026): in thick Mg-doped GaN the edge dislocations hold f = 1.1 to 2.8 positive charges per lattice step c (at most 3, a N vacancy in every step), from fits of the hole mobility. The
older estimate here (run_extra_checks.py, run_budget_xc.py) had one charge per step and used weak-scattering theory. That theory fails for such strong charges, so this script asks how much of the gas a line can take.
radius: a line with f charges per c pushes the holes away until the Mg around it is ionized, at most over R = sqrt(f / (c pi N)), N the Mg in the last 10 nm of the cap (SIMS). The holes of the gas also help, so R is an upper limit.
share: the part of the gas that rho lines per area can empty, rho pi R^2. For X4, X5, S and Pa the line crosses t nm of undoped GaN without Mg, and the holes must hide its charge themselves: share rho f t / (c p).
rise: the holes travel only 2 to 3 nm between collisions, less than R, so an emptied disc acts as an insulating hole in a conducting sheet: resistance times (1 + share) / (1 - share). Checked with a resistor network (discs at random places).
strongest: g of all known centres when each is taken at its strongest: most extra donors that the hole number allows (donor_limit.json), neutral Mg and alloy disorder at the upper end (budget_xc.json), steps of 0.25 nm rms, the largest
height reported for such interfaces, with the lateral size (1.5 to 3 nm) that scatters most (steps.json), and 1e10 dislocations per cm^2 with three charges per step; against the largest Drude g of the data. "with Al spread over 1 nm": the same with the Al tail that atom probe finds (al_mixing.json, U = 0.8 eV).
usage: python3 scripts/run_dislocations.py -> results/dislocations.json (seconds)"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
R = os.path.join(HERE, "..", "results")
C0 = 0.5185                                                                # lattice step (nm)
MG = {"B": 6.5e18, "C": 6e18, "D, AlN below": 1.4e19, "D, AlN on top": 1.4e19, "E": 1.2e19}          # Mg in the last 10 nm of the cap (cm^-3), SIMS
FAR = {"X4": (10.0, 2.1e13), "X5": (15.0, 8.1e12), "S": (10.0, 1.3e13), "Pa": (20.0, 5e12)}          # undoped GaN above the gas (nm), holes (cm^-2)
P = {"B": 2.9e12, "C": 4.7e12, "D, AlN below": 9.6e12, "D, AlN on top": 9.6e12, "E": 1.2e13}
r3 = lambda v: float("%.3g" % v)  # noqa: E731
rise = lambda s: (1 + s) / (1 - s)  # noqa: E731


def radius(f, n):
    """nm"""
    return float(np.sqrt(f / (C0 * np.pi * n * 1e-21)))


def network(share, R_nm, a=3.0, L=128, seeds=4):
    """resistance over that of the empty sheet, insulating discs of radius R_nm at random places that may overlap; and their real share"""
    import run_hall_patches as hp
    out = []
    for s in range(seeds):
        rng, x = np.random.default_rng(s), (np.arange(L) + 0.5) * a
        g = np.ones((L, L))
        for c in rng.uniform(0, L * a, (rng.poisson(share * (L * a) ** 2 / np.pi / R_nm ** 2), 2)):
            d = [np.minimum(np.abs(x - v), L * a - np.abs(x - v)) for v in c]
            g[np.hypot(*np.meshgrid(*d, indexing="ij")) < R_nm] = 1e-6
        out.append((1 / hp.network(lambda v: v, lambda v: v, g, L)[0], (g < 0.5).mean()))
    return [r3(v) for v in np.mean(out, 0)]


def main():
    bud, lim, st = (json.load(open(os.path.join(R, n))) for n in ("budget_xc.json", "donor_limit.json", "steps.json"))
    al = json.load(open(os.path.join(R, "al_mixing.json")))
    out = {"near the Mg": {}, "far from the Mg": {}, "network check": {}, "strongest": {}}
    for n, mg in MG.items():
        d = bud[n]["g_Drude"]
        out["near the Mg"][n] = {"path between collisions (nm)": [r3(v / np.sqrt(2 * np.pi * P[n] * 1e-14)) for v in d], **{"f = %g" % f: {"radius (nm)": r3(radius(f, mg)), "share and rise of R at 1e9, 3e9, 1e10 per cm^2": [
            [r3(s), r3(rise(s))] for s in (rho * 1e-14 * np.pi * radius(f, mg) ** 2 for rho in (1e9, 3e9, 1e10))]} for f in (1.1, 2.8, 3.0)}}
    for n, (t, p) in FAR.items():
        out["far from the Mg"][n] = {"f = %g" % f: [[r3(s), r3(rise(s))] for s in (rho * f * t / C0 / p for rho in (1e9, 3e9, 1e10))] for f in (1.0, 3.0)}
    for s in (0.05, 0.1, 0.2):
        r, real = network(s, 17.0)
        out["network check"]["%g" % s] = {"rise, network": r, "real share": real, "rise, formula": r3(rise(real))}
    for n in MG:
        b, g = bud[n], lim["limit"][n + ", charge 1"]["g of the charged centres"]
        gs = min(st[n]["g for 0.26 nm"]["as calculated"][k] for k in ("1.5 nm", "2 nm", "2.5 nm", "3 nm")) * (0.26 / 0.25) ** 2
        w = {"charged centres and donors": min(g), "neutral Mg": b["g_neutral"][0], "alloy": b["g_alloy"][0] or np.inf, "steps": gs}
        t = 1 / sum(1 / v for v in w.values()) / rise(1e-4 * np.pi * radius(3.0, MG[n]) ** 2)
        out["strongest"][n] = {**{k: r3(v) if np.isfinite(v) else None for k, v in w.items()}, "all, with 1e10 dislocations": r3(t), "largest Drude g": max(b["g_Drude"]), "ratio": r3(t / max(b["g_Drude"]))}
        if n in al:
            t2 = 1 / (1 / t + rise(1e-4 * np.pi * radius(3.0, MG[n]) ** 2) * 2 * al[n]["tail 1 nm"]["centres added (1e12 cm^-2), U = 0.6 eV hidden, 0.6, 0.8"][2] / (np.pi * P[n] * 1e-12))
            out["strongest"][n].update({"all, with Al spread over 1 nm": r3(t2), "ratio, with Al spread over 1 nm": r3(t2 / max(b["g_Drude"]))})
    json.dump(out, open(os.path.join(R, "dislocations.json"), "w"), indent=1)
    print(json.dumps(out, indent=0))


if __name__ == "__main__":
    main()
