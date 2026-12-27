"""Can Al that mixes into the GaN next to the holes be the scattering that is missing?

The holes sit where GaN was grown on AlGaN or AlN. Atom probe finds this side of the barrier spread out, 1 nm between 10 and 90 % of the Al, against 0.35 nm on the other side (Mazumder et al., Appl. Phys. Lett. 101, 091601 (2012));
electron microscopy finds a quarter to a third of the Al of the barrier in the GaN cap of transistors (Papamichail et al., Appl. Phys. Lett. 125, 123505 (2024)). Mixed Al and Ga is neutral, needs no Mg and depends on growth.
Every stack is solved again (150 K, fixed charge, band edges and holes together, as in run_graded_interface.py) with an Al tail x(z) = x0 exp(-z ln 9 / w) in the first 3 nm of the GaN, or with a uniform share of the Al.
From the hole profile: change of the hole density, and the alloy scattering in centres at the quantum limit per area, N = (m/hbar^2)^2 U^2 Omega int x(1-x) w(z)^2 dz / 4 (w: share of the holes per nm; U = 0.6 to 0.8 eV; the
low end also hides part of it behind the holes, as in run_budget_xc.py), minus that of the abrupt stack. gap: small centres that are missing (results/missing_count.json; for the gases far from the Mg with the published
lattice vibrations, corrected in run_warm_share.py).
check: 13 nm of GaN on AlN without Mg. All of its scattering was measured (G1, B21 and heavy holes of Chang et al.), so the tail there cannot be wider than this allows.
usage: python3 scripts/run_al_mixing.py -> results/al_mixing.json (about 15 min)"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_graded_interface as G  # noqa: E402
import run_spacer_series as S  # noqa: E402
from holegas import build as B  # noqa: E402

R = os.path.join(HERE, "..", "results")
r3 = lambda v: float("%.3g" % v)  # noqa: E731
load = lambda f: json.load(open(os.path.join(R, f)))  # noqa: E731
_layer = B.layer


def layer(name, t, x, *a, **k):
    L = _layer(name, t, x, *a, **k)
    L._x = x
    return L


B.layer = layer
MASS = {"C": 1.75, "D, AlN below": 1.87, "D, AlN on top": 1.87, "E": 1.89}
NAMES = {"C": ("Zheng C", False), "D, AlN below": ("Zheng D", True), "D, AlN on top": ("Zheng D", False), "E": ("Zheng E / Ng", False)}
OMEGA = np.sqrt(3) * 0.3189 ** 2 * 0.5185 / 4                                  # nm^3 per cation
WIDTHS, SHARES = (0.5, 1.0, 2.0), (0.25, 1 / 3)


def centres(I, m, U):
    """1e12 cm^-2"""
    return (m / 76.1996) ** 2 * (U * 1e3) ** 2 * OMEGA * I / 4 * 100


def far(n):
    kw, _ = S.GASES[n]
    nb = load("spacer_series.json")["density"][n]["barrier Mg that gives it (cm^-3)"]
    k = dict(x_bar=kw["x_bar"], t_bar=kw["t_bar"], t_p=kw["t_p"] + kw["t_uid"], Na_p=kw["Na_p"], Na_bar=nb, t_pint=kw["t_uid"], Na_pint=1e14)
    return {**k, "x_il": 1.0, "t_il": 1.5} if "x_interlayer" in kw else k


def main():
    mc, bx, sp = load("missing_count.json")["near and far from Mg"], load("budget_xc.json"), load("spacer_series.json")["steps"]
    gaps, out = {**mc["among Mg"], **mc["10 to 20 nm from the doped cap"]}, {}
    gaps.pop("Pa")                                                           # its thin gas (5e12) far from the cap converges too slowly with the graded layers
    old = os.path.join(R, "al_mixing.json")
    out = json.load(open(old)) if os.path.exists(old) else {}                 # finished stacks are kept; delete the file to repeat them
    aln = dict(x_bar=1.0, t_bar=40.0, t_p=2.0, Na_p=1e14, Na_bar=1e14, t_pint=11.0, Na_pint=1e14)
    aln["t_p"] = 13.0
    for n in gaps:                                                                     # stored profiles, the gaps as they are now
        if n in out:
            out[n]["gap (1e12 cm^-2)"] = gaps[n]
            for v in out[n].values():
                if isinstance(v, dict) and "share of the gap" in v:
                    N = v["centres added (1e12 cm^-2), U = 0.6 eV hidden, 0.6, 0.8"]
                    v["share of the gap"] = [r3(N[0] / gaps[n][1]), r3(N[2] / gaps[n][0])]
    json.dump(out, open(os.path.join(R, "al_mixing.json"), "w"), indent=1)
    for n in [k for k in (*gaps, "GaN on AlN") if k not in out]:
        kw = aln if n == "GaN on AlN" else far(n) if n in S.GASES else G.make(*NAMES[n], 0.0)
        m = MASS.get(n, 1.87)
        left = bx[n]["alloy_rate_left_if_hidden"] if n in bx else sp[n]["alloy rate left if hidden"] if n in sp else 0.5
        ref = G.solve(kw, 0.0)
        row = {"holes, abrupt (1e12 cm^-2)": r3(ref["p"] / 1e12), "alloy rate left if hidden": r3(left)}
        if n in gaps:
            row["gap (1e12 cm^-2)"] = gaps[n]
        cases = {"tail %g nm" % w: (w, None) for w in ((0.2, 0.35, *WIDTHS) if n == "GaN on AlN" else WIDTHS)}
        if n != "GaN on AlN":
            cases.update({"%.2f of the Al over 3 nm" % s: (0.0, (s, 3.0)) for s in SHARES})
        for lab, (w, pl) in cases.items():
            o = G.solve(kw, w, plateau=pl)
            dI = o["I"] - ref["I"]
            N = [centres(dI, m, 0.6) * left, centres(dI, m, 0.6), centres(dI, m, 0.8)]
            row[lab] = {"holes over abrupt": r3(o["p"] / ref["p"]), "centres added (1e12 cm^-2), U = 0.6 eV hidden, 0.6, 0.8": [r3(v) for v in N], "converged": o["converged"],
                        "Al fraction where the holes are, mean": r3(float((o["x"] * o["w"] * (o["z"] > 0)).sum() / o["w"][o["z"] > 0].sum()))}
            if n in gaps:
                row[lab]["share of the gap"] = [r3(N[0] / gaps[n][1]), r3(N[2] / gaps[n][0])]
        out[n] = row
        print(n, json.dumps(row), flush=True)
        json.dump(out, open(os.path.join(R, "al_mixing.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
