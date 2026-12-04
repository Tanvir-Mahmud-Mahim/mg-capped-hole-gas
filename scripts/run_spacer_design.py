"""Design map for spacer stacks: p-GaN (50 nm, Mg 1e19) / undoped GaN spacer / Al(x)Ga(1-x)N
barrier / undoped GaN, with no Mg in the barrier. The holes then pair with the 2DEG below.
Computes the 2DHG and 2DEG densities with the self-consistent solver (src/holegas), then
the low-temperature conductance of the gas from the neutral Mg left inside it by diffusion
through the spacer, with the closed form g = pi p_heavy / (10 a_B N s) (Erginsoy, s = 1 and 2),
which reproduces the full neutral-impurity calculation to a few per cent.
Also the reference stacks: Nakajima 2010 and Chowdhury IEDM 2020 (MIT/BUET).
usage: python3 scripts/run_spacer_design.py -> results/spacer_design.json
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
from holegas import build as B  # noqa: E402

A_B_HH = 0.0529177e-9 * 10.4 / 1.89          # m, hydrogenic radius for heavy holes
HEAVY_SHARE = 0.89


def g_neutral(p_cm2, N_cm3, s):
    if N_cm3 <= 0:
        return np.inf
    return np.pi * HEAVY_SHARE * p_cm2 * 1e4 / (10 * A_B_HH * N_cm3 * 1e6 * s)


def run_stack(**kw):
    s = B.stack(T=300.0, phi_B=2.2, t_buf=250.0, **kw)
    r = s.solve(tol=1e-5, max_outer=150)
    d = B.sheets(s, r)
    return r["converged"], d


out = {"grid": [], "refs": {}}
for x in (0.20, 0.25, 0.30, 0.35):
    for tb in (15.0, 20.0, 30.0, 45.0):
        conv, d = run_stack(x_bar=x, t_bar=tb, t_p=50.0, Na_p=1e19, t_uid=10.0)
        row = {"x": x, "t_bar": tb, "converged": conv, "p2DHG": d["p2DHG"], "n2DEG": d["n2DEG"]}
        for N in (1e17, 1e18, 3e18):
            row["g_N%.0e" % N] = [g_neutral(d["p2DHG"], N, 1.0), g_neutral(d["p2DHG"], N, 2.0)]
        out["grid"].append(row)
        print("x=%.2f t=%4.0f nm  p2DHG=%.2e n2DEG=%.2e  g(N=1e18, s=1..2)=%.1f-%.1f" %
              (x, tb, d["p2DHG"], d["n2DEG"], row["g_N1e+18"][1], row["g_N1e+18"][0]), flush=True)
refs = {"Nakajima 2010": dict(x_bar=0.23, t_bar=47.0, t_p=30.0, Na_p=3e19, t_uid=10.0),
        "Chowdhury IEDM 2020": dict(x_bar=0.20, t_bar=20.0, t_p=50.0, Na_p=1e19, t_uid=20.0,
                                    t_pp=20.0, Na_pp=1e20)}
for name, kw in refs.items():
    conv, d = run_stack(**kw)
    out["refs"][name] = {"converged": conv, **d}
    print(name, conv, {k: "%.2e" % v for k, v in d.items()}, flush=True)
json.dump(out, open(os.path.join(HERE, "..", "results", "spacer_design.json"), "w"), indent=1)
