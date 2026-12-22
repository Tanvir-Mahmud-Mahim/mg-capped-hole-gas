"""Do the known centres reach the classical (Drude) conductance behind the data, when each is taken at its
strongest? One table for the Letter, from stored results.

Lower bounds on g (every neutral Mg within 3 nm at the quantum limit, alloy disorder, charged centres):
  A  as SIMS reads the Mg (run_budget.py), U = 0.6 eV;
  B  the largest cap Mg that the SIMS step allows (run_closure.py);
  C  B with 1.3 times all neutral Mg (SIMS calibration);
  D  B with the Al tail of 1 nm in the cap instead of an abrupt interface (run_graded_interface.py), U = 0.6 to 0.8.
Drude g: fitted by the theory (run_flat_line_test.py) with 1 to 8 times the standard phase breaking, which the
curves cannot tell apart, and with and without weak spin flips. P3 likewise.
A ratio of at most 1 means that the known centres can account for the conductance.
usage: python3 scripts/run_closure_drude.py -> results/closure_drude.json"""
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "..", "results")


def load(n):
    return json.load(open(os.path.join(R, n)))


cl, gi, nz = load("closure.json"), load("graded_interface.json")["quantum_limit_bound"], load("neutral_2d.json")
th, bud = load("flat_line_test.json")["theory"], load("budget.json")
use = ["theory, t integral", "theory, t = f", "theory, spin flips r=0.04 alpha=0.15", "theory, collisions x4", "theory, collisions x8"]
r3 = lambda v: float("%.3g" % v)  # noqa: E731
out = {}
for key, n in (("Zheng D AlN below", "D"), ("Zheng D", "D"), ("Zheng E / Ng", "E"), ("Patelli 860C", "P3")):
    gd = [th[u]["g_D"][n] for u in use]
    c = cl[key]
    x, p = c["largest_cap_factor_from_SIMS_step"], bud[key]["p"]
    nc = nz[key]["neutral_Mg_sheet_cm2_within_gas"]["cap side 0-3 nm"]
    tail = [1 / (1 / gi[key]["w=1.0 nm, U=%.1f" % U if "w=1.0 nm, U=%.1f" % U in gi[key] else "w=1 nm, U=%.1f" % U]
                 + (x - 1) * 2 * nc / (np.pi * p)) for U in (0.6, 0.8)]
    b = {"A as read": [c["g_limit"]], "B largest cap Mg": [c["g_limit_with_cap_factor"]],
         "C B and 1.3 x Mg": [c["g_limit_all_allowances"]], "D B and 1 nm Al tail": sorted(tail)}
    out[key] = {"g_measured": c["g_meas"], "g_Drude_range": [min(gd), max(gd)], "g_Drude_standard": gd[0],
                "bounds": {k: [r3(v) for v in w] for k, w in b.items()},
                "bound_over_Drude": {k: [r3(min(w) / max(gd)), r3(max(w) / min(gd))] for k, w in b.items()},
                "bound_over_Drude_standard": {k: [r3(min(w) / gd[0]), r3(max(w) / gd[0])] for k, w in b.items()}}
    print(key, json.dumps(out[key]))
json.dump(out, open(os.path.join(R, "closure_drude.json"), "w"), indent=1)
