"""Can the Mg alone reach the measured conductance of D and E at the edge of every uncertainty?

Three uncertainties, each taken at its edge:
  (a) quantum corrections. Near g = 1 to 2 interference and interaction corrections to the Drude
      conductance are of order (1/pi) ln(L_phi / l) in units of e^2/h (Lee and Ramakrishnan, Rev. Mod.
      Phys. 57, 287 (1985)); for L_phi / l = 5 to 20 this is 0.51 to 0.95. If negative, as the
      upturn of D suggests, the Drude g to compare with is g_meas + 0.51 to 0.95.
  (b) SIMS at the interface. Depth smearing of a few nm makes a SIMS reading at a step about half of
      the value just above it, so the cap Mg in the last nanometres may be up to twice the reading.
  (c) strength. Every neutral Mg in the gas scattering at the 2D quantum limit (4 hbar / m each),
      instead of 0.55 to 0.76 of it in the hydrogen-analogy model.
With all three: the quantum-limit g of run_budget.py (every neutral Mg in the gas at 4 hbar/m, a heavy
band holding all holes, alloy disorder with U = 0.6 eV and the charged centres), with the cap-side
neutral Mg multiplied by x = 1 or 2: 1/g(x) = 1/g(1) + (x - 1) 2 n_cap / (pi p).
usage: python3 scripts/run_closure.py  (needs results of run_budget.py, run_neutral_2d.py)
-> results/closure.json"""
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "..", "results")
BUD = json.load(open(os.path.join(R, "budget.json")))
NEU = json.load(open(os.path.join(R, "neutral_2d.json")))
QC = (1 / np.pi * np.log(5.0), 1 / np.pi * np.log(20.0))


def r3(x):
    return float("%.3g" % x)


out = {"quantum_correction_range": [r3(q) for q in QC]}
for key in ("Zheng B", "Zheng C", "Zheng D", "Zheng D AlN below", "Zheng E / Ng", "Patelli 860C"):
    b = BUD[key]
    p, gm = b["p"], b["g_meas"]
    n_cap = NEU[key]["neutral_Mg_sheet_cm2_within_gas"]["cap side 0-3 nm"]
    row = {"g_meas": r3(gm), "drude_target": [r3(gm + q) for q in QC]}
    for x in (1, 2):
        row["g_limit_cap_Mg_x%d" % x] = r3(1 / (1 / b["g_quantum_limit"] + (x - 1) * 2 * n_cap / (np.pi * p)))
    row["closes_with_all_three"] = bool(row["g_limit_cap_Mg_x2"] <= row["drude_target"][1])
    out[key] = row
    print(key, row)
json.dump(out, open(os.path.join(R, "closure.json"), "w"), indent=1)
