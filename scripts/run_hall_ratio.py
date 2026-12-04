"""Single-field Hall density of a two-band hole gas as a function of the light/heavy mobility
ratio r, for the six-band light-hole shares of the Mg-capped samples:
    p_Hall/p = (1 - f + f r)^2 / (1 - f + f r^2).
Limits shown: r about 0.25 if neutral impurities dominate (mobility proportional to mass,
results/budget.json band mobilities), r = 4.75 measured in GaN/AlN (1900/400 cm^2/Vs at 3 K,
Chang et al. 2026). Also mu*B at 9 T for the light band in the second case.
usage: python3 scripts/run_hall_ratio.py -> results/hall_ratio.json"""
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SH = json.load(open(os.path.join(HERE, "..", "results", "sixband_shares.json")))
r = np.logspace(-1, 1, 81)
out = {"r": r.tolist(), "curves": {}}
for name in ("Zheng D", "Zheng E / Ng", "Patelli 860C", "Shao A"):
    f = SH[name]["light_share"]
    ph = (1 - f + f * r) ** 2 / (1 - f + f * r ** 2)
    out["curves"][name] = {"f": f, "pHall_over_p": ph.tolist(),
                           "at_r0.25": float((1 - f + f * 0.25) ** 2 / (1 - f + f * 0.0625)),
                           "at_r4.75": float((1 - f + f * 4.75) ** 2 / (1 - f + f * 4.75 ** 2))}
    print("%-13s f=%.3f  p_Hall/p = %.3f (r=0.25) ... %.3f (r=4.75), minimum %.3f"
          % (name, f, out["curves"][name]["at_r0.25"], out["curves"][name]["at_r4.75"], ph.min()))
json.dump(out, open(os.path.join(HERE, "..", "results", "hall_ratio.json"), "w"), indent=1)
