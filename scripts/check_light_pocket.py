"""Are the light holes a separate channel? Their Fermi energy pi hbar^2 p_L / m_L (six-band shares,
results/overlap_sixband.json) against the level broadening hbar/tau = hbar e / (mu m_H) implied by
the measured Hall mobility (E: 34 cm^2/Vs below 100 K, Ng et al.; D: from R_sh and p; P3: 55.6
cm^2/Vs at 24 K, Patelli et al.). Also the single-field Hall ratio for the computed light/heavy
mobility ratio of short-range scattering with band mixing, and the largest ratio that charge balance
allows. usage: python3 scripts/check_light_pocket.py -> results/light_pocket.json"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
from holegas.prb.constants import HBAR, M0, PI, Q  # noqa: E402

R = os.path.join(HERE, "..", "results")
OV = json.load(open(os.path.join(R, "overlap_sixband.json")))
S = json.load(open(os.path.join(HERE, "..", "data", "samples.json")))
MU = {"Zheng E / Ng": 34.0, "Zheng D": 1.0 / (S["Zheng D"]["R_low"] * S["Zheng D"]["p2DHG"] * 1e4 * Q) * 1e4,
      "Patelli 860C": S["Patelli_SI_hall"]["24K"]["860C"][0]}


def hall_ratio(f, r):
    return (1 - f + f * r) ** 2 / (1 - f + f * r * r)


out = {}
for name, ov in OV.items():
    if "n_light" not in ov:
        continue
    ef_l = PI * HBAR ** 2 * ov["n_light"] * 1e4 / (ov["m_light"] * M0) / Q * 1e3          # meV
    broad = HBAR * Q / (MU[name] * 1e-4 * ov["m_heavy"] * M0) / Q * 1e3                   # meV
    f = ov["n_light"] / (ov["n_light"] + ov["n_heavy"])
    r = ov["mu_light_over_heavy_short_range_with_interband"]
    rr = np.linspace(1, 20, 19001)
    r_max = float(rr[np.argmax(hall_ratio(f, rr) < 0.71)])
    out[name] = {"light_Fermi_energy_meV": ef_l, "broadening_meV": broad, "mu_cm2Vs": MU[name],
                 "light_share": f, "hall_ratio_short_range_mixed": hall_ratio(f, r),
                 "r_max_for_hall_ratio_0.71": r_max}
    print("%-14s E_F(light) %.1f meV  hbar/tau %.1f meV  share %.3f  Hall/true at r=%.2f: %.2f  (r <= %.1f for >= 0.71)"
          % (name, ef_l, broad, f, r, hall_ratio(f, r), r_max))
json.dump(out, open(os.path.join(R, "light_pocket.json"), "w"), indent=1)
