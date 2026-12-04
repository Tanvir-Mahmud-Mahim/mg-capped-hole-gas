"""Band profile of the Ng/Zhang sample E (85 nm p-GaN with Mg 3e19, its last 10 nm at the
1.2e19 read from SIMS / 12 nm Al0.25Ga0.75N with 1.3e13 cm^-2 Mg, field-ionized / GaN) at
150 K, BFV constants, for Fig. 1(b). Saves the valence-band edge, the hole density and the
ionized fraction of Mg along z.
usage: python3 scripts/run_band_profile.py -> results/band_profile_E.json"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
from holegas import build as B  # noqa: E402

s = B.stack(x_bar=0.25, t_bar=12.0, t_p=85.0, Na_p=3e19, Na_bar=1.3e13 / 12e-7, T=150.0, phi_B=2.2,
            t_buf=250.0, consts="BFV", t_pint=10.0, Na_pint=1.2e19, Ea_bar=0.02)
r = s.solve(tol=1e-5, max_outer=250)
d = B.sheets(s, r)
z = r["z"] - s.z_top                     # 0 at the p-GaN / barrier interface, p-GaN at z > 0
keep = (z > -40) & (z < 30)
out = {"z_nm": z[keep].tolist(), "Ev_eV": r["Ev"][keep].tolist(), "Ec_eV": r["Ec"][keep].tolist(),
       "p_cm3": (r["p_quantum"][keep] * 1e-6).tolist(), "Na_ion_cm3": (r["Na_ionized"][keep] * 1e-6).tolist(),
       "Na_cm3": (s.Na[keep] * 1e-6).tolist(), "converged": r["converged"], "sheets": d, "t_bar": 12.0}
json.dump(out, open(os.path.join(HERE, "..", "results", "band_profile_E.json"), "w"))
print(r["converged"], d)
