"""Design test: sample E (Ng et al. 2023; 85 nm p-GaN Mg 3e19 / 12 nm Al0.25Ga0.75N with
1.3e13 cm^-2 Mg) with a thin undoped GaN layer (0, 2, 3, 5 nm) inserted between the cap and the
barrier, keeping the barrier Mg. Does the hole density survive, and where do the holes sit?
150 K, BFV. usage: python3 scripts/run_thin_spacer.py -> results/thin_spacer.json"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
from holegas import build as B  # noqa: E402

out = {}
for t in (0.0, 2.0, 3.0, 5.0):
    s = B.stack(x_bar=0.25, t_bar=12.0, t_p=85.0 - t, Na_p=3e19, t_uid=t, Na_bar=1.3e13 / 12e-7, T=150.0,
                phi_B=2.2, t_buf=250.0, consts="BFV")
    r = s.solve(tol=1e-5, max_outer=150)
    d = B.sheets(s, r)
    z = r["z"] - s.z_top
    p = r["p_quantum"]
    w = z > -1.0
    frac_in_uid = float(p[(z > 0) & (z <= t)].sum() / p.sum()) if t > 0 else 0.0
    out["t_uid=%g" % t] = {"converged": r["converged"], **d, "share_of_holes_in_undoped_layer": frac_in_uid,
                           "centroid_nm": float((z[w] * p[w]).sum() / p[w].sum())}
    print("t_uid=%g nm conv=%s p2DHG=%.2e share in undoped layer=%.2f centroid=%.2f nm"
          % (t, r["converged"], d["p2DHG"], frac_in_uid, out["t_uid=%g" % t]["centroid_nm"]), flush=True)
json.dump(out, open(os.path.join(HERE, "..", "results", "thin_spacer.json"), "w"), indent=1)
