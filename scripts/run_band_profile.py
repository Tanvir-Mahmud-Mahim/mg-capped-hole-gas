"""Band profile of the Ng/Zhang sample E (85 nm p-GaN with Mg 3e19, its last 10 nm at the
1.2e19 read from SIMS / 12 nm Al0.25Ga0.75N with 1.3e13 cm^-2 Mg, its level lowered by the
local field, self-consistently / GaN) at 150 K, BFV constants, for Fig. 1. Saves the band
edges, the hole density and the ionized Mg along z, and prints where the holes sit.
usage: python3 scripts/run_band_profile.py -> results/band_profile_E.json"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
from holegas import build as B  # noqa: E402

s = B.stack(x_bar=0.25, t_bar=12.0, t_p=85.0, Na_p=3e19, Na_bar=1.3e13 / 12e-7, T=150.0, phi_B=2.2,
            t_buf=250.0, consts="BFV", t_pint=10.0, Na_pint=1.2e19)
r = s.solve(tol=1e-5, max_outer=400, hook=B.field_lowered_levels(s))
d = B.sheets(s, r)
z = r["z"] - s.z_top                     # 0 at the p-GaN / barrier interface, p-GaN at z > 0
keep = (z > -20) & (z < 20)


def g5(a):
    return [float("%.5g" % v) for v in a]           # five significant digits are plenty for the figures


out = {"z_nm": g5(z[keep]), "Ev_eV": g5(r["Ev"][keep]), "Ec_eV": g5(r["Ec"][keep]),
       "p_cm3": g5(r["p_quantum"][keep] * 1e-6), "Na_ion_cm3": g5(r["Na_ionized"][keep] * 1e-6),
       "Na_cm3": g5(s.Na[keep] * 1e-6), "converged": r["converged"], "sheets": d, "t_bar": 12.0}
zz, pz = z[keep], r["p_quantum"][keep]
dz = float(zz[1] - zz[0])
tot = pz.sum()
cap, bar = zz > 0, zz < 0
cen = float((pz[cap] * zz[cap]).sum() / pz[cap].sum())
within = float(pz[(zz > 0) & (zz < 1.3)].sum() / tot)
w_eff = float(1.0 / (((pz / tot / dz) ** 2).sum() * dz))
na, ni = np.array(out["Na_cm3"]), np.array(out["Na_ion_cm3"])
c3 = (zz > 0) & (zz < 3)
stats = {"centroid_cap_side_nm": cen, "share_cap_side_0_to_1.3nm": within, "share_within_1.4nm_both_sides": float(pz[np.abs(zz) < 1.4].sum() / tot), "share_in_barrier": float(pz[bar].sum() / tot),
         "peak_cm3": float(pz.max() * 1e-6), "peak_z_nm": float(zz[np.argmax(pz)]),
         "Ev_minus_EF_max_eV": float(np.max(r["Ev"][keep])), "w_eff_nm": w_eff,
         "cap_ionized_fraction_0_3nm": float(ni[c3].sum() / na[c3].sum()),
         "barrier_Mg_ionized_cm2": d["NaBar_ion"], "barrier_level_eV_min_max":
         [float(np.nanmin(s.Ea[(s.z > s.z_bot) & (s.z < s.z_top)])),
          float(np.nanmax(s.Ea[(s.z > s.z_bot) & (s.z < s.z_top)]))]}
out["stats"] = stats
json.dump(out, open(os.path.join(HERE, "..", "results", "band_profile_E.json"), "w"))
print(r["converged"], d)
print(json.dumps(stats, indent=1))
