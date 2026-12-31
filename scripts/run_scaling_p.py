"""How each short-range scatterer makes the mobility depend on the hole density, for the stack of
the annealed wafer of Patelli et al. (100 nm p-GaN, Mg 2e19, 1.25e19 near the barrier / 18 nm Al0.2Ga0.8N / GaN). The density
is set from 6 to 9.5e12 cm^-2 through the barrier Mg (as Mg activation does in the anneals); for
each, the self-consistent profile (gas_profiles.py) gives the heavy-hole rate from neutral cap Mg
(exact 2D partial waves, run_neutral_2d.py) and from alloy disorder (U = 0.7 eV). mu ~ p^k is fitted.
Interface roughness (k = -2.2) is in results/anneal_scaling.json.
usage: python3 scripts/run_scaling_p.py -> results/scaling_p.json"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
sys.path.insert(0, HERE)
from gas_profiles import profile  # noqa: E402
from run_neutral_2d import sigma_centre, A_STAR, M_H  # noqa: E402
from holegas.prb import scatter2d as S2  # noqa: E402
from holegas.prb.constants import HBAR, M0, Q  # noqa: E402

out = {"p": [], "neutral": {k: [] for k in A_STAR}, "alloy_U0.7": []}
for pt in (6.0e12, 7.0e12, 8.0e12, 9.5e12):
    pr = profile("Patelli 860C", p_target=pt)
    z, w, n0, dz = pr["z"], pr["w"], pr["n0"], pr["dz"]
    p = pr["p_model"]
    ph = 0.91 * p                                     # heavy holes (six-band share of P3)
    k = S2.fermi_wavevector(ph)
    mk = 1.85 * M0
    sel = (n0 > 1e-6) & (z > -6) & (z < 8)            # both sides (see run_neutral_2d.py)
    zs, ns = z[sel][::2], n0[sel][::2]
    out["p"].append(p)
    for lab, a in A_STAR.items():
        ha = HBAR ** 2 / (M_H * M0 * (a * 1e-9) ** 2)
        sig = np.array([sigma_centre(k, mk, z, w, z0, a, ha) for z0 in zs])
        out["neutral"][lab].append(float(HBAR * k / mk * np.sum(ns * 1e27 * 2 * dz * 1e-9 * sig)))
    am = pr["alloy_mask"]
    i4 = float((w[am] ** 2).sum() * dz * 1e9)
    x = 0.2
    om = np.sqrt(3) * 0.3189e-9 ** 2 * ((1 - x) * 0.5185e-9 + x * 0.4982e-9) / 4
    out["alloy_U0.7"].append(mk * om * (0.7 * Q) ** 2 * x * (1 - x) * i4 / HBAR ** 3)
    print("p=%.2e  neutral rates %s  alloy %.2e  share in AlGaN %.3f" % (
        p, ["%.2e" % out["neutral"][l][-1] for l in A_STAR], out["alloy_U0.7"][-1], w[am].sum() * dz), flush=True)
lp = np.log(out["p"])
out["k"] = {("neutral " + l): float(-np.polyfit(lp, np.log(out["neutral"][l]), 1)[0]) for l in A_STAR}
out["k"]["alloy"] = float(-np.polyfit(lp, np.log(out["alloy_U0.7"]), 1)[0])
print("mobility exponents k (mu ~ p^k):", out["k"])
json.dump(out, open(os.path.join(HERE, "..", "results", "scaling_p.json"), "w"), indent=1)
