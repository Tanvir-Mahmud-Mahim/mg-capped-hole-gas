"""Strength of one neutral Mg as a scatterer, against its height z0 in sample E: the exact 2D
transport cross section of a heavy hole at the Fermi level, singlet and triplet and their 1/4 : 3/4
average, divided by the largest value an isotropic (m = 0) scatterer can have, 4/k (the 2D unitary
limit), with the Born value for comparison. For Fig. 3(b).
usage: python3 scripts/run_neutral_sigma_E.py -> results/neutral_sigma_E.json"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
sys.path.insert(0, HERE)
from gas_profiles import profile, SAMP  # noqa: E402
from run_neutral_2d import MOD, v2d, A_STAR, M_H  # noqa: E402
from holegas import transport as T  # noqa: E402
from holegas.prb import scatter2d as S2  # noqa: E402
from holegas.prb.constants import HBAR, M0  # noqa: E402

SH = json.load(open(os.path.join(HERE, "..", "results", "sixband_shares.json")))["Zheng E / Ng"]
pr = profile("Zheng E / Ng")
z, w, n0 = pr["z"], pr["w"], pr["n0"]
p = SAMP["Zheng E / Ng"]["p2DHG"]
k = S2.fermi_wavevector((1 - SH["light_share"]) * p)
mk = SH["m_heavy"] * M0
z0s = np.round(np.arange(-4.0, 6.01, 0.25), 3)


def g5(a):
    return [float("%.5g" % v) for v in a]


out = {"z0_nm": z0s.tolist(), "k_per_nm": k * 1e-9, "profile_z_nm": g5(z[(z > -5) & (z < 7)]),
       "psi2_per_nm": g5(w[(z > -5) & (z < 7)]), "neutral_Mg_per_nm3": g5(n0[(z > -5) & (z < 7)])}
for alab, a in A_STAR.items():
    ha = HBAR ** 2 / (M_H * M0 * (a * 1e-9) ** 2)
    res = {"singlet": [], "triplet": [], "average": [], "born_average": []}
    for z0 in z0s:
        tot, totb = 0.0, 0.0
        for spin, wt in (("singlet", 0.25), ("triplet", 0.75)):
            U, Rw = MOD[spin]["U_Ha"], MOD[spin]["R_a"] * a
            rho = np.linspace(1e-4, Rw * 1.0001, 400)
            V = -v2d(rho, z, w, z0, U, Rw) * ha
            s = T.sigma_tr(k, T.phase_shifts(k, mk, rho * 1e-9, V, m_max=5)) * k / 4
            sb = T.sigma_tr(k, T.phase_shifts(k, mk, rho * 1e-9, V, m_max=5, born=True)) * k / 4
            res[spin].append(float("%.5g" % s))
            tot += wt * s
            totb += wt * sb
        res["average"].append(float("%.5g" % tot))
        res["born_average"].append(float("%.5g" % totb))
    out[alab] = res
    print(alab, "max average %.2f at z0 = %.2f nm; Born max %.2f" % (max(res["average"]), z0s[int(np.argmax(res["average"]))],
                                                                 max(res["born_average"])), flush=True)
json.dump(out, open(os.path.join(HERE, "..", "results", "neutral_sigma_E.json"), "w"), separators=(",", ":"))
