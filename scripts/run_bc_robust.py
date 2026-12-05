"""Do the two insulating gases (B, C; g < 1, up to and above T_F) need a theory of the interaction correction?

No controlled theory of the interaction correction exists for g < 1, and the form of Zala, Narozhny and
Aleiner is not defined above T_F (its logarithm ln(E_F/kT) changes sign there). B (E_F = 4.4 meV,
T_F = 51 K) and C (6.4 meV, 74 K) are measured at 20 to 70 K. So we ask whether they need it at all.
Each gas is fitted on 20 to 70 K with its own Drude g and edge (k l)_c (scan over (k l)_c, Drude g
optimized at each) with (1) the edge alone (holes with k l = g_D E/E_F below (k l)_c carry no current; no
interference, no interaction), (2) the edge and interference (dephasing by collisions), and, for
comparison, the old fit with interference and the high-temperature interaction form
(microscopic_ext.json). If (1) describes them within the reading error, their reading, holes below
k l ~ 1 localized, does not rest on an interaction theory. For the edge-alone fits the Hall density at
20 K over that at 70 K is also given (holes below the edge carry no Hall voltage).
usage: python3 scripts/run_bc_robust.py -> results/bc_robust.json (a few minutes)"""
import json
import os
import sys
import warnings

import numpy as np
from scipy.optimize import minimize_scalar

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_full_interaction as fi  # noqa: E402
import run_microscopic as rm  # noqa: E402
import run_scaling_theory as st  # noqa: E402

R = os.path.join(HERE, "..", "results")


def scan(n, cur, wl):
    best = (9.0, None, None)
    for kc in np.linspace(0.3, 2.4, 43):
        def f(lg):
            m = fi.model_R(n, cur[:, 0], np.exp(lg), -0.3, 0.52, klc=kc, mode="none", wl=wl)
            return np.sqrt(np.mean(np.log(m / cur[:, 1]) ** 2))
        r = minimize_scalar(f, bounds=(np.log(0.2), np.log(6.0)), method="bounded", options={"xatol": 1e-3})
        if r.fun < best[0]:
            best = (float(r.fun), float(kc), float(np.exp(r.x)))
    return {"rms_lnR": fi.r3(best[0]), "klc": fi.r3(best[1]), "g_D": fi.r3(best[2])}


def main():
    std = st.curves()
    out = {}
    for n in ("B", "C"):
        ef = rm.EF[n]
        T = std[n][:, 0]
        out[n] = {"E_F_meV": fi.r3(ef), "T_F_K": fi.r3(ef / rm.KB), "T_range_K": [float(T[0]), float(T[-1])],
                  "share_of_points_above_T_F": fi.r3(float(np.mean(rm.KB * T > ef))),
                  "edge_alone": scan(n, std[n], False), "edge_and_interference": scan(n, std[n], True)}
        # Hall density with the edge alone (holes below the edge carry no Hall voltage): 20 K over 70 K
        e = out[n]["edge_alone"]
        h20 = fi.p_hall(n, 20.0, e["g_D"], e["klc"], -1e-6)[1]
        h70 = fi.p_hall(n, 70.0, e["g_D"], e["klc"], -1e-6)[1]
        out[n]["edge_alone"]["pH_20K_over_70K"] = fi.r3(h20 / h70)
        print(n, out[n], flush=True)
    old = json.load(open(os.path.join(R, "microscopic_ext.json")))["B_C_own_F"]
    out["old_fit_interference_and_high_T_interaction_form"] = {k: old[k] for k in ("F", "klc", "rms_lnR")}
    json.dump(out, open(os.path.join(R, "bc_robust.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
