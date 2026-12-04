"""Barrier Mg level lowered by the local field (Poole-Frenkel, dE = sqrt(e F / (pi eps0 eps_r))),
solved self-consistently: before each outer iteration of the Schroedinger-Poisson loop the field
in the barrier is taken from the electrostatic potential and the Mg depth at each grid point is
moved part of the way (damping alpha) toward max(E_A0 - dE, 0.02 eV) (build.field_lowered_levels). Converged when both the
potential and the depths change by less than tol. Cap Mg from SIMS in the last 10 nm.
usage: python3 scripts/run_density_pf_sc.py [sample ...] -> results/density_pf_sc.json"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
from holegas import build as B  # noqa: E402

S = json.load(open(os.path.join(HERE, "..", "data", "samples.json")))
OUT = os.path.join(HERE, "..", "results", "density_pf_sc.json")
T, ALPHA, FLOOR = 150.0, 0.3, 0.02
NAMES = sys.argv[1:] or ["Zheng B", "Zheng C", "Zheng D", "Zheng D AlN below", "Zheng E / Ng"]

out = json.load(open(OUT)) if os.path.exists(OUT) else {}
for name in NAMES:
    s = S[name.replace(" AlN below", "")]
    for consts in ("BFV", "HSE"):
        kw = dict(x_bar=s["x"], t_bar=s["t_bar"], t_p=s["t_p"], Na_p=s["Na_p"], T=T, phi_B=2.2,
                  t_buf=250.0, consts=consts, Na_bar=s["nMg_bar"] / (s["t_bar"] * 1e-7),
                  t_pint=10.0, Na_pint=s["N_Mg_interface"])
        if s.get("x_il"):
            kw.update(x_interlayer=s["x_il"], t_interlayer=s["t_il"], interlayer_below=name.endswith("below"))
        st = B.stack(**kw)
        hook = B.field_lowered_levels(st, alpha=ALPHA, floor=FLOOR)
        bar = hook.mask
        hist = st.pf_history

        t0 = time.time()
        r = st.solve(tol=1e-5, max_outer=400, hook=hook)
        d = B.sheets(st, r)
        phi_F = np.abs(np.gradient(st.Ev0 - r["Ev"], st.z * 1e-9))[bar] / 1e8   # MV/cm from potential
        key = "%s_%s" % (name, consts)
        out[key] = {"p_sc": d["p2DHG"], "p_meas": s["p2DHG"], "ratio": d["p2DHG"] / s["p2DHG"],
                    "barrier_Mg_ionized": d["NaBar_ion"], "n2DEG": d["n2DEG"],
                    "level_eV_min_max": [float(st.Ea[bar].min()), float(st.Ea[bar].max())],
                    "field_MV_cm_min_mean_max": [float(phi_F.min()), float(phi_F.mean()), float(phi_F.max())],
                    "outer_iterations": len(hist) + 1, "last_level_change_eV": hist[-1] if hist else None,
                    "seconds": time.time() - t0}
        print("%-26s p=%.3e meas=%.2e ratio %.3f  levels %.3f-%.3f eV  F %.2f/%.2f/%.2f MV/cm  it %d  last dEa %.1e  %.0f s"
              % (key, d["p2DHG"], s["p2DHG"], d["p2DHG"] / s["p2DHG"], *out[key]["level_eV_min_max"],
                 *out[key]["field_MV_cm_min_mean_max"], len(hist) + 1, hist[-1] if hist else 0, time.time() - t0),
              flush=True)
        json.dump(out, open(OUT, "w"), indent=1)
