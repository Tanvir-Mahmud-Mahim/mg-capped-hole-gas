"""Predicted low-temperature conductance g = sigma/(e^2/h) of Mg-capped and undoped
hole gases, against the measured values (data/low_T_sheet_conductance.md).

Scatterers (all at T -> 0; phonons are not included, so the comparison is made at the
lowest measured temperature):
  1. ionized Mg in the barrier, Z = -1, sheet n_Br spread uniformly over the top t_Mg of
     the barrier (exact partial waves, two-band RPA screening);
  2. compensation inside the gas when the gas lies in Mg-doped GaN: ionized acceptors
     (Z = -1) and compensating donors (Z = +1), each N_D, in a gas of width w;
  3. neutral Mg inside the gas when the gas lies in Mg-doped GaN (Erginsoy estimate).
Two bands: heavy (1.9 m0, 90 %) and light (0.45 m0, 10 %) holes, the shares of the
six-band solutions at 0.6-1.2e13 cm^-2 (scripts/alloy_est.py, scripts/prelim_lh.py).

usage: python3 scripts/run_g_samples.py  -> results/g_samples.json
"""

import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
from holegas import transport as T  # noqa: E402

W_GAS_NM = 2.0          # width of the hole gas for centres inside it (Ng et al.: within 2 nm)
D_GRID = np.array([0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0])

SAMPLES = {
    # name: p (cm^-2), Mg in barrier n_Br (cm^-2), t_Mg (nm), Mg at the gas N_cap (cm^-3; 0 if a
    # spacer keeps the gas in undoped GaN), compensation fraction, measured g, source note
    "Zheng B": dict(p=2.9e12, nBr=3.7e12, tMg=12.5, Ncap=3.0e19, g_meas=0.59),
    "Zheng C": dict(p=4.7e12, nBr=5.4e12, tMg=15.0, Ncap=3.5e19, g_meas=0.36),
    "Zheng D": dict(p=9.6e12, nBr=1.1e13, tMg=9.0, Ncap=5.0e19, g_meas=1.04),
    "Zheng E / Ng": dict(p=1.2e13, nBr=1.3e13, tMg=9.0, Ncap=3.0e19, g_meas=1.64),
    "Patelli 860C": dict(p=0.8e13, nBr=0.8e13, tMg=9.0, Ncap=2.0e19, g_meas=1.75),
    "Chaudhuri A (undoped GaN/AlN)": dict(p=5.0e13, nBr=0.0, tMg=0.0, Ncap=0.0, g_meas=26.0),
}


def scatterer_list(s, comp):
    cen = []
    if s["nBr"] > 0:
        dz = D_GRID[D_GRID <= s["tMg"]]
        w = np.gradient(dz) if len(dz) > 1 else np.array([s["tMg"]])
        w = w / w.sum() * s["nBr"]
        cen += [(-1, float(n), float(d)) for n, d in zip(w, dz)]
    if s["Ncap"] > 0:
        nd2 = comp * s["Ncap"] * W_GAS_NM * 1e-7
        cen += [(-1, nd2, 0.0), (+1, nd2, 0.0)]
    return cen


GASES = {}


def run(comp=0.06, neutral_scale=1.0):
    out = {}
    for name, s in SAMPLES.items():
        lh = 0.1
        if name not in GASES:
            GASES[name] = T.Gas([((1 - lh) * s["p"], 1.9), (lh * s["p"], 0.45)])
        gas = GASES[name]
        extra = None
        if s["Ncap"] > 0:
            n0 = (1 - comp) * s["Ncap"]
            extra = [neutral_scale * T.erginsoy_inv_tau(n0, 1.9),
                     neutral_scale * T.erginsoy_inv_tau(n0, 0.45)]
        cen = scatterer_list(s, comp)
        r = T.conductance(gas, cen, extra_inv_tau=extra) if (cen or extra) else {"g": np.inf}
        out[name] = {"g_pred": r["g"], "g_meas": s["g_meas"],
                     "mu_HH": r["bands"][0]["mu_cm2Vs"] if cen or extra else None,
                     "mu_LH": r["bands"][1]["mu_cm2Vs"] if cen or extra else None}
        print("%-32s g_pred=%7.2f  g_meas=%5.2f" % (name, r["g"], s["g_meas"]), flush=True)
    return out


if __name__ == "__main__":
    res = {}
    for comp in (0.03, 0.06, 0.10):
        for ns in (1.0, 2.0):
            print("compensation %.2f, neutral cross section x%.0f" % (comp, ns))
            res["comp%.2f_ns%.0f" % (comp, ns)] = run(comp, ns)
    json.dump(res, open(os.path.join(HERE, "..", "results", "g_samples.json"), "w"), indent=1)
