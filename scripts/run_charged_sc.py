"""Charged centres with the self-consistent profiles of gas_profiles.py (barrier Mg level lowered by
the local field): ionized Mg in the barrier, binned by depth below the interface, and the charged
centres of the cap inside the gas (z = 0 to 2 nm: ionized Mg and the compensating donors, which the
model keeps at 7 % of the Mg). Exact partial waves with two-band screening (transport.py), as in
run_g_breakdown.py, which assumed the barrier Mg fully ionized and the cap Mg at its nominal value.
usage: python3 scripts/run_charged_sc.py -> results/charged_sc.json"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
sys.path.insert(0, HERE)
from holegas import transport as T  # noqa: E402
from gas_profiles import profile, SAMP  # noqa: E402

R = os.path.join(HERE, "..", "results")
SH = json.load(open(os.path.join(R, "sixband_shares.json")))
D_GRID = np.array([0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0])
W_GAS = 2.0
out = {}
for name, below in (("Zheng B", False), ("Zheng C", False), ("Zheng D", False), ("Zheng D", True),
                    ("Zheng E / Ng", False), ("Patelli 860C", False)):
    key = name + (" AlN below" if below else "")
    pr = profile(name, below)
    z, dz = pr["z"], pr["dz"]
    p = SAMP[name]["p2DHG"]
    sh = SH[name]
    lh = sh["light_share"]
    bands = [((1 - lh) * p, sh["m_heavy"])] + ([(lh * p, sh["m_light"])] if lh > 1e-3 else [])
    gas = T.Gas(bands)
    bar = pr["barrier"] & (z < 0)
    sheet = pr["na_ion"] * dz * 1e14                       # cm^-2 per grid point
    bins = np.zeros(len(D_GRID))
    for zz, ss in zip(z[bar], sheet[bar]):
        bins[np.argmin(np.abs(D_GRID - (-zz)))] += ss
    cen_bar = [(-1, float(n), float(d)) for n, d in zip(bins, D_GRID) if n > 0]
    cap = (z > 0) & (z < W_GAS)
    n_acc = float(pr["na_ion"][cap].sum() * dz * 1e14)
    n_don = float(pr["nd"][cap].sum() * dz * 1e14)
    cen_cap = [(-1, n_acc, 0.0), (+1, n_don, 0.0)]
    rb = T.conductance(gas, cen_bar)
    rc = T.conductance(gas, cen_cap)
    out[key] = {"barrier_ionized_cm2": float(bins.sum()), "cap_ionized_Mg_cm2": n_acc, "cap_donors_cm2": n_don,
                "g_barrier": rb["g"], "mu_barrier": [b["mu_cm2Vs"] for b in rb["bands"]],
                "g_cap_charged": rc["g"], "mu_cap_charged": [b["mu_cm2Vs"] for b in rc["bands"]]}
    print("%-20s barrier ionized %.2e (g %.1f)   cap: ionized Mg %.1e, donors %.1e (g %.1f)"
          % (key, bins.sum(), rb["g"], n_acc, n_don, rc["g"]), flush=True)
    json.dump(out, open(os.path.join(R, "charged_sc.json"), "w"), indent=1)
