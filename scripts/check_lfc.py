"""Robustness check: how much does the ionized-Mg scattering grow if the RPA screening is
weakened by exchange-correlation (the 2D Hubbard local-field factor
G(q) = q / (2 sqrt(q^2 + k_F^2)), eps = 1 + (eps_RPA - 1)(1 - G))? Strongly correlated
gases (r_s about 6-11 here) screen less than RPA; the Hubbard form is a common first estimate.
Ionized Mg in the barrier and the compensation centres only (as in run_g_breakdown.py).
usage: python3 scripts/check_lfc.py -> results/check_lfc.json"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
sys.path.insert(0, HERE)
from holegas import transport as T  # noqa: E402
from holegas.prb import scatter2d as S  # noqa: E402
import run_g_samples as G  # noqa: E402

shares = json.load(open(os.path.join(HERE, "..", "results", "g_breakdown.json")))


class GasLFC(T.Gas):
    def u_of_q(self, q, d_nm):
        v = T.Q ** 2 / (2.0 * self.eps_r * T.EPS0 * q)
        ff = S.form_factor_remote(q, self.b) if d_nm > 0 else S.form_factor_carrier(q, self.b)
        eps = S.dielectric(q, self.bands, self.eps_r, self.b)
        kf = S.fermi_wavevector(self.bands[0]["n_s_cm2"])
        Gq = q / (2.0 * np.sqrt(q * q + kf * kf))
        return v * np.exp(-q * d_nm * 1e-9) * ff / (1.0 + (eps - 1.0) * (1.0 - Gq))


out = {}
for name in ("Zheng B", "Zheng E / Ng"):
    s = G.SAMPLES[name]
    lh = shares[name]["light_share"]
    bands = [((1 - lh) * s["p"], 1.9)] + ([(lh * s["p"], 0.45)] if lh > 1e-3 else [])
    cen = G.scatterer_list(s, 0.06)
    r_rpa = T.conductance(T.Gas(bands), cen)
    r_lfc = T.conductance(GasLFC(bands), cen)
    out[name] = {"g_ionized_RPA": r_rpa["g"], "g_ionized_Hubbard": r_lfc["g"], "g_meas": s["g_meas"]}
    print("%-14s ionized Mg only: g(RPA)=%.1f  g(Hubbard LFC)=%.1f  measured total g=%.2f"
          % (name, r_rpa["g"], r_lfc["g"], s["g_meas"]), flush=True)
json.dump(out, open(os.path.join(HERE, "..", "results", "check_lfc.json"), "w"), indent=1)
