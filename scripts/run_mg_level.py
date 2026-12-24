"""How much does the hole density change if the depth of the Mg level in the cap depends on the doping?

The model takes 0.17 eV everywhere in GaN. Fregolent et al., IEEE Trans. Electron Devices 73, 5167 (2026), after Brochen et al., give E = 0.25 eV - 3.53e-8 eV cm N^(1/3). Version (4) of the density
(Mg from SIMS, barrier level lowered by the local field, 150 K, constants of Bernardini et al.) with the one and with the other.
usage: python3 scripts/run_mg_level.py -> results/mg_level.json (about 3 min)"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
from holegas import build as B  # noqa: E402

S = json.load(open(os.path.join(HERE, "..", "data", "samples.json")))


def density(name, by_doping, below=False):
    s = S[name]
    kw = dict(x_bar=s["x"], t_bar=s["t_bar"], t_p=s["t_p"], Na_p=s["Na_p"], T=150.0, phi_B=2.2, t_buf=250.0, consts="BFV", Na_bar=s["nMg_bar"] / (s["t_bar"] * 1e-7), t_pint=10.0, Na_pint=s["N_Mg_interface"])
    if s.get("x_il"):
        kw.update(x_interlayer=s["x_il"], t_interlayer=s["t_il"], interlayer_below=below)
    st = B.stack(**kw)
    cap = st.z > st.z_top
    if by_doping:
        N = st.Na[cap] * (1e-6 if st.Na.max() > 1e22 else 1.0)         # cm^-3
        st.Ea[cap] = 0.25 - 3.53e-8 * np.maximum(N, 1e14) ** (1 / 3)
    lev = [round(float(v), 3) for v in (st.Ea[cap].min(), st.Ea[cap].max())]
    return B.sheets(st, st.solve(tol=1e-5, max_outer=400, hook=B.field_lowered_levels(st, alpha=0.3, floor=0.02)))["p2DHG"], lev


if __name__ == "__main__":
    out = {}
    for lab, name, below in (("B", "Zheng B", False), ("C", "Zheng C", False), ("D, AlN below", "Zheng D", True), ("E", "Zheng E / Ng", False)):
        a, (b, lev) = density(name, False, below)[0], density(name, True, below)
        out[lab] = {"p, level 0.17 eV": float("%.4g" % a), "p, level by doping": float("%.4g" % b), "change %": round(100 * (b / a - 1), 1), "level in the cap (eV)": lev, "measured": S[name]["p2DHG"]}
        print(lab, out[lab], flush=True)
    json.dump(out, open(os.path.join(HERE, "..", "results", "mg_level.json"), "w"), indent=1)
