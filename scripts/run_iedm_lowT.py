"""Prediction for the MIT/BUET stack of Chowdhury et al., IEDM 2020 (20 nm p++GaN 1e20 / 50 nm
p-GaN 1e19 / 20 nm undoped GaN / 20 nm Al0.2Ga0.8N / GaN), assuming no Mg reached the barrier:
2DHG and 2DEG densities from 300 K down to 77 K, BFV and HSE constants.
usage: python3 scripts/run_iedm_lowT.py -> results/iedm_lowT.json"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
from holegas import build as B  # noqa: E402

out = {}
for consts in ("BFV", "HSE"):
    for T in (300.0, 150.0, 77.0):
        s = B.stack(x_bar=0.20, t_bar=20.0, t_p=50.0, Na_p=1e19, t_uid=20.0, t_pp=20.0, Na_pp=1e20,
                    T=T, phi_B=2.2, t_buf=250.0, consts=consts)
        r = s.solve(tol=1e-5, max_outer=120)
        d = B.sheets(s, r)
        out["%s_%dK" % (consts, T)] = {"converged": r["converged"], "last_change_eV": r["last_change"], **d}
        print(consts, T, r["converged"], "%.1e" % r["last_change"], "p2DHG=%.2e n2DEG=%.2e p_bulk=%.2e"
              % (d["p2DHG"], d["n2DEG"], d["p_bulk"]), flush=True)
        json.dump(out, open(os.path.join(HERE, "..", "results", "iedm_lowT.json"), "w"), indent=1)
