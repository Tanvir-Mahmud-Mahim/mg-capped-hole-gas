"""Hole density with the cap Mg measured by SIMS near the interface (lower than nominal over the
last 10 nm) and the barrier Mg either at its zero-field depth or field-ionized (depth 0.02 eV).
Compensating donors are 7 % of the local Mg. Zhang samples B-E at 150 K.
usage: python3 scripts/run_density_sims.py -> results/density_sims.json"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
from holegas import build as B  # noqa: E402

S = json.load(open(os.path.join(HERE, "..", "data", "samples.json")))
OUT = os.path.join(HERE, "..", "results", "density_sims.json")
out = json.load(open(OUT)) if os.path.exists(OUT) else {}
for name in ("Zheng E / Ng", "Zheng B", "Zheng C", "Zheng D", "Zheng D AlN below"):
    s = S[name.replace(" AlN below", "")]
    for fi in (False, True):
        for consts in ("BFV", "HSE"):
            key = "%s_%s_%s" % (name, consts, "fieldion" if fi else "zerofield")
            if key in out:
                continue
            kw = dict(x_bar=s["x"], t_bar=s["t_bar"], t_p=s["t_p"], Na_p=s["Na_p"], T=150.0, phi_B=2.2,
                      t_buf=250.0, consts=consts, Na_bar=s["nMg_bar"] / (s["t_bar"] * 1e-7),
                      t_pint=10.0, Na_pint=s["N_Mg_interface"])
            if fi:
                kw["Ea_bar"] = 0.02
            if s.get("x_il"):
                kw.update(x_interlayer=s["x_il"], t_interlayer=s["t_il"], interlayer_below=name.endswith("below"))
            st = B.stack(**kw)
            r = st.solve(tol=1e-5, max_outer=150)
            d = B.sheets(st, r)
            out[key] = {"converged": r["converged"], **d, "p_meas": s["p2DHG"]}
            json.dump(out, open(OUT, "w"), indent=1)
            print(key, r["converged"], "p2DHG=%.2e (meas %.2e, ratio %.2f) NaBar_ion=%.2e"
                  % (d["p2DHG"], s["p2DHG"], d["p2DHG"] / s["p2DHG"], d["NaBar_ion"]), flush=True)
