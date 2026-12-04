"""Does field-assisted ionization of the Mg in the barrier close the density shortfall?
The barrier field (1-3 MV/cm) lowers the Mg level by the Poole-Frenkel amount
sqrt(e F / (pi eps0 eps_r)), 0.25 eV at 1 MV/cm, comparable to the level itself
(0.21-0.26 eV in Al0.18-0.25Ga N). As a bound we set the barrier Mg depth to 0.02 eV
(nearly full ionization) and compare with the zero-field depth. Zhang samples B-E at 150 K,
measured barrier Mg (SIMS), BFV and HSE constants.
usage: python3 scripts/run_density_fieldion.py -> results/density_fieldion.json"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
from holegas import build as B  # noqa: E402

S = json.load(open(os.path.join(HERE, "..", "data", "samples.json")))
OUT = os.path.join(HERE, "..", "results", "density_fieldion.json")
out = json.load(open(OUT)) if os.path.exists(OUT) else {}
for name in ("Zheng B", "Zheng C", "Zheng D", "Zheng E / Ng"):
    s = S[name]
    for consts in ("BFV", "HSE"):
        key = "%s_%s" % (name, consts)
        if key in out:
            continue
        kw = dict(x_bar=s["x"], t_bar=s["t_bar"], t_p=s["t_p"], Na_p=s["Na_p"], T=150.0, phi_B=2.2,
                  t_buf=250.0, consts=consts, Na_bar=s["nMg_bar"] / (s["t_bar"] * 1e-7), Ea_bar=0.02)
        if s.get("x_il"):
            kw.update(x_interlayer=s["x_il"], t_interlayer=s["t_il"])
        st = B.stack(**kw)
        r = st.solve(tol=1e-5, max_outer=150)
        d = B.sheets(st, r)
        out[key] = {"converged": r["converged"], **d, "p_meas": s["p2DHG"]}
        json.dump(out, open(OUT, "w"), indent=1)
        print(key, r["converged"], "p2DHG=%.2e NaBar_ion=%.2e meas=%.2e" % (d["p2DHG"], d["NaBar_ion"], s["p2DHG"]), flush=True)
