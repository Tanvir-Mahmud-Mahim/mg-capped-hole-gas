"""How much the hole density depends on the depth of Mg in the barrier. The density model (version 4 of
the Supplement, run_density_pf_sc.py) puts the barrier Mg at 0.17 + 0.34 x eV (0.255 eV at x = 0.25), lowered
by the local field. Temperature-dependent Hall on MOCVD p-Al0.25Ga0.75N gives an activation energy of about
0.295 eV (A. Lanjani, PhD thesis, University at Albany (2025), Sec. 7.4; read there as x of about 0.3), and Ng
et al. used 0.27 eV. Here the zero-field depth is raised by 0.04 eV (to 0.295 eV at x = 0.25) and lowered by
0.04 eV, with everything else as in run_density_pf_sc.py (BFV constants, 150 K).
usage: python3 scripts/run_density_deeper_mg.py -> results/density_deeper_mg.json  (about 2 min)"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
from holegas import build as B  # noqa: E402

S = json.load(open(os.path.join(HERE, "..", "data", "samples.json")))
REF = json.load(open(os.path.join(HERE, "..", "results", "density_pf_sc.json")))
OUT = os.path.join(HERE, "..", "results", "density_deeper_mg.json")
T, ALPHA, FLOOR = 150.0, 0.3, 0.02
NAMES = ["Zheng B", "Zheng C", "Zheng D", "Zheng D AlN below", "Zheng E / Ng"]


def density(name, shift):
    s = S[name.replace(" AlN below", "")]
    kw = dict(x_bar=s["x"], t_bar=s["t_bar"], t_p=s["t_p"], Na_p=s["Na_p"], T=T, phi_B=2.2,
              t_buf=250.0, consts="BFV", Na_bar=s["nMg_bar"] / (s["t_bar"] * 1e-7),
              t_pint=10.0, Na_pint=s["N_Mg_interface"], Ea_bar=0.17 + s["x"] * 0.34 + shift)
    if s.get("x_il"):
        kw.update(x_interlayer=s["x_il"], t_interlayer=s["t_il"], interlayer_below=name.endswith("below"))
    st = B.stack(**kw)
    r = st.solve(tol=1e-5, max_outer=400, hook=B.field_lowered_levels(st, alpha=ALPHA, floor=FLOOR))
    return B.sheets(st, r)["p2DHG"], bool(r["converged"])


if __name__ == "__main__":
    out = {}
    for name in NAMES:
        meas = S[name.replace(" AlN below", "")]["p2DHG"]
        row = {"p_meas": meas, "ratio_reference": REF[name + "_BFV"]["ratio"]}
        for shift in (0.0, 0.04, -0.04):
            p, ok = density(name, shift)
            row["shift=%+.2f eV" % shift] = {"p": p, "ratio": p / meas, "converged": ok}
        out[name] = row
        print(name, json.dumps({k: (round(v["ratio"], 3) if isinstance(v, dict) else round(v, 3))
                                for k, v in row.items() if k != "p_meas"}), flush=True)
    json.dump(out, open(OUT, "w"), indent=1)
