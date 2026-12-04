"""Sample D of Zhang et al. (2026) is listed as Al0.25Ga0.75N (7 nm)/AlN (2 nm); the table does
not say on which side the AlN sits. Hole density at 150 K with the measured barrier Mg for both
placements. usage: python3 scripts/check_sampleD_aln.py -> results/check_sampleD_aln.json"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
from holegas import build as B  # noqa: E402

out = {}
for below in (False, True):
    for consts in ("BFV", "HSE"):
        s = B.stack(x_bar=0.25, t_bar=7.0, t_p=95.0, Na_p=5e19, Na_bar=1.1e13 / 7e-7, x_interlayer=1.0,
                    t_interlayer=2.0, interlayer_below=below, T=150.0, phi_B=2.2, t_buf=250.0, consts=consts)
        r = s.solve(tol=1e-5, max_outer=150)
        d = B.sheets(s, r)
        key = "%s_AlN_%s" % (consts, "below" if below else "above")
        out[key] = {"converged": r["converged"], **d}
        print(key, r["converged"], "p2DHG=%.2e n2DEG=%.2e" % (d["p2DHG"], d["n2DEG"]), flush=True)
json.dump(out, open(os.path.join(HERE, "..", "results", "check_sampleD_aln.json"), "w"), indent=1)
