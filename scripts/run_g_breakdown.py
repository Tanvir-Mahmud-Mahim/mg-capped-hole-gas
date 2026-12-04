"""Which scatterer limits g? Breakdown for each Mg-capped sample with the six-band
light-hole shares (results/sixband_shares.json), exact partial waves and Born.
usage: python3 scripts/run_g_breakdown.py -> results/g_breakdown.json"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src")); sys.path.insert(0, HERE)
from holegas import transport as T
import run_g_samples as R
sh = json.load(open(os.path.join(HERE, "..", "results", "sixband_shares.json")))
out = {}
for name, s in R.SAMPLES.items():
    if s["Ncap"] == 0:
        continue
    six = sh[name]
    lh = six["light_share"]; mh = six["m_heavy"]; ml = six["m_light"] or 0.45
    bands = [((1 - lh) * s["p"], mh)] + ([(lh * s["p"], ml)] if lh > 1e-3 else [])
    gas = T.Gas(bands)
    comp = 0.06
    res = {}
    cen_bar = R.scatterer_list(dict(s, Ncap=0.0), comp)
    cen_comp = R.scatterer_list(dict(s, nBr=0.0), comp)
    n0 = (1 - comp) * s["Ncap"]
    neut = [T.erginsoy_inv_tau(n0, b[1]) for b in bands]
    zero = [0.0] * len(bands)
    for lab, cen, ex, born in [("barrier Mg only (exact)", cen_bar, None, False),
                               ("barrier Mg only (Born)", cen_bar, None, True),
                               ("compensation only", cen_comp, None, False),
                               ("neutral Mg only (Erginsoy)", [], neut, False),
                               ("all (Erginsoy x1)", cen_bar + cen_comp, neut, False),
                               ("all (Erginsoy x2)", cen_bar + cen_comp, [2 * v for v in neut], False)]:
        r = T.conductance(gas, cen, born=born, extra_inv_tau=ex)
        res[lab] = {"g": r["g"], "mu": [b["mu_cm2Vs"] for b in r["bands"]]}
        print("%-14s %-28s g=%8.2f  mu=%s" % (name, lab, r["g"], ["%.0f" % b["mu_cm2Vs"] for b in r["bands"]]), flush=True)
    out[name] = {"light_share": lh, "m_heavy": mh, "m_light": ml, "g_meas": s["g_meas"], **res}
json.dump(out, open(os.path.join(HERE, "..", "results", "g_breakdown.json"), "w"), indent=1)
