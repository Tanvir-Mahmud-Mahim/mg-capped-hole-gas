"""The gases above g = 1 with the unevenness that single random ions give (run_ion_spread.py), not fitted.

run_uneven_all.py fits a spread s to each gas. Here s is set to the calculated value with the holes' own interaction, for waves up to
k_F, 1.5 k_F or 2 k_F ('thick': with their interaction reduced by the finite thickness of the gas), so each gas keeps only its g_D (fitted to R and the Hall density together), and all six share F and the phase-breaking
factor c. D: AlN below ('D, AlN below') or on top. For comparison an even gas (s = 0) and fitted spreads (uneven_all.json).
Fits use effective-medium formulas; 'network' repeats the best cases (D with its AlN below) on random resistor networks, not refitted (Fig. 4(b)).
usage: python3 scripts/run_uneven_predicted.py -> results/uneven_predicted.json (about 25 min)"""
import json
import os
import sys
from multiprocessing import Pool

import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_uneven_all as ua  # noqa: E402

hp, r3 = ua.hp, ua.r3
SP = json.load(open(os.path.join(hp.R, "ion_spread.json")))
CUTS = ("full q<kF", "full q<1.5kF", "full q<2kF", "thick q<kF", "thick q<2kF", "thick pair q<kF", "thick pair q<2kF")
SETS = {"%s; %s" % (cut, d): {n: SP[d if n == "D" else n][cut] for n in ua.NAMES} for cut in CUTS for d in ("D, AlN below", "D, AlN on top")}
SETS["even"] = dict.fromkeys(ua.NAMES, 1e-3)


def fit_gas(n, s, F, c, alpha):
    R, P, ref = ua.data(n)
    Ts = sorted(set(R) | set(P) | {ref})
    rph = {T: ua.rf.x.r_phonon(n, T) for T in Ts}

    def parts(x):
        g, p = ua.gas(n, np.exp(x[0]), s, F, c, alpha, Ts)
        i = Ts.index(ref)
        return (np.array([np.log((ua.H_E2 / g[Ts.index(t)] + rph[t]) / r) for t, r in R.items()]),
                np.array([np.log(p[Ts.index(t)] / p[i] / v) for t, v in P.items()]), g, p / p[i])
    f = min((least_squares(lambda x: np.concatenate(parts(x)[:2]) / 0.02, [np.log(g0)], diff_step=1e-3, bounds=([ua.GL[0]], [ua.GL[-1]]))
             for g0 in (2.0, 3.5)), key=lambda v: v.cost)
    a, b, g, p = parts(f.x)
    return {"s": r3(s), "g_D": r3(np.exp(f.x[0])), "ssR": float(np.sum(a ** 2)), "ssH": float(np.sum(b ** 2)), "n": [len(a), len(b)],
            "Hall_rise": r3(p[0]), "measured": r3(P[Ts[0]]), "g_change": r3(g[0] / g[-1])}


def case(k):
    F, c, alpha = k
    ua._C.clear()
    out = {"F": F, "c": c}
    for lab, s in SETS.items():
        g = {n: fit_gas(n, s[n], F, c, alpha) for n in ua.NAMES}
        out[lab] = {"chi2": r3(sum(v["ssR"] + v["ssH"] for v in g.values()) / 4e-4),
                    "rms_R": r3(np.sqrt(sum(v["ssR"] for v in g.values()) / sum(v["n"][0] for v in g.values()))),
                    "rms_Hall": r3(np.sqrt(sum(v["ssH"] for v in g.values()) / sum(v["n"][1] for v in g.values()))),
                    "gases": {n: {q: v[q] for q in ("s", "g_D", "Hall_rise", "measured", "g_change")} for n, v in g.items()}}
    return out


if __name__ == "__main__":
    grid = [(F, c, 0.208) for c in (1.0, 4.0, 8.0) for F in (-0.44, -0.45, -0.46, -0.47, -0.48, -0.49)]
    rows = []
    with Pool(2) as pool:
        for r in pool.imap(case, grid):
            rows.append(r)
            print(r["F"], r["c"], {k: (v["chi2"], v["rms_R"], v["rms_Hall"]) for k, v in r.items() if isinstance(v, dict)}, flush=True)
            best = {k: min(rows, key=lambda q: q[k]["chi2"]) for k in SETS}  # noqa: B023
            json.dump({"best": {k: {"F": v["F"], "c": v["c"], **v[k]} for k, v in best.items()}, "grid": rows},
                      open(os.path.join(hp.R, "uneven_predicted.json"), "w"), indent=1)
    net = {}
    for k in ("%s; D, AlN below" % c for c in CUTS):
        F, c, net[k] = best[k]["F"], best[k]["c"], {}
        for n in ua.NAMES:
            g = best[k][k]["gases"][n]
            R, P, ref = ua.data(n)
            a, b = ua.gas(n, g["g_D"], g["s"], F, c, 0.208, [min(set(R) | set(P)), ref], net=(128, (1, 2, 3, 4)))
            net[k][n] = {"g": [r3(v) for v in a], "Hall_rise": round(float(b[0] / b[1]), 3), "measured": g["measured"]}
        print(k, json.dumps(net[k]), flush=True)
    f = os.path.join(hp.R, "uneven_predicted.json")
    o = json.load(open(f))
    o["network"] = net
    json.dump(o, open(f, "w"), indent=1)
    for k, v in best.items():
        print(k, v["F"], v["c"], json.dumps(v[k]))
