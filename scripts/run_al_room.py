"""How much spread Al do B and P1 allow? They are explained without it, so they limit it.

Same calculation as run_al_mixing.py (tail of 0.5, 1 and 2 nm). For P1 the barrier Mg is set to give its density. Room: most centres at the quantum limit that fit beside the known ones (results/missing_count.json; for P1 also with the g_D that belongs to its own
heat part, results/heat_part.json: pi p / (2 g_D) minus the known centres at their weakest).
usage: python3 scripts/run_al_room.py -> prints, and adds the block "room in B and P1" to results/al_mixing.json (about 5 min)"""
import json
import os

import numpy as np
import run_al_mixing as am
import run_graded_interface as G

CASES = {"B": ("Zheng B", None, 1.57), "P1": ("Patelli 860C", 6.3e12, 1.87)}

if __name__ == "__main__":
    f = os.path.join(am.R, "al_mixing.json")
    o, bx, out = json.load(open(f)), am.load("budget_xc.json"), {}
    for n, (name, p, m) in CASES.items():
        nb = None
        if p:
            lo, hi = 1e18, 1.5e19
            for _ in range(9):
                nb = np.sqrt(lo * hi)
                lo, hi = (nb, hi) if G.solve(G.make(name, False, 0.0, nb=nb), 0.0)["p"] < p else (lo, nb)
        kw = G.make(name, False, 0.0, nb=nb)
        ref, left = G.solve(kw, 0.0), bx[n]["alloy_rate_left_if_hidden"]
        out[n] = {}
        for w in (0.5, 1.0, 2.0):
            dI = G.solve(kw, w)["I"] - ref["I"]
            out[n]["tail %g nm" % w] = [am.r3(v) for v in (am.centres(dI, m, 0.6) * left, am.centres(dI, m, 0.7), am.centres(dI, m, 0.8))]
        out[n]["room"] = am.load("missing_count.json")[n]["missing small centres at the quantum limit (1e12 cm^-2)"][1]
    g = am.load("heat_part.json")["alpha at the largest calculated value"]["g_D"]["P1"]
    out["P1"]["room, g_D with its own heat part"] = am.r3(np.pi * 6.3 / 2 / g - np.pi * 6.3 / 2 / bx["P1"]["g_all"][1])
    o["room in B and P1 (1e12 cm^-2)"] = out
    json.dump(o, open(f, "w"), indent=1)
    print(json.dumps(out, indent=1))
