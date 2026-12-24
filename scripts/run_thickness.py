"""How much does the thickness of the gas reduce the exchange and correlation energy? First-order change with the pair structure of the gas.

As in De Palo, Botti, Moroni and Senatore, Phys. Rev. Lett. 94, 226405 (2005): the energy per hole changes by (1/2) int d^2q/(2 pi)^2 v(q) [F(q) - 1] [S(q) - 1], F the form factor of the hole
profile and S the structure of the infinitely thin gas, here from the theory of Singwi et al. (run_extra_donors.stls). With S of the free gas this is the change of the exchange energy alone.
The first order is an upper bound of the energy, so the true reduction lies between the two. The ratio of the two reductions is the 1.35 used in run_quantum_uneven.thick.
usage: python3 scripts/run_thickness.py -> results/thickness.json (about 5 min)"""
import json
import os
import sys
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_extra_donors as X  # noqa: E402
import run_quantum_uneven as Q  # noqa: E402
from run_quantum_uneven import E2, sp  # noqa: E402

PI = np.pi


def job(lab):
    name, below = Q.GASES[lab]
    p = sp.SAMP[name]["p2DHG"] * 1e-14
    zg, wg = sp.charges(name, below, p)[:2]
    kF, rs = np.sqrt(2 * PI * p), 1 / np.sqrt(PI * p) / sp.AB
    q = (np.arange(8000) + 0.5) / 1000 * kF
    qt = np.linspace(0, 8 * kF, 400)
    F = np.interp(q, qt, [wg @ np.exp(-a * np.abs(zg[:, None] - zg[None, :])) @ wg for a in qt])
    k, _, S = X.stls(rs, lambda y: 1 + 0 * y)
    y = np.minimum(q / 2 / kF, 1)
    free = 2 / PI * (np.arcsin(y) + y * np.sqrt(1 - y * y))
    change = lambda s: E2 / 2 * np.sum((F - 1) * (s - 1)) * (q[1] - q[0])  # noqa: E731
    ex, c = sp.e_xc(p)
    r = {"exchange only": change(free) / (ex * E2 / 2 / sp.AB), "whole energy, first order": change(np.interp(q / kF, k, S)) / ((ex + c) * E2 / 2 / sp.AB)}
    return lab, {"r_s": round(rs, 2), "reduction, " + list(r)[0]: round(-r["exchange only"], 3), "reduction, " + list(r)[1]: round(-r["whole energy, first order"], 3),
                 "ratio": round(r["whole energy, first order"] / r["exchange only"], 3)}


if __name__ == "__main__":
    with Pool(2) as pool:
        out = dict(pool.map(job, list(Q.GASES), chunksize=1))
    print(json.dumps(out, indent=1))
    json.dump(out, open(os.path.join(HERE, "..", "results", "thickness.json"), "w"), indent=1)
