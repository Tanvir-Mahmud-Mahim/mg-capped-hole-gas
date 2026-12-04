"""A numerical check of the strong-localization flow used for B and C.

run_microscopic.py follows the conductance of holes whose g has fallen below 0.5 with the interpolation
d ln g / d ln L = -ln(1 + 2/(pi g)), which has the weak-localization limit -2/(pi g) for large g and the
exponential (strong-localization) form ln(pi g/2) for small g. Here the flow is computed directly for the
two-dimensional Anderson model (square lattice, hopping 1, on-site disorder uniform in [-W/2, W/2],
energy -1, periodic across the strip, no spin-orbit coupling) with the recursive Green-function
transmission of hamop (TaN-MM-Org, doi:10.5281/zenodo.22311381). For square samples of side L = 16 to
64 sites, g = 2T (two spin directions) with the contact resistance of the N open channels removed,
1/g = 1/(2T) - 1/(2N), averaged as <ln g> over 100 to 200 disorder samples. The slope between L and 2L is
compared with the interpolation at the geometric-mean g.
usage: python3 scripts/run_flow_check.py -> results/flow_check.json (about 4 min; needs hamop)"""
import json
import os

import numpy as np
from hamop.negf import transmission

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "..", "results")
E = -1.0


def strip(M):
    H = np.zeros((M, M))
    for i in range(M):
        H[i, (i + 1) % M] = H[(i + 1) % M, i] = -1.0
    return H


def open_channels(M):
    e = -2 * np.cos(2 * np.pi * np.arange(M) / M)
    return int(np.sum(np.abs(E - e) < 2))


def mean_ln_g(M, W, n, rng):
    H0, H01, N = strip(M), -np.eye(M), open_channels(M)
    vals = []
    for _ in range(n):
        layers = [H0 + np.diag(rng.uniform(-W / 2, W / 2, M)) for _ in range(M)]
        T = float(np.real(transmission([E], layers, [H01] * (M - 1), H0, H01)[0]))
        inv = 1 / (2 * T) - 1 / (2 * N)
        if inv > 0:
            vals.append(np.log(1 / inv))
    v = np.array(vals)
    return float(v.mean()), float(v.std() / np.sqrt(len(v)))


def main():
    rng = np.random.default_rng(11)
    table = {}
    for W in (4.0, 5.0, 5.5, 6.0, 6.5, 7.0, 8.0):
        table[str(W)] = {str(M): mean_ln_g(M, W, 200 if M <= 32 else 100, rng) for M in (16, 24, 32, 48, 64)}
    pts = []
    for W, row in table.items():
        for a, b in ((16, 32), (24, 48), (32, 64)):
            (la, ea), (lb, eb) = row[str(a)], row[str(b)]
            beta, err, g = (lb - la) / np.log(2), np.hypot(ea, eb) / np.log(2), np.exp((la + lb) / 2)
            pts.append({"W": float(W), "L": [a, b], "g": float("%.3g" % g), "beta_numerical": float("%.3g" % beta),
                        "err": float("%.2g" % err), "beta_interpolation": float("%.3g" % -np.log1p(2 / (np.pi * g))),
                        "beta_one_loop": float("%.3g" % (-2 / (np.pi * g)))})
    z = np.array([(p["beta_numerical"] - p["beta_interpolation"]) / p["err"] for p in pts])
    out = {"points": pts, "chi2_per_point_interpolation": float("%.3g" % np.mean(z ** 2)),
           "mean_deviation_in_sigma": float("%.3g" % z.mean()), "n_points": len(pts), "mean_ln_g": table}
    print(json.dumps({k: v for k, v in out.items() if k != "mean_ln_g" and k != "points"}))
    json.dump(out, open(os.path.join(R, "flow_check.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
