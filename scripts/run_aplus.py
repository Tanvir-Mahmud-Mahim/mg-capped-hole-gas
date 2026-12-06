"""A second hole bound to a neutral Mg (the acceptor analogue of H-), from the neutral-Mg model.

The singlet well of results/neutral_model.json was fitted only to electron-hydrogen phase shifts.
1. Its 3D bound state is compared with the H- binding, 0.0277 Ha (Pekeris), as a check of the model,
   and converted to meV for the two acceptor radii (exact values A_STAR of run_neutral_2d.py,
   0.2896 and 0.407 nm; the keys "0.29" and "0.41" are labels only).
2. In the gas, the well projected onto the hole profile (V2 of run_neutral_2d.py) binds a 2D state;
   its energy is found for a Mg at the interface, at the hole centroid, and 1.5 and 3 nm into the cap.
   Radial equation -(hbar^2/2m)(1/rho)(rho R')' + V2 R = E R (m = 0), discretized in symmetric form.
   Solver check: 2D hydrogen, ground state -2 Ha*.
usage: python3 scripts/run_aplus.py -> results/aplus.json"""
import json
import os
import sys

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "src"))
import run_neutral_2d as N  # noqa: E402

HB, M0, Q = 1.054571817e-34, 9.1093837015e-31, 1.602176634e-19
U, RA = N.MOD["singlet"]["U_Ha"], N.MOD["singlet"]["R_a"]
RADII = {"%.2f" % a: a for a in N.A_STAR.values()}   # {"0.29": 0.2896, "0.41": 0.407}


def r3(x):
    return float("%.3g" % x)


def lowest(r, V, c):
    """Lowest eigenvalue of -(c/r)(r R')' + V R with c = hbar^2/(2 m dr^2) (same units as V)."""
    dr = r[1] - r[0]
    rp, rm = r + dr / 2, np.clip(r - dr / 2, 0, None)
    sb = np.sqrt(r)
    return eigh_tridiagonal((c * (rp + rm) + r * V) / r, -c * rp[:-1] / (sb[:-1] * sb[1:]),
                            select="i", select_range=(0, 0))[0][0]


def bound3d():
    f = lambda e: np.sqrt(2 * (U - e)) / np.tan(np.sqrt(2 * (U - e)) * RA) + np.sqrt(2 * e)  # noqa: E731
    es = np.linspace(1e-6, U - 1e-6, 20000)
    v = np.array([f(e) for e in es])
    for i in range(len(es) - 1):
        if np.sign(v[i]) != np.sign(v[i + 1]) and abs(v[i]) < 50 and abs(v[i + 1]) < 50:
            return brentq(f, es[i], es[i + 1])
    return float("nan")


def eb2d(z, w, z0, a, m=1.89):
    ha = HB ** 2 / (1.9 * M0 * (a * 1e-9) ** 2)
    dr = 0.01
    r = np.arange(dr / 2, 120, dr)
    rw = RA * a
    V = np.zeros_like(r)
    inside = r < rw
    V[inside] = -N.v2d(r[inside], z, w, z0, U, rw) * ha
    c = HB ** 2 / (2 * m * M0 * (dr * 1e-9) ** 2)
    return -lowest(r, V, c) / Q * 1e3


def main():
    out = {}
    dr = 0.002
    r = np.arange(dr / 2, 60, dr)
    out["solver_check_2D_hydrogen_Ha"] = r3(lowest(r, -1.0 / r, 0.5 / dr ** 2))   # expect -2
    e3 = bound3d()
    out["bulk"] = {"binding_Ha_star": r3(e3), "H_minus_exact_Ha": 0.0277,
                   "meV": {k: r3(e3 * 0.0762 / 1.9 / a ** 2 * 1e3) for k, a in RADII.items()}}
    for name in ("Zheng B", "Zheng C", "Zheng D", "Zheng E / Ng", "Patelli 860C"):
        pr = N.profile(name)
        z, w = pr["z"], pr["w"]
        zc = float(np.sum(z * w) * (z[1] - z[0]))
        out[name] = {"hole_centroid_nm": r3(zc)}
        for k, a in RADII.items():
            out[name]["a=" + k] = {lab: r3(eb2d(z, w, z0, a)) for lab, z0 in
                                        (("interface", 0.0), ("centroid", zc), ("1.5nm", 1.5), ("3nm", 3.0))}
        print(name, out[name], flush=True)
    print(json.dumps({k: out[k] for k in ("solver_check_2D_hydrogen_Ha", "bulk")}))
    json.dump(out, open(os.path.join(HERE, "..", "results", "aplus.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
