"""Can an uneven AlGaN barrier scatter the holes?

The fixed charge that holds the holes, -e sigma with sigma = x P' (P' = d sigma / dx), comes from the Al of the barrier. Where the Al fraction x varies from place to place, the fixed charge varies with it. On average this takes no holes and
it needs no Mg. For Al in random places run_hall_spin.py gives at most 3.3 % of the scattering. Here the Al is uneven on the scale of L nm in the plane, through the whole barrier or within a height of L only, with rms dx (Gaussian correlation).
Matrix element per unit dx at wave number q, for the holes at height z > 0 with density profile w: fixed charge at the interface, 2 pi e^2 P'/q <exp(-q z)>, and the opposite one at the height -t (the bottom of the
uneven part), minus the change of the wall, d(offset)/dx |psi(0)|^2 (first order, the share of the holes at the wall is small and is taken with the potential itself). The holes hide part of it: divided by 1 + (v F - field) chi, as for the steps
(run_steps.py), also with the usual average repulsion (more hidden).
rate: 1/g, and so centres at the quantum limit, N = pi p / (2 g). needed: rms dx at which this fills the gap of results/missing_count.json. From the same waves: rms variation of the hole density for q < k_F, to compare with the spread that the
Hall data ask for (0.68 B, 1.0 C).
usage: python3 scripts/run_uneven_barrier.py -> results/uneven_barrier.json (about 2 min)"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_ion_spread as sp  # noqa: E402
import run_steps as rs  # noqa: E402
from holegas import materials as MM  # noqa: E402

R = os.path.join(HERE, "..", "results")
r3 = lambda v: float("%.3g" % v)  # noqa: E731
LS = (2.0, 3.0, 5.0, 10.0)
M = {"B": 1.57, "C": 1.75, "D, AlN below": 1.87, "E": 1.89}


def main():
    gaps, out = json.load(open(os.path.join(R, "missing_count.json")))["near and far from Mg"]["among Mg"], {}
    for lab, name, below in rs.GASES[:5]:
        if lab not in M:
            continue
        m, s = M[lab], sp.SAMP[name]
        z, U, off, sig, p = rs.sample(name, below)
        x, t = s["x"], s["t_bar"]
        dP = (abs(MM.sheet_charge_cm2(x + 0.01)) - abs(MM.sheet_charge_cm2(x - 0.01))) / 0.02 * 1e-14
        dW = -1e3 * (MM.alloy(x + 0.01)["Ev"] - MM.alloy(x - 0.01)["Ev"]) / 0.02
        w = rs.subbands(z, U, rs.MZ, 1)[1][:, 0] ** 2
        w = w / w.sum()
        k = w > 1e-6 * w.max()
        zg, wg = z[k], w[k]
        kF = np.sqrt(2 * np.pi * p)
        q = np.linspace(0.01, 2.0, 200) * kF
        F = np.array([wg @ np.exp(-a * np.abs(zg[:, None] - zg[None, :])) @ wg for a in q])
        chi = np.array([sp.stern(a, kF) for a in q]) * m / (np.pi * rs.H2)
        field = np.array([float(sp.thick_field(zg, wg, p)(a)) for a in q])
        v = 2 * np.pi * rs.E2 / q
        hide = {"holes keep apart": 1 + v * (F - field) * chi, "average repulsion": 1 + v * F * chi}
        th = (np.arange(400) + 0.5) / 400 * np.pi
        qt = 2 * kF * np.sin(th / 2)
        row = {"holes (nm^-2)": r3(p), "d sigma/dx (1e12 cm^-2 per 0.01)": r3(dP * 100 * 0.01), "d wall/dx (meV per 0.01)": r3(dW * 0.01)}
        for L in LS:
            for kind, h in (("whole barrier", t), ("height L", min(L, t))):
                near = np.array([wg @ np.exp(-a * np.abs(zg)) for a in q])
                bare = v * dP * near * (1 - np.exp(-q * h)) - dW * wg[zg < 0].sum()
                S = np.pi * L * L * np.exp(-(q * L) ** 2 / 4)
                res = {}
                for n, e in hide.items():
                    W2 = np.interp(qt, q, S * (bare / e) ** 2)
                    inv = (m / rs.H2) ** 2 / (2 * np.pi * p) * np.mean((1 - np.cos(th)) * W2)                    # 1/g for dx = 1: hbar/tau = (m/hbar^2) <(1-cos) S W^2>, g = 2 pi (hbar^2/m) p / (hbar/tau)
                    N = np.pi * p / 2 * inv * 100
                    lo = q <= kF
                    dens = np.sqrt(np.trapezoid(q[lo] * S[lo] * (chi[lo] * bare[lo] / e[lo]) ** 2, q[lo]) / (2 * np.pi)) / p
                    res[n] = {"centres at the limit for rms dx = 0.01 (1e12 cm^-2)": r3(N * 1e-4), "spread of the holes for rms dx = 0.01": r3(dens * 0.01)}
                    if lab in gaps:
                        res[n]["rms dx that fills the gap"] = [r3(np.sqrt(g / N)) for g in gaps[lab]]
                row["L = %g nm, %s" % (L, kind)] = res
        out[lab] = row
        print(lab, json.dumps(row, indent=0), flush=True)
    json.dump(out, open(os.path.join(R, "uneven_barrier.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
