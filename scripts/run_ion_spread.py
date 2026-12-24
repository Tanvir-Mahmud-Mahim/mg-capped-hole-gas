"""How uneven do single Mg ions make the hole gas? The spread with the real hole profile and the holes' own interaction.

run_extra_checks.py and run_grouped_mg.py put all holes at their mean height and let them mirror the charges below
perfectly (Fogler, Phys. Rev. B 69, 121409 (2004): mean-square variation n_i/(8 pi d^2)). Two things are added here.
1. The holes have a profile |psi(z)|^2 and each ion its own depth. The potential of an ion at z0 on the gas is
   v(q) E(q, z0), E = int |psi|^2 exp(-q|z - z0|) dz, and that of the gas on itself v(q) F(q), v = e^2/(2 eps q).
2. The holes repel each other, so they avoid each other. This makes the gas give way more easily (its inverse
   compressibility is negative at low density; measured in GaAs hole gases, Allison et al., Phys. Rev. Lett. 96, 216407
   (2006)). The response of the density to the charges is then
       R(q, z0) = E(q, z0) / [F(q) + q a_B/(2 S(q)) - G(q)],
   S the response of free holes relative to its value at q = 0 (Stern 1967), and G from the exchange and correlation energy of
   a uniform gas (Tanatar and Ceperley, Phys. Rev. B 39, 5005 (1989)), G = -(2 eps/e^2) q d^2(n e_xc)/dn^2 up to k_F and held at
   that value beyond (cautious: it grows further in the uniform gas up to about 2 k_F).
   m = 1.9 m0 and 10.4 for the dielectric constant give a_B = 0.29 nm.
The rms variation is s^2 = (1/2 pi p^2) int q dq sum_j n_j R^2. Five versions: 'mean height' (as before), 'profile' (R = E up to
k_F, zero beyond), 'free' (no G), 'full', 'thick' (G reduced by the finite thickness of the gas); each for all waves, and for waves up to 2 k_F and k_F only. Written for the ionized Mg and donors within 40 nm.
Also: 'uneven Al', the spread from the Al fraction as atom probe maps it in Al0.15Ga0.85N (rms 0.0114, correlation length 12.3 nm, mean
over 3 nm in depth; Ahmadi et al., J. Appl. Phys. 116, 133702 (2014)). The polarization charge at the hole interface then varies by
0.0114 times 5.5e13 cm^-2; its mirror charge at the lower interface, t below, takes part of this back: (1 - exp(-q t))^2.
usage: python3 scripts/run_ion_spread.py -> results/ion_spread.json (about 5 min)"""
import json
import os
import sys
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from gas_profiles import SAMP, profile  # noqa: E402

PI, AB = np.pi, 0.29                                              # a_B in nm
CASES = (("B", "Zheng B", False), ("C", "Zheng C", False), ("D, AlN on top", "Zheng D", False), ("D, AlN below", "Zheng D", True),
         ("E", "Zheng E / Ng", False), ("P3", "Patelli 860C", False), ("P1", "Patelli pristine", False), ("P2", "Patelli 780C", False),
         ("P4", "Patelli 900C", False))


def e_xc(n):
    """Exchange and correlation energy per hole of the uniform, unpolarized gas (Ry*), n in nm^-2."""
    rs = 1 / np.sqrt(PI * n) / AB
    x = np.sqrt(rs)
    ex = -8 * np.sqrt(2) / (3 * PI) / rs
    c = -0.3568 * (1 + 1.13 * x) / (1 + 1.13 * x + 0.9052 * x ** 2 + 0.4165 * x ** 3)
    return ex, c


def xc_length(n, corr=True):
    """-(2 eps/e^2) d^2(n e_xc)/dn^2 in nm (positive: the gas gives way). Ry* = e^2/(8 pi eps a_B), so 2 eps/e^2 Ry* = 1/(4 pi a_B)."""
    h = 1e-3 * n
    f = lambda v: v * (e_xc(v)[0] + (e_xc(v)[1] if corr else 0))  # noqa: E731
    return -(f(n + h) - 2 * f(n) + f(n - h)) / h ** 2 / (4 * PI * AB)


def stern(q, kF):
    r = np.minimum(2 * kF / q, 1)
    return 1 - np.sqrt(1 - r ** 2)


def charges(name, below, p):
    """hole profile and charged centres (depth in nm, sheet density per slab in nm^-2), barrier Mg marked."""
    pat = name in ("Patelli pristine", "Patelli 780C", "Patelli 900C")
    pr = profile("Patelli 860C" if pat else name, below, **({"p_target": p * 1e14} if pat else {}))
    z, w, dz = pr["z"], pr["w"], pr["dz"]
    s = w > 1e-6 * w.max()
    zg, wg = z[s], w[s] * dz / (w[s].sum() * dz)
    near = np.abs(z) < 40
    zz = z[near]
    mg, nd = np.clip(pr["na_ion"][near], 0, None) * dz, np.clip(pr["nd"][near], 0, None) * dz
    return zg, wg, zz, np.where(zz < 0, mg, 0), np.where(zz < 0, 0, mg) + nd


def response(q, zg, wg, zz, p, mode="full", x=None):
    """R(q, z0), rows q, columns z0."""
    kF = np.sqrt(2 * PI * p)
    E, F = np.empty((len(q), len(zz))), np.empty(len(q))
    d1, d2 = np.abs(zz[:, None] - zg[None, :]), np.abs(zg[:, None] - zg[None, :])
    for i, k in enumerate(q):
        E[i] = np.exp(-k * d1) @ wg
        F[i] = wg @ np.exp(-k * d2) @ wg
    if mode == "profile":
        return E * (q <= kF)[:, None]
    G = np.minimum(q, kF) * (x or xc_length(p)) if mode == "full" else 0
    return E / (F + q * AB / 2 / stern(q, kF) - G)[:, None]


def al_spread(p, t, R0, q, dq):
    """rms density variation from the measured variation of the Al fraction; R0: response to a charge in the plane of the gas"""
    W = PI * 12.3 ** 2 * 0.0114 ** 2 * np.exp(-(q * 12.3) ** 2 / 4) * (5.5e13 * 1e-14) ** 2
    return float(np.sqrt(np.sum(q * W * ((1 - np.exp(-q * t)) * R0) ** 2) * dq / (2 * PI)) / p)


def one(job):
    lab, name, below = job
    p = SAMP[name]["p2DHG"] * 1e-14
    zg, wg, zz, nmg, rest = charges(name, below, p)
    kF, zc = np.sqrt(2 * PI * p), float(zg @ wg)
    q = np.linspace(2e-3, 6 * kF, 500)
    dq = q[1] - q[0]
    row = {"r_s": 1 / np.sqrt(PI * p) / AB, "k_F": kF, "xc_length_nm": float(xc_length(p)), "exchange_only_nm": float(xc_length(p, False)),
           "ionized_barrier_Mg_cm2": nmg.sum() * 1e14, "mean_height": np.sqrt(np.sum((nmg + rest) / (8 * PI * ((zz - zc) ** 2 + 0.25)))) / p}
    from run_quantum_uneven import kernel, thick                      # that script imports this one
    row["xc_length_thick_nm"] = thick(kernel(lab))["x"]
    for m in ("profile", "free", "full", "thick"):
        R = response(q, zg, wg, zz, p, "full" if m == "thick" else m, row["xc_length_thick_nm"] if m == "thick" else None)
        for tag, sel in (("", q > 0), (" q<2kF", q <= 2 * kF), (" q<1.5kF", q <= 1.5 * kF), (" q<kF", q <= kF)):
            v = lambda n: float(np.sum(q[sel] * (R[sel] ** 2 @ n)) * dq / (2 * PI) / p ** 2)  # noqa: B023, E731
            row[m + tag] = np.sqrt(v(nmg + rest))
            row[m + tag + ", barrier Mg only"] = np.sqrt(v(nmg))
    i0 = int(np.argmin(np.abs(zz)))
    row["uneven Al"] = al_spread(p, SAMP[name].get("t_bar", 18.0), response(q, zg, wg, zz[i0:i0 + 1], p, "full")[:, 0] * (q <= 2 * kF), q, dq)
    return lab, {k: float("%.3g" % v) for k, v in row.items()}


if __name__ == "__main__":
    out = {}
    with Pool(min(os.cpu_count(), 4)) as pool:
        for lab, r in pool.imap(one, CASES):
            out[lab] = r
            print(lab, json.dumps(r), flush=True)
            json.dump(out, open(os.path.join(HERE, "..", "results", "ion_spread.json"), "w"), indent=1)
