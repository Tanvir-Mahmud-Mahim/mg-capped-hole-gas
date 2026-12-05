"""Mg clusters. Atom probe of a Mg-doped AlGaN/GaN stack grown by MOCVD (Lanjani et al., J. Appl. Phys. 139,
095305 (2026)) finds about 1e17 Mg-rich clusters per cm^3, 1 to 9 nm across (mean 2.8 nm, most often 4 nm),
holding 1.3e21 cm^-3 Mg, with 6.8e18 cm^-3 Mg left in the matrix out of 1.6e19 cm^-3 in all, so that about
58 % of the Mg sits in clusters. Two consequences are computed here.

1. Density. If only the matrix share f = 6.8/16 = 0.425 of the barrier and interface cap Mg acted as single
   acceptors, how many holes would the stacks hold? Same model as run_density_pf_sc.py (Mg level lowered by the
   local field, self-consistent, 150 K), with the barrier Mg and the cap Mg in the last 10 nm multiplied by f
   (and by 0.7 as a milder case). Clusters are given no charge.
2. Scattering. Could the clusters be the missing short-range centres (Table S4: 0.9 to 1.3e13 cm^-2 centres at
   the quantum limit 4/k in D and E)? A cluster of radius a overlaps the gas (width w = 1.8 nm) if its centre
   lies within a + w/2 of the hole centroid on either side, so the sheet density of clusters met by the holes
   is N_c (2a + w). Each is given (i) the exact transport cross section of an impenetrable disc,
   tan(delta_m) = J_m(ka)/Y_m(ka), and (ii) the largest cross section any target of that size can have,
   (4/k) times the number of partial waves it can reach, 2M+1 with M = ceil(ka) + 1. Heavy holes,
   k = sqrt(2 pi p).
3. Charged clusters. Point 1 says nearly all the Mg near the interface must give up its hole, and in
   N-implanted GaN part of the Mg in clusters does act as acceptors (Ishikawa et al., Appl. Phys. Lett.
   128, 252102 (2026)). A cluster holding Z charges scatters about Z^2 times as strongly as one charge
   (Born rate, an upper estimate for so strong a centre), so grouping the same barrier charge into
   clusters multiplies the barrier rate by at most (1 - s) + s Z, with s = 0.58 the clustered share and
   Z = 92 Mg per cluster (9.2e18 / 1e17), all of them charged. This is compared with the factor the
   barrier rate would need to supply the missing resistance 1/g_meas - 1/g_known
   (results/charged_sc.json, results/extra_checks.json).
usage: python3 scripts/run_mg_clusters.py -> results/mg_clusters.json (about 2 min)"""
import json
import math
import os
import sys

import numpy as np
from scipy.special import jv, yv

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
from holegas import build as B  # noqa: E402

S = json.load(open(os.path.join(HERE, "..", "data", "samples.json")))
R = os.path.join(HERE, "..", "results")
F_MATRIX = 6.8e18 / 1.6e19
N_CLUSTER = 1e17                       # cm^-3
SIZES_NM = (2.8, 4.0, 9.0)             # diameters: mean, most common, largest
W_GAS = 1.8                            # nm, density-weighted width of the gas (Sec. S2)
NEED = {"D": (12.6e12, 13.0e12), "E": (9.0e12, 9.8e12), "P3": (3.1e12, 4.0e12)}   # Table S4, n_x
P = {"D": 9.6e12, "E": 1.2e13, "P3": 9.1e12}


def r3(x):
    return float("%.3g" % x)


def density(name, f):
    s = S[name.replace(" AlN below", "")]
    kw = dict(x_bar=s["x"], t_bar=s["t_bar"], t_p=s["t_p"], Na_p=s["Na_p"], T=150.0, phi_B=2.2, t_buf=250.0,
              consts="BFV", Na_bar=f * s["nMg_bar"] / (s["t_bar"] * 1e-7), t_pint=10.0,
              Na_pint=f * s["N_Mg_interface"])
    if s.get("x_il"):
        kw.update(x_interlayer=s["x_il"], t_interlayer=s["t_il"], interlayer_below=name.endswith("below"))
    st = B.stack(**kw)
    hook = B.field_lowered_levels(st, alpha=0.3, floor=0.02)
    r = st.solve(tol=1e-5, max_outer=400, hook=hook)
    d = B.sheets(st, r)
    return d["p2DHG"], s["p2DHG"]


def sigma_disc(k, a):
    """Exact 2D transport cross section of an impenetrable disc (length units of 1/k)."""
    M = int(math.ceil(k * a)) + 25
    m = np.arange(-M, M + 2)
    d = np.arctan2(jv(np.abs(m), k * a), yv(np.abs(m), k * a))
    return float(4.0 / k * np.sum(np.sin(d[:-1] - d[1:]) ** 2))


def sigma_max(k, a):
    M = int(math.ceil(k * a)) + 1
    return 4.0 / k * (2 * M + 1)


def main():
    out = {"source": "Lanjani et al., J. Appl. Phys. 139, 095305 (2026)", "f_single": r3(F_MATRIX),
           "density": {}, "scattering": {}}
    for name in ("Zheng B", "Zheng C", "Zheng D", "Zheng D AlN below", "Zheng E / Ng"):
        row = {}
        for f in (1.0, 0.7, F_MATRIX):
            p, meas = density(name, f)
            row["f=%.3g" % f] = {"p": r3(p), "over_measured": r3(p / meas)}
        out["density"][name] = row
        print(name, row, flush=True)
    for lab, p in P.items():
        k = math.sqrt(2 * math.pi * p * 1e4) * 1e-9          # 1/nm
        need = [n * 4.0 / k for n in NEED[lab]]               # cm^-2 nm, sum of n sigma needed
        row = {"k_per_nm": r3(k)}
        for dd in SIZES_NM:
            a = dd / 2
            nc = N_CLUSTER * (2 * a + W_GAS) * 1e-7           # cm^-2
            sd, sm = sigma_disc(k, a), sigma_max(k, a)
            row["d=%.1f nm" % dd] = {"clusters_met_cm2": r3(nc), "sigma_disc_nm": r3(sd), "sigma_max_nm": r3(sm),
                                     "short_by_disc": [r3(x / (nc * sd)) for x in need],
                                     "short_by_max": [r3(x / (nc * sm)) for x in need]}
        out["scattering"][lab] = row
        print(lab, row, flush=True)
    cs = json.load(open(os.path.join(R, "charged_sc.json")))
    ex = json.load(open(os.path.join(R, "extra_checks.json")))
    share = 1 - F_MATRIX
    z = (1.6e19 - 6.8e18) / N_CLUSTER
    fmax = (1 - share) + share * z
    out["charged"] = {"Mg_per_cluster": r3(z), "max_factor": r3(fmax), "samples": {}}
    for key in ("Zheng D", "Zheng D AlN below", "Zheng E / Ng", "Patelli 860C"):
        p, gb = ex[key]["p_cm2"], cs[key]["g_barrier"]
        need = [1 + 2 * ex[key]["extra_unitary_centres_cm2_" + lab] / (math.pi * p) * gb for lab in ("lo", "hi")]
        out["charged"]["samples"][key] = {"g_barrier": r3(gb), "factor_needed": [r3(x) for x in need],
                                          "short_by": [r3(x / fmax) for x in need]}
    print(json.dumps(out["charged"]), flush=True)
    json.dump(out, open(os.path.join(R, "mg_clusters.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
