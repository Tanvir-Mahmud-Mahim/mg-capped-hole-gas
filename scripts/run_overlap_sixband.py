"""Interband scattering of light holes by short-range centres (neutral Mg, alloy disorder) in the
Mg-capped gases, with the Bloch overlaps computed by the six-band solver of the hole-mass PRB
(kp6_het, as in scripts/run_sixband_shares.py) rather than assumed.

For each sample the self-consistent six-band solution at the measured density gives the branches
(Kramers pairs); bloch_overlap(i, j, theta) is the squared overlap between branch i at azimuth 0
and branch j at azimuth theta on their Fermi circles, summed over the Kramers partner. A
short-range centre has a matrix element that does not depend on q, so the coupled Boltzmann
equations (scatter2d.two_band_lifetimes, unscreened, w = const) give the light/heavy mobility ratio
with interband scattering included, independent of the strength of the centres (Born).
Run from the PRB code directory (needs gan2dhg on the path):
    python3 /path/to/this/repository/scripts/run_overlap_sixband.py
-> results/overlap_sixband.json"""
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, "src")
from gan2dhg import kp6_het as H, kp6  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
from holegas.prb import scatter2d as S  # noqa: E402


def vbo(x):
    eg = x * 6.10 + (1 - x) * 3.43 - 0.7 * x * (1 - x)
    return 0.3 * (eg - 3.43)


cases = {"Zheng D": (0.25, 9.6e12), "Zheng E / Ng": (0.25, 1.2e13), "Patelli 860C": (0.20, 0.8e13)}
if len(sys.argv) > 1:
    cases = {k: v for k, v in cases.items() if k in sys.argv[1:]}
G = kp6.GAN
A_ = H.ALN_KP
OUT = os.path.join(HERE, "..", "results", "overlap_sixband.json")
out = json.load(open(OUT)) if os.path.exists(OUT) else {}
th = np.linspace(0.0, np.pi, 13)
for name, (x, p) in cases.items():
    t0 = time.time()
    bar = {k: (1 - x) * G[k] + x * A_[k] for k in ("A1", "A2", "A3", "A4", "A5", "A6", "D_CR", "D_SO")}
    s = H.self_consistent_het(p_s_cm2=p, vbo_eV=vbo(x), L_bar=4.0, L_gan=12.0, dz=0.1, n_kt=12,
                              kt_max=2.0, max_iter=90, tol=5e-5, mix=0.6, sparse=True,
                              strain=(0.0, 0.0, 0.0), aln=bar)
    per = s["per_subband_nm2"]
    br = []
    for b in range(len(per)):
        if per[b] > 0:
            kF, m = H.mass_at_kf(s, b)
            br.append({"index": b, "n_cm2": float(per[b] * 1e14), "m": float(m)})
    heavy = [q for q in br if q["m"] > 1.0]
    light = [q for q in br if q["m"] <= 1.0]
    print(name, "branches", [(q["index"], round(q["n_cm2"] / 1e12, 2), round(q["m"], 2)) for q in br], flush=True)
    if not light:
        out[name] = {"branches": br, "note": "no light holes"}
        continue
    ih, il = heavy[0]["index"], light[0]["index"]
    ov = {"theta_rad": th.tolist(),
          "light_to_heavy": [H.bloch_overlap(s, il, ih, float(t)) for t in th],
          "heavy_to_heavy": [H.bloch_overlap(s, ih, ih, float(t)) for t in th],
          "light_to_light": [H.bloch_overlap(s, il, il, float(t)) for t in th],
          "heavy_to_light": [H.bloch_overlap(s, ih, il, float(t)) for t in th]}

    def interp(table):
        tab = np.array(table)

        def f(t):
            t = np.mod(t, 2 * np.pi)
            t = np.where(t > np.pi, 2 * np.pi - t, t)
            return np.interp(t, th, tab)
        return f

    f = {("l", "h"): interp(ov["light_to_heavy"]), ("h", "h"): interp(ov["heavy_to_heavy"]),
         ("l", "l"): interp(ov["light_to_light"]), ("h", "l"): interp(ov["heavy_to_light"])}
    # pair densities (both Kramers partners) and masses, light first
    n_l = sum(q["n_cm2"] for q in light)
    n_h = sum(q["n_cm2"] for q in heavy)
    m_l = float(np.mean([q["m"] for q in light]))
    m_h = float(np.mean([q["m"] for q in heavy]))
    bands = [{"m_over_m0": m_l, "n_s_cm2": n_l}, {"m_over_m0": m_h, "n_s_cm2": n_h}]
    lab = ["l", "h"]

    def ofn(i, j, t):
        return f[(lab[i], lab[j])](t)
    w = lambda q: 1.0e-75                                   # q-independent (short range); scale cancels
    b = S.fang_howard_b(p, 0.0, 1.9, 10.4)
    r_ov = S.two_band_lifetimes(bands, w, 10.4, b, screen=False, overlap_fn=ofn)
    r_no = S.two_band_lifetimes(bands, w, 10.4, b, screen=False, overlap=np.eye(2))
    mu_ratio = float(r_ov["mu_cm2Vs"][0] / r_ov["mu_cm2Vs"][1])
    mu_ratio_intra = float(r_no["mu_cm2Vs"][0] / r_no["mu_cm2Vs"][1])
    out[name] = {"branches": br, "overlap": ov, "n_light": n_l, "n_heavy": n_h, "m_light": m_l, "m_heavy": m_h,
                 "angle_avg_light_to_heavy": float(np.trapezoid(ov["light_to_heavy"], th) / np.pi),
                 "mu_light_over_heavy_short_range_with_interband": mu_ratio,
                 "mu_light_over_heavy_short_range_intraband_only": mu_ratio_intra,
                 "interband_fraction": [float(v) for v in r_ov["interband_fraction_of_quantum_rate"]],
                 "seconds": time.time() - t0}
    print("  overlap l->h avg %.3f  mu_l/mu_h short-range: with interband %.2f, intraband only %.2f  (%.0f s)"
          % (out[name]["angle_avg_light_to_heavy"], mu_ratio, mu_ratio_intra, time.time() - t0), flush=True)
    json.dump(out, open(OUT, "w"), indent=1)
