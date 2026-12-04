"""Light- and heavy-hole shares and in-plane masses at the Fermi level from the
six-band self-consistent solver of the hole-mass PRB (kp6_het), for unstrained GaN on
Al(x)Ga(1-x)N barriers at the measured densities. The barrier band parameters are
interpolated linearly between GaN (Chang et al. 2026) and AlN (Rinke et al. 2008); the
valence offset is 0.3 of the gap difference (gap bowing 0.7 eV).
Needs the gan2dhg package of the PRB code (Mahim, Mohsin and Rahman, Phys. Rev. B 114,
L291304 (2026); code at https://doi.org/10.5281/zenodo.21791358). Run from that code's
directory:
    python3 /path/to/this/repository/scripts/run_sixband_shares.py
"""
import json
import os
import sys
sys.path.insert(0, 'src')
HERE = os.path.dirname(os.path.abspath(__file__))
import numpy as np
from gan2dhg import kp6_het as H, kp6

def vbo(x):
    eg = x * 6.10 + (1 - x) * 3.43 - 0.7 * x * (1 - x)
    return 0.3 * (eg - 3.43)

cases = {"Zheng B": (0.18, 2.9e12), "Zheng C": (0.20, 4.7e12), "Zheng D": (0.25, 9.6e12),
         "Zheng E / Ng": (0.25, 1.2e13), "Patelli 860C": (0.20, 0.8e13), "Shao A": (0.35, 1.3e13)}
G = kp6.GAN; A = H.ALN_KP
out = {}
for name, (x, p) in cases.items():
    bar = {k: (1 - x) * G[k] + x * A[k] for k in ("A1", "A2", "A3", "A4", "A5", "A6", "D_CR", "D_SO")}
    s = H.self_consistent_het(p_s_cm2=p, vbo_eV=vbo(x), L_bar=4.0, L_gan=12.0, dz=0.1, n_kt=12,
                              kt_max=2.0, max_iter=90, tol=5e-5, mix=0.6, sparse=True,
                              strain=(0.0, 0.0, 0.0), aln=bar)
    per = s["per_subband_nm2"]
    sub = []
    for b in range(len(per)):
        if per[b] <= 0:
            continue
        kF, m = H.mass_at_kf(s, b)
        sub.append({"n_cm2": float(per[b] * 1e14), "m": float(m)})
    heavy = sum(q["n_cm2"] for q in sub if q["m"] > 1.0)
    light = sum(q["n_cm2"] for q in sub if q["m"] <= 1.0)
    mh = np.mean([q["m"] for q in sub if q["m"] > 1.0]); ml = np.mean([q["m"] for q in sub if q["m"] <= 1.0]) if light > 0 else None
    out[name] = {"x": x, "p": p, "vbo_eV": vbo(x), "converged": s["converged"], "subbands": sub,
                 "light_share": light / p, "m_heavy": mh, "m_light": ml}
    print(name, "conv", s["converged"], "light share %.3f" % (light / p), "m_h %.2f" % mh, "m_l", ml, flush=True)
json.dump(out, open(os.path.join(HERE, '..', 'results', 'sixband_shares.json'), 'w'), indent=1)
