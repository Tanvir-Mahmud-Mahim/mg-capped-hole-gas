"""What a single-field Hall measurement reports for a two-band hole gas.

For two bands of densities p_i and mobilities mu_i at low field (mu_i B << 1):
    p_Hall  = (sum p_i mu_i)^2 / sum p_i mu_i^2,
    mu_Hall = sum p_i mu_i^2 / sum p_i mu_i.
Inputs: six-band light-hole shares (results/sixband_shares.json) and band mobilities of
the transport model (results/g_breakdown.json, all scatterers, Erginsoy x1 and x2); for
comparison the measured light/heavy mobility ratio of the undoped GaN/AlN gas
(about 1900/400 at 3 K, Chang et al., arXiv:2501.16213).
Also reports mu*B at 9 T, which decides whether a two-carrier fit is possible at all.
usage: python3 scripts/run_hall_bias.py -> results/hall_bias.json
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "..", "results")
bd = json.load(open(os.path.join(R, "g_breakdown.json")))


def hall(fs, mus):
    s1 = sum(f * m for f, m in zip(fs, mus))
    s2 = sum(f * m * m for f, m in zip(fs, mus))
    return s1 * s1 / s2, s2 / s1      # p_Hall / p, mu_Hall


out = {}
for name, d in bd.items():
    lh = d["light_share"]
    for lab in ("all (Erginsoy x1)", "all (Erginsoy x2)"):
        mus = d[lab]["mu"]
        fs = [1 - lh] + ([lh] if len(mus) > 1 else [])
        ph, mh = hall(fs, mus)
        mud = sum(f * m for f, m in zip(fs, mus))
        out.setdefault(name, {})[lab] = {"pHall_over_p": ph, "mu_Hall": mh, "mu_drift": mud,
                                         "muB_9T_max": max(mus) * 1e-4 * 9}
        print("%-14s %-18s p_Hall/p=%.3f  mu_Hall=%5.1f  mu_drift=%5.1f  max(mu B) at 9 T=%.3f"
              % (name, lab, ph, mh, mud, max(mus) * 1e-4 * 9))
# undoped GaN/AlN reference with the measured ratio, light share 0.17 (8.0 and 38 x 1e12 in Chang)
fs = [38.0 / 46.0, 8.0 / 46.0]
ph, mh = hall(fs, [400.0, 1900.0])
out["GaN/AlN (Chang ratio)"] = {"pHall_over_p": ph, "mu_Hall": mh, "muB_9T_max": 1900e-4 * 9}
print("GaN/AlN with the measured mobilities: p_Hall/p=%.3f  mu_Hall=%.0f  mu B at 9 T=%.2f" % (ph, mh, 1900e-4 * 9))
json.dump(out, open(os.path.join(R, "hall_bias.json"), "w"), indent=1)
