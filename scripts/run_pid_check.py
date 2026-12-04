"""Could Mg-rich pyramidal inversion domains (PIDs) supply the missing scattering of D and E?

Literature (MOCVD GaN): PIDs appear from about 1e19 (Persson et al., Sci. Rep. 12, 17987 (2022)) to
2.4e19 cm^-3 Mg; none up to 1.6e19; at 6.7e19 cm^-3 they are 5.4 nm wide at 1.9 to 8.9e16 cm^-3
(Papamichail et al., J. Appl. Phys. 131, 185704 (2022)).
Each PID is taken, generously, as an impenetrable disc of its full width (exact 2D partial waves,
tan delta_m = J_m(ka) / Y_m(ka)) scattering the heavy holes at the Fermi level. The density needed
to bring the all-allowance quantum-limit g of results/closure.json to the Drude target (with
phonons) is converted to a volume density in the slab where a PID would cut the gas (PID width
plus 1.8 nm gas thickness).
usage: python3 scripts/run_pid_check.py -> results/pid_check.json"""
import json
import os

import numpy as np
from scipy.special import jv, yv

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "..", "results")
CL = json.load(open(os.path.join(R, "closure.json")))
SH = json.load(open(os.path.join(R, "sixband_shares.json")))
WIDTH, SLAB = 5.4e-9, 7.2e-7                       # m, cm
LIT_MAX, LIT_MIN = 8.9e16, 1.9e16                   # cm^-3 at 6.7e19 Mg


def r3(x):
    return float("%.3g" % x)


def sigma_disc(k, a, M=40):
    m = np.arange(M)
    d = np.arctan(jv(m, k * a) / yv(m, k * a))
    return 4 / k * np.sum(np.sin(d[:-1] - d[1:]) ** 2)


out = {"width_nm": WIDTH * 1e9, "slab_nm": SLAB * 1e7}
for key in ("Zheng D", "Zheng D AlN below", "Zheng E / Ng"):
    name = key.replace(" AlN below", "")
    c = CL[key]
    p = {"Zheng D": 9.6e12, "Zheng E / Ng": 1.2e13}[name]
    n_h = (1 - SH[name]["light_share"]) * p * 1e4
    k = np.sqrt(2 * np.pi * n_h)
    s = sigma_disc(k, WIDTH / 2)
    g_all = c["g_limit_all_allowances"]
    row = {"ka": r3(k * WIDTH / 2), "sigma_tr_nm": r3(s * 1e9), "g_all_allowances": g_all}
    for t in c["drude_target_with_phonons"]:
        need = 1 / t - 1 / g_all
        n2 = max(need, 0) * 2 * np.pi * p * 1e4 / (k * s) / 1e4
        row["target %.3g" % t] = {"PIDs_needed_cm2": r3(n2), "PIDs_needed_cm3": r3(n2 / SLAB),
                                  "over_literature_at_6.7e19": [r3(n2 / SLAB / LIT_MAX), r3(n2 / SLAB / LIT_MIN)]}
    out[key] = row
    print(key, row)
json.dump(out, open(os.path.join(R, "pid_check.json"), "w"), indent=1)
