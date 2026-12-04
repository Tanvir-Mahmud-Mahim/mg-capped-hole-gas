"""Scaling description of the crossover, fitted to all eight low-temperature R(T) curves at once.

Near a two-dimensional metal-insulator transition the sheet resistance takes the standard scaling form
(Kravchenko et al., Phys. Rev. B 51, 7038 (1995); Coleridge et al., Phys. Rev. B 56, R12764 (1997))
    R(T) = R_c exp(A T^(-1/(z nu))),
with one critical resistance R_c and one exponent product z nu shared by all samples, and one
amplitude A per sample (A > 0 insulating side, A < 0 metallic side; A is proportional to the
distance from the transition). Curves: B to E from Zhang et al. Fig. 3(b) (digitized, 20 to 70 K),
P1 to P4 from the printed tables of Patelli et al. (up to 56 K, above which phonons grow).
Reported: the best fit, leave-one-curve-out values, other temperature windows, R_c held at the
noninteracting spin-orbit value (1.42 e^2/h, Markos and Schweitzer 2006), z nu held at 2 x 2.73
(noninteracting spin-orbit class with the length set by phase breaking, tau_phi ~ 1/T), at 1
(simple activation) and at other values, and the rms profile against z nu. Last, 10 to 70 K with a
temperature-independent parallel conductance for B and C (the defect-band path that Zhang et al.
report below about 20 K), one extra parameter for each of the two curves.
usage: python3 scripts/run_scaling_theory.py -> results/scaling_fit.json"""
import json
import os

import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "..", "results")
RT = json.load(open(os.path.join(HERE, "..", "data", "zhang2026_fig3b_RT_digitized.json")))
SAMP = json.load(open(os.path.join(HERE, "..", "data", "samples.json")))
H_E2 = 25812.807
G = {"B": 0.587, "C": 0.359, "D": 1.04, "E": 1.64, "P1": 1.89, "P2": 1.56, "P3": 2.26, "P4": 1.65}


def r3(x):
    return float("%.3g" % x)


def curves(tz=(20.0, 70.0), tp=56.0):
    out = {}
    for k in ("B", "C", "D", "E"):
        a = np.array(RT[k])
        out[k] = a[(a[:, 0] >= tz[0]) & (a[:, 0] <= tz[1])]
    pt = SAMP["Patelli_SI_tables"]
    for lab, key in (("P1", "pristine"), ("P2", "780C"), ("P3", "860C"), ("P4", "900C")):
        a = np.array(pt[key])
        out[lab] = a[a[:, 0] <= tp]
    return out


def fit(cur, names, rc=None, x=None):
    def unpack(p):
        i = 0
        xx = x if x is not None else p[i]
        i += x is None
        rr = rc if rc is not None else np.exp(p[i])
        i += rc is None
        return xx, rr, p[i:]

    def resid(p):
        xx, rr, amp = unpack(p)
        return np.concatenate([np.log(cur[n][:, 1] / rr) - amp[j] * cur[n][:, 0] ** (-xx) for j, n in enumerate(names)])
    p0 = ([0.5] if x is None else []) + ([np.log(16000.0)] if rc is None else []) + [0.0] * len(names)
    res = least_squares(resid, p0)
    xx, rr, amp = unpack(res.x)
    return {"z_nu": r3(1 / xx), "R_c_ohm": r3(rr), "g_c": r3(H_E2 / rr), "rms_lnR": r3(np.sqrt(np.mean(res.fun ** 2))),
            "n_points": int(res.fun.size), "A": {n: r3(a) for n, a in zip(names, amp)}}


def fit_parallel(cur, names):
    """Scaling law plus a constant parallel conductance G_p for B and C: R = 1 / (1/R_scaling + G_p)."""
    def resid(p):
        x, rc, amp, gp = p[0], np.exp(p[1]), p[2:2 + len(names)], np.exp(p[2 + len(names):])
        out = []
        for j, n in enumerate(names):
            rr = rc * np.exp(amp[j] * cur[n][:, 0] ** (-x))
            if n in ("B", "C"):
                rr = 1.0 / (1.0 / rr + gp[("B", "C").index(n)])
            out.append(np.log(rr / cur[n][:, 1]))
        return np.concatenate(out)
    p0 = [0.66, np.log(17000.0)] + [0.0] * len(names) + [np.log(1 / 2e5), np.log(1 / 2e6)]
    res = least_squares(resid, p0)
    return {"z_nu": r3(1 / res.x[0]), "g_c": r3(H_E2 / np.exp(res.x[1])), "rms_lnR": r3(np.sqrt(np.mean(res.fun ** 2))),
            "n_points": int(res.fun.size), "R_parallel_kOhm": {"B": r3(np.exp(-res.x[-2]) / 1e3), "C": r3(np.exp(-res.x[-1]) / 1e3)}}


def main():
    cur = curves()
    names = list(cur)
    out = {"best": fit(cur, names)}
    out["best"]["g_at_minimum"] = G
    out["leave_one_out"] = {n: {k: v for k, v in fit(cur, [m for m in names if m != n]).items() if k in ("z_nu", "g_c")}
                            for n in names}
    win = {}
    for tz, tp in (((15.0, 70.0), 80.0), ((25.0, 60.0), 48.0), ((20.0, 80.0), 80.0), ((10.0, 70.0), 56.0)):
        c = curves(tz, tp)
        f = fit(c, list(c))
        win["Zheng %g-%g K, Patelli <= %g K" % (tz[0], tz[1], tp)] = {k: f[k] for k in ("z_nu", "g_c", "rms_lnR")}
    out["windows"] = win
    f = fit(cur, names, rc=H_E2 / 1.42)
    out["R_c_fixed_at_1.42"] = {k: f[k] for k in ("z_nu", "rms_lnR")}
    fixed = {}
    for zv in (1.0, 1.2, 1.4, 1.5, 1.6, 1.8, 2.0, 2.5, 3.0, 5.46):
        f = fit(cur, names, x=1 / zv)
        fixed["%g" % zv] = {k: f[k] for k in ("g_c", "rms_lnR")}
    out["z_nu_fixed"] = fixed
    c = curves((10.0, 70.0), 56.0)
    out["parallel_path_10_70K"] = fit_parallel(c, list(c))
    for k, v in out.items():
        print(k, v)
    json.dump(out, open(os.path.join(R, "scaling_fit.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
