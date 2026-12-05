"""Two checks on the fitted interaction strength F (six gases, 10 to 70 K, full form).

1. The crossover function t. Our transcription of t (zna_full.t_cross) reproduces the printed x ln x term
   of its small-x limit (Zala, Narozhny and Aleiner 2001, Eq. 2.17) but not its linear term; they differ
   by (pi/3) ln(1+F)/(1+F). The released fit uses the transcribed t and gives t = f as a bracket. Here t is
   forced to the printed linear term by adding 1.5 (1+F) ln(1+F) Ht(u,F) to the h4 term, which reproduces
   the printed small-x limit; it is ad hoc (it makes t exceed 1 at intermediate x), so it only widens the
   bracket. Fits with standard collisions and with the two spin-flip settings.
1b. The single-coefficient reading. The printed integral (with h_1 ... h_5 as printed, checked against the
   arXiv text) and the printed small-x constants gamma_2, gamma_3 of the same paper cannot both hold: the
   integral gives a linear coefficient that differs from the printed gamma_2 by (pi/3) ln(1+F)/(1+F). Changing
   one coefficient removes the difference exactly: either gamma_3 should read -(5/2 - 5F) ln(1+F)/F (then the
   integral, 't_int', is right) or h_5 should contain (1/2 - F/2)(1+F)^2 instead of (1/2 - 2F)(1+F)^2 (then the
   printed expansion is right; 't_alt' here). Both readings are fitted; t = f stays as the outer bracket.
1c. The heavy-hole mass. Cyclotron resonance in a GaN/AlN hole gas gives 2.6 +- 0.2 m_0 for the heavy holes
   (J. Wang et al., Appl. Phys. Lett. 126, 213102 (2025)) against 1.92 +- 0.16 m_0 from quantum oscillations
   (Chang et al. 2026), 1.61 +- 0.20 m_0 from photoemission (Della Valle et al., Commun. Mater. 7, 225 (2026))
   and our six-band 1.85 to 1.9 m_0. The six gases are refitted with every Fermi energy scaled by 1.9/m for
   m = 2.6 and 1.61 ('--mass').
2. Thermal light holes in the conductance. Two parabolic bands with the six-band masses and an edge
   offset set by the six-band light-hole share; the light share at each temperature and density, with
   light holes r times more mobile than heavy ones (r = 2 and 4.5), multiplies the conductance by
   1 + f (r - 1). Does F move?
usage: python3 scripts/run_bracket_checks.py [--alt-only | --alt-only --mass] -> results/bracket_checks.json
(about 1 hour for all; the flags rerun one part and keep the rest)"""
import json
import os
import sys
import warnings

import numpy as np
from scipy.optimize import brentq

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_full_interaction as fi  # noqa: E402
import run_microscopic as rm  # noqa: E402
import run_scaling_theory as st  # noqa: E402
import zna_full as z  # noqa: E402

R = os.path.join(HERE, "..", "results")
SH = json.load(open(os.path.join(R, "sixband_shares.json")))
KEY = {"D": "Zheng D", "E": "Zheng E / Ng", "P1": "Patelli 860C", "P2": "Patelli 860C",
       "P3": "Patelli 860C", "P4": "Patelli 860C"}
r3 = fi.r3


def t_forced(x, F):
    u = 2 * x * z._Z
    xz = x * z._Z
    H = z._H(u)
    Ht = z._Ht
    h1 = Ht(u, 1 + 2 * F) * (5 + 6 * F - 4 * (2 + 3 * F) * H)
    h2 = h1 + Ht(u, F) * (-0.5 * (1 + F) + F * u * u * (0.5 - (1 + F) * Ht(u, F)))
    h3 = Ht(u, 1 + 2 * F) * (-1 - 2 * F + (2 + 3 * F) * H) + F / 2 * Ht(u, F) * (1 + F * u * u * Ht(u, F))
    h5 = (2 * F - 1) * Ht(u, 1 + 2 * F) + Ht(u, F) ** 2 * ((0.5 - 2 * F) * (1 + F) ** 2 - F * F * u * u * (0.5 + 2 * F))
    h4 = Ht(u, F) * ((5 * F - 3) / 2 + (1 - F * F) / F * np.log1p(F)) + h5 * (1 + F) / F * np.log1p(F)
    h4 = h4 + 1.5 * np.log1p(F) * (1 + F) * Ht(u, F)
    b = ((xz / np.pi) * ((H + h1) * np.log(2) + h4) + (1 / np.pi) * (1 + H + u * u * h3) * np.arctan(1 / u)
         + (xz / (2 * np.pi)) * (0.5 + H + h2) * np.log1p(1 / u ** 2) + (2 / np.pi) * np.arctan(u) - 1)
    return 8 / 3 * np.trapezoid(z._K * b, z._Z)


def t_alt(x, F):
    """Integral of Eq. (3.43) with h_5 = (2F - 1) Ht(u; 1+2F) + Ht(u; F)^2 [(1/2 - F/2)(1+F)^2 - F^2 u^2 (1/2 + 2F)]."""
    u = 2 * x * z._Z
    xz = x * z._Z
    H = z._H(u)
    Ht = z._Ht
    h1 = Ht(u, 1 + 2 * F) * (5 + 6 * F - 4 * (2 + 3 * F) * H)
    h2 = h1 + Ht(u, F) * (-0.5 * (1 + F) + F * u * u * (0.5 - (1 + F) * Ht(u, F)))
    h3 = Ht(u, 1 + 2 * F) * (-1 - 2 * F + (2 + 3 * F) * H) + F / 2 * Ht(u, F) * (1 + F * u * u * Ht(u, F))
    h5 = (2 * F - 1) * Ht(u, 1 + 2 * F) + Ht(u, F) ** 2 * ((0.5 - 0.5 * F) * (1 + F) ** 2 - F * F * u * u * (0.5 + 2 * F))
    h4 = Ht(u, F) * ((5 * F - 3) / 2 + (1 - F * F) / F * np.log1p(F)) + h5 * (1 + F) / F * np.log1p(F)
    b = ((xz / np.pi) * ((H + h1) * np.log(2) + h4) + (1 / np.pi) * (1 + H + u * u * h3) * np.arctan(1 / u)
         + (xz / (2 * np.pi)) * (0.5 + H + h2) * np.log1p(1 / u ** 2) + (2 / np.pi) * np.arctan(u) - 1)
    return 8 / 3 * np.trapezoid(z._K * b, z._Z)


def part_t_alt():
    out = {"limit_check": {}, "values_t_int_t_alt_f": {}}
    for F in (-0.45, -0.3, 0.3):
        xs = np.array([1e-5, 3e-5, 1e-4, 3e-4])
        ts = np.array([t_alt(v, F) for v in xs])
        c = np.linalg.lstsq(np.vstack([xs, xs * np.log(xs)]).T, ts - 1, rcond=None)[0]
        lin, xlog = printed_small_x(F)
        out["limit_check"]["%.2f" % F] = {"fitted_linear_and_xlnx": [r3(c[0]), r3(c[1])], "printed": [r3(lin), r3(xlog)]}
        out["values_t_int_t_alt_f"]["%.2f" % F] = {str(x): [r3(float(z.t_cross(x, F))), r3(t_alt(x, F)), r3(float(z.f_cross(x)))]
                                                   for x in (0.03, 0.1, 0.3, 1.0, 3.0, 10.0)}
    old = z._TT.copy()
    z._TT = np.array([[t_alt(np.exp(v), F if abs(F) > 1e-6 else 1e-6) for v in z._LX] for F in z._FG])
    ext = st.curves((10.0, 70.0), 56.0)
    for lab, kw in (("standard collisions", {}), ("spin flips 0.15/0.40", dict(alpha=0.40, smag=0.15)),
                    ("spin flips 0.10/0.15", dict(alpha=0.15, smag=0.10))):
        o = fi.fit(ext, rm.MET, mode="full", **kw)[0]
        out[lab] = {"F": o["F"], "rms_lnR": o["rms_lnR"], "alpha_meV_nm": o["alpha_meV_nm"]}
        print("t_alt", lab, out[lab], flush=True)
    z._TT = old
    return out


def part_mass(m=2.6):
    ext = st.curves((10.0, 70.0), 56.0)
    old = dict(rm.EF)
    try:
        for n in rm.MET:
            rm.EF[n] *= 1.9 / m
        o = fi.fit(ext, rm.MET, mode="full")[0]
    finally:
        rm.EF.update(old)
    return {"F": o["F"], "rms_lnR": o["rms_lnR"], "alpha_meV_nm": o["alpha_meV_nm"], "g_D": o["g_D"]}


def printed_small_x(F):
    a = 1 / (1 + F)
    g3 = 1 - (5 * F - 3) / (1 + F) - (2.5 - 2 * F) * np.log1p(F) / F
    g2 = (0.9375482543158437 / (3 * np.pi) * (3 + a) - np.pi * g3 / (9 * (1 + F))
          + np.pi / 18 * (0.5772156649015329 * (3 + a) + np.log(2) * (1 + 3 * a)))
    return -g2, np.pi / 18 * (3 + a)


def part_t():
    out = {"limit_check": {}}
    for F in (-0.37, 0.3):
        xs = np.array([1e-5, 3e-5, 1e-4, 3e-4])
        ts = np.array([t_forced(v, F) for v in xs])
        c = np.linalg.lstsq(np.vstack([xs, xs * np.log(xs)]).T, ts - 1, rcond=None)[0]
        lin, xlog = printed_small_x(F)
        out["limit_check"]["%.2f" % F] = {"fitted_linear_and_xlnx": [r3(c[0]), r3(c[1])],
                                          "printed": [r3(lin), r3(xlog)]}
    out["t_forced_vs_f_at_F_-0.45"] = {str(x): [r3(t_forced(x, -0.45)), r3(float(z.f_cross(x)))] for x in (0.1, 0.3, 1.0, 3.0)}
    old = z._TT.copy()
    z._TT = np.array([[t_forced(np.exp(v), F if abs(F) > 1e-6 else 1e-6) for v in z._LX] for F in z._FG])
    ext = st.curves((10.0, 70.0), 56.0)
    for lab, kw in (("standard collisions", {}), ("spin flips 0.15/0.40", dict(alpha=0.40, smag=0.15)),
                    ("spin flips 0.10/0.15", dict(alpha=0.15, smag=0.10))):
        o = fi.fit(ext, rm.MET, mode="full", **kw)[0]
        out[lab] = {"F": o["F"], "rms_lnR": o["rms_lnR"]}
        print(lab, out[lab], flush=True)
    z._TT = old
    return out


def light_share_fn(n):
    s = SH[KEY[n]]
    mh, ml, fl, p0 = s["m_heavy"], s["m_light"], s["light_share"], s["p"] * 1e-14
    c = np.pi * 76.2
    ef = c * (1 - fl) * p0 / mh
    delta = ef - c * fl * p0 / ml
    p = rm.PDEN[n] * 1e-14

    def share(T):
        kT = rm.KB * T
        nh = lambda mu: mh / c * kT * np.log1p(np.exp(mu / kT))
        nl = lambda mu: ml / c * kT * np.log1p(np.exp((mu - delta) / kT))
        mu = brentq(lambda m: nh(m) + nl(m) - p, -200, 200)
        return nl(mu) / p
    return share


def part_light():
    share = {n: light_share_fn(n) for n in rm.MET}
    out = {"light_share_10K_70K": {n: [r3(share[n](10.0)), r3(share[n](70.0))] for n in rm.MET}}
    orig = fi.model_R
    ext = st.curves((10.0, 70.0), 56.0)
    for r in (2.0, 4.5):
        def model_R(name, Ts, gd, F, alpha, klc=None, _r=r, **kw):
            f = np.array([share[name](T) for T in Ts])
            return orig(name, Ts, gd, F, alpha, klc=klc, **kw) / (1 + f * (_r - 1))
        fi.model_R = model_R
        try:
            o = fi.fit(ext, rm.MET, mode="full")[0]
        finally:
            fi.model_R = orig
        out["r=%.1f" % r] = {"F": o["F"], "rms_lnR": o["rms_lnR"]}
        print(r, out["r=%.1f" % r], flush=True)
    return out


def main():
    f = os.path.join(R, "bracket_checks.json")
    out = json.load(open(f)) if os.path.exists(f) else {}
    if "--alt-only" not in sys.argv:
        out["t_forced_to_printed_small_x_limit"] = part_t()
        out["thermal_light_holes_in_conductance"] = part_light()
    if "--mass" in sys.argv:
        for m in (2.6, 1.61):
            out["heavy_mass_%s" % m] = part_mass(m)
            print(m, out["heavy_mass_%s" % m], flush=True)
    else:
        out["t_alt_h5_single_coefficient"] = part_t_alt()
    json.dump(out, open(f, "w"), indent=1)


if __name__ == "__main__":
    main()
