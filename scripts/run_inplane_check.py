"""A field in the plane of the gas as a test of spin flips on the neutral Mg.

A field B along the gas does almost nothing to the orbits of holes in a gas only 1.8 nm thick, and the heavy
holes of wurtzite have almost no Zeeman splitting for a field perpendicular to c (the Gamma9 states
J_z = +-3/2 do not couple through J_x or J_y). The neutral Mg, however, carry the spin of their bound hole,
and in thin Mg-doped GaN films its g-factor is close to 2 in every direction (g_perp = 1.99 to 2.01, g_par =
2.06 to 2.08 for films with 5e19 to 1.5e20 cm^-3; g_perp = 0.28 in unstrained free-standing crystals; Sunay et
al., J. Phys.: Condens. Matter 31, 345702 (2019)). An in-plane field therefore aligns the Mg spins and freezes
the spin flips, without touching the holes. If the phase of the holes is broken by these flips, the
interference correction grows and the gas becomes more resistive; if it is broken by hole collisions only,
nothing happens.

The rates follow Kashuba, Glazman and Fal'ko, Phys. Rev. B 93, 045206 (2016), Eqs. (8), (9) and (11), for
spin-1/2 defects (M_1 = 2P/3, M_2 = 1/3, P = tanh(g_i mu_B B / 2 k T)), with the defect g-factor g_i, the hole
g-factor g_e = 0 (Omega_B = (g_e - g_i) mu_B B / hbar) and energies eps_sigma = eps - sigma g_i mu_B B:
  1/tau_{1,+-1} = [1 - M_2 -+ M_1 (1 - 2 n_F(eps_-+))] / tau_s + 1/tau_T
  1/tau_{0,+-}  = [1 + M_2 - M_1 (n_F(eps_+) - n_F(eps_-))] / tau_s +- sqrt(1/tau_{1,+1} tau_{1,-1} - Omega_B^2) + 1/tau_T
(in the square root only the spin-flip parts of 1/tau_{1,+-1}, without 1/tau_T, as their zero-field limit
1/tau_{0,+} = 2/tau_s + 1/tau_T, 1/tau_{0,-} = 2/(3 tau_s) + 1/tau_T requires)
  delta g = (1/2 pi) int d eps sum_alpha (-n_F'(eps_alpha)) [L(tau_{1,alpha}) + A_alpha (L(tau_{0,-}) - L(tau_{0,+}))]
with A_alpha = (1/tau_{1,alpha} - 1/tau_T) / (1/tau_{0,+} - 1/tau_{0,-}) and, as in our model, L(t) = ln(1 + t/tau)
(the cut-off at the momentum time); the sign is that of Eq. (2) there (singlet +, triplets -), i.e. delta g is
the (negative) interference correction. Complex rates (Omega_B above the spin-flip rate) are handled in complex
arithmetic; the result is real. At B = 0 this gives the singlet x + 2s and triplet x + 2s/3 of our model.
Spin-orbit coupling (tau/tau_so below 0.01 with the spin flips, against s = 0.1 to 0.15) is left out here.
1/tau_T is the collision rate of the fitted model at each T, held fixed in field.

Fits: the six gases (10 to 70 K, all refinements) with spin flips r = tau/tau_s = 0.10 (alpha 0.15) and 0.15
(alpha 0.40). For D, E and P3: g(B) - g(0) at T = 2, 4 and 10 K for B = 1 to 14 T, for g_i = 2.0 and 0.28.
The 2 and 4 K values extrapolate the model below the fitted range (10 K and up).
The in-plane orbital effect, hbar/tau_B ~ D (e B d)^2 / hbar with d ~ 0.6 nm the rms width, is also reported,
and its effect on g for the fits without spin flips (the only in-plane effect left there).
For a perpendicular field (along c) at 10 K: the orbital effect and the Mg-spin alignment (g_i = 2.07)
together, for a hole g-factor along c of 0, 2.07 or 4 (not measured), and an upper bound of the hole Zeeman
effect on the interaction term (two of the three triplet channels removed). Finally the in-plane numbers
with the spin-flip fits redone with the full interaction correction (run_full_interaction.py).
usage: python3 scripts/run_inplane_check.py -> results/inplane_check.json (about 6 min)"""
import json
import os
import sys

import numpy as np
from scipy.special import digamma

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_microscopic as rm  # noqa: E402
import run_microscopic_ext as x  # noqa: E402
import run_scaling_theory as st  # noqa: E402

R = os.path.join(HERE, "..", "results")
KB_MEV, MUB_MEV = 0.08617333, 0.05788382        # meV/K, meV/T
HB, QE, M0 = 1.054571817e-34, 1.602176634e-19, 9.1093837015e-31
FULL = dict(loops=True, shape="3.5")


def r3(v):
    return float("%.3g" % v)


def nF(e):
    return 0.5 * (1 - np.tanh(e / 2))


def mdnF(e):                       # -dn_F/de, e in units of k T
    return 0.25 / np.cosh(e / 2) ** 2


def delta_g(B, T, x_tau, s, gi, ef_meV, gd, ge=0.0, b_orb=0.0):
    """Interference correction (units of e^2/h) with spin-1/2 defects polarized by an in-plane field.
    Rates in units of 1/tau: collisions x_tau = tau/tau_phi, spin flips s = tau/tau_s."""
    kT = KB_MEV * T
    hb_tau = 2 * ef_meV / gd                       # hbar/tau in meV
    z = gi * MUB_MEV * B / kT                      # Zeeman energy of the Mg spin over k T
    P = np.tanh(z / 2)
    M1, M2 = 2 * P / 3, 1 / 3
    Om = abs(ge - gi) * MUB_MEV * B / hb_tau       # |g_e - g_i| mu_B B in units of hbar/tau
    e = np.linspace(-40, 40, 4001)
    ep, em = e - z, e + z                          # eps_+ = eps - g mu B, eps_- = eps + g mu B
    t1p = (1 - M2 - M1 * (1 - 2 * nF(em))) * s + x_tau
    t1m = (1 - M2 + M1 * (1 - 2 * nF(ep))) * s + x_tau
    base = (1 + M2 - M1 * (nF(ep) - nF(em))) * s + x_tau
    root = np.sqrt(((t1p - x_tau) * (t1m - x_tau) - Om ** 2).astype(complex))   # spin parts only, so that B = 0 gives x + 2s and x + 2s/3
    t0p, t0m = base + root, base - root

    def Lr(rate):
        if b_orb <= 0:
            return np.log(1 + 1 / rate)
        # perpendicular field: psi(1/2 + (1 + t)/b) - psi(1/2 + t/b), t the decay rate in units of 1/tau
        return digamma(0.5 + (1 + rate) / b_orb) - digamma(0.5 + rate / b_orb)
    out = 0.0
    for alpha, w, t1 in ((+1, mdnF(ep), t1p), (-1, mdnF(em), t1m)):
        A = (t1 - x_tau) / (t0p - t0m)
        integrand = Lr(t1) + A * (Lr(t0m) - Lr(t0p))
        out += np.trapezoid(w * integrand, e)
    # Eq. (2) of Kashuba et al.: singlet enters with +, triplets with -; the bracket above is
    # triplet(m=+-1) + [triplet(m=0) - singlet] weights, so the correction is minus it
    return float(np.real(-out / (2 * np.pi)))


def check_zero_field():
    """At B = 0 the formula must reduce to our model's -(1/pi)[1.5 ln(1+1/(x+2s/3)) - 0.5 ln(1+1/(x+2s))]."""
    rows = []
    for xx, s in ((0.03, 0.1), (0.06, 0.15), (0.2, 0.0)):
        ours = -(1 / np.pi) * (1.5 * np.log1p(1 / (xx + 2 * s / 3)) - 0.5 * np.log1p(1 / (xx + 2 * s)))
        kgf = delta_g(1e-9, 10.0, xx, max(s, 1e-12), 2.0, 12.0, 2.0)
        rows.append({"x": xx, "s": s, "ours": r3(ours), "Kashuba_form": r3(kgf)})
    return rows


def full_form_check():
    """The in-plane numbers with the spin-flip fits redone with the full interaction correction
    (run_full_interaction.py; triplet crossover function from the integral or set to the singlet one)."""
    import run_full_interaction as fi
    ext = st.curves((10.0, 70.0), 56.0)
    res = {}
    for tv in ("t_int", "t_f"):
        for r, a in ((0.10, 0.15), (0.15, 0.40)):
            o, p = fi.fit(ext, rm.MET, alpha=a, smag=r, mode="full", tvar=tv)
            F, gds = p[0], p[3]
            row = {"F": o["F"], "rms_lnR": o["rms_lnR"]}
            for n in ("D", "E", "P3"):
                so = rm.tau_so_ratio(n, gds[n], a)
                for T in (10.0, 4.0, 2.0):
                    xx = 1 / fi.g_full(T, rm.EF[n], gds[n], F, so=so, smag=r, mode="full", tvar=tv)[1]
                    d0 = delta_g(1e-9, T, xx, r, 2.0, rm.EF[n], gds[n])
                    row["%s_T%.0f_dg_9T" % (n, T)] = r3(delta_g(9.0, T, xx, r, 2.0, rm.EF[n], gds[n]) - d0)
            res["%s, r=%.2f, alpha=%.2f" % (tv, r, a)] = row
            print(row, flush=True)
    return res


def main():
    ext = st.curves((10.0, 70.0), 56.0)
    out = {"zero_field_check": check_zero_field()}
    print(out, flush=True)
    cases = {"r=0.10, alpha=0.15": (0.15, 0.10), "r=0.15, alpha=0.40": (0.40, 0.15)}
    res = {}
    for lab, (a, r) in cases.items():
        o, p, _ = x.fit(ext, rm.MET, alpha=a, ph=1.0, smag=r, **FULL)
        F, gds = p[0], p[4]
        row = {"F": o["F"], "rms_lnR": o["rms_lnR"], "samples": {}}
        for n in ("D", "E", "P3"):
            gd, ef, kf = gds[n], rm.EF[n], rm.KF[n]
            so = rm.tau_so_ratio(n, gd, a)
            srow = {"g_D": r3(gd), "hbar_over_tau_meV": r3(2 * ef / gd), "hbar_over_tau_s_meV": r3(r * 2 * ef / gd)}
            for T in (2.0, 4.0, 10.0):
                gm, tpt, _, _ = x.g_model(T, ef, gd, F, so=so, smag=r, **FULL)
                xx = 1 / tpt
                for gi in (2.0, 0.28):
                    d0 = delta_g(1e-9, T, xx, r, gi, ef, gd)
                    srow["T%.0f_gi%.2f" % (T, gi)] = {
                        "g_model": r3(gm), "tau_over_tau_phi": r3(xx),
                        "dg": {str(B): r3(delta_g(B, T, xx, r, gi, ef, gd) - d0) for B in (1, 2, 5, 9, 14)}}
            # in-plane orbital rate for a gas of rms width ~0.6 nm (90 per cent within 1.4 nm), 9 T
            v = HB * kf * 1e9 / (1.9 * M0)
            l = gd / kf * 1e-9
            D = v * l / 2
            d = 0.6e-9
            srow["inplane_orbital_rate_meV_at_9T"] = r3(D * (QE * 9 * d) ** 2 / HB / QE * 1e3)
            # perpendicular field (along c): orbital effect and Mg-spin alignment together (Kashuba et al.
            # Eq. (12) structure), g_i = 2.07 (g_par of thin films), hole g-factor along c unknown: 0, 2.07, 4
            Btr = HB / (2 * QE * l ** 2)
            gm10, tpt10, _, _ = x.g_model(10.0, ef, gd, F, so=so, smag=r, **FULL)
            x10 = 1 / tpt10
            perp = {}
            for ge in (0.0, 2.07, 4.0):
                d0 = delta_g(1e-9, 10.0, x10, r, 2.07, ef, gd, ge=ge)
                perp["ge%.2f" % ge] = {str(B): r3(delta_g(B, 10.0, x10, r, 2.07, ef, gd, ge=ge, b_orb=B / Btr) - d0)
                                      for B in (9, 14)}
            d0 = delta_g(1e-9, 10.0, x10, r, 2.07, ef, gd)
            perp["orbital_only"] = {str(B): r3(delta_g(1e-9, 10.0, x10, r, 2.07, ef, gd, b_orb=B / Btr) - d0)
                                    for B in (9, 14)}
            # upper bound of the hole Zeeman effect on the interaction term at 10 K: two of the three triplet
            # channels removed, K -> 1 + F/(1 + F), change g (kT/E_F) (-2F/(1+F)) (raises g)
            perp["interaction_zeeman_upper_bound"] = r3(gm10 * KB_MEV * 10.0 / ef * (-2 * F / (1 + F)))
            srow["perpendicular_10K"] = perp
            row["samples"][n] = srow
        res[lab] = row
        print(lab, json.dumps(row)[:600], flush=True)
    out["inplane_magnetoconductance"] = res
    # without spin flips the in-plane field acts only through the orbital rate (hole g_perp ~ 0): its effect
    # on g for the no-flip fits (standard rate, and collisions 4 and 8 times faster)
    def corr(xx, y, s):
        return -(1 / np.pi) * (1.5 * np.log1p(1 / (xx + 4 * y / 3 + 2 * s / 3)) - 0.5 * np.log1p(1 / (xx + 2 * s)))
    nof = {}
    for lab, (a, c) in {"standard rate": (None, 1.0), "c_phi=4, alpha=1.5": (1.5, 4.0),
                        "c_phi=8, alpha=2": (2.0, 8.0)}.items():
        o, p, _ = x.fit(ext, rm.MET, alpha=a, ph=1.0, cphi=c, **FULL)
        F, aa, gds = p[0], p[1], p[4]
        rr = {}
        for T in (4.0, 10.0):
            for B in (9, 14):
                vals = []
                for n in ("D", "E", "P3"):
                    gd, ef, kf = gds[n], rm.EF[n], rm.KF[n]
                    so = rm.tau_so_ratio(n, gd, aa)
                    y = 0.0 if not np.isfinite(so) else 1 / so
                    v = HB * kf * 1e9 / (1.9 * M0)
                    D = v * (gd / kf * 1e-9) / 2
                    dx = D * (QE * B * 0.6e-9) ** 2 / HB / QE * 1e3 / (2 * ef / gd)
                    gm, tpt, _, _ = x.g_model(T, ef, gd, F, so=so, cphi=c, **FULL)
                    vals.append(corr(1 / tpt + dx, y, 0.0) - corr(1 / tpt, y, 0.0))
                rr["T%.0f_B%d" % (T, B)] = [r3(min(vals)), r3(max(vals))]
        nof[lab] = rr
    out["no_flips_inplane_orbital_dg"] = nof
    print(nof, flush=True)
    out["with_full_interaction_term"] = full_form_check()
    json.dump(out, open(os.path.join(R, "inplane_check.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
