"""A microscopic model of the crossover, built only from standard theory, fitted to the measured curves.

Ingredients (each is established theory; here they are used at g of 1 to 3 and T up to 0.6 T_F, the edge
of where they are controlled):
1. Holes at energy E have the Drude conductance g_D E / E_F (short-range centres, energy-independent
   scattering time tau, as found for these gases in earlier scripts). At fixed density the thermal
   average of this is exactly g_D at any T, so all temperature dependence comes from items 2 to 4.
2. Quantum interference with spin-orbit coupling, Hikami-Larkin-Nagaoka at zero field:
   delta g = (1/pi) [ (3/2) ln(x + 4y/3) - (1/2) ln x ],  x = tau/tau_phi, y = tau/tau_so
   (units e^2/h; written with ln(1 + 1/x) so that it vanishes when tau_phi < tau). Weak localization
   when tau_phi << tau_so, antilocalization when tau_phi >> tau_so. Spin relaxation by the Rashba
   splitting Delta E = 2 alpha k_F (D'yakonov-Perel): tau_so / tau = ((hbar/tau) / Delta E)^2, with one
   alpha shared by all samples and compared with alpha = 0.53 to 6.1 meV nm found from weak
   antilocalization in GaN/AlGaN/GaN hole gases (Yamada et al., Appl. Phys. Lett. 124, 262102 (2024)).
   Where the corrected g at an energy falls below 0.5 the strong-localization flow
   d ln g / d ln L = -ln(1 + 2/(pi g)) is used instead (it matters only for B and C).
3. Dephasing by hole-hole collisions (Altshuler, Aronov and Khmelnitsky): hbar/tau_phi = k T ln(g/2)/g
   for large g, here k T ln(1 + g/2)/g (same limit, finite near g = 1), found self-consistently with
   the total g; prefactor varied x0.5 and x2.
4. The Zala-Narozhny-Aleiner interaction correction, ballistic regime, short-range disorder, one valley:
   delta g = K g k T / E_F,  K = 1 + 3 F / (1 + F)  (Proskuryakov et al., PRL 89, 076406 (2002), Eq. 1),
   F = F_0^sigma the Fermi-liquid constant, shared by all samples. K < 0 (F < -1/4) is metallic.
Free parameters: g_D for each sample, F and alpha shared. Fitted to the six curves with g > 1 (D, E, P1
to P4), where items 2 to 4 apply; B and C (g < 1, T up to T_F) are outside every one of them.
Reported: fits in two temperature windows, and with only T <= 0.35 T_F, dephasing x0.5 and x2, leave-one-out F, F held fixed,
no interaction term (K = 0), no spin-orbit coupling; tau_so/tau, Delta E and the temperature below which
spin-orbit coupling wins (tau_phi = tau_so); the quantum corrections at the lowest temperature and at
the resistance minimum, set against the lowest g the Mg can give (closure_vs_edge.json); the
temperature T* and conductance g* at which interference and interaction balance; the scaling law of
run_scaling_theory.py fitted to the model curves; and the predicted interference magnetoconductance.
usage: python3 scripts/run_microscopic.py -> results/microscopic.json"""
import json
import os
import sys

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_scaling_theory as st  # noqa: E402

R = os.path.join(HERE, "..", "results")
SAMP = json.load(open(os.path.join(HERE, "..", "data", "samples.json")))
EXTRA = json.load(open(os.path.join(R, "extra_checks.json")))
ME = json.load(open(os.path.join(R, "mobility_edge.json")))["predictions"]
CVE = json.load(open(os.path.join(R, "closure_vs_edge.json")))
KB = 8.617333e-2                                    # meV / K
H_E2 = 25812.807
EF = {"B": EXTRA["Zheng B"]["subbands"]["EF_heavy_at_measured_p_meV"],
      "C": EXTRA["Zheng C"]["subbands"]["EF_heavy_at_measured_p_meV"],
      "D": EXTRA["Zheng D"]["subbands"]["EF_heavy_at_measured_p_meV"],
      "E": EXTRA["Zheng E / Ng"]["subbands"]["EF_heavy_at_measured_p_meV"],
      "P1": ME["P1"]["EF_meV"], "P2": ME["P2"]["EF_meV"], "P3": ME["P3"]["EF_meV"], "P4": ME["P4"]["EF_meV"]}
PDEN = {"B": SAMP["Zheng B"]["p2DHG"], "C": SAMP["Zheng C"]["p2DHG"], "D": SAMP["Zheng D"]["p2DHG"],
        "E": SAMP["Zheng E / Ng"]["p2DHG"], "P1": SAMP["Patelli pristine"]["p2DHG"],
        "P2": SAMP["Patelli 780C"]["p2DHG"], "P3": SAMP["Patelli 860C"]["p2DHG"], "P4": SAMP["Patelli 900C"]["p2DHG"]}
KF = {n: np.sqrt(2 * np.pi * PDEN[n] * 1e-14) for n in PDEN}          # nm^-1
MET = ["D", "E", "P1", "P2", "P3", "P4"]


def r3(x):
    return float("%.3g" % x)


def rs(name, eps=9.5):
    """r_s and m*/m0 from density and the heavy-hole Fermi energy (m* = pi hbar^2 p / E_F)."""
    m = np.pi * 76.2 * PDEN[name] * 1e-14 / EF[name]        # hbar^2/m0 = 76.2 meV nm^2
    return 1.0 / (np.sqrt(np.pi * PDEN[name] * 1e-14) * 0.0529 * eps / m), m


# strong-localization flow, tabulated: s(g) = int dg / (g ln(1 + 2/(pi g)))
_LG = np.linspace(np.log(1e-12), np.log(200.0), 6000)
_S = cumulative_trapezoid(1.0 / np.log1p(2.0 / (np.pi * np.exp(_LG))), _LG, initial=0.0)


def flow(g0, x):
    s0 = np.interp(np.log(np.maximum(g0, 1e-12)), _LG, _S)
    return np.exp(np.interp(s0 - x, _S, _LG))


def tau_so_ratio(name, gd, alpha):
    """tau_so / tau for Rashba splitting 2 alpha k_F (alpha in meV nm); inf if alpha = 0."""
    if alpha <= 0:
        return np.inf
    return max(((2 * EF[name] / gd) / (2 * alpha * KF[name])) ** 2, 1.01)


def g_model(T, ef, gd, F, so=np.inf, cphi=1.0, n_it=40):
    """Returns total g, tau_phi/tau, interference correction at E_F, interaction correction."""
    kT = KB * T
    mu = kT * np.log(np.expm1(ef / kT)) if ef / kT < 600 else ef
    E = np.linspace(1e-4, ef + 40 * kT, 3000)
    xx = np.clip((E - mu) / kT, -300, 300)
    mdf = np.exp(xx) / (kT * (1 + np.exp(xx)) ** 2)
    mdf /= np.trapezoid(mdf, E)
    K = 1 + 3 * F / (1 + F)
    g0E = gd * E / ef
    g = gd
    for _ in range(n_it):
        tphi_tau = max((2 * ef / gd) / (cphi * kT * np.log1p(max(g, 1e-9) / 2) / max(g, 1e-9)), 1.0)
        x, y = 1 / tphi_tau, (0.0 if not np.isfinite(so) else 1 / so)
        corr = -(1 / np.pi) * (1.5 * np.log1p(1 / (x + 4 * y / 3)) - 0.5 * np.log1p(1 / x))
        gE = np.where(g0E + corr > 0.5, g0E + corr, flow(g0E, max(-corr * np.pi / 2, 0.0)))
        gb = np.trapezoid(gE * mdf, E)
        gn = gb * (1 + K * kT / ef)
        if abs(gn - g) < 1e-8 * g:
            break
        g = 0.5 * (g + gn)
    return max(gn, 1e-9), tphi_tau, corr, gb * K * kT / ef


def model_R(name, Ts, gd, F, alpha=0.0, cphi=1.0):
    so = tau_so_ratio(name, gd, alpha)
    return np.array([H_E2 / g_model(T, EF[name], gd, F, so=so, cphi=cphi)[0] for T in Ts])


def fit(cur, names, F=None, alpha=None, cphi=1.0):
    """Shared F and alpha (each free unless given), g_D per sample. Returns summary and parameters."""
    nF, nA = F is None, alpha is None

    def unpack(p):
        i = 0
        FF = p[i] if nF else F
        i += nF
        aa = np.exp(p[i]) if nA else alpha
        i += nA
        return FF, aa, np.exp(p[i:])

    def resid(p):
        FF, aa, gds = unpack(p)
        return np.concatenate([np.log(model_R(n, cur[n][:, 0], gds[j], FF, aa, cphi) / cur[n][:, 1])
                               for j, n in enumerate(names)])
    p0 = ([-0.35] if nF else []) + ([np.log(0.6)] if nA else []) + [np.log(2.5)] * len(names)
    lb = ([-0.8] if nF else []) + ([np.log(0.01)] if nA else []) + [np.log(0.3)] * len(names)
    ub = ([0.5] if nF else []) + ([np.log(50.0)] if nA else []) + [np.log(30.0)] * len(names)
    res = least_squares(resid, p0, bounds=(lb, ub), diff_step=1e-3)
    FF, aa, gds = unpack(res.x)
    out = {"F": r3(FF), "K": r3(1 + 3 * FF / (1 + FF)), "alpha_meV_nm": r3(aa),
           "rms_lnR": r3(np.sqrt(np.mean(res.fun ** 2))), "n_points": int(res.fun.size),
           "g_D": {n: r3(g) for n, g in zip(names, gds)}}
    try:
        cov = np.linalg.inv(res.jac.T @ res.jac) * np.mean(res.fun ** 2)
        err = np.sqrt(np.diag(cov))
        if nF:
            out["F_err"] = r3(err[0])
        if nA:
            out["ln_alpha_err"] = r3(err[int(nF)])
    except np.linalg.LinAlgError:
        pass
    return out, FF, aa, dict(zip(names, gds))


def main():
    std, ext = st.curves(), st.curves((10.0, 70.0), 56.0)
    out = {"inputs": {n: {"EF_meV": r3(EF[n]), "p_cm2": PDEN[n], "r_s": r3(rs(n)[0]), "m_over_m0": r3(rs(n)[1])}
                      for n in EF}}
    best, F, A, gds = fit(std, MET)
    out["best_20_70K"] = best
    e2 = fit(ext, MET)
    out["window_10_70K"] = e2[0]
    out["dephasing_x0.5"] = fit(std, MET, cphi=0.5)[0]
    out["dephasing_x2"] = fit(std, MET, cphi=2.0)[0]
    out["no_spin_orbit"] = fit(std, MET, alpha=0.0)[0]
    out["no_interaction_K0"] = {k: v for k, v in fit(std, MET, F=-0.25)[0].items() if k in ("rms_lnR", "alpha_meV_nm")}
    out["F_fixed"] = {"%g" % f: {k: v for k, v in fit(std, MET, F=f)[0].items() if k in ("rms_lnR", "alpha_meV_nm")}
                      for f in (-0.30, -0.45)}
    c35 = {n: ext[n][KB * ext[n][:, 0] <= 0.35 * EF[n]] for n in MET}
    out["only_T_below_0.35_TF"] = fit(c35, MET)[0]
    out["leave_one_out_F"] = {n: fit(std, [m for m in MET if m != n])[0]["F"] for n in MET}
    # derived quantities with the best fit
    der = {}
    for n in MET:
        so = tau_so_ratio(n, gds[n], A)
        hbt = 2 * EF[n] / gds[n]
        t20 = g_model(20.0, EF[n], gds[n], F, so=so)[1]
        Tlist = std[n][:, 0]
        der[n] = {"hbar_over_tau_meV": r3(hbt), "tau_so_over_tau": r3(so), "Delta_E_meV": r3(2 * A * KF[n]),
                  "T_where_tau_phi_equals_tau_so_K": r3(20.0 * t20 / so),
                  "kT_tau_over_hbar_range": [r3(KB * Tlist.min() / hbt), r3(KB * Tlist.max() / hbt)],
                  "T_over_TF_range": [r3(KB * Tlist.min() / EF[n]), r3(KB * Tlist.max() / EF[n])],
                  "T_star_K": r3(hbt / (2 * np.pi * abs(1 + 3 * F / (1 + F))) / KB),
                  "g_star_40K": r3(EF[n] / (np.pi * abs(1 + 3 * F / (1 + F)) * KB * 40.0))}
        # corrections at the lowest fitted temperature and at the measured minimum
        for lab, T in (("lowest_T", float(Tlist.min())), ("at_R_min", float(std[n][np.argmin(std[n][:, 1]), 0]))):
            g, tt, corr, dint = g_model(T, EF[n], gds[n], F, so=so)
            der[n]["corrections_" + lab] = {"T": T, "g_model": r3(g), "g_D_minus_g": r3(gds[n] - g),
                                            "interference": r3(corr), "interaction": r3(dint),
                                            "tau_phi_over_tau": r3(tt)}
        # interference magnetoconductance at 20 K: removing the zero-field interference correction;
        # field scale B_phi = hbar / (4 e D tau_phi), D = l^2 / (2 tau), l = g_D / k_F
        g, tt, corr, _ = g_model(20.0, EF[n], gds[n], F, so=so)
        l_m = gds[n] / KF[n] * 1e-9
        der[n]["magnetoconductance_20K"] = {"delta_g_high_field": r3(-corr),
                                            "B_phi_T": r3(1.0546e-34 / (2 * 1.602e-19 * l_m ** 2) / tt)}
    out["derived"] = der
    # closure: the lowest g the Mg can give against the Drude g behind the data, with the fitted
    # range from the three dephasing prefactors
    gD_rng = {n: sorted([gds[n], out["dephasing_x0.5"]["g_D"][n], out["dephasing_x2"]["g_D"][n]]) for n in MET}
    clo = {}
    for lab, key in (("E", "Zheng E / Ng"), ("D, AlN below", "Zheng D, AlN below"), ("D, AlN on top", "Zheng D, AlN on top"),
                     ("D, AlN on top, Mg in AlN", "Zheng D, AlN on top, Mg in AlN"), ("P3", "Patelli 860C")):
        n = lab.split(",")[0]
        gl = CVE[key]["g_lowest_from_Mg"]
        clo[lab] = {"g_lowest_from_Mg": gl, "g_D_fitted": [r3(gD_rng[n][0]), r3(gD_rng[n][2])],
                    "ratio": [r3(gl / gD_rng[n][2]), r3(gl / gD_rng[n][0])]}
    out["closure_with_fitted_drude_g"] = clo
    # the scaling law fitted to model curves (same temperatures) and to data, six curves; and with B, C data
    mc = {n: np.column_stack([std[n][:, 0], model_R(n, std[n][:, 0], gds[n], F, A)]) for n in MET}
    out["scaling_six_data"] = st.fit({n: std[n] for n in MET}, MET)
    out["scaling_six_model"] = st.fit(mc, MET)
    c8 = dict(std)
    c8.update(mc)
    out["scaling_B_C_data_plus_six_model"] = st.fit(c8, list(std))
    out["B_and_C_outside"] = {n: {"g_meas_min": r3(H_E2 / std[n][:, 1].min()), "T_over_TF_range":
                                  [r3(KB * 20 / EF[n]), r3(KB * 70 / EF[n])]} for n in ("B", "C")}
    for k, v in out.items():
        print(k, json.dumps(v)[:700])
    json.dump(out, open(os.path.join(R, "microscopic.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
