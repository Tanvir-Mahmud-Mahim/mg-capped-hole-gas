"""The interaction correction at every T tau/hbar, one localization edge for all eight gases, and the Hall density.

Why. The fits so far used the interaction term only in its ballistic form, K g k T/E_F, but in these gases
k T tau/hbar is 0.06 to 0.85, where the theory of Zala, Narozhny and Aleiner (zna_full.py) adds a
logarithm that pulls the other way and changes the linear term through crossover functions. And the
localization edge (holes with k l = g_D E/E_F below (k l)_c carry no current) was given only to B and C,
although it should act in every gas. Both are fixed here.

1. Model (as run_microscopic_ext with all refinements: four-loop interference, smeared ripple q_s/2k_F
   = 3.5, phonons at the bound of E) with the full ZNA term added to the thermal average of the Drude and
   interference conductance, g = <g_D E/E_F + delta g_WL>_mobile + delta g_ZNA(x = g_D k T/2E_F).
   Variants: ballistic only (the old form, check that it is reproduced), full with t from the integral,
   full with t = f; standard collisions with fitted alpha, and spin flips (r = 0.10, alpha 0.15; r = 0.15,
   alpha 0.40) with and without the cut of the triplet channels by the flips.
2. Six gases above g = 1 (10 to 70 K, P1-P4 to 56 K), then all eight with one F and one (k l)_c.
3. Hall density. Interference does not change R_H; the interaction does (zna_full.hall_rel); and holes
   below the edge carry neither current nor Hall voltage, so with an energy-independent tau the Hall
   density is p_eff = nu int_{E_c} E (-dn_F/dE) dE, which falls as T rises (more holes sit below E_c).
   Predicted p_H(24 K)/p_H(80 K) for P1-P4 against the printed Hall densities (Patelli et al. SI tables),
   and p_H(20 K)/p_H(70 K) for B to E against Zhang et al. (Hall density rising below 70 K in B to D,
   which they ascribe to conduction in a Mg defect band; E nearly flat, Ng et al.).
usage: python3 scripts/run_full_interaction.py -> results/full_interaction.json (about 1 hour)"""
import json
import os
import sys
import warnings

import numpy as np
from scipy.optimize import least_squares

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_microscopic as rm  # noqa: E402
import run_microscopic_ext as x  # noqa: E402
import run_scaling_theory as st  # noqa: E402
import zna_full as z  # noqa: E402

R = os.path.join(HERE, "..", "results")
KB, H_E2, EF, MET, ALL = rm.KB, rm.H_E2, rm.EF, rm.MET, x.ALL
SHAPE = x.shape_fn("3.5")
SAMP = json.load(open(os.path.join(HERE, "..", "data", "samples.json")))


def r3(v):
    return float("%.3g" % v)


def g_full(T, ef, gd, F, so=np.inf, cphi=1.0, smag=0.0, klc=None, mode="full", tvar="t_int", tsup=False,
           n_it=80, wl=True):
    kT = KB * T
    S = SHAPE(kT / ef)
    mu = kT * np.log(np.expm1(ef / kT)) if ef / kT < 600 else ef
    E = np.linspace(1e-4, ef + 40 * kT, 3000)
    xx = np.clip((E - mu) / kT, -300, 300)
    mdf = np.exp(xx) / (kT * (1 + np.exp(xx)) ** 2)
    mdf /= np.trapezoid(mdf, E)
    hts = smag * 2 * ef / gd
    g0E = gd * E / ef
    loc = (g0E < klc) if klc is not None else np.zeros_like(E, dtype=bool)
    if mode == "none":                          # no interaction term at all
        dint = 0.0
    elif mode == "ballistic_old":                 # exactly the old multiplicative form
        dint = None
        K = 1 + 3 * F / (1 + F) * (kT / (kT + hts) if tsup else 1.0)
    elif mode == "ballistic":
        dint = gd * (1 + 3 * F / (1 + F) * (kT / (kT + hts) if tsup else 1.0)) * S
    else:
        dint = z.delta_g(kT, ef, gd, F, S=S, tvar=tvar, hts=hts, tsup=tsup)
    g = gd
    tphi_tau = 1.0
    for _ in range(n_it):
        gg = max(g, 1e-9)
        tphi_tau = max((2 * ef / gd) / (cphi * kT * np.log1p(gg / 2) / gg), 1.0)
        xph, y = 1 / tphi_tau, (0.0 if not np.isfinite(so) else 1 / so)
        corr = -(1 / np.pi) * (1.5 * np.log1p(1 / (xph + 4 * y / 3 + 2 * smag / 3)) - 0.5 * np.log1p(1 / (xph + 2 * smag)))
        t_ = 1 / (np.pi * max(gg, 0.6))
        corr *= (1 + 6 * x.Z3 * t_ ** 3 - 6.75 * x.Z4 * t_ ** 4) if wl else 0.0
        gE = np.where(g0E + corr > 0.5, g0E + corr, rm.flow(g0E, max(-corr * np.pi / 2, 0.0)))
        gE = np.where(loc, 0.0, gE)
        gb = np.trapezoid(gE * mdf, E)
        gn = max(gb * (1 + K * S), 1e-9) if dint is None else max(gb + dint, 1e-9)
        if abs(gn - g) < 1e-9 * g:
            break
        g = 0.5 * (g + gn)
    return gn, tphi_tau


def model_R(name, Ts, gd, F, alpha, klc=None, **kw):
    so = rm.tau_so_ratio(name, gd, alpha)
    return np.array([H_E2 / g_full(T, EF[name], gd, F, so=so, klc=klc, **kw)[0] + x.r_phonon(name, T) for T in Ts])


def fit(cur, names, F=None, alpha=None, klc=None, fit_klc=False, **kw):
    free = []
    if F is None:
        free.append(("F", -0.35, -0.74, 0.29))
    if alpha is None:
        free.append(("lna", np.log(0.6), np.log(0.01), np.log(50.0)))
    if fit_klc:
        free.append(("klc", 1.0, 0.2, 3.0))

    def unpack(p):
        d = {k: v for (k, *_), v in zip(free, p[:len(free)])}
        gds = dict(zip(names, np.exp(p[len(free):])))
        return d.get("F", F), (np.exp(d["lna"]) if "lna" in d else alpha), d.get("klc", klc), gds

    def resid(p):
        FF, aa, kc, gds = unpack(p)
        return np.concatenate([np.log(model_R(n, cur[n][:, 0], gds[n], FF, aa, klc=kc, **kw) / cur[n][:, 1]) for n in names])
    lb = [f[2] for f in free] + [np.log(0.05)] * len(names)
    ub = [f[3] for f in free] + [np.log(30.0)] * len(names)
    res = None
    for F0, a0 in ((-0.35, 0.6), (-0.45, 0.2)):          # two starts, keep the better
        st0 = {"F": F0, "lna": np.log(a0), "klc": 1.0}
        p0 = [st0[f[0]] for f in free] + [np.log(max(1.2 * H_E2 / cur[n][:, 1].min(), 0.4)) for n in names]
        r_ = least_squares(resid, p0, bounds=(lb, ub), diff_step=1e-3)
        if res is None or r_.cost < res.cost:
            res = r_
    FF, aa, kc, gds = unpack(res.x)
    J = res.jac
    try:
        cov = np.linalg.inv(J.T @ J) * np.sum(res.fun ** 2) / max(res.fun.size - len(res.x), 1)
        sF = float(np.sqrt(cov[0, 0])) if F is None else None
    except np.linalg.LinAlgError:
        sF = None
    out = {"F": r3(FF), "F_err": (r3(sF) if sF else None), "alpha_meV_nm": r3(aa), "klc": (r3(kc) if kc else None),
           "rms_lnR": r3(np.sqrt(np.mean(res.fun ** 2))), "chi2_lnR": r3(np.sum(res.fun ** 2)),
           "n_points": int(res.fun.size), "g_D": {n: r3(gds[n]) for n in names}}
    return out, (FF, aa, kc, gds)


def p_hall(name, T, gd, klc, F):
    """Hall density over the true density: holes below the edge carry no Hall voltage; ZNA interaction."""
    ef = EF[name]
    kT = KB * T
    mu = kT * np.log(np.expm1(ef / kT)) if ef / kT < 600 else ef
    E = np.linspace(1e-4, ef + 40 * kT, 6000)
    xx = np.clip((E - mu) / kT, -300, 300)
    mdf = np.exp(xx) / (kT * (1 + np.exp(xx)) ** 2)
    mob = (gd * E / ef >= klc) if klc else np.ones_like(E, dtype=bool)
    peff = np.trapezoid(E * mob * mdf, E) / np.trapezoid(E * mdf, E)
    return peff / (1 + z.hall_rel(kT, ef, gd, F)), peff


def main():
    out = {"crossover_checks": z.check_crossover()}
    ext = st.curves((10.0, 70.0), 56.0)
    # 0. the old form is reproduced
    o_old, p_old, _ = x.fit(ext, MET, ph=1.0, loops=True, shape="3.5")
    o_chk, _ = fit(ext, MET, mode="ballistic_old")
    out["check_old_form"] = {"run_microscopic_ext": {k: o_old[k] for k in ("F", "alpha_meV_nm", "rms_lnR")},
                             "here": {k: o_chk[k] for k in ("F", "alpha_meV_nm", "rms_lnR")}}
    print(out["check_old_form"], flush=True)
    # 1. six gases
    six = {}
    for lab, kw in {"ballistic (additive)": dict(mode="ballistic"),
                    "full, t integral": dict(mode="full", tvar="t_int"),
                    "full, t = f": dict(mode="full", tvar="t_f")}.items():
        six[lab + ", standard collisions"] = fit(ext, MET, **kw)[0]
        for r, a in ((0.10, 0.15), (0.15, 0.40)):
            six[lab + ", spin flips r=%.2f alpha=%.2f" % (r, a)] = fit(ext, MET, alpha=a, smag=r, **kw)[0]
            if kw["mode"] == "full":
                six[lab + ", spin flips r=%.2f alpha=%.2f, triplet cut by flips" % (r, a)] = \
                    fit(ext, MET, alpha=a, smag=r, tsup=True, **kw)[0]
        print(lab, flush=True)
    # ZNA hold their constant-F form only for T/E_F < (1 + F)^2 (their Eq. 2.20): fit only those points
    win = {n: ext[n][KB * ext[n][:, 0] / EF[n] <= (1 - 0.45) ** 2] for n in MET}
    win = {n: v for n, v in win.items() if len(v) >= 3}
    six["full, t integral, standard collisions, only T <= 0.30 T_F"] = fit(win, list(win), mode="full")[0]
    six["full, t integral, spin flips r=0.15 alpha=0.40, only T <= 0.30 T_F"] = fit(win, list(win), alpha=0.40, smag=0.15, mode="full")[0]
    for c in (4.0, 8.0):
        six["full, t integral, collisions x%g (alpha 1.5/2)" % c] = fit(ext, MET, alpha=(1.5 if c == 4 else 2.0), cphi=c, mode="full")[0]
    out["six_gases_10_70K"] = six
    for k, v in six.items():
        print(k, v["F"], v["rms_lnR"], v["alpha_meV_nm"], flush=True)
    # 2. all eight, one F, one edge
    std = st.curves()
    eight = {}
    best = None
    for lab, kw in {"full, t integral, standard collisions": dict(mode="full"),
                    "full, t = f, standard collisions": dict(mode="full", tvar="t_f"),
                    "full, t integral, spin flips r=0.15 alpha=0.40": dict(mode="full", alpha=0.40, smag=0.15),
                    "full, t integral, spin flips r=0.10 alpha=0.15": dict(mode="full", alpha=0.15, smag=0.10),
                    "ballistic, standard collisions": dict(mode="ballistic")}.items():
        o, p = fit(std, ALL, fit_klc=True, **kw)
        eight[lab] = o
        if best is None:
            best = (lab, kw, p)
        print(lab, o["F"], o["klc"], o["rms_lnR"], flush=True)
    # the six alone with the edge (does the edge change F?)
    o6e, p6e = fit(ext, MET, fit_klc=True, mode="full")
    eight["six only, with the edge, full, t integral"] = o6e
    out["all_eight_one_F_one_edge_20_70K"] = eight
    # 3. Hall density predictions with the all-eight fit (and the six-only fit with edge)
    hall = {}
    for lab, (FF, aa, kc, gds) in (("all eight, full", best[2]), ("six with edge, full", p6e)):
        rows = {}
        for n in ALL:
            if n not in gds:
                continue
            T1, T2 = (24.0, 80.0) if n.startswith("P") else (20.0, 70.0)
            a1, e1 = p_hall(n, T1, gds[n], kc, FF)
            a2, e2 = p_hall(n, T2, gds[n], kc, FF)
            rows[n] = {"T_low_high": [T1, T2], "pH_ratio_low_over_high": r3(a1 / a2),
                       "edge_only_ratio": r3(e1 / e2), "interaction_only_ratio": r3((a1 / e1) / (a2 / e2)),
                       "pH_over_p_low": r3(a1), "pH_over_p_high": r3(a2)}
        hall[lab] = rows
    hs = SAMP["Patelli_SI_hall"]
    meas = {lab: r3(hs["24K"][k][1] / hs["80K"][k][1]) for lab, k in (("P1", "pristine"), ("P2", "780C"),
                                                                       ("P3", "860C"), ("P4", "900C"))}
    hall["measured_P_pH_24K_over_80K"] = meas
    hall["measured_note"] = ("Zhang et al.: Hall density of B to D rises below 70 K (read as defect-band "
                             "conduction); E (Ng et al.) nearly constant below 200 K")
    out["hall_density"] = hall
    print(json.dumps(hall, indent=0)[:3000], flush=True)
    json.dump(out, open(os.path.join(R, "full_interaction.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
