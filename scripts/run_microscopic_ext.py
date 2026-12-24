"""The microscopic model of run_microscopic.py pushed to its limits, and tested on data it was not fitted to.

Four questions.
1. Is the interference term trusted at g = 1 to 3? In the orthogonal class the flow of t = 1/(pi g) (g in
   e^2/h, both spins) is dt/d ln L = 2 t^2 + 12 zeta(3) t^5 - (27/2) zeta(4) t^6 + ..., with no t^3 or t^4
   terms (Wegner, Nucl. Phys. B 316, 663 (1989); series as given by Ueoka and Slevin,
   arXiv:1708.00152). The weak-localization rate is therefore multiplied by 1 + 6 zeta(3) t^3
   - (27/4) zeta(4) t^4, at the running g. Option 'loops'.
2. Is the linear interaction term trusted up to T = 0.6 T_F? run_friedel_shape.py computes how the
   smearing of the density ripple around a centre grows with T at any T/T_F; its shape S(t) (S = t at
   small t) replaces k T / E_F. Option 'shape' (q_s/2k_F = 2.5, 3.5 or 5).
3. Phonons. The rise of the resistance of E above its 10 to 60 K value bounds its phonon resistance at
   90 K (262 Ohm, run_hot_gas.py). Acoustic phonons coupled by a deformation potential give in a thin gas
   rho_ph proportional to m^2 b / p times
   r(T) = int_0^1 du u^3 (z u) N (N + 1) / sqrt(1 - u^2),  N = 1/(exp(z u) - 1),  z = T_BG / T,
   T_BG = 2 hbar k_F v / k_B with v = 8.0 km/s (longitudinal sound in the GaN plane), b ~ p^(1/3) the
   inverse width. 'phonon' = 1 puts every gas at that upper bound; it can also be fitted (one shared
   factor).
4. Out-of-sample tests: (a) fit at T >= 20 K, predict the points below 20 K (D, E at 10 and 15 K, P2 at
   4.4, 8 and 16 K); (b) fit F and alpha on the anneal series of Patelli et al. alone, then give D and E
   only their own Drude g, and the reverse.
Then B and C: they need the localization of their low-energy holes, holes with k l = g_D E / E_F
below an order-one value (k l)_c carrying no current, with the same interference, dephasing and
interaction (fitted with their own F, with the F of the six, and all eight with one F). The scaling law
(run_scaling_theory.py) is fitted to the model curves, on the data window and on others, to see what
sets z nu and g_c.
usage: python3 scripts/run_microscopic_ext.py  (needs results/friedel_shape.json) -> results/microscopic_ext.json"""
import json
import os
import sys

import numpy as np
from scipy.optimize import least_squares
from scipy.special import zeta

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import phonons  # noqa: E402
import run_microscopic as rm  # noqa: E402
import run_scaling_theory as st  # noqa: E402

R = os.path.join(HERE, "..", "results")
FS = json.load(open(os.path.join(R, "friedel_shape.json")))
KB, H_E2, EF, MET = rm.KB, rm.H_E2, rm.EF, rm.MET
ALL = ["B", "C", "D", "E", "P1", "P2", "P3", "P4"]
Z3, Z4 = zeta(3), zeta(4)
V_SOUND = 8.0e3                     # m/s
R_PH_E_90 = 262.0                   # Ohm, older bound for E at 90 K (too small, see phonons.py)
PUBLISHED = True


def r3(x):
    return float("%.3g" % x)


def shape_fn(key):
    if key is None:
        return lambda t: t
    d = FS[key]
    tt, ss = np.array(d["t"]), np.array(d["S"])
    return lambda t: float(np.interp(t, tt, ss, left=t, right=ss[-1]))


def r_bg(T, name):
    tbg = 2 * 1.0546e-34 * rm.KF[name] * 1e9 * V_SOUND / 1.380649e-23
    z = tbg / T
    u = np.linspace(1e-4, 1 - 1e-6, 4000)
    zu = z * u
    N = 1 / np.expm1(np.clip(zu, 1e-12, 700))
    return np.trapezoid(u ** 3 * zu * N * (N + 1) / np.sqrt(1 - u ** 2), u)


def r_phonon(name, T):
    """Resistance added by acoustic phonons: published strength (phonons.py); PUBLISHED = False gives the old, too small bound from E at 90 K."""
    if PUBLISHED:
        return phonons.resistance(rm.PDEN[name], T)
    mE, m = rm.rs("E")[1], rm.rs(name)[1]
    pE, p = rm.PDEN["E"], rm.PDEN[name]
    scale = (m / mE) ** 2 * (p / pE) ** (1 / 3) * (pE / p)
    return R_PH_E_90 * scale * r_bg(T, name) / r_bg(90.0, "E")


def g_model(T, ef, gd, F, so=np.inf, cphi=1.0, shape=None, loops=False, klc=None, n_it=60, smag=0.0,
            trip_sup=False):
    """smag = tau/tau_s, spin-flip (magnetic) scattering in units of the momentum rate, temperature
    independent: it adds 2 s to the singlet and 2 s/3 to the triplet Cooperon (Hikami-Larkin-Nagaoka).
    trip_sup: also cut the triplet part of the interaction term by k T / (k T + hbar/tau_s) (rough)."""
    kT = KB * T
    S = shape_fn(shape)(kT / ef)
    mu = kT * np.log(np.expm1(ef / kT)) if ef / kT < 600 else ef
    E = np.linspace(1e-4, ef + 40 * kT, 3000)
    xx = np.clip((E - mu) / kT, -300, 300)
    mdf = np.exp(xx) / (kT * (1 + np.exp(xx)) ** 2)
    mdf /= np.trapezoid(mdf, E)
    hts = smag * 2 * ef / gd
    K = 1 + 3 * F / (1 + F) * (kT / (kT + hts) if trip_sup else 1.0)
    g0E = gd * E / ef
    loc = (g0E < klc) if klc is not None else np.zeros_like(E, dtype=bool)
    g = gd
    for _ in range(n_it):
        gg = max(g, 1e-9)
        tphi_tau = max((2 * ef / gd) / (cphi * kT * np.log1p(gg / 2) / gg), 1.0)
        x, y = 1 / tphi_tau, (0.0 if not np.isfinite(so) else 1 / so)
        corr = -(1 / np.pi) * (1.5 * np.log1p(1 / (x + 4 * y / 3 + 2 * smag / 3)) - 0.5 * np.log1p(1 / (x + 2 * smag)))
        if loops:
            t = 1 / (np.pi * max(gg, 0.6))
            corr *= 1 + 6 * Z3 * t ** 3 - 6.75 * Z4 * t ** 4
        gE = np.where(g0E + corr > 0.5, g0E + corr, rm.flow(g0E, max(-corr * np.pi / 2, 0.0)))
        gE = np.where(loc, 0.0, gE)
        gb = np.trapezoid(gE * mdf, E)
        gn = max(gb * (1 + K * S), 1e-9)
        if abs(gn - g) < 1e-8 * g:
            break
        g = 0.5 * (g + gn)
    return gn, tphi_tau, corr, gb * K * S


def model_R(name, Ts, gd, F, alpha=0.0, ph=0.0, **kw):
    so = rm.tau_so_ratio(name, gd, alpha)
    out = []
    for T in Ts:
        Rm = H_E2 / g_model(T, EF[name], gd, F, so=so, **kw)[0]
        out.append(Rm + (ph * r_phonon(name, T) if ph else 0.0))
    return np.array(out)


def fit(cur, names, F=None, alpha=None, ph=0.0, klc=None, fit_ph=False, fit_klc=False, gd_fixed=None, **kw):
    """Free: F, alpha (unless given), phonon factor (if fit_ph), (k l)_c (if fit_klc), g_D per gas."""
    free = []
    if F is None:
        free.append(("F", -0.35, -0.8, 0.5))
    if alpha is None:
        free.append(("lna", np.log(0.6), np.log(0.01), np.log(50.0)))
    if fit_ph:
        free.append(("ph", 0.5, 0.0, 20.0))
    if fit_klc:
        free.append(("klc", 1.2, 0.3, 3.0))
    gnames = [n for n in names if not (gd_fixed and n in gd_fixed)]

    def unpack(p):
        d = {k: v for (k, *_), v in zip(free, p[:len(free)])}
        gds = dict(zip(gnames, np.exp(p[len(free):])))
        if gd_fixed:
            gds.update(gd_fixed)
        return (d.get("F", F), np.exp(d["lna"]) if "lna" in d else alpha, d.get("ph", ph),
                d.get("klc", klc), gds)

    def resid(p):
        FF, aa, pp, kc, gds = unpack(p)
        return np.concatenate([np.log(model_R(n, cur[n][:, 0], gds[n], FF, aa, pp, klc=kc, **kw) / cur[n][:, 1])
                               for n in names])
    p0 = [f[1] for f in free] + [np.log(max(1.2 * H_E2 / cur[n][:, 1].min(), 0.4)) for n in gnames]
    lb = [f[2] for f in free] + [np.log(0.05)] * len(gnames)
    ub = [f[3] for f in free] + [np.log(30.0)] * len(gnames)
    res = least_squares(resid, p0, bounds=(lb, ub), diff_step=1e-3)
    FF, aa, pp, kc, gds = unpack(res.x)
    out = {"F": r3(FF), "alpha_meV_nm": r3(aa), "phonon_factor": r3(pp), "klc": (r3(kc) if kc else None),
           "rms_lnR": r3(np.sqrt(np.mean(res.fun ** 2))), "n_points": int(res.fun.size),
           "g_D": {n: r3(gds[n]) for n in names}}
    return out, (FF, aa, pp, kc, gds), res


def rms_of(cur, names, pars, **kw):
    FF, aa, pp, kc, gds = pars
    r = np.concatenate([np.log(model_R(n, cur[n][:, 0], gds[n], FF, aa, pp, klc=kc, **kw) / cur[n][:, 1]) for n in names])
    return r3(np.sqrt(np.mean(r ** 2))), [r3(v) for v in r]


def main():
    std, ext = st.curves(), st.curves((10.0, 70.0), 56.0)
    out = {}
    # 1-3: the six gases above g = 1, each refinement alone and all together
    out["six_baseline"] = fit(std, MET)[0]
    out["six_four_loop_interference"] = fit(std, MET, loops=True)[0]
    for k in FS:
        out["six_friedel_shape_qs_" + k] = fit(std, MET, shape=k)[0]
    out["six_phonons_at_bound"] = fit(std, MET, ph=1.0)[0]
    out["six_phonon_factor_fitted"] = fit(std, MET, fit_ph=True)[0]
    full = dict(loops=True, shape="3.5")
    o, pars, _ = fit(std, MET, ph=1.0, **full)
    out["six_all_refinements_phonons_at_bound"] = o
    o_ext, pars_ext, _ = fit(ext, MET, ph=1.0, **full)
    out["six_all_refinements_10_70K"] = o_ext
    # temperature below which spins relax faster than phases break (tau_phi = tau_so), refined fits
    tso = {}
    for lab, (o_, p_) in (("20-70 K", (o, pars)), ("10-70 K", (o_ext, pars_ext))):
        row = {}
        for n in MET:
            so = rm.tau_so_ratio(n, p_[4][n], p_[1])
            tt = g_model(20.0, EF[n], p_[4][n], p_[0], so=so, **full)[1]
            row[n] = r3(20.0 * tt / so)
        tso[lab] = {"alpha_meV_nm": o_["alpha_meV_nm"], "T_K": row}
    out["T_tau_phi_equals_tau_so"] = tso
    # phonon share at 56 and 70 K at the bound
    out["phonon_share_at_bound"] = {n: {str(T): r3(r_phonon(n, T) / model_R(n, [T], pars[4][n], pars[0], pars[1], 1.0, **full)[0])
                                        for T in (40.0, 56.0, 70.0)} for n in MET}
    # 4a: fit above 20 K, predict below
    low = {n: ext[n][ext[n][:, 0] < 20.0] for n in ("D", "E", "P2")}
    hi = {n: ext[n][ext[n][:, 0] >= 20.0] for n in MET}
    o_hi, p_hi, _ = fit(hi, MET, ph=1.0, **full)
    pr = {}
    for n in low:
        r, res = rms_of({n: low[n]}, [n], p_hi, **full)
        pr[n] = {"T": low[n][:, 0].tolist(), "residual_lnR": res}
    out["fit_above_20K_predict_below"] = {"fit": o_hi, "predictions": pr,
                                          "rms_all_predicted": rms_of(low, list(low), p_hi, **full)[0]}
    # 4b: cross-group
    P = ["P1", "P2", "P3", "P4"]
    Z = ["D", "E"]
    oP, pP, _ = fit(std, P, ph=1.0, **full)
    oZ_given_P = fit(std, Z, F=pP[0], alpha=pP[1], ph=1.0, **full)[0]
    oZ_free = fit(std, Z, ph=1.0, **full)[0]
    oZ, pZ, _ = fit(std, Z, ph=1.0, **full)
    oP_given_Z = fit(std, P, F=pZ[0], alpha=pZ[1], ph=1.0, **full)[0]
    out["cross_group"] = {"fit_on_P1_P4": oP, "D_E_with_F_alpha_from_P": oZ_given_P, "D_E_own_fit": oZ_free,
                          "P1_P4_with_F_alpha_from_D_E": oP_given_Z}
    # B and C: their low-energy holes localized below (k l)_c; alpha and the refinements as for the six.
    # (i) F and (k l)_c fitted to B and C alone; (ii) F held at the six-gas value; (iii) one F for all eight.
    oBC, pBC, _ = fit(std, ["B", "C"], alpha=pars[1], ph=1.0, fit_klc=True, **full)
    out["B_C_own_F"] = oBC
    out["B_C_with_F_of_six"] = fit(std, ["B", "C"], F=pars[0], alpha=pars[1], ph=1.0, fit_klc=True, **full)[0]
    out["all_eight_one_F"] = fit(std, ALL, ph=1.0, fit_klc=True, **full)[0]

    def model_curves(Ts_by):
        mc = {n: np.column_stack([Ts_by[n], model_R(n, Ts_by[n], pars[4][n], pars[0], pars[1], 1.0, **full)]) for n in MET}
        mc.update({n: np.column_stack([Ts_by[n], model_R(n, Ts_by[n], pBC[4][n], pBC[0], pBC[1], 1.0, klc=pBC[3], **full)])
                   for n in ("B", "C")})
        return mc
    out["scaling_of_eight_model_curves"] = st.fit(model_curves({n: std[n][:, 0] for n in ALL}), ALL)
    out["scaling_of_eight_data"] = st.fit(std, ALL)
    win = {}
    for lo_, hi_ in ((20.0, 70.0), (10.0, 70.0), (30.0, 90.0), (20.0, 100.0), (5.0, 50.0)):
        Ts = np.arange(lo_, hi_ + 0.1, 5.0)
        f = st.fit(model_curves({n: Ts for n in ALL}), ALL)
        win["%g-%g K" % (lo_, hi_)] = {k: f[k] for k in ("z_nu", "g_c", "rms_lnR")}
    out["scaling_of_model_curves_other_windows"] = win
    for k, v in out.items():
        print(k, json.dumps(v)[:500], flush=True)
    json.dump(out, open(os.path.join(R, "microscopic_ext.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
