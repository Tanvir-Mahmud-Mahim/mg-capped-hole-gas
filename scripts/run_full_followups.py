"""The tests of the model repeated with the full interaction correction (run_full_interaction.py).

1. Cross-group: F and alpha fitted to P1-P4 alone, then D and E with only their own Drude g; the reverse.
2. Leave-one-out F; fit at T >= 20 K and predict D, E (10, 15 K) and P2 (4.4 to 16 K).
3. Where the two corrections balance: the Drude g at which dg/dT = 0 at 40 K, for E_F = 8 to 13 meV.
4. The scaling law fitted to the eight model curves (six with the full term; B and C with the edge alone,
   the description that needs no interaction theory, run_bc_robust.py), in several windows.
5. A parallel path that carries little current: refit the six with P1-P4 corrected for a path carrying the
   share s of the current that the Hall densities require (s24 = 6.5, 1.8, 4.5, 4.4 % at 24 K for a path
   with no Hall voltage, run_hall_paths.py), held constant or falling linearly to zero at 80 K.
6. The gated measurement: one gas like E (Mg fixed, so hbar/tau fixed and g_D, E_F proportional to p) at
   0.6, 0.8, 1.0, 1.2 times its density and 4, 8, 15, 25, 40, 60 K (24 readings, 3 % each): the errors of F,
   alpha and the dephasing prefactor from the Fisher matrix, and the sign of dR/dT against density.
usage: python3 scripts/run_full_followups.py -> results/full_followups.json (about 15 min)"""
import json
import os
import sys
import warnings

import numpy as np
from scipy.optimize import brentq, minimize_scalar

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_full_interaction as fi  # noqa: E402
import run_microscopic as rm  # noqa: E402
import run_scaling_theory as st  # noqa: E402

R = os.path.join(HERE, "..", "results")
MET, ALL, KB, H_E2, EF = rm.MET, fi.ALL, rm.KB, rm.H_E2, rm.EF
r3 = fi.r3


def rms_of(cur, names, pars, **kw):
    FF, aa, kc, gds = pars
    r = np.concatenate([np.log(fi.model_R(n, cur[n][:, 0], gds[n], FF, aa, klc=kc, **kw) / cur[n][:, 1]) for n in names])
    return r3(np.sqrt(np.mean(r ** 2)))


def edge_only_best(n, cur):
    best = (9.0, None, None)
    for kc in np.linspace(0.3, 2.4, 43):
        f = lambda lg: np.sqrt(np.mean(np.log(fi.model_R(n, cur[:, 0], np.exp(lg), -0.3, 0.52, klc=kc, mode="none", wl=False)
                                              / cur[:, 1]) ** 2))
        r = minimize_scalar(f, bounds=(np.log(0.2), np.log(6.0)), method="bounded", options={"xatol": 1e-3})
        if r.fun < best[0]:
            best = (r.fun, kc, float(np.exp(r.x)))
    return best


def main():
    ext = st.curves((10.0, 70.0), 56.0)
    std = st.curves()
    out = {}
    P, Z = ["P1", "P2", "P3", "P4"], ["D", "E"]
    for tv in ("t_int", "t_f"):
        kw = dict(mode="full", tvar=tv)
        oP, pP = fi.fit(ext, P, **kw)
        oZ_given = fi.fit(ext, Z, F=pP[0], alpha=pP[1], **kw)[0]
        oZ, pZ = fi.fit(ext, Z, **kw)
        oP_given = fi.fit(ext, P, F=pZ[0], alpha=pZ[1], **kw)[0]
        out["cross_group_" + tv] = {"fit_on_P1_P4": oP, "D_E_with_F_alpha_from_P": oZ_given, "D_E_own_fit": oZ,
                                    "P1_P4_with_F_alpha_from_D_E": oP_given}
        print("cross", tv, oP["F"], oZ_given["rms_lnR"], oZ["F"], oZ["rms_lnR"], oP_given["rms_lnR"], oP["rms_lnR"], flush=True)
    loo = {}
    for n in MET:
        rest = [m for m in MET if m != n]
        loo[n] = fi.fit(ext, rest, mode="full")[0]["F"]
    out["leave_one_out_F_full_t_int"] = loo
    print("loo", loo, flush=True)
    low = {n: ext[n][ext[n][:, 0] < 20.0] for n in ("D", "E", "P2")}
    hi = {n: ext[n][ext[n][:, 0] >= 20.0] for n in MET}
    predv = {}
    for lab, kw in {"full, t integral": dict(mode="full"), "full, t = f": dict(mode="full", tvar="t_f"),
                    "full, t integral, flips r=0.15 alpha=0.40": dict(mode="full", alpha=0.40, smag=0.15),
                    "full, t = f, flips r=0.15 alpha=0.40": dict(mode="full", tvar="t_f", alpha=0.40, smag=0.15),
                    "full, t integral, flips r=0.10 alpha=0.15": dict(mode="full", alpha=0.15, smag=0.10),
                    "high-T form (additive)": dict(mode="ballistic")}.items():
        o_hi, p_hi = fi.fit(hi, MET, **kw)
        kw2 = {k: v for k, v in kw.items() if k != "alpha"}
        FF, aa, kc, gds = p_hi
        pred = {n: [r3(v) for v in np.log(fi.model_R(n, low[n][:, 0], gds[n], FF, aa, **kw2) / low[n][:, 1])] for n in low}
        predv[lab] = {"F": o_hi["F"], "alpha_meV_nm": o_hi["alpha_meV_nm"], "rms_fit": o_hi["rms_lnR"],
                      "T": {n: low[n][:, 0].tolist() for n in low}, "residual_lnR_predicted": pred}
        print("pred", lab, pred, flush=True)
    out["fit_above_20K_predict_below_full"] = predv
    # 3. balance at 40 K: the Drude g at which dg/dT = 0 (no spin-orbit coupling; it matters below 10 K)
    bal = {}
    for lab, (F, kw) in {"F=-0.45, t integral": (-0.45, dict(mode="full")),
                         "F=-0.40, t=f": (-0.40, dict(mode="full", tvar="t_f")),
                         "F=-0.37, high-T form (additive)": (-0.37, dict(mode="ballistic")),
                         "F=-0.369, high-T form (old, multiplicative)": (-0.369, dict(mode="ballistic_old"))}.items():
        row = {}
        for ef in (8.0, 10.0, 13.0):
            def slope(gd):
                return (fi.g_full(42.0, ef, gd, F, **kw)[0] - fi.g_full(38.0, ef, gd, F, **kw)[0]) / 4.0
            gs = [g for g in np.linspace(0.8, 6.0, 53) if fi.g_full(38.0, ef, g, F, **kw)[0] > 0.05]
            v = [slope(g) for g in gs]
            ch = [i for i in range(len(gs) - 1) if np.sign(v[i]) != np.sign(v[i + 1])]
            if ch:
                gd = brentq(slope, gs[ch[0]], gs[ch[0] + 1])
                row[str(ef)] = {"g_D_star": r3(gd), "g_star_at_40K": r3(fi.g_full(40.0, ef, gd, F, **kw)[0])}
            else:
                row[str(ef)] = None
        bal[lab] = row
    out["balance_at_40K_no_spin_orbit"] = bal
    print("balance", bal, flush=True)
    # 4. scaling of the eight model curves
    o6, p6 = fi.fit(ext, MET, mode="full")
    bc = {n: edge_only_best(n, std[n]) for n in ("B", "C")}
    out["B_C_edge_only_20_70K"] = {n: {"rms_lnR": r3(v[0]), "klc": r3(v[1]), "g_D": r3(v[2])} for n, v in bc.items()}
    print("BC edge", out["B_C_edge_only_20_70K"], flush=True)

    def curves_model(Ts_by):
        FF, aa, kc, gds = p6
        mc = {n: np.column_stack([Ts_by[n], fi.model_R(n, Ts_by[n], gds[n], FF, aa, mode="full")]) for n in MET}
        for n in ("B", "C"):
            mc[n] = np.column_stack([Ts_by[n], fi.model_R(n, Ts_by[n], bc[n][2], -0.3, 0.52, klc=bc[n][1], mode="none", wl=False)])
        return mc
    sc = {"data_20_70K": st.fit(std, ALL), "model_20_70K": st.fit(curves_model({n: std[n][:, 0] for n in ALL}), ALL)}
    for lo_, hi_ in ((10.0, 70.0), (30.0, 90.0), (20.0, 100.0), (5.0, 50.0)):
        Ts = np.arange(lo_, hi_ + 0.1, 5.0)
        f = st.fit(curves_model({n: Ts for n in ALL}), ALL)
        sc["model_%g_%g_K" % (lo_, hi_)] = {k: f[k] for k in ("z_nu", "g_c", "rms_lnR")}
    out["scaling_of_model_curves"] = sc
    print("scaling", json.dumps(sc)[:800], flush=True)
    # 5. parallel path
    s24 = {"P1": 0.065, "P2": 0.018, "P3": 0.045, "P4": 0.044}
    par = {}
    for lab in ("constant", "linear to zero at 80 K"):
        cur = {n: ext[n].copy() for n in MET}
        for n, s in s24.items():
            T = cur[n][:, 0]
            sh = np.full_like(T, s) if lab == "constant" else s * np.clip((80.0 - T) / 56.0, 0.0, 1.0)
            cur[n][:, 1] = cur[n][:, 1] / (1 - sh)          # the gas alone is more resistive
        o = fi.fit(cur, MET, mode="full")[0]
        par[lab] = {k: o[k] for k in ("F", "alpha_meV_nm", "rms_lnR")}
    out["parallel_path_share_from_Hall"] = {"s24": s24, "refits_full_t_int": par}
    print("parallel", par, flush=True)
    # 6. gated plan (Fisher) for a gas like E
    FF, aa, kc, gds = p6
    gdE, efE = gds["E"], EF["E"]
    Ts = np.array([4.0, 8.0, 15.0, 25.0, 40.0, 60.0])
    facs = np.array([0.6, 0.8, 1.0, 1.2])

    def lnR(theta):
        F, la, lc = theta
        vals = []
        for fac in facs:
            gd, ef = gdE * fac, efE * fac
            kf = rm.KF["E"] * np.sqrt(fac)
            # spin-orbit: tau_so/tau = (hbar/tau / (2 alpha k_F))^2 with hbar/tau = 2 E_F/g_D (fixed)
            so = ((2 * ef / gd) / (2 * np.exp(la) * kf)) ** 2
            for T in Ts:
                vals.append(np.log(H_E2 / fi.g_full(T, ef, gd, F, so=so, cphi=np.exp(lc), mode="full")[0]))
        return np.array(vals)
    th0 = np.array([FF, np.log(aa), 0.0])
    J = np.zeros((Ts.size * facs.size, 3))
    for i, h in enumerate((0.005, 0.05, 0.05)):
        d = np.zeros(3)
        d[i] = h
        J[:, i] = (lnR(th0 + d) - lnR(th0 - d)) / (2 * h)
    cov = np.linalg.inv(J.T @ J / 0.03 ** 2)
    err = np.sqrt(np.diag(cov))
    # sign of dR/dT along the gate sweep
    sweep = {}
    for T in (5.0, 10.0, 20.0, 40.0):
        row = []
        for fac in np.linspace(0.4, 1.4, 41):
            gd, ef = gdE * fac, efE * fac
            kf = rm.KF["E"] * np.sqrt(fac)
            so = ((2 * ef / gd) / (2 * aa * kf)) ** 2
            g1 = fi.g_full(T * 0.95, ef, gd, FF, so=so, mode="full")[0]
            g2 = fi.g_full(T * 1.05, ef, gd, FF, so=so, mode="full")[0]
            row.append((fac, g1 + g2, np.sign(g1 - g2)))      # sign of dR/dT
        ch = [r3(0.25 * (row[i][1] + row[i + 1][1])) for i in range(len(row) - 1) if row[i][2] != row[i + 1][2]]
        sweep[str(T)] = {"g_at_sign_changes": ch}
    out["gated_plan_E_like"] = {"F_err": r3(err[0]), "alpha_rel_err": r3(err[1]), "dephasing_rel_err": r3(err[2]),
                                "sign_of_dRdT_changes": sweep}
    print("gated", out["gated_plan_E_like"], flush=True)
    json.dump(out, open(os.path.join(R, "full_followups.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
