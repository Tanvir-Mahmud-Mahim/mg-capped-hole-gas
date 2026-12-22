"""Follow-up checks of the microscopic model, and a plan for the measurement that would settle it.

1. B and C. Their interaction constant F under every reasonable variant of the model for gases with
   g < 1 and T near T_F: the three ripple shapes, no phonons, dephasing x0.5 and x2, the linear form,
   and only T <= 50 K. If the spread is as large as the gap to the six-gas value, the gap is not firm.
2. Spin-orbit strength. Profile of the misfit against alpha (F and the Drude g refitted at each alpha),
   10 to 70 K with all refinements: the range allowed at one and two standard deviations (reading error
   taken from the best fit), and the temperature below which spins relax faster than phases break.
3. Spin splitting from the field alone. Six-band k.p (kpenvelope 0.38.1, GaN set of Rinke et al. 2008,
   doi:10.5281/zenodo.22015269) in the self-consistent potential of sample E: the spin splitting of the
   top subband at k_F, and alpha_SIA = Delta E / (2 k_F). It holds no bulk k-linear term of the valence
   band, whose size has not been settled; that term would add to it.
4. Phonons. Profile of the misfit against the phonon strength (in units of the upper bound set by E at
   90 K), for longitudinal (8.0 km/s) and transverse (4.47 km/s) sound, both from the elastic constants
   of Polian et al., J. Appl. Phys. 79, 3343 (1996) (C11 = 390, C66 = 123 GPa) and a density of about
   6.1 g/cm^3 (from the lattice constants): the strength the six curves allow at two standard
   deviations, and F along the way.
5. A plan for one gated sample (labplan 0.8.0, doi:10.5281/zenodo.22826765). Settings: T = 4, 8, 15, 25,
   40 and 60 K at densities 0.6, 0.8, 1.0 and 1.2 times that of E, with the Mg fixed (scattering rate
   fixed, so g_D and E_F scale with the density). Model A, the microscopic model (parameters F, ln alpha,
   ln g_D at the density of E). Model B, a true transition: ln R = ln R_c + a (f_c - f) T^(-1/z nu)
   (parameters ln R_c, z nu, a, f_c). With reading errors of 3 per cent: the error bars on F and alpha
   if A holds, and the chance that the measurement rejects B if A holds, and A if B holds.
usage: python3 scripts/run_followups.py -> results/followups.json  (about 40 min; needs kpenvelope and labplan)"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_microscopic as rm  # noqa: E402
import run_microscopic_ext as x  # noqa: E402
import run_scaling_theory as st  # noqa: E402

R = os.path.join(HERE, "..", "results")
FULL = dict(loops=True, shape="3.5")


def r3(v):
    return float("%.3g" % v)


def chi2(res):
    return float(np.sum(res.fun ** 2))


def part_bc(std, alpha):
    out = {}
    variants = (("q_s/2k_F = 3.5", dict(FULL, ph=1.0)), ("q_s/2k_F = 5", dict(loops=True, shape="5.0", ph=1.0)),
                ("q_s/2k_F = 2.5", dict(loops=True, shape="2.5", ph=1.0)), ("no phonons", dict(FULL, ph=0.0)),
                ("dephasing x0.5", dict(FULL, ph=1.0, cphi=0.5)), ("dephasing x2", dict(FULL, ph=1.0, cphi=2.0)),
                ("linear in T", dict(loops=True, shape=None, ph=1.0)))
    for lab, kw in variants:
        o, p, res = x.fit(std, ["B", "C"], alpha=alpha, fit_klc=True, **kw)
        cov = np.linalg.inv(res.jac.T @ res.jac) * np.mean(res.fun ** 2)
        out[lab] = {"F": o["F"], "F_err": r3(np.sqrt(cov[0, 0])), "klc": o["klc"], "rms_lnR": o["rms_lnR"]}
    c50 = {n: std[n][std[n][:, 0] <= 50.0] for n in ("B", "C")}
    o = x.fit(c50, ["B", "C"], alpha=alpha, fit_klc=True, **FULL, ph=1.0)[0]
    out["only T <= 50 K"] = {"F": o["F"], "klc": o["klc"], "rms_lnR": o["rms_lnR"]}
    Fs = [v["F"] for v in out.values()]
    out["spread"] = [min(Fs), max(Fs)]
    return out


def part_alpha(ext):
    rows = {}
    for a in (0.2, 0.4, 0.6, 0.8, 0.9, 1.0, 1.1, 1.2, 1.35, 1.5, 2.0):
        o, p, res = x.fit(ext, rm.MET, alpha=a, ph=1.0, **FULL)
        rows["%g" % a] = {"F": o["F"], "rms_lnR": o["rms_lnR"], "chi2": r3(chi2(res)), "n": o["n_points"]}
    best = min(rows, key=lambda k: rows[k]["chi2"])
    n = rows[best]["n"]
    s2 = rows[best]["chi2"] / (n - 8)                      # reading error from the best fit (8 parameters)
    one = [float(k) for k, v in rows.items() if v["chi2"] - rows[best]["chi2"] <= s2]
    two = [float(k) for k, v in rows.items() if v["chi2"] - rows[best]["chi2"] <= 4 * s2]
    # temperature where tau_phi = tau_so, scales as alpha^2 at fixed tau_phi(T) ~ 1/T
    ref = json.load(open(os.path.join(R, "microscopic_ext.json")))["T_tau_phi_equals_tau_so"]["10-70 K"]
    a0, T0 = ref["alpha_meV_nm"], ref["T_K"]
    tso = {lab: [r3(min(T0.values()) * (a / a0) ** 2), r3(max(T0.values()) * (a / a0) ** 2)]
           for lab, a in (("best", float(best)), ("1 sigma low", min(one)), ("1 sigma high", max(one)))}
    return {"profile": rows, "best_alpha": float(best), "alpha_1sigma": [min(one), max(one)],
            "alpha_2sigma": [min(two), max(two)], "T_so_K": tso}


def part_sia():
    from kpenvelope import gan_rinke2008
    from kpenvelope.dispersion import splitting_vs_k, subband_dispersion
    d = json.load(open(os.path.join(R, "band_profile_E.json")))
    z, Ev = np.array(d["z_nm"]), np.array(d["Ev_eV"])
    sel = (z > -8) & (z < 12)
    zz, V = z[sel] - z[sel][0], -Ev[sel]                   # kpenvelope takes the hole potential, -E_v
    p = gan_rinke2008()
    kF = rm.KF["E"]
    ks = np.array([0.2, 0.4, 0.6, kF, 1.0])
    out = {}
    for th in (0.0, np.pi / 6):
        s = splitting_vs_k(p, zz, ks, theta=th, potential=V, n_pairs=1)[:, 0]
        out["theta=%.2f" % th] = {"k_nm": [r3(k) for k in ks], "split_meV": [r3(abs(v) * 1e3) for v in s]}
    sF = abs(splitting_vs_k(p, zz, np.array([kF]), potential=V, n_pairs=1)[0, 0])
    out["at_kF"] = {"k_F_nm": r3(kF), "split_meV": r3(sF * 1e3), "alpha_SIA_meV_nm": r3(sF * 1e3 / (2 * kF))}
    return out


def part_phonons(std):
    out = {}
    for v in (8.0e3, 4.47e3):
        x.V_SOUND = v
        rows = {}
        for ph in (0.0, 1.0, 3.0, 6.0, 10.0, 20.0):
            o, p, res = x.fit(std, rm.MET, ph=ph, **FULL)
            share = x.r_phonon("P1", 70.0) * ph / x.model_R("P1", [70.0], p[4]["P1"], p[0], p[1], ph, **FULL)[0]
            rows["%g" % ph] = {"F": o["F"], "rms_lnR": o["rms_lnR"], "chi2": r3(chi2(res)),
                               "phonon_share_P1_70K": r3(share)}
        c0 = rows["0"]["chi2"]
        s2 = c0 / (46 - 8)
        allowed = [float(k) for k, r in rows.items() if r["chi2"] - c0 <= 4 * s2]
        out["v=%.2f km/s" % (v / 1e3)] = {"profile": rows, "largest_factor_within_2sigma": max(allowed)}
    x.V_SOUND = 8.0e3
    return out


def part_plan():
    from labplan import Model, information, rejection_chance
    b = json.load(open(os.path.join(R, "microscopic_ext.json")))["six_all_refinements_10_70K"]
    efE, pE = rm.EF["E"], rm.PDEN["E"]
    Ts = [4.0, 8.0, 15.0, 25.0, 40.0, 60.0]
    fs = [0.6, 0.8, 1.0, 1.2]
    X = np.array([[T, f] for f in fs for T in Ts])

    def lnR_A(th, xx):
        F, lna, lngd = th
        out = []
        for T, f in xx:
            ef, gd = efE * f, np.exp(lngd) * f
            kf = np.sqrt(2 * np.pi * pE * f * 1e-14)
            so = max(((2 * ef / gd) / (2 * np.exp(lna) * kf)) ** 2, 1.01)
            out.append(np.log(x.H_E2 / x.g_model(T, ef, gd, F, so=so, **FULL)[0]))
        return np.array(out)

    def lnR_B(th, xx):
        lnrc, znu, a, fc = th
        return lnrc + a * (fc - xx[:, 1]) * xx[:, 0] ** (-1.0 / znu)

    A = Model("microscopic", lnR_A, param_names=("F", "ln_alpha", "ln_gD"),
              reference="this work, run_microscopic_ext.py (interference, dephasing, ZNA interaction term)")
    B = Model("transition", lnR_B, param_names=("ln_Rc", "z_nu", "a", "f_c"),
              reference="scaling form of Kravchenko et al. PRB 51, 7038 (1995)")
    thA = [b["F"], float(np.log(b["alpha_meV_nm"])), float(np.log(b["g_D"]["E"]))]
    sig = 0.03
    info = information(A, theta=thA, x=X, sigmas=sig)
    pred = lnR_A(thA, X)
    # starting point for B: its fit to the eight measured curves
    sf = json.load(open(os.path.join(R, "scaling_fit.json")))["best"]
    thB0 = [float(np.log(sf["R_c_ohm"])), sf["z_nu"], -3.0, 1.0]
    rejB = rejection_chance(A, thA, B, thB0, X, sig)
    bf = rejB["best_fit"]
    thB = [bf[k] for k in ("ln_Rc", "z_nu", "a", "f_c")] if isinstance(bf, dict) and "ln_Rc" in bf else thB0
    rejA = rejection_chance(B, thB, A, thA, X, sig)
    # in model A, where does dR/dT change sign as the gate moves the density, at each temperature?
    def gA(T, f):
        ef, gd = efE * f, b["g_D"]["E"] * f
        kf = np.sqrt(2 * np.pi * pE * f * 1e-14)
        so = max(((2 * ef / gd) / (2 * b["alpha_meV_nm"] * kf)) ** 2, 1.01)
        return x.g_model(T, ef, gd, b["F"], so=so, **FULL)[0]
    signs = {}
    fg = np.linspace(0.6, 1.6, 21)
    for T in (5.0, 10.0, 20.0, 40.0):
        d = np.array([gA(T * 1.05, f) - gA(T / 1.05, f) for f in fg])
        idx = np.where(np.diff(np.sign(d)) != 0)[0]
        fx = [fg[i] - d[i] * (fg[i + 1] - fg[i]) / (d[i + 1] - d[i]) for i in idx]
        signs["%g K" % T] = {"density_factor": [r3(v) for v in fx], "g_there": [r3(gA(T, v)) for v in fx]}
    return {"settings": {"T_K": Ts, "density_factors": fs, "reading_error_lnR": sig},
            "model_A_predictions_lnR": [r3(v) for v in pred],
            "error_bars_if_A": {k: r3(v) for k, v in info["sigma"].items()},
            "identifiable": bool(info["identifiable"]),
            "chance_to_reject_transition_if_microscopic": r3(rejB["chance"]),
            "noncentrality_B": r3(rejB["noncentrality"]),
            "chance_to_reject_microscopic_if_transition": r3(rejA["chance"]),
            "noncentrality_A": r3(rejA["noncentrality"]),
            "model_A_sign_change_with_density": signs}


def main():
    std, ext = st.curves(), st.curves((10.0, 70.0), 56.0)
    al = json.load(open(os.path.join(R, "microscopic_ext.json")))["six_all_refinements_phonons_at_bound"]["alpha_meV_nm"]
    out = {}
    for name, fn in (("spin_splitting_from_field_E", part_sia), ("B_and_C_variants", lambda: part_bc(std, al)),
                     ("alpha_profile_10_70K", lambda: part_alpha(ext)), ("phonon_profile", lambda: part_phonons(std)),
                     ("gated_sample_plan", part_plan)):
        if name != "spin_splitting_from_field_E" and "--old" not in sys.argv:
            continue              # superseded by run_full_followups.py and run_flat_line_test.py (full interaction form)
        out[name] = fn()
        print(name, json.dumps(out[name])[:700], flush=True)
        json.dump(out, open(os.path.join(R, "followups.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
