"""How much do the fits to the low-temperature curves really say? Each is set against the simplest
alternative, a resistance that does not change with temperature at all (one number per gas).

1. The six gases above g = 1: a flat line per gas (6 numbers), a straight line in T per gas (12), the
   scaling law (z nu, R_c and one amplitude per gas, fitted to all eight), and the theory of
   run_full_interaction.py (F, alpha and one Drude g per gas, 8 numbers), also without the hole-hole
   interaction and without interference. For each: rms in ln R in total and per gas, and the change of g on
   cooling from 56 K (60 K for D and E) to the lowest temperature, measured and calculated.
2. F held fixed: the rms against F shows how sharply the nearly flat curves fix it.
3. The printed Hall data of P1 to P4, 24 to 56 K: how the change of the resistance divides between Hall
   density and Hall mobility (slopes of the logarithms against ln T).
The resistance that heat adds is the one measured in clean gases of the same density (run_clean_heat.py; up to 1.75.0 the published vibrations).
usage: python3 scripts/run_flat_line_test.py -> results/flat_line_test.json (about 10 min)"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_full_interaction as rf  # noqa: E402
import run_microscopic as rm  # noqa: E402
import run_scaling_theory as st  # noqa: E402

R = os.path.join(HERE, "..", "results")
H_E2, MET = st.H_E2, rm.MET


def r3(x):
    return float("%.3g" % x)


def rms(v):
    return r3(np.sqrt(np.mean(np.asarray(v) ** 2)))


def change(T, g):
    """g at the lowest temperature over g at the highest one."""
    return r3(g[0] / g[-1])


def main():
    import run_clean_heat as ch
    rf.HEAT = lambda n, T: ch.resistance(ch.PD[n], T)              # since 1.76.0: heat part measured in clean gases of the same density, not the published vibrations
    cur = {n: v[v[:, 0] <= 60.0] for n, v in st.curves().items()}
    allc = st.curves()
    out = {"points": {n: len(allc[n]) for n in allc}}
    # simple curves
    flat, lin = {}, {}
    for n in MET:
        T, y = allc[n][:, 0], np.log(allc[n][:, 1])
        flat[n] = y - y.mean()
        lin[n] = y - np.polyval(np.polyfit(T, y, 1), T)
    out["flat"] = {"n_par": 6, "rms": rms(np.concatenate(list(flat.values()))), "per_gas": {n: rms(v) for n, v in flat.items()}}
    out["line_in_T"] = {"n_par": 12, "rms": rms(np.concatenate(list(lin.values()))), "per_gas": {n: rms(v) for n, v in lin.items()}}
    s = st.fit(allc, list(allc))
    res = {n: np.log(allc[n][:, 1] / s["R_c_ohm"]) - s["A"][n] * allc[n][:, 0] ** (-1 / s["z_nu"]) for n in allc}
    out["scaling_law_all_eight"] = {"z_nu": s["z_nu"], "R_c_ohm": s["R_c_ohm"], "g_c": s["g_c"], "rms": s["rms_lnR"],
                                    "rms_six": rms(np.concatenate([res[n] for n in MET])), "per_gas": {n: rms(v) for n, v in res.items()}}
    meas = {n: change(cur[n][:, 0], H_E2 / cur[n][:, 1]) for n in MET}
    out["g_lowest_over_56K_measured"] = meas
    variants = {"theory, t integral": dict(mode="full", tvar="t_int"), "theory, t = f": dict(mode="full", tvar="t_f"),
                "no interaction, alpha free": dict(mode="none"),
                "no interaction, alpha = 0.26 (largest computed)": dict(mode="none", alpha=0.26),
                "no interaction, alpha = 0.05 (smallest computed)": dict(mode="none", alpha=0.05),
                "no interference": dict(mode="full", wl=False, alpha=0.01),
                "theory, spin flips r=0.10 alpha=0.15": dict(mode="full", alpha=0.15, smag=0.10),
                "theory, spin flips r=0.04 alpha=0.15": dict(mode="full", alpha=0.15, smag=0.04),
                "theory, collisions x4": dict(mode="full", cphi=4.0), "theory, collisions x8": dict(mode="full", cphi=8.0)}
    out["theory"] = {}
    for lab, kw in variants.items():
        F = -0.1 if kw["mode"] == "none" else None                   # F plays no part then
        o, p = rf.fit(allc, MET, F=F, **kw)
        k2 = {k: v for k, v in kw.items() if k != "alpha"}
        m = {n: rf.model_R(n, allc[n][:, 0], p[3][n], p[0], p[1], **k2) for n in MET}
        sel = {n: allc[n][:, 0] <= 60.0 for n in MET}
        dev = {n: np.log(m[n] / allc[n][:, 1]) for n in MET}
        out["theory"][lab] = {"F": None if F is not None else o["F"], "F_err": o["F_err"], "alpha_meV_nm": o["alpha_meV_nm"], "rms": o["rms_lnR"],
                              "g_D": o["g_D"], "per_gas": {n: rms(v) for n, v in dev.items()},
                              "largest_miss": r3(max(np.abs(v).max() for v in dev.values())),
                              "g_lowest_over_56K": {n: change(None, H_E2 / m[n][sel[n]]) for n in MET}}
        print(lab, out["theory"][lab], flush=True)
    P = ["P1", "P2", "P3", "P4"]
    o, _ = rf.fit({n: allc[n] for n in P}, P, mode="full")
    out["P1_to_P4_alone"] = {"F": o["F"], "alpha_meV_nm": o["alpha_meV_nm"], "rms": o["rms_lnR"],
                             "rms_flat": rms(np.concatenate([flat[n] for n in P]))}
    o2, _ = rf.fit({n: allc[n] for n in ("D", "E")}, ["D", "E"], F=o["F"], alpha=o["alpha_meV_nm"], mode="full")
    out["D_E_with_F_from_P"] = {"rms": o2["rms_lnR"], "rms_flat": rms(np.concatenate([flat[n] for n in ("D", "E")]))}
    out["rms_against_F"] = {"%g" % F: {k: v for k, v in rf.fit(allc, MET, F=F, mode="full")[0].items() if k in ("alpha_meV_nm", "rms_lnR")}
                            for F in (-0.30, -0.35, -0.40, -0.43, -0.45, -0.47, -0.50, -0.55)}
    # Hall data
    hs = st.SAMP["Patelli_SI_hall_vs_T"]
    hall = {}
    for lab, key in (("P1", "pristine"), ("P2", "780C"), ("P3", "860C"), ("P4", "900C")):
        a = np.array([[np.nan if v is None else v for v in row] for row in hs[key]], float)
        a = a[(a[:, 0] >= 24) & (a[:, 0] <= 56)]
        x = np.log(a[:, 0])
        row = {}
        for nm, y in (("R_sh", a[:, 1]), ("mobility", a[:, 2]), ("density", a[:, 3])):
            c, V = np.polyfit(x, np.log(y), 1, cov=True)
            row[nm] = {"slope": r3(c[0]), "err": r3(np.sqrt(V[0, 0])), "24K_over_mean_48_56K": r3(y[0] / y[-2:].mean())}
        hall[lab] = row
    out["hall_split_24_56K"] = hall
    for k in ("flat", "line_in_T", "scaling_law_all_eight", "g_lowest_over_56K_measured", "P1_to_P4_alone", "D_E_with_F_from_P", "rms_against_F", "hall_split_24_56K"):
        print(k, out[k])
    json.dump(out, open(os.path.join(R, "flat_line_test.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
