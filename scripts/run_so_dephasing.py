"""Can the resistance curves tell spin-orbit coupling from fast dephasing, and can a gated sample?

1. The six gases, 10 to 70 K, all refinements (as alpha_profile_10_70K of run_followups.py), on a grid of
   spin-orbit strength alpha and of the dephasing rate in units of the standard estimate (c_phi = 1 is
   hbar/tau_phi = k_B T ln(1 + g/2) / g). For each pair: F, rms and chi^2.
2. The gated-sample plan of run_followups.py (T = 4 to 60 K, densities 0.6 to 1.2 of E, 3 per cent
   readings) with the dephasing rate as a fourth free parameter: the error bars on F, alpha and c_phi,
   at (alpha, c_phi) = (1.0, 1), at the best pair of part 1, (1.5, 8), and at (0.15, 8), weak
   spin-orbit coupling with fast dephasing.
3. B and C (holes below (kl)_c localized) at the standard pair (1.0, 1) and at the best pairs of part 1;
   all eight gases with one F, 20 to 70 K, at (1.0, 1), (1.5, 4) and (2.0, 8).
usage: python3 scripts/run_so_dephasing.py -> results/so_dephasing.json (about 30 min; 'python3 scripts/run_so_dephasing.py bc' redoes only part 3)"""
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


def part_grid():
    ext = st.curves((10.0, 70.0), 56.0)
    rows = []
    for a in (0.15, 0.3, 0.6, 1.0, 1.5, 2.0, 3.0, 5.0):
        for c in (0.5, 1.0, 2.0, 4.0, 8.0, 16.0):
            o, p, res = x.fit(ext, rm.MET, alpha=a, ph=1.0, cphi=c, **FULL)
            rows.append({"alpha": a, "c_phi": c, "F": o["F"], "rms_lnR": o["rms_lnR"],
                         "chi2": r3(float(np.sum(res.fun ** 2))), "n": o["n_points"]})
            print(rows[-1], flush=True)
    best = min(rows, key=lambda r: r["chi2"])
    s2 = best["chi2"] / (best["n"] - 8)
    within = [r for r in rows if r["chi2"] - best["chi2"] <= 4 * s2]
    return {"grid": rows, "best": best,
            "within_two_sigma": [[r["alpha"], r["c_phi"], r["F"]] for r in within]}


def part_plan():
    from labplan import Model, information
    b = json.load(open(os.path.join(R, "microscopic_ext.json")))["six_all_refinements_10_70K"]
    efE, pE = rm.EF["E"], rm.PDEN["E"]
    Ts, fs = [4.0, 8.0, 15.0, 25.0, 40.0, 60.0], [0.6, 0.8, 1.0, 1.2]
    X = np.array([[T, f] for f in fs for T in Ts])

    def lnR(th, xx):
        F, lna, lngd, lnc = th
        v = []
        for T, f in xx:
            ef, gd = efE * f, np.exp(lngd) * f
            kf = np.sqrt(2 * np.pi * pE * f * 1e-14)
            so = max(((2 * ef / gd) / (2 * np.exp(lna) * kf)) ** 2, 1.01)
            v.append(np.log(x.H_E2 / x.g_model(T, ef, gd, F, so=so, cphi=np.exp(lnc), **FULL)[0]))
        return np.array(v)

    A = Model("microscopic, dephasing free", lnR, param_names=("F", "ln_alpha", "ln_gD", "ln_cphi"),
              reference="run_microscopic_ext.py with the dephasing rate free")
    out = {}
    for a, c in ((1.0, 1.0), (1.5, 8.0), (0.15, 8.0)):
        th = [b["F"], float(np.log(a)), float(np.log(b["g_D"]["E"])), float(np.log(c))]
        info = information(A, theta=th, x=X, sigmas=0.03)
        out["alpha=%g, c_phi=%g" % (a, c)] = {"identifiable": bool(info["identifiable"]),
                                              "error_bars": {k: (r3(v) if v is not None else None)
                                                             for k, v in (info["sigma"] or {}).items()}}
    return out


def part_bc():
    """B and C (holes below (kl)_c localized, as in run_microscopic_ext.py) at the best pairs of part 1."""
    std = st.curves()
    out = {}
    for a, c in ((1.0, 1.0), (1.5, 4.0), (2.0, 8.0), (3.0, 8.0)):
        o = x.fit(std, ["B", "C"], alpha=a, fit_klc=True, ph=1.0, cphi=c, **FULL)[0]
        out["alpha=%g, c_phi=%g" % (a, c)] = {"F": o["F"], "klc": o["klc"], "rms_lnR": o["rms_lnR"]}
        print(out, flush=True)
    for a, c in ((1.0, 1.0), (1.5, 4.0), (2.0, 8.0)):        # all eight gases, one F, 20 to 70 K
        o = x.fit(std, x.ALL, alpha=a, ph=1.0, fit_klc=True, cphi=c, **FULL)[0]
        out["all eight, one F, alpha=%g, c_phi=%g" % (a, c)] = {"F": o["F"], "klc": o["klc"],
                                                                "rms_lnR": o["rms_lnR"]}
        print(out, flush=True)
    return out


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "bc":          # add part 3 to an existing result
        out = json.load(open(os.path.join(R, "so_dephasing.json")))
        out["B_and_C_at_these_pairs"] = part_bc()
        json.dump(out, open(os.path.join(R, "so_dephasing.json"), "w"), indent=1)
        return
    out = {"grid_10_70K": part_grid()}
    json.dump(out, open(os.path.join(R, "so_dephasing.json"), "w"), indent=1)
    out["gated_plan_dephasing_free"] = part_plan()
    print(json.dumps(out["gated_plan_dephasing_free"], indent=1))
    out["B_and_C_at_these_pairs"] = part_bc()
    json.dump(out, open(os.path.join(R, "so_dephasing.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
