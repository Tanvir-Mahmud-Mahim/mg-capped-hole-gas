"""A gas from another group as a test of the picture: Wang et al., Appl. Phys. Lett. 129, 063306 (2026).

Their non-etched sample is a p-GaN-gate stack (95 nm p-GaN with 4e19 cm^-3 Mg / 14.5 nm Al0.23Ga0.77N /
1 nm AlN / GaN) after a thin-Mg anneal of the surface. They give its sheet resistance from 20 to 300 K and
its Hall density and mobility from 41 to 300 K (their Fig. 4(g), (h), read here; data/samples.json,
'Wang 2026'). Their etched control (50 nm p-GaN with 2e19 cm^-3 Mg on i-GaN, same surface treatment)
freezes out with E_A = 0.197 eV (their Fig. 4(b), (d)), so below about 150 K the cap carries no current
and the conduction of the non-etched sample is the hole gas, as they note. None of these data were used
to build or fit the model. Here:
1. Consistency of the reading: 1/(e p mu) from the Hall data against the read R(T); g at the minimum;
   spread of the Hall density.
2. Where it sits: g at the minimum against the crossover band of Fig. 2(a) (1.65 to 1.89).
3. The rise on cooling (20 to 90 K), with E_F from the Hall density (heavy band, same band shares as P3):
   (a) the edge picture of run_mobility_edge.py (g_D matched at the minimum, (k l)_c fitted to the rise
       between 30 and 90 K) and the rise to 20 K it predicts with the values of B and C;
   (b) the edge alone with g_D free on 20 to 70 K (as run_bc_robust.py);
   (c) the full model with the values of the six metallic gases (F and alpha of
       run_full_interaction.py, no edge), g_D free.
4. Hopping in a Mg-doped cap: the etched control bounds a parallel path that does not freeze out; this is
   compared with the path that the Hall rise of P1 to P4 would need at 24 K (run_hall_paths.py).
5. Short-range centres the gas needs at the quantum limit, n = pi p / (2 g_D), against the neutral Mg
   that the nominal cap doping puts within 3 nm of the interface.
6. The gas of Pardon et al. (measured only down to 77 K): its predicted rise and thermopower with the
   lower edge that this gas gives, next to the values of B and C (run_mobility_edge.py).
7. Density: the self-consistent model for this stack with 0 to 2e19 cm^-3 Mg in the barrier (both sets of
   polarization constants), read from results/wang_density.json (made with --density, about 40 min).
usage: python3 scripts/run_wang_check.py [--density] -> results/wang_check.json (a few minutes)"""
import json
import os
import sys
import warnings

import numpy as np
from scipy.optimize import minimize_scalar

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "src"))
import run_full_interaction as fi  # noqa: E402
import run_microscopic as rm  # noqa: E402
import run_mobility_edge as me  # noqa: E402

R = os.path.join(HERE, "..", "results")
SAMP = json.load(open(os.path.join(HERE, "..", "data", "samples.json")))
W = SAMP["Wang 2026"]
KBC = json.load(open(os.path.join(R, "mobility_edge.json")))["klc_range"]          # C, B
H_E2, QE, KB = 25812.807, 1.602176634e-19, rm.KB
r3 = fi.r3
SIX = json.load(open(os.path.join(R, "full_interaction.json")))["six_gases_10_70K"]["full, t integral, standard collisions"]
CUR = np.array(W["RT_20_100K_every_5K"])
R90 = float(np.interp(90.0, CUR[:, 0], CUR[:, 1]))
EF3 = json.load(open(os.path.join(R, "extra_checks.json")))["Patelli 860C"]["subbands"]["EF_heavy_at_measured_p_meV"]


def ef_of(p):
    return EF3 * p / SAMP["Patelli 860C"]["p2DHG"]          # same band shares as P3


def part_data():
    hall = np.array(W["Hall_T_p_mu"])
    rh = 1 / (QE * hall[:, 1] * hall[:, 2])
    rt = np.interp(hall[:, 0], CUR[:, 0], CUR[:, 1], right=np.nan)
    ok = ~np.isnan(rt)
    sel = hall[:, 0] <= 145
    return {"g_at_minimum": r3(H_E2 / W["R_low"]), "g_at_20K": r3(H_E2 / CUR[0, 1]),
            "rise_20K_over_90K": r3(CUR[0, 1] / R90),
            "Hall_R_over_read_R_41_to_80K": [r3(v) for v in (rh[ok] / rt[ok])],
            "Hall_density_41_145K_mean_min_max": [r3(hall[sel, 1].mean()), r3(hall[sel, 1].min()), r3(hall[sel, 1].max())],
            "Hall_angle_at_0.7T": r3(hall[:, 2].max() * 1e-4 * 0.7),
            "E_F_meV_mean_min_max_density": [r3(ef_of(v)) for v in (1.5e13, 1.2e13, 1.8e13)]}


def part_edge_picture():
    out = {}
    for p in (1.2e13, 1.5e13, 1.8e13):
        ef = ef_of(p)
        for tmin in (85.0, 90.0):
            g = H_E2 / np.interp(tmin, CUR[:, 0], CUR[:, 1])
            sel = (CUR[:, 0] >= 30) & (CUR[:, 0] <= tmin)
            Ts, Rm = CUR[sel, 0], CUR[sel, 1]
            Rref = np.interp(tmin, CUR[:, 0], CUR[:, 1])

            def cost(k):
                Rmod, _ = me.model_R(Ts, ef, g, tmin, k)
                R0, _ = me.model_R([tmin], ef, g, tmin, k)
                return float(np.sum((np.log(Rmod / R0[0]) - np.log(Rm / Rref)) ** 2))
            r = minimize_scalar(cost, bounds=(0.2, 2.0), method="bounded")
            pr = me.predict(ef, g, tmin, 20.0, r.x)
            out["p=%.2g, T_min=%g" % (p, tmin)] = {
                "E_F_meV": r3(ef), "klc_best": r3(r.x), "rms_lnR": r3(np.sqrt(r.fun / len(Ts))),
                "g_drude": pr["g_drude"], "edge_above_EF_meV": pr["edge_above_EF_meV"],
                "rise_20K_predicted": pr["rise_low_over_min"],
                "rise_20K_with_klc_of_C": me.predict(ef, g, tmin, 20.0, KBC[0])["rise_low_over_min"],
                "rise_20K_with_klc_of_B": me.predict(ef, g, tmin, 20.0, KBC[1])["rise_low_over_min"]}
    out["measured_rise_20K"] = r3(CUR[0, 1] / R90)
    return out


def register(p):
    rm.EF["W"] = fi.EF["W"] = ef_of(p)
    rm.PDEN["W"] = p
    rm.KF["W"] = np.sqrt(2 * np.pi * p * 1e-14)


def part_models():
    c70 = CUR[CUR[:, 0] <= 70]
    out = {}
    for p in (1.2e13, 1.5e13, 1.8e13):
        register(p)
        row = {}
        for lab, (F, a, kc) in (("six metallic gases, no edge", (SIX["F"], SIX["alpha_meV_nm"], None)),):
            def f(lg):
                m = fi.model_R("W", c70[:, 0], np.exp(lg), F, a, klc=kc, mode="full")
                return np.sqrt(np.mean(np.log(m / c70[:, 1]) ** 2))
            r = minimize_scalar(f, bounds=(np.log(0.2), np.log(8.0)), method="bounded")
            m = fi.model_R("W", np.array([20.0, 90.0]), np.exp(r.x), F, a, klc=kc, mode="full")
            row[lab] = {"g_D": r3(np.exp(r.x)), "rms_lnR_20_70K": r3(r.fun), "rise_20K_over_90K": r3(m[0] / m[1])}
        best = (9.0, None, None)
        for kc in np.linspace(0.3, 2.4, 43):
            def f(lg):
                m = fi.model_R("W", c70[:, 0], np.exp(lg), -0.3, 0.52, klc=kc, mode="none", wl=False)
                return np.sqrt(np.mean(np.log(m / c70[:, 1]) ** 2))
            r = minimize_scalar(f, bounds=(np.log(0.2), np.log(8.0)), method="bounded")
            if r.fun < best[0]:
                best = (float(r.fun), float(kc), float(np.exp(r.x)))
        row["edge alone, g_D free"] = {"rms_lnR_20_70K": r3(best[0]), "klc": r3(best[1]), "g_D": r3(best[2]),
                                       "edge_over_EF": r3(best[1] / best[2])}
        out["p=%.2g" % p] = row
        print(p, row, flush=True)
    return out


def part_hopping():
    ctl = np.array(W["etched_control_Rsh"]["T_K_Rsh_ohm"])
    x = 1000 / ctl[:, 0]
    k, b = np.polyfit(x[:-1], np.log(ctl[:-1, 1]), 1)           # activated fit without the coldest point
    ext = np.exp(k * x[-1] + b)
    paths = json.load(open(os.path.join(R, "hall_paths.json")))
    tab = SAMP["Patelli_SI_hall_vs_T"]
    need = {}
    for lab, key in (("P1", "pristine"), ("P2", "780C"), ("P3", "860C"), ("P4", "900C")):
        r24 = [r[1] for r in tab[key] if r[0] == 24][0]
        s = paths[lab]["share_at_24K_percent"]["0.0"] / 100
        need[lab] = r3(r24 / s)
    bound_50 = ctl[-1, 1]
    return {"E_A_from_R_eV": r3(k * 1000 * 8.617333e-5),
            "R_167K_measured": r3(bound_50), "R_167K_activated_extrapolation": r3(ext),
            "parallel_path_bound_50nm_ohm": r3(bound_50),
            "parallel_path_bound_scaled_to_100nm_ohm": r3(bound_50 / 2),
            "path_needed_at_24K_ohm": need,
            "margin": {lab: r3(bound_50 / 2 / v) for lab, v in need.items()}}


def part_centres():
    out = {}
    for p in (1.2e13, 1.5e13, 1.8e13):
        for gd in (0.86, 0.95, 1.03):
            out["p=%.2g, g_D=%.2f" % (p, gd)] = r3(np.pi * p / (2 * gd))
    out["neutral_Mg_within_3nm_cap_side_at_nominal_4e19"] = r3(4e19 * 3e-7)
    return out


def part_pardon():
    d = json.load(open(os.path.join(R, "mobility_edge.json")))["predictions"]["Pardon 2026 (prediction)"]
    ef0, g = d["EF_meV"], d["g_meas"]
    out = {}
    for k in (0.85, 1.0):
        row = {"rise_40K": me.predict(ef0, g, 77.0, 40.0, k)["rise_low_over_min"],
               "rise_20K": me.predict(ef0, g, 77.0, 20.0, k)["rise_low_over_min"], "thermopower_uV_per_K": {}}
        for ef in (0.89 * ef0, ef0, 1.11 * ef0):
            gd = me.brentq(lambda x: x * me.frac(77.0, ef, k * ef / x) - g, g, 50 * g)
            row["thermopower_uV_per_K"]["EF=%.2f" % ef] = {T: r3(me.seebeck(T, ef, k * ef / gd)) for T in (65.0, 77.0, 150.0, 300.0)}
        out["klc=%.2f" % k] = row
    out["with B and C values"] = {k: v["rise_low_over_min"] for k, v in d["model"].items()}
    return out


def density_key(consts, nb, fieldion, low):
    return "%s, barrier Mg %.2g cm^-3%s, cap %s" % (consts, nb, " field-ionized" if fieldion else "",
                                                   "lowered to 1.2e19 over its last 10 nm" if low else "nominal")


def solve_density(consts, nb, fieldion=False, low=False):
    from holegas import build as B
    kw = dict(x_bar=0.23, t_bar=14.5, t_p=95, Na_p=4e19, Na_bar=nb, T=100.0, phi_B=2.2, t_buf=250.0, consts=consts,
              x_interlayer=1.0, t_interlayer=1.0, interlayer_below=True)
    if fieldion:
        kw["Ea_bar"] = 0.02
    if low:
        kw.update(t_pint=10.0, Na_pint=1.2e19)
    st = B.stack(**kw)
    r = st.solve(tol=1e-5, max_outer=150)
    d = B.sheets(st, r)
    return {**{k: r3(v) for k, v in d.items()}, "converged": bool(r["converged"])}


# (1e19 field-ionized with the lowered cap did not converge within 150 outer steps and is left out)
CASES = ([(c, nb, False, False) for c in ("BFV", "HSE") for nb in (0.0, 5e18, 1e19, 2e19)]
         + [(c, nb, True, low) for c in ("BFV", "HSE") for nb, low in ((1e19, False), (2e19, False), (2e19, True))])


def part_density(run):
    """At 100 K; the solves are independent and can be run in parallel (each a few minutes)."""
    f = os.path.join(R, "wang_density.json")
    res = json.load(open(f)) if os.path.exists(f) else {}
    if run:
        for case in CASES:
            k = density_key(*case)
            if k not in res:
                res[k] = solve_density(*case)
                print(k, res[k], flush=True)
                json.dump(res, open(f, "w"), indent=1)
    return res or None


def main():
    out = {"data": part_data(), "trace_20_100K": [CUR[:, 0].tolist(), CUR[:, 1].tolist()]}
    print(out["data"], flush=True)
    out["edge_picture_30_90K"] = part_edge_picture()
    print(out["edge_picture_30_90K"], flush=True)
    out["models_20_70K"] = part_models()
    out["hopping_bound"] = part_hopping()
    print(out["hopping_bound"], flush=True)
    out["centres_needed_cm2"] = part_centres()
    out["pardon_with_this_edge"] = part_pardon()
    out["density_model"] = part_density("--density" in sys.argv)
    json.dump(out, open(os.path.join(R, "wang_check.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
