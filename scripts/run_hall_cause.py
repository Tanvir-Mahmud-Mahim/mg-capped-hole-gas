"""What makes the Hall density of P1 to P4 rise on cooling? Three more candidates, each computed.

run_hall_temperature.py and run_hall_paths.py exclude the interaction correction to the Hall coefficient (with
the F of the resistance fits), thermal light holes, an energy-dependent collision time, and (with
run_wang_check.py) hopping in a Mg-doped cap. Here:
1. Patches of different density. Let the local density be p(r) = <p>(1 + e(r)) with a small, smooth random
   e (rms s) and the local conductance g ~ p^k (k = d ln g / d ln p). In two dimensions, to second order in
   s, the weak-field Hall density is
        p_H / <p> = 1 + (k - 1) s^2.
   Derivation: sigma_xy^eff = < sigma_xy(r) det[E1(r), E2(r)] > with E1, E2 the zero-field fields for unit
   applied fields along x and y (first order in B), <det> = 1 for periodic fields, the first-order det is
   -k e, sigma_eff = <sigma> - var(sigma)/(2<sigma>); then R_eff = [1 - (2k - 1) s^2] / [1 - k s^2].
   Check: a layered medium (exact, any s) gives R = <mu>/(e <p mu>), which agrees to second order.
   In the model the quantum corrections hardly depend on p while the Drude g is proportional to p (neutral
   Mg, constant mobility), so k = g_D / g. A gas whose conductance rises on cooling has k falling, and the
   patches then lower its Hall density; a gas that turns insulating has k rising, and they raise it. For
   B and C (edge picture, g_D and E_F proportional to p, (k l)_c fixed) k is computed numerically.
2. An interaction constant that changes with temperature, F(T) = F70 + b ln(70 K / T), fitted to the six
   resistance curves (10 to 70 K, full form), free and with F(24 K) held at the values the Hall rise needs
   (-0.62, -0.73, -0.85; run_hall_temperature.py).
3. The run-to-run difference of P3 (its Hall table and its resistance table differ by 7.7 % at 24 K and up
   to 2.2 % at 40 to 80 K) next to its Hall rise.
4. Any parallel path ('--paths'). With a path of sheet conductance s and no Hall voltage, p_H = p (1 + x)^2,
   x = s / (sigma - s), sigma the measured total. If s does not grow on cooling and p is fixed, the Hall
   density at 24 K over that at 48 K is at most [sigma24/(sigma24 - s)]^2 / [sigma48/(sigma48 - s)]^2, which is
   below 1 for any s when the gas grows more conductive on cooling (P1, P3); for P2 and P4 it reaches the
   measured rise only for a path carrying a large share of the current. A path small enough to be minor has
   g = (h/e^2) s of a few hundredths to 0.15 (holes hopping, or electrons with a Hall voltage of their own,
   from run_hall_paths.py); spread over the sample, such a path is far below g = 1 and conducts less on
   cooling, not more.
5. Screened charged centres ('--charged'). Das Sarma and Hwang (Phys. Rev. Lett. 95, 016401 (2005)) showed
   that screened charged impurities make the Hall coefficient of a dilute 2D hole gas change with
   temperature, through the energy dependence of the collision time, and proposed this for the GaAs rise of
   Gao et al. Here the charged centres are a small share eps of the scattering (results/hot_gas.json,
   results/budget.json; eps is taken against the Drude resistance, g_D = g_meas + 1.3, the largest the
   model allows). With 1/tau = a [1 + eps psi(E)], <psi> = 1, the Hall factor is
   r_H = <tau^2>/<tau>^2 = 1 + eps^2 var(psi) + ..., second order in eps. It is computed exactly for a 2D
   degenerate gas (weight E (-df/dE), constant density of states) with psi ~ (E/E_F)^(-n), n = -1 to 3,
   at 24 and 48 K (P3) or 20 and 70 K (D, E), and compared with the measured rise of the Hall density.
usage: python3 scripts/run_hall_cause.py [--paths] [--charged] -> results/hall_cause.json (about 30 min; --paths seconds)"""
import json
import os
import sys
import warnings

import numpy as np
from scipy.optimize import least_squares

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_full_interaction as fi  # noqa: E402
import run_microscopic as rm  # noqa: E402
import run_mobility_edge as me  # noqa: E402
import run_scaling_theory as st  # noqa: E402

R = os.path.join(HERE, "..", "results")
SAMP = json.load(open(os.path.join(HERE, "..", "data", "samples.json")))
FULL = json.load(open(os.path.join(R, "full_interaction.json")))["six_gases_10_70K"]["full, t integral, standard collisions"]
EXTRA = json.load(open(os.path.join(R, "extra_checks.json")))
ME = json.load(open(os.path.join(R, "mobility_edge.json")))
H_E2 = 25812.807
r3 = fi.r3


def layered_check(k, s, n=200001):
    e = s * np.sqrt(3) * np.linspace(-1, 1, n)          # uniform distribution with rms s
    p = 1 + e
    mu = p ** (k - 1)
    return float(np.mean(p * mu) / np.mean(mu)), 1 + (k - 1) * s * s


def part_patches():
    out = {"formula": "p_H/<p> = 1 + (k - 1) s^2, k = d ln g / d ln p",
           "layered_exact_vs_formula": {"k=%g, s=%g" % (k, s): [r3(v) for v in layered_check(k, s)]
                                        for k in (1.0, 2.0, 3.0) for s in (0.1, 0.2)}}
    tab = SAMP["Patelli_SI_hall_vs_T"]
    met = {}
    for lab, key in (("P1", "pristine"), ("P2", "780C"), ("P3", "860C"), ("P4", "900C")):
        rows = {r[0]: r for r in tab[key]}
        g24, g80 = H_E2 / rows[24][1], H_E2 / rows[80][1]
        gd = FULL["g_D"][lab]
        dk = gd * (1 / g24 - 1 / g80)
        met[lab] = {"g_24K": r3(g24), "g_80K": r3(g80), "g_D": gd, "k_24K": r3(gd / g24), "k_80K": r3(gd / g80),
                    "change_of_pH_24K_over_80K_for_s": {str(s): r3(dk * s * s) for s in (0.1, 0.2, 0.3)}}
    out["metallic_P1_P4"] = met
    ins = {}
    fits = ME["fits"]
    for name, key in (("Zheng B", "B"), ("Zheng C", "C")):
        ef0 = fits[name]["EF_meV"]
        g = fits[name]["g_meas"]
        klc = fits[name]["klc_best"]
        _, gd0 = me.model_R([90.0], ef0, g, 90.0, klc)
        Ec = klc * ef0 / gd0                       # fixed: E_F and g_D both scale with p
        row = {}
        for T in (20.0, 70.0):
            gl = [gd0 * (1 + d) * me.frac(T, ef0 * (1 + d), Ec) for d in (-0.02, 0.02)]
            row["k_%dK" % T] = r3((np.log(gl[1]) - np.log(gl[0])) / (np.log(1.02) - np.log(0.98)))
        row["change_of_pH_20K_over_70K_for_s"] = {str(s): r3((row["k_20K"] - row["k_70K"]) * s * s) for s in (0.1, 0.2, 0.3)}
        ins[key] = row
    out["insulating_B_C_edge_picture"] = ins
    return out


def part_flowing_F():
    ext = st.curves((10.0, 70.0), 56.0)
    names = rm.MET

    def FT(T, F70, b):
        return np.clip(F70 + b * np.log(70.0 / T), -0.95, 0.5)

    def model(n, Ts, gd, F70, b, a):
        return np.array([fi.model_R(n, [T], gd, FT(T, F70, b), a, mode="full")[0] for T in Ts])

    def fitb(fixF24=None):
        def unpack(p):
            if fixF24 is None:
                F70, b, la = p[:3]
                g = p[3:]
            else:
                F70, la = p[:2]
                g = p[2:]
                b = (fixF24 - F70) / np.log(70 / 24)
            return F70, b, np.exp(la), dict(zip(names, np.exp(g)))

        def res(p):
            F70, b, a, g = unpack(p)
            return np.concatenate([np.log(model(n, ext[n][:, 0], g[n], F70, b, a) / ext[n][:, 1]) for n in names])
        g0 = [np.log(1.2 * H_E2 / ext[n][:, 1].min()) for n in names]
        if fixF24 is None:
            p0, lb, ub = [-0.45, 0.0, np.log(0.5)] + g0, [-0.9, -0.3, np.log(0.01)] + [np.log(0.05)] * 6, [0.2, 0.3, np.log(50)] + [np.log(30)] * 6
        else:
            p0, lb, ub = [-0.45, np.log(0.5)] + g0, [-0.9, np.log(0.01)] + [np.log(0.05)] * 6, [0.2, np.log(50)] + [np.log(30)] * 6
        r = least_squares(res, p0, bounds=(lb, ub), diff_step=1e-3)
        F70, b, a, g = unpack(r.x)
        return {"F_70K": r3(F70), "F_24K": r3(FT(24, F70, b)), "F_10K": r3(FT(10, F70, b)), "alpha_meV_nm": r3(a),
                "rms_lnR": r3(float(np.sqrt(np.mean(r.fun ** 2))))}
    out = {"constant_F_fit": {"F": FULL["F"], "rms_lnR": FULL["rms_lnR"]}, "F_free_to_change": fitb()}
    print(out, flush=True)
    for f24 in (-0.62, -0.73, -0.85):
        out["F_24K_held_at_%.2f" % f24] = fitb(f24)
        print(f24, out["F_24K_held_at_%.2f" % f24], flush=True)
    return out


def part_p3_runs():
    h = json.load(open(os.path.join(R, "hall_temperature.json")))
    return {"R_Hall_run_over_printed_R": h["data"]["P3"]["R_from_Hall_over_printed_R"],
            "pH_over_mean_64_80K": dict(zip(map(str, h["data"]["P3"]["T_K"]), h["data"]["P3"]["pH_over_mean_64_80K"]))}


def part_parallel_path():
    from scipy.optimize import brentq
    rt = SAMP["Patelli_SI_tables"]
    h = json.load(open(os.path.join(R, "hall_temperature.json")))["data"]
    hp = json.load(open(os.path.join(R, "hall_paths.json")))
    out = {}
    for lab, key in (("P1", "pristine"), ("P2", "780C"), ("P3", "860C"), ("P4", "900C")):
        tab = {int(round(t)): r for t, r in rt[key]}
        ph = dict(zip(h[lab]["T_K"], h[lab]["pH_over_mean_64_80K"]))
        gl, gh = H_E2 / tab[24], H_E2 / tab[48]
        rise = ph[24] / ph[48]

        def ratio(sg):
            return ((gl / (gl - sg)) / (gh / (gh - sg))) ** 2
        top = 0.999 * min(gl, gh)
        if ratio(top) > rise:
            sg = brentq(lambda v: ratio(v) - rise, 1e-9, top)
            need = {"g_path": r3(sg), "share_of_current_at_48K": r3(sg / gh)}
        else:
            need = "no constant path gives the rise"
        x = rise ** 0.5 - 1.0
        shares = hp[lab]["share_at_24K_percent"]
        out[lab] = {"g_24K": r3(gl), "g_48K": r3(gh), "pH_24K_over_48K": r3(rise),
                    "ratio_for_constant_path_g_0.05_0.15": [r3(ratio(0.05)), r3(ratio(0.15))],
                    "constant_path_needed": need,
                    "growing_path_g_at_24K_if_absent_at_48K": r3(x / (1 + x) * gl),
                    "electron_path_g_at_24K": {k: r3(float(v) / 100 * gl) for k, v in shares.items()
                                               if k in ("-300.0", "-1000.0", "-5000.0")}}
    return out


def hall_factor(eps, n, t):
    """r_H for 1/tau = 1 + eps psi(E), psi = x^-n normalized, x = E/E_F, t = T/T_F; 2D, constant DOS."""
    x = np.linspace(1e-4, 1 + 40 * t, 40001)
    mu = t * np.log(np.expm1(1 / t))                # 2D chemical potential, constant density of states
    z = np.clip((x - mu) / t, -700, 700)
    w = x * np.exp(z) / (t * (1 + np.exp(z)) ** 2)
    w /= np.trapezoid(w, x)
    psi = x ** (-float(n))
    psi /= np.trapezoid(w * psi, x)
    tau = 1.0 / (1.0 + eps * psi)
    return np.trapezoid(w * tau ** 2, x) / np.trapezoid(w * tau, x) ** 2


def part_charged_hall():
    hot = json.load(open(os.path.join(R, "hot_gas.json")))
    bud = json.load(open(os.path.join(R, "budget.json")))
    ef = {k: v["subbands"]["EF_heavy_at_measured_p_meV"] for k, v in EXTRA.items() if isinstance(v, dict) and "subbands" in v}
    out = {}
    for key, (tl, th) in (("Patelli 860C", (24, 48)), ("Zheng D", (20, 70)), ("Zheng D AlN below", (20, 70)),
                          ("Zheng E / Ng", (20, 70))):
        h = hot[key]
        gT = [v for k, v in h.items() if k.startswith("T=") and isinstance(v, dict)][0]["g_cap_charged"]
        g_ch = 1.0 / (1.0 / h["g_barrier_T0"] + 1.0 / min(gT, h["g_cap_charged_T0"]))
        gd = bud[key]["g_meas"] + 1.3
        eps = gd / g_ch
        tf = ef[key] / 0.08617
        worst = 0.0
        for n in np.linspace(-1, 3, 17):
            rl, rh = hall_factor(eps, n, tl / tf), hall_factor(eps, n, th / tf)
            worst = max(worst, abs(rh / rl - 1))
        out[key] = {"charged_share_of_drude_resistance": r3(eps), "T_F_K": r3(tf),
                    "max_change_of_Hall_density_between_%d_and_%d_K" % (tl, th): float("%.2g" % worst)}
    out["measured_rise_P1_P4_24K_over_48K"] = [r3(v["pH_24K_over_48K"]) for v in part_parallel_path().values()]
    return out


def main():
    if "--charged" in sys.argv:
        f = os.path.join(R, "hall_cause.json")
        out = json.load(open(f))
        out["screened_charges"] = part_charged_hall()
        print(json.dumps(out["screened_charges"], indent=1))
        json.dump(out, open(f, "w"), indent=1)
        return
    if "--paths" in sys.argv:
        f = os.path.join(R, "hall_cause.json")
        out = json.load(open(f))
        out["parallel_path"] = part_parallel_path()
        print(json.dumps(out["parallel_path"], indent=1))
        json.dump(out, open(f, "w"), indent=1)
        return
    out = {"patches": part_patches()}
    print(json.dumps(out, indent=0)[:3000], flush=True)
    out["P3_two_runs"] = part_p3_runs()
    out["F_changing_with_T"] = part_flowing_F()
    out["parallel_path"] = part_parallel_path()
    out["screened_charges"] = part_charged_hall()
    json.dump(out, open(os.path.join(R, "hall_cause.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
