"""The Hall density of the anneal series at every printed temperature, and what could make it rise on cooling.

Patelli et al. print, for each of the four pieces of one wafer (P1 pristine, P2 780 C, P3 860 C, P4 900 C),
the sheet resistance, Hall mobility and Hall density from 4 to 128 K (data/samples.json,
'Patelli_SI_hall_vs_T'; Hall with fields up to 0.8 T). Here:
1. The Hall density over its mean at 64 to 80 K, at each temperature; the scatter between 48 and 80 K,
   where the model expects no change; and the Hall angle mu B at 0.8 T.
2. Consistency of each table: 1/(e mu p) against the printed sheet resistance.
3. Candidate causes, each computed:
   (a) the interaction correction to the Hall coefficient (zna_full.hall_rel, Zala, Narozhny and Aleiner
       2001) with the fitted Drude g and Fermi energy, for F = -0.40 to -0.70, and the F that alone would
       give the measured rise;
   (b) the thermal share of light holes (two parabolic bands with the six-band masses, edge offset set
       by the six-band light-hole share at the density of each piece) for a light/heavy mobility ratio
       r = 2, 3.6 (the upper bound of the Hall analysis) and 4.5 (the coupled-band value), and whether
       the order of the predicted rises between the pieces matches the measured order;
   (c) an energy-dependent scattering time of the computed neutral Mg (exact partial waves, P3 profile):
       Hall factor <tau^2>/<tau>^2 and the thermal Drude factor <tau>/tau(E_F) (weights E (-df/dE));
   (d) a parallel path (run_hall_paths.py).
4. P3 refitted with the resistance implied by its Hall table instead of its printed resistance (they
   differ by up to 8 % at 24 K), to see how much the run-to-run difference moves F.
usage: python3 scripts/run_hall_temperature.py -> results/hall_temperature.json (about 10 min)"""
import json
import os
import sys
import warnings

import numpy as np
from scipy.optimize import brentq

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "src"))
import run_full_interaction as fi  # noqa: E402
import run_microscopic as rm  # noqa: E402
import run_scaling_theory as st  # noqa: E402
import zna_full as z  # noqa: E402

R = os.path.join(HERE, "..", "results")
SAMP = json.load(open(os.path.join(HERE, "..", "data", "samples.json")))
SH = json.load(open(os.path.join(R, "sixband_shares.json")))["Patelli 860C"]
FULL = json.load(open(os.path.join(R, "full_interaction.json")))["six_gases_10_70K"]["full, t integral, standard collisions"]
KEYS = (("P1", "pristine"), ("P2", "780C"), ("P3", "860C"), ("P4", "900C"))
QE, KB = 1.602176634e-19, rm.KB
r3 = fi.r3


def table(key):
    return [r for r in SAMP["Patelli_SI_hall_vs_T"][key] if r[0] <= 128]


def part_data():
    out = {}
    for lab, key in KEYS:
        rows = table(key)
        T = np.array([r[0] for r in rows if r[3] is not None])
        p = np.array([r[3] for r in rows if r[3] is not None]) * 1e-5          # cm^-2
        ref = p[(T >= 64) & (T <= 80)].mean()
        mid = p[(T >= 48) & (T <= 80)] / ref
        cons = [(r[0], r3(1 / (QE * r[2] * r[3] * 1e-5) / r[1])) for r in rows if None not in r and r[0] <= 80]
        mu = [r[2] for r in rows if r[0] <= 80]
        out[lab] = {"T_K": T.tolist(), "pH_over_mean_64_80K": [r3(v) for v in p / ref],
                    "scatter_48_80K_rms": r3(float(np.sqrt(np.mean((mid - 1) ** 2)))),
                    "Hall_angle_at_0.8T": [r3(min(mu) * 1e-4 * 0.8), r3(max(mu) * 1e-4 * 0.8)],
                    "R_from_Hall_over_printed_R": cons}
    return out


def part_interaction(data):
    out = {}
    for lab, key in KEYS:
        ef, gd = rm.EF[lab], FULL["g_D"][lab]
        T = np.array(data[lab]["T_K"])
        meas = np.array(data[lab]["pH_over_mean_64_80K"])
        sel = T <= 24
        Tl = T[sel]
        row = {"E_F_meV": r3(ef), "g_D": gd, "measured_low_T": dict(zip([str(t) for t in Tl], meas[sel].tolist()))}

        def model(F, t):
            ref = np.mean([1 / (1 + z.hall_rel(KB * tt, ef, gd, F)) for tt in (64.0, 72.0, 80.0)])
            return (1 / (1 + z.hall_rel(KB * t, ef, gd, F))) / ref
        row["model"] = {"%.2f" % F: {str(t): r3(model(F, t)) for t in Tl} for F in (-0.40, -0.45, -0.50, -0.60, -0.70)}
        # F that alone gives the measured value at 24 K
        target = meas[T == 24][0] if np.any(T == 24) else None
        if target is not None:
            try:
                row["F_needed_at_24K"] = r3(brentq(lambda F: model(F, 24.0) - target, -0.95, -0.3))
            except ValueError:
                row["F_needed_at_24K"] = "below -0.95"
        out[lab] = row
    return out


def part_light_holes():
    """Two parabolic bands: heavy (m_H) from 0, light (m_L) from Delta; Delta from the six-band light
    share at the six-band density (8e12) and E_F of the heavy band. Share f(T) at fixed density."""
    mh, ml, fl, p0 = SH["m_heavy"], SH["m_light"], SH["light_share"], SH["p"] * 1e-14     # nm^-2
    c = np.pi * 76.2                                    # pi hbar^2/m0 in meV nm^2
    ef = c * (1 - fl) * p0 / mh
    delta = ef - c * fl * p0 / ml
    out = {"Delta_meV": r3(delta), "m_heavy": r3(mh), "m_light": r3(ml)}

    def share(p, T):
        kT = KB * T
        nh = lambda mu: mh / c * kT * np.log1p(np.exp(mu / kT))
        nl = lambda mu: ml / c * kT * np.log1p(np.exp((mu - delta) / kT))
        mu = brentq(lambda m: nh(m) + nl(m) - p, -200, 200)
        return nl(mu) / p
    for lab, key in KEYS:
        p = np.mean([r[3] for r in table(key) if r[3] is not None and 64 <= r[0] <= 80]) * 1e-5 * 1e-14
        row = {}
        for r in (2.0, 3.6, 4.5):
            ratio = lambda f: (1 - f + f * r) ** 2 / (1 - f + f * r * r)
            f24, f80, f8 = share(p, 24.0), share(p, 80.0), share(p, 8.0)
            row["r=%.1f" % r] = {"share_8_24_80K": [r3(f8), r3(f24), r3(f80)],
                                 "pH_24K_over_80K": r3(ratio(f24) / ratio(f80)), "pH_8K_over_80K": r3(ratio(f8) / ratio(f80))}
        out[lab] = row
    meas = {lab: np.mean([r[3] for r in table(key) if r[0] == 24]) /
            np.mean([r[3] for r in table(key) if r[3] is not None and 64 <= r[0] <= 80]) for lab, key in KEYS}
    out["order_of_rise_at_24K"] = {"measured": sorted(meas, key=meas.get, reverse=True),
                                   "light holes, r=3.6": sorted(meas, key=lambda l: out[l]["r=3.6"]["pH_24K_over_80K"],
                                                                reverse=True)}
    return out


def part_energy_dependent_tau():
    """Rate of the computed neutral Mg against hole energy for P3 (heavy band), acceptor radius 0.41 nm."""
    from run_neutral_2d import sigma_centre, A_STAR, M_H
    from gas_profiles import profile
    from holegas.prb import scatter2d as S2
    from holegas.prb.constants import HBAR, M0
    pr = profile("Patelli 860C")
    zz, w, n0 = pr["z"], pr["w"], pr["n0"]
    sel = (n0 > 1e-6) & (zz > 0.0) & (zz < 8)
    zs, ns, step = zz[sel][::2], n0[sel][::2], 2 * pr["dz"]
    p = SAMP["Patelli 860C"]["p2DHG"]
    mh = SH["m_heavy"] * M0
    kF = S2.fermi_wavevector((1 - SH["light_share"]) * p)
    a = A_STAR["from E_A 0.41 nm"]
    ha = HBAR ** 2 / (M_H * M0 * (a * 1e-9) ** 2)
    eps = np.array([0.1, 0.25, 0.5, 1.0, 1.5, 2.2, 3.2, 4.5])
    rate = []
    for e in eps:
        k = kF * np.sqrt(e)
        sig = np.array([sigma_centre(k, mh, zz, w, z0, a, ha) for z0 in zs])
        rate.append(HBAR * k / mh * np.sum(ns * 1e27 * step * 1e-9 * sig))
    rate = np.array(rate)
    ef = rm.EF["P3"]
    out = {"E_over_EF": eps.tolist(), "rate_over_rate_EF": [r3(v) for v in rate / np.interp(1.0, eps, rate)]}
    for share_label, s in (("neutral Mg only", 1.0), ("neutral Mg as 45 % of the scattering", 0.45)):
        def tau(E):
            rr = np.interp(E / ef, eps, rate / np.interp(1.0, eps, rate), left=rate[0] / np.interp(1.0, eps, rate))
            return 1 / (s * rr + (1 - s))
        row = {}
        for T in (24.0, 56.0, 80.0):
            kT = KB * T
            mu = kT * np.log(np.expm1(ef / kT))
            E = np.linspace(1e-3, ef + 30 * kT, 4000)
            x = np.clip((E - mu) / kT, -300, 300)
            wgt = E * np.exp(x) / (1 + np.exp(x)) ** 2
            t = tau(E)
            m1 = np.trapezoid(wgt * t, E) / np.trapezoid(wgt, E)
            m2 = np.trapezoid(wgt * t * t, E) / np.trapezoid(wgt, E)
            row[str(T)] = {"Hall_factor": r3(m2 / m1 ** 2), "Drude_g_over_g_at_EF": r3(m1 / tau(ef))}
        row["pH_24K_over_80K"] = r3(row["80.0"]["Hall_factor"] / row["24.0"]["Hall_factor"])
        out[share_label] = row
    return out


def part_p3_alternative():
    ext = st.curves((10.0, 70.0), 56.0)
    alt = {n: ext[n].copy() for n in rm.MET}
    rows = {r[0]: r for r in table("860C")}
    for i, (T, Rp) in enumerate(alt["P3"]):
        r = rows.get(round(T))
        if r and None not in r:
            alt["P3"][i, 1] = 1 / (QE * r[2] * r[3] * 1e-5)
    o = fi.fit(alt, rm.MET, mode="full")[0]
    return {"F": o["F"], "rms_lnR": o["rms_lnR"], "printed_R_fit_F": FULL["F"]}


def main():
    out = {"data": part_data()}
    out["interaction_correction"] = part_interaction(out["data"])
    out["light_hole_share"] = part_light_holes()
    print(json.dumps(out, indent=0)[:3000], flush=True)
    out["energy_dependent_tau_P3"] = part_energy_dependent_tau()
    print(out["energy_dependent_tau_P3"], flush=True)
    out["P3_with_resistance_of_its_Hall_run"] = part_p3_alternative()
    print(out["P3_with_resistance_of_its_Hall_run"], flush=True)
    json.dump(out, open(os.path.join(R, "hall_temperature.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
