"""A minimal picture of the insulating rise: a mobility edge in a warm gas.

For short-range centres the scattering time tau hardly depends on energy (at the quantum limit
not at all), so k l = 2 E tau / hbar grows in proportion to the hole energy E, and the measured g, which
is 2 E_F tau / hbar, fixes it: k l(E) = g_D E / E_F, with g_D the Drude g. Following Mott, holes
with k l below an order-one value (k l)_c are taken as localized and holes above it as conducting
with the Drude rate. The edge is then at E_c = (k l)_c E_F / g_D, and
    g(T) = g_D (1 / E_F) int_{E_c}^inf E (-df/dE) dE,
with the chemical potential set by the fixed density, n = D kT ln(1 + exp(mu / kT)). Hopping below
the edge is left out, so the rise at the lowest temperatures is overestimated.
g_D is chosen so that g(T) matches the measured g at the resistance minimum; (k l)_c is the only
parameter. It is fitted to the plotted points of B and of C from 30 to 100 K (Zhang et al. Fig. 3(b)),
and the range found is then used for D, E and the Patelli anneal series (printed tables), and to predict
the rise of the spacer gas of Pardon et al. (2026), measured only down to 77 K, and its thermopower
(measured 0.3 to 0.4 mV/K from 65 to 300 K), with and without the edge.
usage: python3 scripts/run_mobility_edge.py -> results/mobility_edge.json"""
import json
import os

import numpy as np
from scipy.optimize import brentq, minimize_scalar

import phonons

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "..", "results")
SAMP = json.load(open(os.path.join(HERE, "..", "data", "samples.json")))
EXTRA = json.load(open(os.path.join(R, "extra_checks.json")))
RT = json.load(open(os.path.join(HERE, "..", "data", "zhang2026_fig3b_RT_digitized.json")))
KB = 8.617333e-2                                    # meV / K
for _n, _p in (("B", 2.9e12), ("C", 4.7e12)):        # what follows is the resistance without lattice vibrations (phonons.py; 10 % in B, 4 % in C at 100 K, nothing at 20 K)
    RT[_n] = [[t, v - phonons.resistance(_p, t)] for t, v in RT[_n]]


def r3(x):
    return float("%.3g" % x)


def frac(T, EF, Ec):
    """(1/E_F) int_{Ec} E (-df/dE) dE at fixed density."""
    kT = KB * T
    mu = kT * np.log(np.expm1(EF / kT)) if EF / kT < 600 else EF
    E = np.linspace(0.0, max(EF, Ec) + 45 * kT, 30000)
    x = np.clip((E - mu) / kT, -300, 300)
    mdf = np.exp(x) / (kT * (1 + np.exp(x)) ** 2)
    return np.trapezoid(np.where(E >= Ec, E, 0.0) * mdf, E) / EF


def seebeck(T, EF, Ec):
    """Thermopower (uV/K) of holes conducting above Ec, tau independent of energy, fixed density:
    S = (1/eT) <E - mu> weighted by E (-df/dE) above Ec (Mott-Cutler form, 2D)."""
    kT = KB * T
    mu = kT * np.log(np.expm1(EF / kT)) if EF / kT < 600 else EF
    E = np.linspace(0.0, EF + Ec + 60 * kT, 200000)
    x = np.clip((E - mu) / kT, -300, 300)
    s = E * np.exp(x) / (kT * (1 + np.exp(x)) ** 2) * (E >= Ec)
    return np.trapezoid((E - mu) * s, E) / np.trapezoid(s, E) / kT * 86.173


def model_R(Ts, EF, g_meas, T_min, klc):
    gd = brentq(lambda gd: gd * frac(T_min, EF, klc * EF / gd) - g_meas, g_meas, 50 * g_meas)
    return np.array([1.0 / (gd * frac(T, EF, klc * EF / gd)) for T in Ts]), gd


def fit(name, key, T_min, Tfit=(30.0, 100.0)):
    d = np.array(RT[key])
    EF = EXTRA[name]["subbands"]["EF_heavy_at_measured_p_meV"]
    g_meas = 25812.807 / float(np.interp(T_min, d[:, 0], d[:, 1]))
    sel = (d[:, 0] >= Tfit[0]) & (d[:, 0] <= Tfit[1])
    Ts, Rm = d[sel, 0], d[sel, 1]
    Rref = float(np.interp(T_min, d[:, 0], d[:, 1]))

    def cost(klc):
        Rmod, _ = model_R(Ts, EF, g_meas, T_min, klc)
        Rmod0, _ = model_R([T_min], EF, g_meas, T_min, klc)
        return float(np.sum((np.log(Rmod / Rmod0[0]) - np.log(Rm / Rref)) ** 2))
    res = minimize_scalar(cost, bounds=(0.2, 2.6), method="bounded")
    return {"EF_meV": r3(EF), "g_meas": r3(g_meas), "T_min_K": T_min, "klc_best": r3(res.x),
            "rms_lnR": r3(np.sqrt(res.fun / len(Ts)))}


def predict(EF, g_meas, T_min, T_low, klc):
    Rm, gd = model_R([T_low, T_min], EF, g_meas, T_min, klc)
    return {"g_drude": r3(gd), "edge_above_EF_meV": r3(klc * EF / gd - EF), "rise_low_over_min": r3(Rm[0] / Rm[1])}


def main():
    out = {"fits": {"Zheng B": fit("Zheng B", "B", 100.0), "Zheng C": fit("Zheng C", "C", 100.0)}}
    out["fits_20_100K"] = {"Zheng B": fit("Zheng B", "B", 100.0, (20.0, 100.0)), "Zheng C": fit("Zheng C", "C", 100.0, (20.0, 100.0))}
    out["fits_15_100K"] = {"Zheng C": fit("Zheng C", "C", 100.0, (15.0, 100.0))}
    ks = sorted(v["klc_best"] for v in out["fits"].values())
    out["klc_range"] = ks
    pred = {}
    d = {k: np.array(v) for k, v in RT.items()}
    for name, key, T_min, T_low in (("Zheng B", "B", 100.0, 20.0), ("Zheng C", "C", 100.0, 20.0),
                                    ("Zheng D", "D", 60.0, 20.0), ("Zheng E / Ng", "E", 60.0, 20.0)):
        EF = EXTRA[name]["subbands"]["EF_heavy_at_measured_p_meV"]
        Rm_ = lambda T: float(np.interp(T, d[key][:, 0], d[key][:, 1]))
        g = 25812.807 / Rm_(T_min)
        meas = Rm_(T_low) / Rm_(T_min)
        pred[name] = {"EF_meV": r3(EF), "g_meas": r3(g), "T_low_K": T_low, "measured_rise": r3(meas),
                      "model": {"klc=%.2f" % k: predict(EF, g, T_min, T_low, k) for k in ks}}
    pt = SAMP["Patelli_SI_tables"]
    for lab, key in (("P1", "pristine"), ("P2", "780C"), ("P3", "860C"), ("P4", "900C")):
        s = SAMP["Patelli " + key]
        arr = np.array(pt[key])
        i0 = int(np.argmin(arr[:, 1]))
        T_min, Rmin = arr[i0, 0], arr[i0, 1]
        T_low = arr[0, 0]
        ef3 = EXTRA["Patelli 860C"]["subbands"]["EF_heavy_at_measured_p_meV"]
        EF = ef3 * s["p2DHG"] / SAMP["Patelli 860C"]["p2DHG"]      # same band shares as P3
        g = 25812.807 / Rmin
        pred[lab] = {"EF_meV": r3(EF), "g_meas": r3(g), "T_low_K": float(T_low), "T_min_K": float(T_min),
                     "measured_rise": r3(arr[0, 1] / Rmin),
                     "model": {"klc=%.2f" % k: predict(EF, g, T_min, T_low, k) for k in ks}}
    # Pardon et al. (2026): spacer gas, 5e12 cm^-2, 52 kOhm at 77 K (lowest temperature measured), nearly
    # flat from 150 to 77 K. E_F scaled from C (same heavy-band mass at 4.7e12). Prediction of the rise to 20 K.
    pa = SAMP["Pardon 2026"]
    EF = EXTRA["Zheng C"]["subbands"]["EF_heavy_at_measured_p_meV"] * pa["p2DHG"] / SAMP["Zheng C"]["p2DHG"]
    g = 25812.807 / pa["R_low"]
    pred["Pardon 2026 (prediction)"] = {"EF_meV": r3(EF), "TF_K": r3(EF / KB), "g_meas": r3(g), "T_low_K": 20.0,
                                        "T_min_K": 77.0, "measured_rise": None,
                                        "model": {"klc=%.2f" % k: predict(EF, g, 77.0, 20.0, k) for k in ks},
                                        "model_40K": {"klc=%.2f" % k: predict(EF, g, 77.0, 40.0, k) for k in ks}}
    # thermopower of the Pardon gas (measured 0.3 to 0.4 mV/K, nearly constant from 65 to 300 K): with the
    # edge fixed by g at 77 K, and without an edge; density +-11 per cent (E_F 6.07 to 7.57 meV)
    th = {}
    for ef in (0.89 * EF, EF, 1.11 * EF):
        for k in ks:
            gd = brentq(lambda x: x * frac(77.0, ef, k * ef / x) - g, g, 50 * g)
            th["EF=%.2f, klc=%.2f" % (ef, k)] = {T: r3(seebeck(T, ef, k * ef / gd)) for T in (65.0, 77.0, 150.0, 300.0)}
        th["EF=%.2f, no edge" % ef] = {T: r3(seebeck(T, ef, 0.0)) for T in (65.0, 77.0, 150.0, 300.0)}
    pred["Pardon 2026 (prediction)"]["thermopower_uV_per_K"] = th
    out["predictions"] = pred
    for k, v in out.items():
        print(k, json.dumps(v, indent=None))
    json.dump(out, open(os.path.join(R, "mobility_edge.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
