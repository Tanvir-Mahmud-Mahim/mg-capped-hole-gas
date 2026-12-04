"""Can the Mg alone reach the measured conductance, granting it every benefit of the doubt?

Two allowances, each taken at its edge:
  (a) Quantum corrections. Near g = 1 to 2, interference and interaction corrections to the Drude
      conductance are of order (1/pi) ln(tau_phi / tau) in units of e^2/h (Lee and Ramakrishnan,
      Rev. Mod. Phys. 57, 287 (1985)), 0.51 to 0.95 for a phase-breaking time tau_phi of 5 to 20
      scattering times. If they lower g, the Drude g behind the data is g_meas + 0.51 to 0.95.
      (GaN/AlGaN/GaN hole gases show weak antilocalization below about 40 mT, Yamada et al., Appl.
      Phys. Lett. 124, 262102 (2024): spin-orbit coupling reverses the interference correction only
      beyond a length of tens of nm, so it is taken here as lowering g.)
  (b) Strength. Every neutral Mg in the gas scatters at the 2D quantum limit (4 hbar / m each). The
      hydrogen-like model gives the strongest ones 0.55 to 0.76 of it (run_neutral_2d.py), and at most
      0.89 with an interaction-enhanced hole mass (run_strength_scan.py), so this goes beyond what a
      Mg atom can do.
The quantum-limit g is that of run_budget.py (a heavy band holding all holes, alloy disorder with
U = 0.6 eV and the charged centres). Also tested: more cap Mg at the interface than the SIMS reading.
Depth smearing makes SIMS read the average of the two sides of a step, so the cap Mg just above the
interface is at most 2 N_int - N_bar, with N_bar the barrier Mg averaged over the barrier
(nMg_bar / t_bar); for P3 the Mg falls sharply in the AlGaN (Patelli et al.), N_bar = 0. The cap-side
neutral Mg is multiplied by x = (2 N_int - N_bar) / N_int (at least 1): 1/g(x) = 1/g(1) + (x - 1) 2 n_cap / (pi p).
Then the remaining input uncertainties, also at their edges: the SIMS calibration (to the nominal doping,
about 30 per cent), taken as 1.3 times all neutral Mg in the gas, and phonons for D, whose lowest
resistance is reached at 60 to 80 K: at most 9 per cent of the resistance at 80 K (bound from the printed
mobilities of Patelli et al., run_extra_checks.py), so its impurity-limited g is g_meas / 0.91. For E
(20 K), P3 (24 K) the phonon share is taken as zero; B and C reach their lowest resistance at 80 to
250 K, where the bound does not apply, and are left without it.
usage: python3 scripts/run_closure.py  (needs results of run_budget.py, run_neutral_2d.py)
-> results/closure.json"""
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "..", "results")
BUD = json.load(open(os.path.join(R, "budget.json")))
NEU = json.load(open(os.path.join(R, "neutral_2d.json")))
SAMP = json.load(open(os.path.join(HERE, "..", "data", "samples.json")))
QC = (1 / np.pi * np.log(5.0), 1 / np.pi * np.log(20.0))


def r3(x):
    return float("%.3g" % x)


out = {"quantum_correction_range": [r3(q) for q in QC]}
for key in ("Zheng B", "Zheng C", "Zheng D", "Zheng D AlN below", "Zheng E / Ng", "Patelli 860C"):
    b = BUD[key]
    s = SAMP[key.replace(" AlN below", "")]
    p, gm = b["p"], b["g_meas"]
    n_cap = NEU[key]["neutral_Mg_sheet_cm2_within_gas"]["cap side 0-3 nm"]
    t_bar = s["t_bar"] + s.get("t_il", 0.0)
    n_bar_avg = s["nMg_bar"] / (t_bar * 1e-7) if "nMg_bar" in s else 0.0
    x = max(1.0, (2 * s["N_Mg_interface"] - n_bar_avg) / s["N_Mg_interface"])
    target = [gm + q for q in QC]
    g1 = b["g_quantum_limit"]
    gx = 1 / (1 / g1 + (x - 1) * 2 * n_cap / (np.pi * p))
    row = {"g_meas": r3(gm), "drude_target": [r3(t) for t in target],
           "barrier_Mg_avg_cm3": r3(n_bar_avg), "cap_Mg_at_interface_cm3": s["N_Mg_interface"],
           "largest_cap_factor_from_SIMS_step": r3(x),
           "g_limit": r3(g1), "g_limit_with_cap_factor": r3(gx),
           "too_conductive_by_at_limit": [r3(g1 / target[1]), r3(g1 / target[0])],
           "too_conductive_by_at_limit_with_cap_factor": [r3(gx / target[1]), r3(gx / target[0])],
           "reached": bool(gx <= target[1])}
    n_all = sum(NEU[key]["neutral_Mg_sheet_cm2_within_gas"].values()) if key != "Patelli 860C" else n_cap
    g_all = 1 / (1 / gx + 0.3 * 2 * n_all / (np.pi * p))
    f_ph = 0.09 if key.startswith("Zheng D") else 0.0
    target2 = [gm / (1 - f_ph) + q for q in QC]
    row.update({"g_limit_all_allowances": r3(g_all), "drude_target_with_phonons": [r3(t) for t in target2],
                "too_conductive_by_all_allowances": [r3(g_all / target2[1]), r3(g_all / target2[0])],
                "reached_all_allowances": bool(g_all <= target2[1])})
    out[key] = row
    print(key, row)
json.dump(out, open(os.path.join(R, "closure.json"), "w"), indent=1)
