"""Sample D: does it matter whether its 2 nm AlN layer holds Mg?

Zhang et al. give the barrier of D as Al0.25Ga0.75N (7 nm)/AlN (2 nm) and its SIMS gives the Mg of
the whole barrier, 1.1e13 cm^-2; 2 nm is below the SIMS depth resolution, so the Mg inside the AlN
is not measured. The earlier profiles put all of it in the AlGaN and none in the AlN. With the AlN
on top, next to the holes, that leaves the holes with no Mg on the barrier side; with the AlN below
it does not matter much. Here the same total is spread evenly over AlGaN and AlN (Mg depth in the
AlN 0.51 eV, lowered by the local field like the rest of the barrier). For both placements and both
choices this script gives
  - the model hole density (150 K) against the measured 9.6e12 cm^-2;
  - the neutral Mg sheet within the gas (barrier side, -6 to 0 nm; cap side, 0 to 3 nm);
  - the conductance with every neutral Mg in the gas at the quantum limit, alloy disorder (0.6 eV)
    and the charged centres, as in run_budget.py, and then with the allowances of run_closure.py
    (SIMS step factor 1.13 on the cap side, 1.3 on all neutral Mg in the gas, phonons 9 per cent,
    quantum corrections 0.51 to 0.95);
  - the hydrogen-like neutral-Mg g (acceptor radii 0.29 and 0.41 nm), as in run_neutral_2d.py.
The first case (AlN on top, no Mg in it) must reproduce budget.json and closure.json.
usage: python3 scripts/run_mg_in_aln.py -> results/mg_in_aln.json"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
sys.path.insert(0, HERE)
from holegas import transport as T  # noqa: E402
from holegas.prb import scatter2d as S2  # noqa: E402
from holegas.prb.constants import HBAR, M0, PI, Q  # noqa: E402
from gas_profiles import profile, SAMP  # noqa: E402
import run_neutral_2d as N  # noqa: E402

R = os.path.join(HERE, "..", "results")
SH = json.load(open(os.path.join(R, "sixband_shares.json")))
CL = json.load(open(os.path.join(R, "closure.json")))
H_E2 = 2 * PI * HBAR / Q ** 2
D_GRID = np.array([0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0])
QC = (np.log(5.0) / np.pi, np.log(20.0) / np.pi)


def r3(x):
    return float("%.3g" % x)


def run(below, mg_in_il):
    name = "Zheng D"
    s = SAMP[name]
    p = s["p2DHG"]
    sh = SH[name]
    lh = sh["light_share"]
    bands = [((1 - lh) * p, sh["m_heavy"]), (lh * p, sh["m_light"])]
    pr = profile(name, below, mg_in_il=mg_in_il)
    z, w, n0, dz = pr["z"], pr["w"], pr["n0"], pr["dz"]
    row = {"p_model": r3(pr["p_model"]), "p_measured": p}
    sheets = {}
    for lab, (lo, hi) in (("barrier side", (-6, 0)), ("cap side 0-3 nm", (0, 3))):
        m = (z > lo) & (z <= hi)
        sheets[lab] = float(n0[m].sum() * dz * 1e14)
    row["neutral_Mg_sheet_cm2"] = {k: r3(v) for k, v in sheets.items()}
    n2 = float(n0[(z > -3) & (z < 3)].sum() * dz * 1e14)
    row["neutral_Mg_within_3nm_cm2"] = r3(n2)
    # charged centres (as run_charged_sc.py)
    gas = T.Gas(bands)
    bar = pr["barrier"] & (z < 0)
    sheet = pr["na_ion"] * dz * 1e14
    bins = np.zeros(len(D_GRID))
    for zz, ss in zip(z[bar], sheet[bar]):
        bins[np.argmin(np.abs(D_GRID - (-zz)))] += ss
    rb = T.conductance(gas, [(-1, float(n), float(d)) for n, d in zip(bins, D_GRID) if n > 0])
    cap = (z > 0) & (z < 2.0)
    rc = T.conductance(gas, [(-1, float(pr["na_ion"][cap].sum() * dz * 1e14), 0.0),
                             (+1, float(pr["nd"][cap].sum() * dz * 1e14), 0.0)])
    mh = bands[0][1] * M0
    r_bar = Q / (mh * rb["bands"][0]["mu_cm2Vs"] * 1e-4)
    r_cmp = Q / (mh * rc["bands"][0]["mu_cm2Vs"] * 1e-4)
    # alloy disorder, U = 0.6 eV (run_budget.alloy_rate)
    am = pr["alloy_mask"]
    i4 = float((w[am] ** 2).sum() * dz * 1e9)
    x = pr["x_al"]
    a, c = 0.3189e-9, (1 - x) * 0.5185e-9 + x * 0.4982e-9
    r_al = mh * (np.sqrt(3) * a * a * c / 4) * Q ** 2 * x * (1 - x) * i4 / HBAR ** 3 * 0.36
    r_lim = 4 * HBAR / mh * n2 * 1e4 + r_al + r_bar + r_cmp
    g_lim = p * 1e4 * Q ** 2 / (mh * r_lim) * H_E2
    row.update({"g_barrier_charged": r3(rb["g"]), "g_cap_charged": r3(rc["g"]), "share_in_AlGaN": r3(w[am].sum() * dz),
                "g_quantum_limit": r3(g_lim)})
    # allowances of run_closure.py
    n_bar_avg = s["nMg_bar"] / ((s["t_bar"] + s["t_il"]) * 1e-7)
    xf = max(1.0, (2 * s["N_Mg_interface"] - n_bar_avg) / s["N_Mg_interface"])
    n_cap = sheets["cap side 0-3 nm"]
    gx = 1 / (1 / g_lim + (xf - 1) * 2 * n_cap / (np.pi * p))
    n_all = sheets["cap side 0-3 nm"] + sheets["barrier side"]
    g_all = 1 / (1 / gx + 0.3 * 2 * n_all / (np.pi * p))
    gm = H_E2 / s["R_low"]
    target = [gm / 0.91 + q for q in QC]
    row.update({"g_all_allowances": r3(g_all), "drude_target_with_phonons": [r3(t) for t in target],
                "too_conductive_by": [r3(g_all / target[1]), r3(g_all / target[0])],
                "reached": bool(g_all <= target[1])})
    # hydrogen-like neutral Mg (run_neutral_2d.py)
    sel = (n0 > 1e-6) & (z > -6) & (z < 8)
    zs, ns, step = z[sel][::2], n0[sel][::2], 2 * dz
    for alab, a_nm in N.A_STAR.items():
        ha = HBAR ** 2 / (N.M_H * M0 * (a_nm * 1e-9) ** 2)
        g = 0.0
        for n_b, m_b in bands:
            k = S2.fermi_wavevector(n_b)
            mk = m_b * M0
            sig = np.array([N.sigma_centre(k, mk, z, w, z0, a_nm, ha) for z0 in zs])
            rate = HBAR * k / mk * np.sum(ns * 1e27 * step * 1e-9 * sig)
            g += n_b * 1e4 * Q ** 2 / (mk * rate) * H_E2
        row["g_neutral_" + alab] = r3(g)
    return row


def main():
    out = {}
    for below in (False, True):
        for mg in (False, True):
            key = "AlN %s, %s" % ("below" if below else "on top", "Mg in AlN" if mg else "no Mg in AlN")
            out[key] = run(below, mg)
            print(key, out[key], flush=True)
            json.dump(out, open(os.path.join(R, "mg_in_aln.json"), "w"), indent=1)
    out["check_against_closure"] = {"AlN on top": CL["Zheng D"]["g_limit_all_allowances"],
                                    "AlN below": CL["Zheng D AlN below"]["g_limit_all_allowances"]}
    json.dump(out, open(os.path.join(R, "mg_in_aln.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
