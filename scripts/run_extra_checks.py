"""Further checks on what can and cannot set the conductance of the Mg-capped hole gases.

1. One subband. The hole subband energies of the self-consistent profiles (gas_profiles.py, 150 K):
   Fermi energy above the first subband and the gap to the second.
2. Threading dislocations. A dislocation is a line of charge f e per c-lattice constant (c0 = 0.5185 nm)
   threading the gas (Jena, Gossard and Mishra, Appl. Phys. Lett. 76, 1707 (2000)). Its potential is
   the sum of point charges along the line, each screened by the two-band hole gas (transport.py),
   and its cross section is computed with exact partial waves. f = 1 (one charge per c0) is the
   largest charge; densities 1e9 and 1e10 cm^-2 (the range Chowdhury et al. 2019 give for their
   GaN-on-Si p-GaN/AlGaN/GaN wafer).
3. Puddles from the ionized Mg. Random charged centres at distance s from a gas that screens them
   make the hole density vary by K0^(1/2), K0 = sum_j n_j / (8 pi s_j^2), and the gas breaks into
   puddles below the percolation density n_p = 0.12 n_i^(1/2) / s (Fogler, Phys. Rev. B 69, 121409
   (2004); Efros 1988 gives 0.11), i.e. n_p = 0.6 K0^(1/2). We take every charged centre of the
   self-consistent profile within 40 nm (ionized Mg and donors on both sides), at its distance from
   the hole centroid. Also the rms potential with linear screening, compared with the Fermi energy.
4. Hidden centres. Centres that scatter at the 2D quantum limit (4 hbar/m each) give g = pi p / (2 n).
   For each sample, the number n_extra of such centres that must be added to the identified
   scatterers to reach the measured g; compared with the Mg dose that SIMS measures near the
   interface (SIMS smears a profile in depth but keeps its dose).
5. Compensating donors. Ionized donors inside the gas (charge +1, exact partial waves): the sheet
   density needed to reach the measured g, as a fraction of the cap Mg in the first 2 nm.
6. Phonons. Upper bound from the printed Hall mobilities of Patelli et al. at 24 and 80 K: if all
   the change is phonon scattering, 1/mu_ph(80 K) = 1/mu(80 K) - 1/mu(24 K).
usage: python3 scripts/run_extra_checks.py -> results/extra_checks.json"""
import json
import os
import sys

import numpy as np
from scipy.special import j0

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
sys.path.insert(0, HERE)
from holegas import transport as T  # noqa: E402
from holegas.prb import scatter2d as S  # noqa: E402
from holegas.prb.constants import HBAR, M0, PI, Q  # noqa: E402
from gas_profiles import profile, SAMP  # noqa: E402

R = os.path.join(HERE, "..", "results")
SH = json.load(open(os.path.join(R, "sixband_shares.json")))
BUD = json.load(open(os.path.join(R, "budget.json")))
NEU = json.load(open(os.path.join(R, "neutral_2d.json")))
EPS0, ER, C0 = 8.8541878128e-12, 10.4, 0.5185
CASES = (("Zheng B", False), ("Zheng C", False), ("Zheng D", False), ("Zheng D", True),
         ("Zheng E / Ng", False), ("Patelli 860C", False))


def r3(x):
    return float("%.3g" % x)


def line_potential(gas, r_m, f=1.0, zmax=40.0, dz=0.25, q_max=40e9, n_q=1500):
    """Hole potential energy (J) of a charged line (charge +f e per c0) through the gas: the screened
    point-charge potentials of transport.Gas summed along the line in q space, then one Hankel
    transform."""
    zs = np.arange(0.0, zmax + dz / 2, dz)
    q = np.linspace(1e5, q_max, n_q)
    u = np.zeros(n_q)
    for zz in zs:
        wgt = (1.0 if zz > 0 else 0.5) * 2 * dz / C0          # both sides of the gas, f per c0
        u += wgt * np.array([gas.u_of_q(qq, zz) for qq in q])
    out = np.empty(len(r_m))
    for i0 in range(0, len(r_m), 500):
        rr = r_m[i0:i0 + 500]
        out[i0:i0 + 500] = np.trapezoid((q * u)[None, :] * j0(np.outer(rr, q)), q, axis=1) / (2.0 * PI)
    return f * out


def g_dislocation(gas, n_dis_cm2, f=1.0):
    V = line_potential(gas, T.R_GRID, f)
    sig = 0.0
    out = []
    for bd in gas.bands:
        k = S.fermi_wavevector(bd["n_s_cm2"])
        m = bd["m_over_m0"] * M0
        d = T.phase_shifts(k, m, T.R_GRID, V, m_max=25)
        s_tr = T.sigma_tr(k, d)
        rate = HBAR * k / m * n_dis_cm2 * 1e4 * s_tr
        sig += bd["n_s_cm2"] * 1e4 * Q * Q / (m * rate)
        out.append({"sigma_tr_nm": s_tr * 1e9, "unitary_s_wave_nm": 4 / k * 1e9})
    return sig * T.H_OVER_E2, out


def main():
    out = {}
    for name, below in CASES:
        key = name + (" AlN below" if below else "")
        s = SAMP[name]
        p = s["p2DHG"]
        sh = SH[name]
        lh = sh["light_share"]
        bands = [((1 - lh) * p, sh["m_heavy"])] + ([(lh * p, sh["m_light"])] if lh > 1e-3 else [])
        gas = T.Gas(bands)
        pr = profile(name, below)
        z, w, dz = pr["z"], pr["w"], pr["dz"]
        row = {"p_cm2": p}
        # 1. subbands
        eh = np.sort(pr["Eh_eV"])
        mh = sh["m_heavy"]
        ef_meas = PI * HBAR ** 2 * (1 - lh) * p * 1e4 / (mh * M0) / Q
        row["subbands"] = {"EF_above_E1_meV": r3(-eh[0] * 1e3), "E2_minus_E1_meV": r3((eh[1] - eh[0]) * 1e3),
                           "EF_heavy_at_measured_p_meV": r3(ef_meas * 1e3)}
        # 2. dislocations
        dis = {}
        for nd in (1e9, 1e10):
            g, det = g_dislocation(gas, nd)
            dis["%.0e" % nd] = {"g": r3(g), "heavy_sigma_tr_nm": r3(det[0]["sigma_tr_nm"]),
                                "heavy_s_wave_limit_nm": r3(det[0]["unitary_s_wave_nm"])}
        row["dislocations_f1"] = dis
        # 3. puddles
        zc = float(np.sum(z * w) * dz)
        q_cent = np.clip(pr["na_ion"] + pr["nd"], 0, None)          # charged centres, nm^-3
        sel = (np.abs(z) < 40) & (q_cent > 0)
        dist = np.sqrt((z[sel] - zc) ** 2 + 0.25)                  # nm; 0.5 nm floor for centres in the gas
        n_j = q_cent[sel] * dz                                      # nm^-2 per grid sheet
        K0 = float(np.sum(n_j / (8 * PI * dist ** 2)))             # nm^-4
        n_i = float(np.sum(n_j))
        s_eff = float(np.sqrt(n_i / (8 * PI * K0)))
        n_perc = 0.6 * np.sqrt(K0) * 1e14                           # cm^-2
        # linear screening rms potential (eV): <V^2> = sum n_j int d2q/(2pi)^2 [e^2/(2 eps (q+qTF))]^2 e^{-2 q s}
        aB = 4 * PI * ER * EPS0 * HBAR ** 2 / (mh * M0 * Q ** 2)
        qtf = 2 / aB
        qq = np.linspace(1e6, 3e10, 6000)
        v2 = 0.0
        for nn, dd in zip(n_j, dist):
            integ = (Q ** 2 / (2 * ER * EPS0 * (qq + qtf))) ** 2 * np.exp(-2 * qq * dd * 1e-9) * qq / (2 * PI)
            v2 += nn * 1e18 * np.trapezoid(integ, qq)
        row["puddles"] = {"charged_centres_within_40nm_cm2": r3(n_i * 1e14), "hole_centroid_nm": r3(zc),
                          "effective_distance_nm": r3(s_eff), "density_rms_cm2": r3(np.sqrt(K0) * 1e14),
                          "percolation_density_cm2": r3(n_perc), "p_over_percolation": r3(p / n_perc),
                          "rms_potential_linear_meV": r3(np.sqrt(v2) / Q * 1e3),
                          "rms_potential_over_EF": r3(np.sqrt(v2) / Q / ef_meas)}
        # 4. hidden quantum-limit centres
        b = BUD[key]
        for lab in ("lo", "hi"):
            n_need = PI * p / 2 * (1 / b["g_meas"] - 1 / b["g_known_" + lab])
            row["extra_unitary_centres_cm2_" + lab] = r3(max(n_need, 0.0))
        nnei = NEU[key]["neutral_Mg_sheet_cm2_within_gas"]
        row["neutral_Mg_in_gas_cm2"] = r3(sum(nnei.values()))
        row["SIMS_cap_Mg_last_3nm_cm2"] = r3(s["N_Mg_interface"] * 3e-7)
        row["SIMS_cap_Mg_last_10nm_cm2"] = r3(s["N_Mg_interface"] * 1e-6)
        row["SIMS_barrier_Mg_cm2"] = r3(s["nMg_bar"]) if "nMg_bar" in s else None
        # 5. compensating donors in the gas
        gd = T.conductance(gas, [(+1, 1e12, 0.0)])["g"]                  # g for 1e12 donors at d = 0
        for lab in ("lo", "hi"):
            inv_extra = 1 / b["g_meas"] - 1 / b["g_known_" + lab]
            n_don = max(inv_extra, 0.0) * gd * 1e12
            row["donors_needed_cm2_" + lab] = r3(n_don)
            row["compensation_needed_" + lab] = r3(n_don / (s["N_Mg_interface"] * 2e-7))
        row["g_per_1e12_donors_in_gas"] = r3(gd)
        out[key] = row
        print(key, json.dumps(row), flush=True)
    # unitary-centre count per neutral Mg in the gas needed by D and E, applied to B and C
    ratios = []
    for key in ("Zheng D", "Zheng D AlN below", "Zheng E / Ng"):
        r = out[key]
        ratios.append(PI * r["p_cm2"] / (2 * BUD[key]["g_meas"]) / r["neutral_Mg_in_gas_cm2"])
    out["unitary_centres_per_neutral_Mg_needed_D_E"] = [r3(min(ratios)), r3(max(ratios))]
    for key in ("Zheng B", "Zheng C", "Patelli 860C"):
        r = out[key]
        out[key]["g_with_D_E_ratio_at_unitary"] = [r3(PI * r["p_cm2"] / (2 * x * r["neutral_Mg_in_gas_cm2"]))
                                                   for x in (max(ratios), min(ratios))]
    # 6. phonon bound from Patelli et al.
    hall = SAMP["Patelli_SI_hall"]
    ph = {}
    for a in ("pristine", "780C", "860C", "900C"):
        m24, m80 = hall["24K"][a][0], hall["80K"][a][0]
        inv = 1 / m80 - 1 / m24
        ph[a] = {"mu24": m24, "mu80": m80, "mu_phonon_80K_lower_bound": r3(1 / inv) if inv > 0 else None,
                 "phonon_share_at_80K_upper_bound": r3(max(inv, 0) * m80)}
    out["phonon_bound_Patelli"] = ph
    print(json.dumps(ph))
    json.dump(out, open(os.path.join(R, "extra_checks.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
