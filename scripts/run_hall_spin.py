"""Two checks added in version 1.32.0.

1. Hall rise from aligned Mg spins (a candidate, not a result). Each neutral Mg holds one hole and so
   one spin. The perpendicular field of a Hall measurement aligns these spins a little (Curie law), and
   if holes scatter off aligned spins more to one side than the other (skew scattering on paramagnetic
   centres, seen in nominally nonmagnetic ZnO 2D electron gases, Maryenko et al., Nat. Commun. 8, 14777
   (2017), and in Mn-doped II-VI wells, Cumings et al., Phys. Rev. Lett. 96, 196404 (2006)), the Hall
   voltage gains a part proportional to the spin alignment. At low field that part is linear in B and
   grows as 1/T, so it shows up as a Hall density that changes on cooling.
   Here: (a) the Hall densities of P1 to P4 (Patelli et al., printed tables, normalized to their 64-80 K
   mean, results/hall_temperature.json) are fitted, up to 80 K, with A (1/T - <1/T>_64-80K) and, for
   comparison, two other smooth shapes; (b) the Mg spin alignment at 0.8 T (bound-hole g factor 2.07 along
   c, Ref. Sunay et al. 2019, spin 1/2) and the sideways bias per fully aligned spin that the fitted rise
   at 24 K needs, gamma = delta * theta_H / (P_Mg * s), for a share s of the scattering by spin-carrying
   centres; (c) what a Hall measurement to 9 T at 4 to 10 K would see: the anomalous part follows
   tanh(g muB B / 2 kT) and bends, the ordinary part stays linear.
   The sign of the bias and its size are not computed here; this only tests whether the idea is consistent.

2. Scattering by the uneven polarization of the AlGaN barrier ("dipole scattering", Jena, Gossard and
   Mishra, J. Appl. Phys. 88, 4734 (2000)). Al and Ga sit at random, so each cation cell of the barrier
   carries a random electric dipole along c of mean square x(1-x)(Delta P Omega)^2, with Delta P the
   polarization of AlN strained to GaN minus that of GaN and Omega the volume per cation. Rate for a hole
   sheet at height z0 above the interface (Born, static two-dimensional screening q_TF = 2/a_B, also with
   the Hubbard local-field factor, which weakens screening), compared with the Drude scattering rate.
usage: python3 scripts/run_hall_spin.py -> results/hall_spin.json  (seconds)"""
import json
import os

import numpy as np
from scipy.integrate import quad

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "..", "results")
KB = 8.617333262e-5          # eV/K
MUB = 5.7883818060e-5        # eV/T
G_MG = 2.07                  # neutral Mg along c, Mg-doped GaN films (Sunay et al. 2019: 2.06 to 2.08)
E = 1.602176634e-19
EPS0 = 8.8541878128e-12
HBAR = 1.054571817e-34
M0 = 9.1093837015e-31
H = 2 * np.pi * HBAR
REF_T = np.array([64.0, 72.0, 80.0])


def alignment(B, T, g=G_MG):
    return np.tanh(g * MUB * B / (2 * KB * T))


def part_curie():
    data = json.load(open(os.path.join(R, "hall_temperature.json")))["data"]
    shapes = {"1/T (Curie)": lambda T: 1 / T,
              "1/T^2": lambda T: 1 / T ** 2,
              "exp(-T/20 K)": lambda T: np.exp(-T / 20.0)}
    out = {}
    for k, v in data.items():
        T = np.array(v["T_K"], float)
        y = np.array(v["pH_over_mean_64_80K"])
        sel = T <= 80
        T, y = T[sel], y[sel]
        row = {"scatter_48_80K_rms": v["scatter_48_80K_rms"]}
        for name, f in shapes.items():
            x = f(T) - np.mean(f(REF_T))
            A = float(np.sum(x * (y - 1)) / np.sum(x * x))
            r = y - 1 - A * x
            row[name] = {"A": round(A, 4), "rms": round(float(np.sqrt(np.mean(r ** 2))), 4),
                         "residuals": {int(t): round(float(q), 3) for t, q in zip(T, r)}}
        A = row["1/T (Curie)"]["A"]
        delta24 = A * (1 / 24.0 - np.mean(1 / REF_T))
        th = float(np.mean(v["Hall_angle_at_0.8T"]))
        P = float(alignment(0.8, 24.0))
        row["rise_24K_from_fit"] = round(float(delta24), 4)
        row["Hall_angle_0.8T"] = round(th, 5)
        row["Mg_alignment_0.8T_24K"] = round(P, 4)
        row["bias_needed_per_aligned_spin"] = {"s=1": round(delta24 * th / P, 4),
                                               "s=0.4": round(delta24 * th / (P * 0.4), 4)}
        out[k] = row
    # what a 9 T sweep would show: anomalous part / its low-field extrapolation
    bend = {}
    for T in (4.0, 10.0, 24.0):
        Bs = np.array([0.8, 2.0, 5.0, 9.0])
        lin = G_MG * MUB * Bs / (2 * KB * T)
        bend["%g K" % T] = {"B_T": Bs.tolist(), "alignment": [round(float(q), 3) for q in alignment(Bs, T)],
                            "anomalous_over_linear": [round(float(q), 3) for q in alignment(Bs, T) / lin]}
    out["field_sweep"] = bend
    return out


def part_dipole():
    a, c, a_aln = 0.3189e-9, 0.5185e-9, 0.3112e-9
    e31, e33, c13, c33 = -0.60, 1.46, 108.0, 373.0      # AlN (Ambacher et al. 2000)
    psp_gan, psp_aln = -0.029, -0.081                   # C/m^2 (Bernardini et al. 1997)
    ppz = 2 * (a - a_aln) / a_aln * (e31 - e33 * c13 / c33)
    dP = psp_aln + ppz - psp_gan
    omega = np.sqrt(3) / 4 * a * a * c
    cases = {"E": (0.25, 1.2e13, 1.06e13, (2.3, 2.9), 12e-9), "D": (0.25, 0.96e13, 0.86e13, (1.6, 2.2), 7e-9),
             "P3": (0.20, 0.8e13, 0.8e13, (2.2, 2.2), 18e-9)}
    out = {"Delta_P_C_m2": round(dP, 4), "volume_per_cation_nm3": round(omega * 1e27, 5)}
    for name, (x, p, ph, gD, tb) in cases.items():
        m, epsr = 1.9, 10.4
        kF = np.sqrt(2 * np.pi * ph * 1e4)
        aB = 4 * np.pi * EPS0 * epsr * HBAR ** 2 / (m * M0 * E ** 2)
        qTF = 2 / aB
        p2 = x * (1 - x) * (dP * omega) ** 2
        res = {}
        for z0 in (0.3e-9, 0.7e-9):
            for lfc in (False, True):
                def V2(q):
                    G = q / (2 * np.sqrt(q * q + kF * kF)) if lfc else 0.0
                    zint = (np.exp(-2 * q * z0) - np.exp(-2 * q * (z0 + tb))) / (2 * q)
                    return p2 / omega * (E / (2 * EPS0 * epsr)) ** 2 * zint / (1 + qTF * (1 - G) / q) ** 2
                I = 2 * quad(lambda t: V2(2 * kF * np.sin(t / 2)) * (1 - np.cos(t)), 0, np.pi, limit=200)[0]
                rate = m * M0 / (2 * np.pi * HBAR ** 3) * I
                mob = E / (rate * m * M0) * 1e4
                res["z0=%.1f nm%s" % (z0 * 1e9, ", local field" if lfc else "")] = {
                    "mobility_cm2Vs": round(float(mob), 0), "hbar_over_tau_meV": round(HBAR * rate / E * 1e3, 3)}
        drude = []
        for g in gD:
            mu = g * (E ** 2 / H) / (p * 1e4 * E)
            drude.append(round(HBAR * E / (mu * m * M0) / E * 1e3, 2))
        worst = max(v["hbar_over_tau_meV"] for v in res.values())
        out[name] = {"x": x, "barrier_nm": tb * 1e9, "dipole": res, "Drude_hbar_over_tau_meV": drude,
                     "largest_share_of_Drude_rate": round(worst / min(drude), 3)}
    return out


def main():
    out = {"curie_hall": part_curie(), "dipole_scattering": part_dipole()}
    json.dump(out, open(os.path.join(R, "hall_spin.json"), "w"), indent=1)
    for k in ("P1", "P2", "P3", "P4"):
        r = out["curie_hall"][k]
        print(k, "curie rms", r["1/T (Curie)"]["rms"], "scatter", r["scatter_48_80K_rms"], "rise24",
              r["rise_24K_from_fit"], "bias", r["bias_needed_per_aligned_spin"])
    print(json.dumps(out["curie_hall"]["field_sweep"]))
    for k in ("E", "D", "P3"):
        print(k, out["dipole_scattering"][k]["largest_share_of_Drude_rate"], out["dipole_scattering"][k]["dipole"])


if __name__ == "__main__":
    main()
