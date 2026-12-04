"""Two short estimates used in the Supplement.

1. Roughness at a GaN/AlN interface (sample D with its AlN on top). If all the low-temperature
   scattering of the undoped GaN/AlN hole gas, 190 cm^2/Vs at about 5e13 cm^-2 (Chaudhuri et al.,
   Science 365, 1454 (2019)), came from interface roughness, and roughness scales as p^-2.2
   (results/anneal_scaling.json), the roughness-limited g at the density of D is
   g = p mu h / e.
2. Spin relaxation. GaN/AlGaN/GaN hole gases show a spin splitting of 0.6 to 6 meV (Yamada et al.,
   Appl. Phys. Lett. 124, 262102 (2024)). With hbar/tau = 11 to 24 meV here, the spin-relaxation
   time in units of the scattering time is (hbar/tau / Delta E)^2 (motional narrowing).
usage: python3 scripts/run_small_bounds.py -> results/small_bounds.json"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "..", "results")
H_OVER_E = 4.135667696e-15          # V s


def r3(x):
    return float("%.3g" % x)


mu_aln, p_aln, p_d, expo = 190.0, 5e13, 9.6e12, 2.2
mu_d = mu_aln * (p_aln / p_d) ** expo
g_ir = p_d * 1e4 * mu_d * 1e-4 * H_OVER_E
spin = {"tau_s_over_tau_min": r3((11.0 / 6.0) ** 2), "tau_s_over_tau_max": r3((24.0 / 0.6) ** 2)}
out = {"roughness_GaN_AlN": {"mu_GaN_AlN_cm2Vs": mu_aln, "p_GaN_AlN_cm2": p_aln, "exponent": -expo,
                             "mu_IR_at_D_cm2Vs_min": r3(mu_d), "g_IR_at_D_min": r3(g_ir)},
       "spin_relaxation": spin}
print(out)
json.dump(out, open(os.path.join(R, "small_bounds.json"), "w"), indent=1)
