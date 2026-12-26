"""Does the Hall density rise on cooling only where Mg is close to the holes?

Every GaN hole gas for which a trend of the Hall density is published. 'near': the holes sit at most 5 nm from the Mg-doped cap (B to E, Zhang et al. 2026; P1 to P4, Patelli et al. 2026; X2 and X3, T. Zhang et al. 2025).
'far': 10 nm or more of undoped GaN in between (X4, X5, T. Zhang et al. 2025), or no Mg at the interface (GaN/AlN on bulk AlN, Z. Zhang et al. 2021, data/gan_aln_zhang2021.json). Numbers: Hall density at the cold end over the warm end.
Trends that are only stated in words: S (Shao et al. 2025) level below 180 K; Pa (Pardon et al. 2026) level from 77 to 300 K within 11 %; GaN/AlN of Chaudhuri et al. 2021 'similar' at all temperatures.
Not used: X1 (markers hidden), Wa (Hall density scatters by 20 %), W (loses its holes on cooling), N (Mg-doped buffer).
Also: the fall that light holes give if they are r times as mobile as the heavy ones, h(r) = (1 - x + x r)^2 / (1 - x + x r^2) for a share x, and the temperature at which the resistance of the gas on bulk AlN has risen 1.5 times
(for run_turning.py), and all its scattering at 10 K as centres at the quantum limit, with fewer than 1e4 against 1e9 to 1e10 dislocations per cm^2.
usage: python3 scripts/run_hall_near_mg.py -> results/hall_near_mg.json"""
import json
import os

import numpy as np

H = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(H, "..", "results")
r3 = lambda v: float("%.3g" % v)  # noqa: E731


def hall(x, r):
    """Hall density over the true one for a share x of holes that are r times as mobile as the others"""
    return (1 - x + x * r) ** 2 / (1 - x + x * r * r)


if __name__ == "__main__":
    d = lambda n: json.load(open(os.path.join(H, "..", "data", n)))  # noqa: E731
    p, s, z = json.load(open(os.path.join(R, "hall_patches.json")))["Hall_density_cm2"], d("samples.json"), d("gan_aln_zhang2021.json")
    near = {n: [20, 100, r3(p[n]["20"] / p[n]["100"])] for n in "BCDE"}
    for n, k in (("P1", "pristine"), ("P2", "780C"), ("P3", "860C"), ("P4", "900C")):
        t = [(q[0], q[3]) for q in s["Patelli_SI_hall_vs_T"][k] if q[3]]
        near[n] = [24, 72, r3(dict(t)[24] / np.mean([v for T, v in t if 64 <= T <= 80]))]
    x, far = s["Zhang T 2025"], {}
    for n in ("X2", "X3", "X4", "X5"):
        t = {q[0]: q[2] for q in x[n]["T_R_p_mu"] if q[2]}
        v = [90, 198, r3(t[90] / t[198])]
        if n in ("X2", "X3"):
            near[n] = v
        else:
            far[n] = v
    T, h, m = (np.array(z[k], float) for k in ("T_K", "Hall density (1e13 cm^-2)", "Hall mobility (cm^2/Vs)"))
    far["GaN/AlN, Z. Zhang et al."] = [10, 290, r3(h[0] / h[-1])]
    far["the same from 90 to 190 K"] = [90, 190, r3(h[4] / h[9])]
    rho = 1 / (1.602177e-19 * h * 1e13 * m)
    lim = lambda mu: r3(1.602177e-19 / (4 * 1.0545718e-34 * mu * 1e-4) * 1e-16)  # noqa: E731
    f5 = z["Fig. 5, 10 K, (Hall density 1e13, mobility)"]
    o = {"near, Hall density cold over warm [T cold, T warm, ratio]": near, "far or no Mg": far, "level, stated in words, far or no Mg": ["S", "Pa", "GaN/AlN of Chaudhuri et al. 2021"],
         "Hall over true density for 11.5 % light holes": {str(r): r3(hall(0.115, r)) for r in (1, 2, 4, 6)},
         "with the fitted numbers of Dill et al. near 10 K (0.5e13 light and 3 to 4e13 heavy holes, mobility ratio 3.7 to 6.1; J. Appl. Phys. 137, 025702 (2025), erratum 139, 249901 (2026))": [r3(f(hall(0.5 / (0.5 + h_), r) for h_ in (3, 4) for r in (3.7, 6.1))) for f in (min, max)],
         "gas on bulk AlN": {"g": r3(25812.807 / rho.min()), "R has risen 1.25, 1.5, 2 times at (K)": [r3(np.exp(np.interp(np.log(f), np.log(rho / rho[0]), np.log(T)))) for f in (1.25, 1.5, 2)],
                             "all scattering at 10 K (1e12 cm^-2)": {k: [lim(v[1]) for v in q] for k, q in f5.items()}}}
    json.dump(o, open(os.path.join(R, "hall_near_mg.json"), "w"), indent=1)
    print(json.dumps(o, indent=0))
