"""What the rise of the Hall density on cooling asks for.

The printed Hall densities of P1-P4 (Patelli et al. SI tables) are higher at 24 K than at 80 K; the model
(run_full_interaction.py: interaction correction to R_H, holes below the edge, interference none) gives
the ratio p_H(24 K)/p_H(80 K) = m. A parallel path that carries the share s of the current with Hall
mobility mu_p lowers the Hall coefficient by [1 + (mu_p/mu) phi]/(1 + phi)^2, phi = s/(1 - s), mu the
Hall mobility of the gas. Assuming no such path at 80 K, the share at 24 K that makes up the measured
ratio is found for mu_p = 0 (a path with no Hall voltage), -1 cm^2/Vs (hopping; nearest-neighbour hopping
can have a Hall coefficient of the opposite sign, Zhang et al.), and -300, -1000, -5000 cm^2/Vs (electrons).
Electrons bend the Hall resistance against field near mu_p B = 1, i.e. at 1/mu_p tesla; the electron sheet
density needed at 1000 cm^2/Vs is s / (R_sh(24 K) e mu_p). Also the exponent k of mu ~ p^k at 24 K with the
path removed.
usage: python3 scripts/run_hall_paths.py (needs results/full_interaction.json) -> results/hall_paths.json"""
import json
import os

from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "..", "results")
SAMP = json.load(open(os.path.join(HERE, "..", "data", "samples.json")))


def main():
    model = json.load(open(os.path.join(R, "full_interaction.json")))["hall_density"]["six with edge, full"]
    hs = SAMP["Patelli_SI_hall"]
    out = {}
    for lab, k in (("P1", "pristine"), ("P2", "780C"), ("P3", "860C"), ("P4", "900C")):
        m = model[lab]["pH_ratio_low_over_high"]
        r = hs["24K"][k][1] / hs["80K"][k][1]
        mu = hs["24K"][k][0]
        row = {"measured_ratio": round(r, 4), "model_ratio": m, "Hall_mobility_24K": round(mu, 1), "share_at_24K_percent": {}}
        for mup in (0.0, -1.0, -300.0, -1000.0, -5000.0):
            ph = brentq(lambda p: (1 + mup / mu * p) / (1 + p) ** 2 - m / r, 0.0, 5.0)
            row["share_at_24K_percent"][str(mup)] = float("%.3g" % (100 * ph / (1 + ph)))
        # electrons needed (density) for the share at 1000 cm^2/Vs: sigma_e = s sigma(24 K)
        R24 = dict((round(t, 3), r) for t, r in SAMP["Patelli_SI_tables"][k])[24.0]
        s1000 = row["share_at_24K_percent"]["-1000.0"] / 100
        row["electron_density_cm2_at_1000cm2Vs"] = float("%.2g" % (s1000 / R24 / (1.602176634e-19 * 1000.0)))
        out[lab] = row
    out["field_of_bending_T"] = {str(m): round(1e4 / m, 1) for m in (300.0, 1000.0, 5000.0)}
    # mobility against density at 24 K (run_hall_ratio / Fig. S5 of the paper) with such a path removed:
    # true density = 80 K Hall density x model ratio, gas conductance = (1 - s) x measured
    import numpy as np
    keys = (("P1", "pristine"), ("P2", "780C"), ("P3", "860C"), ("P4", "900C"))
    exps = {}
    for lab, mode in (("printed", 0), ("path with no Hall voltage removed", 1)):
        ps, mus = [], []
        for P, k in keys:
            mu24, p24 = hs["24K"][k]
            p80 = hs["80K"][k][1]
            if mode:
                sh = out[P]["share_at_24K_percent"]["0.0"] / 100
                pt = p80 * out[P]["model_ratio"]
                mu = p24 * mu24 * (1 - sh) / pt
            else:
                pt, mu = p24, mu24
            ps.append(np.log(pt))
            mus.append(np.log(mu))
        A = np.vstack([ps, np.ones(4)]).T
        c = np.linalg.lstsq(A, mus, rcond=None)[0]
        r = np.array(mus) - A @ c
        se = np.sqrt(np.sum(r ** 2) / 2 / np.sum((np.array(ps) - np.mean(ps)) ** 2))
        exps[lab] = [round(float(c[0]), 2), round(float(se), 2)]
    out["mobility_exponent_24K"] = exps
    print(json.dumps(out, indent=1))
    json.dump(out, open(os.path.join(R, "hall_paths.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
