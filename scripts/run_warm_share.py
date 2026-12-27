"""How much of the resistance of the gases far from the Mg is due to their temperature, and what is then left for defects?

X4 and X5 (T. Zhang et al. 2025) were measured from 198 down to 90 K only. run_spacer_series.py takes out lattice vibrations with the published strength (phonons.py), 9 and 13 % of the resistance at 90 K. But the data themselves rise faster on
warming. law (since 1.73.0, used for everything below): R = R0 (1 + c T^2) + published vibrations with the one c of all gases (run_heat_law.py, 2.0 to 2.4e-5 per K^2; gases read down to 4 to 20 K follow it, while vibrations with a stronger strength
miss them by 7 to 24 %), thermal share at 90 K. fits, the older way, for comparison: 1/mobility = 1/mu_0 + f (published vibrations), least squares from 90 K up to 114 ... 174 K, gives f and the thermal share at 90 K (X3 for comparison; X2 gets more mobile on warming and has no such rise). undoped: the same factor
between 77 and 20 K for GaN/AlN without Mg (Chaudhuri et al. 2021). Whatever causes this rise, it is no defect that is there at low temperature.
left: Drude g and small centres that are missing (as in run_spacer_series.charged) with the measured thermal share. S and Pa have no such curve; they get the same law at 77 K.
c: B and C, see run_heat_law.py (share).
al: share of what is left that Al spread over 1 nm would fill (al_mixing.json).
usage: python3 scripts/run_warm_share.py -> results/warm_share.json (seconds)"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import phonons  # noqa: E402
import run_missing_count as mc  # noqa: E402
import run_spacer_series as S  # noqa: E402

R = os.path.join(HERE, "..", "results")
load = lambda f: json.load(open(os.path.join(R, f)))  # noqa: E731
r3 = lambda v: float("%.3g" % v)  # noqa: E731
rate = lambda p, T: phonons.bg(p, T) / phonons.mu_warm(p, T)  # noqa: E731


def fits(n):
    a = np.array([[np.nan if u is None else u for u in v] for v in S.X[n]["T_R_p_mu"]])
    T, p, im = a[:, 0], a[0, 2], 1 / a[:, 3]
    ph, out = np.array([rate(p, t) for t in T]), {}
    for top in (114, 126, 138, 150, 174):
        s = T <= top
        c = np.linalg.lstsq(np.c_[np.ones(s.sum()), ph[s]], im[s], rcond=None)[0]
        out["%d K" % top] = {"f": r3(c[1]), "mobility without the warm part": r3(1 / c[0]) if c[0] > 0 else None, "thermal share at 90 K": r3(c[1] * ph[0] / im[0]),
                             "worst misfit (%)": r3(np.abs(np.c_[np.ones(s.sum()), ph[s]] @ c / im[s] - 1).max() * 100)}
    return out


def left(p, Rm, share, known):
    """Drude g and missing small centres (1e12 cm^-2) for a thermal share of the measured resistance"""
    g = S.H_E2 / Rm / (1 - share)
    d = [g + 0.51, g + 0.95]
    return d, mc.count(p * 1e-12, d, known)


def law(p, Rm, T, c):
    """share of the measured resistance that heat adds, by the law of run_heat_law.py"""
    v = phonons.resistance(p, T)
    return 1 - (Rm - v) / (1 + c * T * T) / Rm


def main():
    old, al = load("spacer_series.json")["charged"], load("al_mixing.json")
    out = {"fits": {n: fits(n) for n in ("X3", "X4", "X5")}}
    q = lambda p: rate(p, 77) - rate(p, 20)  # noqa: E731
    out["undoped GaN/AlN, f from 77 and 20 K"] = {"B21": r3((1 / 54.2 - 1 / 85) / q(4.86e13)), "C21": r3((1 / 48 - 1 / 64) / q(5.24e13))}
    out["left"] = {}
    for n in S.NAMES:
        o, p = old[n], S.GASES[n][1]
        T, Rm = S.READ[n]
        sh = [law(p, Rm, T, c) for c in (2.0e-5, 2.4e-5)]
        kn = [v for t in o["g of charged centres alone"].values() for v in t]
        kn = (min(kn), max(kn))
        a, b = left(p, Rm, min(sh), kn), left(p, Rm, max(sh), kn)
        d, N = [min(a[0] + b[0]), max(a[0] + b[0])], [min(a[1] + b[1]), max(a[1] + b[1])]
        row = {"thermal share of R": [r3(min(sh)), r3(max(sh))], "Drude g": [r3(v) for v in d], "missing small centres (1e12 cm^-2)": [r3(v) for v in N], "with the published vibrations": o["missing small centres at the quantum limit (1e12 cm^-2)"],
               "neutral Mg that Eq. (1) would need (1e19 cm^-3)": [r3(np.pi * p / (10 * 0.29e-7 * v) / 1e19) for v in d[::-1]]}
        if n in al:
            c = al[n]["tail 1 nm"]["centres added (1e12 cm^-2), U = 0.6 eV hidden, 0.6, 0.8"]
            row["share filled by Al spread over 1 nm"] = [r3(c[0] / N[1]), r3(c[2] / N[0])]
        out["left"][n] = row
    out["law, thermal share at 90 K at the calculated density"] = {n: [r3(law(p, S.X[n]["T_R_p_mu"][0][1], 90, c)) for c in (2.0e-5, 2.4e-5)] for n, p in (("X2", 1.88e13), ("X3", 1.99e13))}
    json.dump(out, open(os.path.join(R, "warm_share.json"), "w"), indent=1)
    print(json.dumps(out, indent=0))


if __name__ == "__main__":
    main()
