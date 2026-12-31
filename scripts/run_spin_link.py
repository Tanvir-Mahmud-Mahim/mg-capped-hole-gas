"""Can the link between spin and motion explain what P2 and P3 do below 16 K.

From 16 to 4.4 K the logarithm of the common loss asks for 0.34 less g. P2 loses 0.06 and P3 gains 0.23 (heat part taken out). With a strong link between
spin and motion interference changes sign and helps the holes (weak antilocalization). Here the theory of the papers (run_full_interaction.py: interference after Hikami,
Larkin, Nagaoka, repulsion after Zala, Narozhny, Aleiner, heat part of the clean gases) is fitted to the four pieces of one wafer, P1 to P4, down to 4.4 K, with one F and one
strength alpha of the link for all, and with alpha held at the largest value of the six-band calculation (0.26 meV nm).
Then: what a perpendicular magnetic field should do at 4.4 K in P3 and P2 (interference part only, run_wal_check.py), for both strengths.
bound: with the strongest link and phase breaking that goes as T, interference alone changes g by -(1/2 pi) ln(T1/T2), so g gains at most 0.21 from 16 to 4.4 K. The repulsion can only
add to this if F lies below -0.454, where its logarithm changes sign.
half: holes in strained InGaAs (Minkov et al., Phys. Rev. B 76, 165314 (2007)) at a Drude conductivity of 11 e^2/(2 pi^2 hbar), g_D = 3.5, show only half of the repulsion term, with F = -0.43. So the six gases
above g = 1 are fitted again with the whole term reduced to 0.75 and 0.5 (P3 from 16 K, as in the papers).
For comparison: alpha from the field of the conductance minimum of Yamada et al. 2024 in other gases, 0.10 to 0.19 meV nm (results/wal_check.json).
usage: python3 scripts/run_spin_link.py -> results/spin_link.json (about 3 min)"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_clean_heat as ch  # noqa: E402
import run_full_interaction as rf  # noqa: E402
import run_microscopic as rm  # noqa: E402
import run_wal_check as wc  # noqa: E402

OUT = os.path.join(HERE, "..", "results", "spin_link.json")
P = ("P1", "P2", "P3", "P4")
r3 = wc.r3


def curves():
    C = ch.curves()
    return {n: C[n][0][C[n][0][:, 0] <= 56] for n in P}


def field(n, gd, F, alpha, T=4.4, B=(0.1, 0.3, 1.0, 3.0, 9.0)):
    """change of g in a perpendicular field at T, interference only"""
    so = rm.tau_so_ratio(n, gd, alpha)
    tpt = rf.g_full(T, rf.EF[n], gd, F, so=so)[1]
    Btr = wc.HB / (2 * wc.QE * (gd / rm.KF[n] * 1e-9) ** 2)
    b = np.geomspace(0.005, 14, 400)
    d = wc.dg_curve(b / Btr, 1 / tpt, 1 / so, 0.0)
    i = int(np.argmin(d))
    return {"tau over tau_phi and tau_so": [r3(1 / tpt), r3(1 / so)], "change of g at 0.1, 0.3, 1, 3, 9 T": [r3(np.interp(q, b, d)) for q in B],
            "g lowest at (T)": r3(b[i]) if d[i] < -1e-3 else None, "change there": r3(d[i]) if d[i] < -1e-3 else 0.0}


def main():
    cur, out = curves(), {}
    rf.HEAT = lambda n, T: ch.resistance(ch.PD[n], T)
    try:
        for lab, kw in (("alpha = 0.26", {"alpha": 0.26}), ("alpha free", {}), ("alpha free, F = -0.414", {"F": -0.414})):
            f, p = rf.fit(cur, P, mode="full", **kw)
            row = {"F": f["F"], "alpha (meV nm)": f["alpha_meV_nm"], "rms (%)": r3(100 * f["rms_lnR"]), "g_D": f["g_D"]}
            for n in ("P2", "P3"):
                T = cur[n][:, 0]
                m = rf.model_R(n, T, p[3][n], p[0], p[1], mode="full")
                h = ch.resistance(ch.PD[n], T)
                g, gm = ch.H / (cur[n][:, 1] - h), ch.H / (m - h)
                i, j = np.argmin(abs(T - 4.4)), np.argmin(abs(T - 16))
                row["%s, change of g from 16 to 4.4 K, measured and calculated" % n] = [r3(g[i] - g[j]), r3(gm[i] - gm[j])]
                row["%s, magnetic field at 4.4 K" % n] = field(n, p[3][n], p[0], p[1])
            out[lab] = row
            print(lab, json.dumps(row), flush=True)
    finally:
        rf.HEAT = None
    g = {n: {round(t): ch.H / (r - ch.resistance(ch.PD[n], t)) for t, r in cur[n][:3]} for n in ("P2", "P3")}
    top = lambda a, b: np.log(a / b) / (2 * np.pi)  # noqa: E731
    out["largest gain by interference, 16 to 4.4, 16 to 8, 8 to 4.4 K"] = [r3(top(16, 4.4)), r3(top(16, 8)), r3(top(8, 4.4))]
    out["measured gain, same steps"] = {n: [r3(v[4] - v[16]), r3(v[8] - v[16]), r3(v[4] - v[8])] for n, v in g.items()}
    import run_scaling_theory as st
    six = {k: v.copy() for k, v in st.curves().items()}
    p3 = ch.curves()["P3"][0]
    six["P3"] = p3[(p3[:, 0] <= 56) & (p3[:, 0] >= 12)]
    rf.HEAT, z0 = (lambda n, T: ch.resistance(ch.PD[n], T)), rf.z.delta_g
    out["repulsion term made smaller, six gases, alpha = 0.26"] = {}
    try:
        for c in (1.0, 0.75, 0.5):
            rf.z.delta_g = lambda *a, c=c, **k: c * z0(*a, **k)
            f, _ = rf.fit(six, rm.MET, alpha=0.26, mode="full")
            out["repulsion term made smaller, six gases, alpha = 0.26"]["%g" % c] = {"F": f["F"], "rms (%)": r3(100 * f["rms_lnR"])}
    finally:
        rf.z.delta_g, rf.HEAT = z0, None
    print({k: v for k, v in out.items() if "alpha f" not in k}, flush=True)
    json.dump(out, open(OUT, "w"), indent=1)


if __name__ == "__main__":
    main()
