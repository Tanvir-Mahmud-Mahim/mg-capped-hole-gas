"""How often can the neutral Mg flip the spins of the holes? A limit from the coldest data.

Every neutral Mg holds one hole and so carries an unpaired spin. Zhang, Foster and Mueller (arXiv:2608.28739) find that spins like these, once they flip the
spins of the carriers faster than k T/hbar, remove most of the interaction effect that makes a gas conduct better on cooling, and the gas turns insulating.
Here the theory of run_full_interaction.py, with the triplet part of the interaction cut below k T = hbar/tau_s (option tsup), is fitted to all points of the six gases
above g = 1 from 4 K up (P2 to 4.4 K; P1 at 8 K from the printed Hall mobility and density, 1/(e p mu) = 13466 Ohm, which reproduces the printed resistance of P1 within
0.1 % at all other temperatures). r = tau/tau_s, the flips per collision, is held on a grid; F, alpha (or alpha held at the six-band values 0.05 to 0.26 meV nm) and one Drude g per
gas are free. Compared with r of neutral Mg in the spin-1/2 picture (run_spin_flip.py): hbar/tau_flip over 2 E_F/g_D.
Part 'alone': P1 and P2 each fitted by itself up to 33 K, P3, E up to 57, 71 K (own F and Drude g, alpha held at 0.05, 0.15, 0.26 meV nm).
Also: where the best fits put the largest g of P1 and P3 on further cooling.
usage: python3 scripts/run_spin_limit.py -> results/spin_limit.json (about 40 min); 'python3 scripts/run_spin_limit.py alone' (10 min)"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_full_interaction as rf  # noqa: E402
import run_microscopic as rm  # noqa: E402
import run_scaling_theory as st  # noqa: E402

R = os.path.join(HERE, "..", "results")
r3 = rf.r3
RS = (0.0, 0.005, 0.01, 0.02, 0.04, 0.07, 0.1, 0.15)


def data():
    cur = {k: np.array(v, float) for k, v in st.curves((4.0, 70.0), 56.0).items()}
    h = rf.SAMP["Patelli_SI_hall_vs_T"]["pristine"][0]
    cur["P1"] = np.vstack([[8.0, 1 / (1.602176634e-19 * h[3] * 1e-5 * h[2])], cur["P1"]])
    return cur


def alone():
    cur, out, T = data(), {}, np.array([2, 3, 4, 5, 6, 8, 10, 12, 14, 16, 20, 24.0])
    for tv in ("t_int", "t_f"):
        for a in (0.05, 0.15, 0.26):
            for n, tm in (("P1", 33), ("P2", 33), ("P3", 57), ("E", 71)):
                c, rows = {n: cur[n][cur[n][:, 0] < tm]}, []
                for r in (0.0, 0.02, 0.05, 0.09, 0.15):
                    o, (F, _, _, gd) = rf.fit(c, [n], alpha=a, smag=r, tsup=True, tvar=tv)
                    g = rf.H_E2 / rf.model_R(n, T, gd[n], F, a, smag=r, tsup=True, tvar=tv)
                    rows.append({"r": r, "F": o["F"], "rms": o["rms_lnR"], "T of largest g": float(T[np.argmax(g)]), "g(2 K) over largest": r3(g[0] / g.max())})
                out["%s alpha=%g %s" % (tv, a, n)] = rows
                print(tv, a, n, rows, flush=True)
    res = json.load(open(os.path.join(R, "spin_limit.json")))
    res["each gas alone"] = out
    json.dump(res, open(os.path.join(R, "spin_limit.json"), "w"), indent=1)


def main():
    cur, out = data(), {}
    out["points"] = {n: [r3(t) for t in cur[n][:, 0]] for n in rm.MET}
    sf = json.load(open(os.path.join(R, "spin_flip.json")))["computed_rates"]
    T = np.array([1.0, 1.5, 2, 3, 4, 6, 8, 10, 12, 16, 20, 24])
    for lab, kw, al in (("standard", dict(tvar="t_int"), None), ("standard, alpha 0.26", dict(tvar="t_int"), 0.26), ("standard, alpha 0.05", dict(tvar="t_int"), 0.05),
                        ("t = f", dict(tvar="t_f"), None), ("collisions x4", dict(tvar="t_int", cphi=4.0), None), ("collisions x8", dict(tvar="t_int", cphi=8.0), None)):
        rows = []
        for r in RS:
            o, (F, a, _, gd) = rf.fit(cur, rm.MET, alpha=al, smag=r, tsup=True, **kw)
            row = {"r": r, "F": o["F"], "alpha": o["alpha_meV_nm"], "rms": o["rms_lnR"], "chi2": o["chi2_lnR"], "n": o["n_points"], "g_D": o["g_D"]}
            g = {n: rf.H_E2 / rf.model_R(n, T, gd[n], F, a, smag=r, tsup=True, **kw) for n in ("P1", "P2", "P3")}
            row["T of largest g"] = {n: float(T[np.argmax(g[n])]) for n in g}
            row["g(4.4 K)/g(24 K) of P2"] = r3(np.interp(4.4, T, g["P2"]) / g["P2"][-1])
            rows.append(row)
            print(lab, json.dumps({k: v for k, v in row.items() if k != "g_D"}), flush=True)
        out[lab] = rows
        json.dump(out, open(os.path.join(R, "spin_limit.json"), "w"), indent=1)
    out["measured g(4.4 K)/g(24 K) of P2"] = r3(np.interp(24, *cur["P2"].T) / cur["P2"][0, 1])
    s = {}
    for k, n in (("Zheng E / Ng", "E"), ("Zheng D AlN below", "D"), ("Patelli 860C", "P3")):
        gd = out["standard"][0]["g_D"][n]
        s[n] = [r3(sf[k][a]["hbar_over_tau_flip_meV"] / (2 * rm.EF[n] / gd)) for a in ("hydrogenic 0.29 nm", "from E_A 0.41 nm")]
    out["r of neutral Mg, spin-1/2 picture"] = s
    best = {lab: min(v["chi2"] for v in out[lab]) for lab in out if isinstance(out[lab], list)}
    out["largest r within 2 sigma of the best r"] = {lab: max([v["r"] for v in out[lab] if v["chi2"] <= best[lab] * (1 + 4 / (v["n"] - 9))]) for lab in best}
    print(out["r of neutral Mg, spin-1/2 picture"], out["largest r within 2 sigma of the best r"], best)
    json.dump(out, open(os.path.join(R, "spin_limit.json"), "w"), indent=1)


if __name__ == "__main__":
    alone() if "alone" in sys.argv else main()
