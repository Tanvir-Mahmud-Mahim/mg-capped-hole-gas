"""Can one uneven density explain both the resistance and the Hall density of the gases above g = 1?

Until version 1.40 the theory of the gases above g = 1 (interference and hole-hole interaction, run_full_interaction.py) was
fitted to the resistance of an even gas, and the unevenness was added afterwards with F held fixed. Here both are fitted
together: every place has the g of the theory at its own density (E_F and g_D proportional to p, as for fixed centres), a
place where the theory gives g <= 0 does not conduct, the local Hall coefficient is 1/(e p), and effective-medium formulas
give g and the Hall density of the whole (lognormal density, rms spread s). One F and one phase-breaking factor c for all six
gases (alpha held at a value of the six-band range), g_D and s for each gas; even gas (s = 0) for comparison.
Data: R of D, E at 20 to 70 K and of P1 to P4 at 24 to 56 K; Hall density of D, E at 20 to 60 K over the 60 K value and of
P1 to P4 at 24 to 48 K over their 64 to 80 K mean, compared with the calculated value over that at 56 K. 2 % errors.
Tests: (a) grid of F, c and alpha; (b) s fitted to the resistance alone, Hall density predicted; (c) one gas left out when F and
c are chosen; (d) P1 and P2 below 24 K, not fitted; (e) the best case on random resistor networks.
usage: python3 scripts/run_uneven_all.py (grid, about 40 min), then with 'tests' (3 min) -> results/uneven_all.json"""
import json
import os
import sys
import warnings
from multiprocessing import Pool

import numpy as np
from scipy.optimize import least_squares

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_full_interaction as rf  # noqa: E402
import run_hall_patches as hp  # noqa: E402
import run_microscopic as rm  # noqa: E402
import run_scaling_theory as st  # noqa: E402

OUT = os.path.join(hp.R, "uneven_all.json")
H_E2, r3 = hp.H_E2, hp.r3
NAMES = ("D", "E", "P1", "P2", "P3", "P4")
U = np.geomspace(0.05, 9.0, 44)
GL = np.log(np.geomspace(0.8, 8.0, 15))
HT = json.load(open(os.path.join(hp.R, "hall_temperature.json")))["data"]
PT = {n: np.array(hp.S["Patelli_SI_tables"][k]) for n, k in (("P1", "pristine"), ("P2", "780C"), ("P3", "860C"), ("P4", "900C"))}
CUR = st.curves()
_C = {}


def data(n):
    if n in "DE":
        R = {float(T): hp.RT[n][T] for T in sorted(hp.RT[n]) if 20 <= T <= 70}
        P = {float(T): hp.PH[n][T] / hp.PH[n][60] for T in hp.PH[n] if 20 <= T < 60}
        return R, P, 60.0
    R = {float(t): r for t, r in CUR[n] if t >= 20}
    P = {float(t): v for t, v in zip(HT[n]["T_K"], HT[n]["pH_over_mean_64_80K"]) if 20 <= t < 56}
    return R, P, 56.0


def table(n, T, F, c, alpha):
    """ln of the local g on the grid of densities U (columns) and mean g_D (rows)."""
    k = (n, T, F, c, alpha)
    if k not in _C:
        E0, K0, P0 = rm.EF[n], rm.KF[n], rm.PDEN[n]
        t = np.zeros((len(GL), len(U)))
        for j, u in enumerate(U):
            rm.KF[n], rm.PDEN[n] = K0 * u ** 0.5, P0 * u
            for i, gl in enumerate(GL):
                gd = np.exp(gl) * u
                t[i, j] = rf.g_full(T, E0 * u, gd, F, so=rm.tau_so_ratio(n, gd, alpha), cphi=c, n_it=40)[0]
        rm.KF[n], rm.PDEN[n] = K0, P0
        _C[k] = t
    return _C[k]


def local(n, T, gd, F, c, alpha, u):
    t = table(n, T, F, c, alpha)
    i = min(max(np.searchsorted(GL, np.log(gd)) - 1, 0), len(GL) - 2)
    w = (np.log(gd) - GL[i]) / (GL[i + 1] - GL[i])
    row = (1 - w) * t[i] + w * t[i + 1]                          # g itself: linear, so that g = 0 stays sharp
    return np.maximum(np.interp(np.log(u), np.log(U), row), 1e-6)


def gas(n, gd, s, F, c, alpha, Ts, net=None):
    g, p = [], []
    q = hp.densities(s) if net is None else None
    for T in Ts:
        if net is None:
            gl = local(n, T, gd, F, c, alpha, q)
            a, b = hp.effective(gl, gl * gl / q)
            g.append(a)
            p.append(a * a / b)
        else:
            x_, y_ = [], []
            for sd in net[1]:
                f = hp.level_field(net[0], 8.0, sd, s, "lognormal")
                gl = local(n, T, gd, F, c, alpha, np.clip(f, U[0], U[-1]))
                a, b = hp.network(lambda v: gl, lambda v: gl * gl / f, f, net[0])  # noqa: B023
                x_.append(np.log(a))
                y_.append(np.log(a * a / b))
            g.append(np.exp(np.mean(x_)))
            p.append(np.exp(np.mean(y_)))
    return np.array(g), np.array(p)


def fit_gas(n, F, c, alpha, even=False, use="RH", x0=None, net=None):
    R, P, ref = data(n)
    Ts = sorted(set(R) | set(P) | {ref})
    rph = {T: rf.x.r_phonon(n, T) for T in Ts}

    def parts(x):
        s = 1e-3 if even else np.exp(x[1])
        g, p = gas(n, np.exp(x[0]), s, F, c, alpha, Ts, net)
        i = Ts.index(ref)
        a = np.array([np.log((H_E2 / g[Ts.index(t)] + rph[t]) / r) for t, r in R.items()])
        b = np.array([np.log(p[Ts.index(t)] / p[i] / v) for t, v in P.items()])
        return a, b, g, p / p[i]
    best = None
    for s0 in ([None] if even else [0.15, 0.5, 0.9]):
        st0 = [np.log(3.0)] + ([] if even else [np.log(s0)])
        f = least_squares(lambda x: np.concatenate(parts(x)[:2] if use == "RH" else parts(x)[:1]) / 0.02, st0, diff_step=1e-3,
                          bounds=([GL[0]] + ([] if even else [np.log(0.02)]), [GL[-1]] + ([] if even else [np.log(1.6)])))
        best = f if best is None or f.cost < best.cost else best
    a, b, g, p = parts(best.x)
    return {"s": 0.0 if even else r3(np.exp(best.x[1])), "g_D": r3(np.exp(best.x[0])), "rms_R": r3(np.sqrt(np.mean(a ** 2))),
            "rms_Hall": r3(np.sqrt(np.mean(b ** 2))), "chi2": r3((np.sum(a ** 2) + np.sum(b ** 2)) / 0.02 ** 2),
            "chi2_R": r3(np.sum(a ** 2) / 0.02 ** 2), "n": [len(a), len(b)], "T_K": Ts, "g": [r3(v) for v in g], "Hall": [r3(v) for v in p]}


def case(k):
    F, c, alpha = k
    _C.clear()
    o = {"F": F, "c": c, "alpha": alpha}
    for lab, kw in (("even", {"even": True}), ("uneven", {}), ("uneven, R only", {"use": "R"})):
        g = {n: fit_gas(n, F, c, alpha, **kw) for n in NAMES}
        o[lab] = {"chi2": r3(sum(v["chi2"] for v in g.values())), "chi2_R": r3(sum(v["chi2_R"] for v in g.values())), "gases": g}
    return o


if __name__ == "__main__":
    out = json.load(open(OUT)) if os.path.exists(OUT) else {}
    if "tests" not in sys.argv:
        grid = [(F, c, 0.208) for c in (1.0, 2.0, 4.0, 8.0) for F in (-0.44, -0.46, -0.47, -0.48, -0.49, -0.50, -0.51, -0.52)]
        grid += [(F, 2.0, a) for a in (0.05, 0.26) for F in (-0.46, -0.48, -0.50)]
        grid += [(F, c, 0.208) for c in (1.0, 4.0) for F in (-0.40, -0.42, -0.45)] + [(-0.45, 8.0, 0.208), (-0.465, 8.0, 0.208)]
        grid += [(F, 16.0, 0.208) for F in (-0.45, -0.46, -0.47)] + [(F, 32.0, 0.208) for F in (-0.44, -0.45, -0.46)]
        rows = []
        with Pool(os.cpu_count()) as pool:
            for r in pool.imap(case, grid):
                rows.append(r)
                print(r["F"], r["c"], r["alpha"], "even", r["even"]["chi2"], "(R %s)" % r["even"]["chi2_R"], "uneven", r["uneven"]["chi2"],
                      [(n, v["s"], v["g_D"], v["rms_R"], v["rms_Hall"]) for n, v in r["uneven"]["gases"].items()], "R only", r["uneven, R only"]["chi2_R"],
                      [(n, v["s"], v["rms_Hall"]) for n, v in r["uneven, R only"]["gases"].items()], flush=True)
                out["grid"] = rows
                json.dump(out, open(OUT, "w"), indent=1)
    else:
        rows = out["grid"]
        best = min((r for r in rows if r["alpha"] == 0.208), key=lambda r: r["uneven"]["chi2"])
        F, c, al = best["F"], best["c"], best["alpha"]
        t = {"best": [F, c, al]}
        # rms over all values, and how much of the change from the warm end to the lowest temperature is reproduced
        for lab, r in (("uneven", best), ("even", min((r for r in rows if r["alpha"] == 0.208), key=lambda r: r["even"]["chi2"]))):
            g = r["uneven" if lab == "uneven" else "even"]["gases"]
            nR, nH = sum(v["n"][0] for v in g.values()), sum(v["n"][1] for v in g.values())
            t[lab] = {"F": r["F"], "c": r["c"], "n_R": nR, "n_Hall": nH,
                      "rms_R": r3(np.sqrt(sum(v["rms_R"] ** 2 * v["n"][0] for v in g.values()) / nR)),
                      "rms_Hall": r3(np.sqrt(sum(v["rms_Hall"] ** 2 * v["n"][1] for v in g.values()) / nH)), "chi2": r[lab]["chi2"],
                      "change": {n: {"g_calc": r3(v["g"][0] / v["g"][-1]), "g_measured": r3(data(n)[0][v["T_K"][-1]] / data(n)[0][v["T_K"][0]]),
                                     "Hall_calc": v["Hall"][0], "Hall_measured": r3(data(n)[1][v["T_K"][0]])} for n, v in g.items() if v["T_K"][-1] in data(n)[0]}}
        # one gas left out when F and c are chosen
        t["left_out"] = {}
        for n in NAMES:
            r = min((r for r in rows if r["alpha"] == 0.208), key=lambda r: r["uneven"]["chi2"] - r["uneven"]["gases"][n]["chi2"])  # noqa: B023
            t["left_out"][n] = {"F": r["F"], "c": r["c"]}
        # each gas with its own F: even (resistance alone) and uneven
        t["even_own_F"] = {"c = %g" % c_: {n: min(({"F": r["F"], **{k: r["even"]["gases"][n][k] for k in ("rms_R", "rms_Hall")}} for r in rows
                                                       if r["c"] == c_ and r["alpha"] == al), key=lambda v: v["rms_R"]) for n in NAMES} for c_ in (1.0, 4.0)}  # noqa: B023
        t["uneven_own_F"] = {n: min(({"F": r["F"], **{k: r["uneven"]["gases"][n][k] for k in ("s", "rms_R", "rms_Hall", "chi2")}} for r in rows
                                     if r["c"] == c and r["alpha"] == al), key=lambda v: v["chi2"]) for n in NAMES}
        # P1 and P2 below 24 K, not fitted
        t["below_24K"] = {}
        for n in ("P1", "P2"):
            b = best["uneven"]["gases"][n]
            H = {float(T): v for T, v in zip(HT[n]["T_K"], HT[n]["pH_over_mean_64_80K"]) if T < 24}
            M = {float(q[0]): q[1] for q in PT[n] if q[0] < 24}
            Ts = sorted(set(H) | set(M))
            g, p = gas(n, b["g_D"], b["s"], F, c, al, Ts + [56.0])
            t["below_24K"][n] = {"T_K": Ts, "R_calc_over_measured": [r3(H_E2 / a / M[T]) if T in M else None for a, T in zip(g, Ts)],
                                 "Hall_calc": [r3(v / p[-1]) for v in p[:-1]], "Hall_measured": [H.get(T) for T in Ts]}
        # the best case on random resistor networks (same numbers, not refitted), and refitted
        t["network"] = {}
        for n in NAMES:
            b = best["uneven"]["gases"][n]
            Ts = [b["T_K"][0], b["T_K"][-1]]
            g, p = gas(n, b["g_D"], b["s"], F, c, al, Ts, net=(128, (1, 2, 3, 4)))
            t["network"][n] = {"T_K": Ts, "g": [r3(v) for v in g], "Hall_rise": r3(p[0] / p[-1]), "effective_medium_g": [b["g"][0], b["g"][-1]],
                               "effective_medium_Hall_rise": b["Hall"][0]}
        out["tests"] = t
        json.dump(out, open(OUT, "w"), indent=1)
        print(json.dumps(t, indent=1))
