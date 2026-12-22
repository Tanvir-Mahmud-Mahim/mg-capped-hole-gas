"""Follow-ups to the uneven-density picture of samples B and C (run_hall_patches.py).

1. 'hopping': the sharp edge of run_hall_patches.py makes R at 20 K 1.4 to 1.6 times too high. Here holes below the edge
   carry a small current by hopping, k l = c (k l)_c at any temperature, with ONE c for both gases. B from 20 K, C from
   15 K (its lowest plotted point), R and Hall density together: 21 values, 7 numbers (g_D, (k l)_c, s for each gas, c).
2. 'strict': only the holes above the edge count in the Hall voltage (Carroll et al., Appl. Phys. Lett. 127, 222104
   (2025), report that in a clean GaAs electron gas). s free, 30 to 100 K.
3. 'barrier': what could make the density uneven? Density of B and C with the barrier Mg, the Al fraction, the barrier
   thickness or the cap Mg next to the barrier changed (the self-consistent density model of run_density_pf_sc.py).
4. 'above_g1': D and P1 to P4 with the interaction theory at the local density (F, alpha from flat_line_test.json), g_D
   and s fitted to R and the Hall density together (effective medium). Superseded by run_uneven_all.py, which fits F too.
usage: python3 scripts/run_hall_followups.py [hopping strict barrier above_g1] -> results/hall_followups.json"""
import json
import os
import sys

import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "src"))
import run_hall_patches as hp  # noqa: E402
import run_mobility_edge as me  # noqa: E402

OUT = os.path.join(hp.R, "hall_followups.json")
KB, H_E2, r3 = me.KB, hp.H_E2, hp.r3
Q = np.geomspace(1e-3, 60, 300)


def save(key, val):
    o = json.load(open(OUT)) if os.path.exists(OUT) else {}
    o[key] = val
    json.dump(o, open(OUT, "w"), indent=1)
    print(key, json.dumps(val), flush=True)


def below(T, EF, Ec):
    """E_c/E_F times the thermal weight int_0^{E_c} (-df/dE) dE."""
    kT = KB * T
    mu = kT * np.log(np.expm1(EF / kT)) if EF / kT < 600 else EF
    f = lambda E: 1 / (1 + np.exp(np.clip((E - mu) / kT, -300, 300)))  # noqa: E731
    return Ec / EF * (f(0.0) - f(Ec))


def gas(gd, klc, s, EF, Ts, c, L, seeds, count=True):
    Ec = klc * EF / gd
    X, Y = [], []
    F = {T: np.log(np.maximum([me.frac(T, EF * a, Ec) + c * below(T, EF * a, Ec) for a in Q], 1e-12)) for T in Ts}
    for sd in seeds:
        u = hp.level_field(L, 8.0, sd, s, "lognormal")
        lu = np.log(np.clip(u, Q[0], Q[-1]))
        x_, y_ = [], []
        for T in Ts:
            f = np.exp(np.interp(lu, np.log(Q), F[T]))
            g = np.maximum(gd * u * f, 1e-9)
            sh = g ** 2 / u if count else g ** 2 / (u * np.minimum(f, 1))
            a, b = hp.network(lambda v: g, lambda v: sh, u, L)  # noqa: B023
            x_.append(np.log(a))
            y_.append(np.log(a * a / b))
        X.append(x_)
        Y.append(y_)
    return H_E2 / np.exp(np.mean(X, 0)), np.exp(np.mean(Y, 0))


def data(n, tmin):
    EF = hp.EX[hp.KEY[n]]["subbands"]["EF_heavy_at_measured_p_meV"]
    TR = [T for T in sorted(hp.RT[n]) if tmin <= T <= 100]
    TH = [T for T in TR if T in hp.PH[n]]
    return EF, TR, np.array([hp.RT[n][T] for T in TR]), TH, np.array([hp.PH[n][T] / hp.PH[n][100] for T in TH])


def resid(p, names, dat, c, L, seeds, count=True, full=False):
    r, out = [], {}
    for i, n in enumerate(names):
        EF, TR, Rm, TH, pm = dat[n]
        Rc, P = gas(*np.exp(p[3 * i:3 * i + 3]), EF, TR, c, L, seeds, count)
        ph = np.array([P[TR.index(T)] for T in TH]) / P[-1]
        r += list(np.log(Rc / Rm)) + list(np.log(ph / pm)[:-1])
        out[n] = {"T_K": TR, "R_over_measured": [r3(v) for v in Rc / Rm], "T_Hall_K": TH, "Hall_over_100K": [r3(v) for v in ph],
                  "Hall_measured": [r3(v) for v in pm]}
    return (np.array(r), out) if full else np.array(r) / 0.03


def hopping():
    dat = {"B": data("B", 20), "C": data("C", 15)}
    x0 = [np.log(0.95), np.log(1.8), np.log(0.85), np.log(0.7), np.log(1.3), np.log(1.05), np.log(0.03)]
    fun = lambda p: resid(p[:6], "BC", dat, np.exp(p[6]), 96, (1, 2, 3))  # noqa: E731
    f = least_squares(fun, x0, diff_step=1e-2, max_nfev=10)
    err = np.sqrt(np.diag(np.linalg.pinv(f.jac.T @ f.jac)))
    e = np.exp(f.x)
    r, o = resid(f.x[:6], "BC", dat, e[6], 200, (11, 12, 13, 14), full=True)
    save("hopping", {"c": r3(e[6]), "c_rel_error": r3(err[6]), "B": {"g_D": r3(e[0]), "klc": r3(e[1]), "s": r3(e[2])},
                     "C": {"g_D": r3(e[3]), "klc": r3(e[4]), "s": r3(e[5])}, "rel_errors": [r3(v) for v in err],
                     "rms_ln": r3(np.sqrt(np.mean((0.03 * f.fun) ** 2))), "n_values": len(f.fun), "n_numbers": 7,
                     "rms_ln_larger_networks": r3(np.sqrt(np.mean(r ** 2))), "gases_larger_networks": o})


def strict():
    out = {}
    for n, x0 in (("B", [0.95, 1.5, 0.9]), ("C", [0.7, 1.2, 1.0])):
        dat = {n: data(n, 30)}
        f = least_squares(lambda p: resid(p, n, dat, 0.0, 96, (1, 2, 3), count=False), np.log(x0), diff_step=1e-2, max_nfev=10,  # noqa: B023
                          bounds=(np.log([0.05, 0.05, 0.01]), np.log([30, 10, 3.0])))
        r, o = resid(f.x, n, dat, 0.0, 96, (1, 2, 3), count=False, full=True)
        out[n] = {"g_D": r3(np.exp(f.x[0])), "klc": r3(np.exp(f.x[1])), "s": r3(np.exp(f.x[2])), "rms_ln": r3(np.sqrt(np.mean(r ** 2))), **o[n]}
    save("strict", out)


def barrier():
    from holegas import build as B
    S = json.load(open(os.path.join(HERE, "..", "data", "samples.json")))
    out = {}
    for n in ("B", "C"):
        s0 = S["Zheng " + n]
        rows = {}
        for lab, ch in (("as measured", {}), ("barrier Mg x 0.5", {"nMg_bar": 0.5}), ("barrier Mg x 0.75", {"nMg_bar": 0.75}),
                        ("barrier Mg x 1.25", {"nMg_bar": 1.25}), ("barrier Mg x 1.5", {"nMg_bar": 1.5}), ("Al fraction -0.02", {"x": -0.02}),
                        ("Al fraction +0.02", {"x": 0.02}), ("barrier 1.5 nm thinner", {"t_bar": -1.5}), ("barrier 1.5 nm thicker", {"t_bar": 1.5}),
                        ("cap Mg at the barrier x 0.5", {"N_Mg_interface": 0.5}), ("cap Mg at the barrier x 1.5", {"N_Mg_interface": 1.5})):
            s = dict(s0)
            for k, v in ch.items():
                s[k] = s0[k] + v if k in ("x", "t_bar") else s0[k] * v
            st = B.stack(x_bar=s["x"], t_bar=s["t_bar"], t_p=s["t_p"], Na_p=s["Na_p"], T=150.0, phi_B=2.2, t_buf=250.0, consts="BFV",
                         Na_bar=s["nMg_bar"] / (s0["t_bar"] * 1e-7), t_pint=10.0, Na_pint=s["N_Mg_interface"])
            rows[lab] = float(B.sheets(st, st.solve(tol=1e-5, max_outer=400, hook=B.field_lowered_levels(st, alpha=0.3, floor=0.02)))["p2DHG"])
        b = rows["as measured"]
        out[n] = {"p_cm2": r3(b), "density_over_as_measured": {k: r3(v / b) for k, v in rows.items()},
                  "dlnp_dlnMg": r3(np.log(rows["barrier Mg x 1.25"] / rows["barrier Mg x 0.75"]) / np.log(1.25 / 0.75))}
    save("barrier", out)


def above_g1():
    import run_full_interaction as rf
    import run_microscopic as rm
    import run_scaling_theory as st
    th = json.load(open(os.path.join(hp.R, "flat_line_test.json")))["theory"]["theory, t integral"]
    ht = json.load(open(os.path.join(hp.R, "hall_temperature.json")))["data"]
    cur = st.curves()
    out, us = {}, np.geomspace(0.05, 8.0, 24)
    for n in ("D", "P1", "P2", "P3", "P4"):
        ref = 60.0 if n == "D" else 56.0
        if n == "D":
            R = {float(T): hp.RT["D"][T] for T in (20, 40, 60)}
            H = {float(T): hp.PH["D"][T] / hp.PH["D"][60] for T in (20, 40)}
        else:
            R = {float(t): r for t, r in cur[n]}
            H = {float(t): v for t, v in zip(ht[n]["T_K"], ht[n]["pH_over_mean_64_80K"]) if 24 <= t <= 48}
        R = {t: r for t, r in R.items() if (20 if n == "D" else 24) <= t <= ref}
        Ts = sorted(set(R) | set(H) | {ref})
        EF, KF, PD = rm.EF[n], rm.KF[n], rm.PDEN[n]
        lg = [np.log(th["g_D"][n] * v) for v in (0.8, 0.9, 1.0, 1.1, 1.25, 1.4)]
        tab = np.zeros((len(lg), len(Ts), len(us)))
        for i, l_ in enumerate(lg):
            for j, u in enumerate(us):
                rm.EF[n] = rf.EF[n] = EF * u
                rm.KF[n], rm.PDEN[n] = KF * u ** 0.5, PD * u
                tab[i, :, j] = np.log(np.maximum(H_E2 / rf.model_R(n, Ts, np.exp(l_) * u, th["F"], th["alpha_meV_nm"], mode="full"), 1e-4))
        rm.EF[n] = rf.EF[n] = EF
        rm.KF[n], rm.PDEN[n] = KF, PD

        def model(p):
            q = hp.densities(np.exp(p[1]))
            t = np.array([[np.interp(p[0], lg, tab[:, a, b]) for b in range(len(us))] for a in range(len(Ts))])  # noqa: B023
            g, ph = [], []
            for a in range(len(Ts)):  # noqa: B023
                gl = np.exp(np.interp(np.log(q), np.log(us), t[a]))
                x, y = hp.effective(gl, gl * gl / q)
                g.append(x)
                ph.append(x * x / y)
            g, ph = np.array(g), np.array(ph)
            return g, ph / ph[Ts.index(ref)]  # noqa: B023

        def rr(p, sfix=None):
            g, ph = model(p if sfix is None else [p[0], np.log(sfix)])
            a = [np.log(H_E2 / g[Ts.index(t)] / r) for t, r in R.items()]  # noqa: B023
            b = [np.log(ph[Ts.index(t)] / v) for t, v in H.items()]  # noqa: B023
            return np.array(a), np.array(b)
        o = {"T_K": Ts}
        for lab, sfix in (("even", 1e-3), ("s free", None)):
            f = least_squares(lambda p: np.concatenate(rr(p, sfix)) / 0.02, [lg[2]] + ([] if sfix else [np.log(0.3)]), diff_step=1e-3,  # noqa: B023
                              bounds=([lg[0]] + ([] if sfix else [np.log(0.01)]), [lg[-1]] + ([] if sfix else [np.log(1.0)])))
            a, b = rr(f.x, sfix)
            g, ph = model(f.x if sfix is None else [f.x[0], np.log(sfix)])
            o[lab] = {"s": r3(sfix or np.exp(f.x[1])), "g_D": r3(np.exp(f.x[0])), "rms_R": r3(np.sqrt(np.mean(a ** 2))),
                      "rms_Hall": r3(np.sqrt(np.mean(b ** 2))), "g": [r3(v) for v in g], "Hall": [r3(v) for v in ph]}
        o["measured"] = {"g": [[t, r3(H_E2 / r)] for t, r in R.items()], "Hall": [[t, r3(v)] for t, v in H.items()]}
        out[n] = o
    save("above_g1", out)


if __name__ == "__main__":
    todo = sys.argv[1:] or ["hopping", "strict", "barrier", "above_g1"]
    for k in todo:
        {"hopping": hopping, "strict": strict, "barrier": barrier, "above_g1": above_g1}[k]()
