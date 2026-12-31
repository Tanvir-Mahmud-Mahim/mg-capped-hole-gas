"""Two questions a careful reader asks about the data. (1) Is all the Mg active, or is part of it blocked by hydrogen. (2) Can the Hall counts be trusted, when nobody shows how the contacts behave in the cold.

fit: active Mg in the caps of samples A to E, read from Fig. 4(b) of Zhang et al. 2026. The authors fitted the holes of the cap above 200 K (their Eq. 1). Pixel positions on the frame of the figure, error about 3 %. The mass of the holes in that fit is assumed, not measured.
density: the density model (cap Mg from SIMS near the interface, barrier Mg ionized by the field, 150 K, as version (4) with the level 0.02 eV deep) when only a share of the Mg is active, in barrier and cap alike. Donors stay as they are (7 % of all Mg).
   The model only knows (active share) x (Mg of SIMS), so 1.3 stands for all Mg active and SIMS 30 % too low. needed: the active share at which the model gives the measured holes, if SIMS is right and if it is 30 % too low.
scatter: what the holes run into when only a share of the cap Mg is active. An Mg with a hydrogen atom is neutral too, but holds no hole of its own. How strongly it scatters is not known, so it counts as nothing here, which is the largest possible change.
   Neutral atoms that hold a hole: share x N - N_D. Known centres (results/budget_xc.json) again, their g over the Drude g, the missing small centres, and the share below which neutral atoms (Mg and mixed Al and Ga) no longer scatter more than the charged ones.
counts: all Hall counts of the Mg-capped gases times s (0.5 to 2), those of the clean gases as they are (only the ratio matters). Loss k of the six gases, the loss of each of the ten gases with the full heat part, strength of the heat part (grows as s), and how many of the eight turning temperatures stay within 25 %.
limits: how far all counts together may be off before a statement misses by more than 25 % (Fig. S5 of the Supplemental Material).
random: each gas gets its own error of 30 % (one standard deviation, log-normal), 300 times.
Which contact checks each source reports is in data/contact_checks.json.
usage: python3 scripts/run_data_checks.py [fit density scatter counts limits random] -> results/data_checks.json (about 20 min)"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "src"))
R = os.path.join(HERE, "..", "results")
OUT = os.path.join(R, "data_checks.json")
r3 = lambda v: float("%.3g" % v)  # noqa: E731
S = json.load(open(os.path.join(HERE, "..", "data", "samples.json")))
load = lambda n: json.load(open(os.path.join(R, n)))  # noqa: E731
KEY = {"B": "Zheng B", "C": "Zheng C", "D": "Zheng D", "E": "Zheng E / Ng", "P1": "Patelli 860C", "P2": "Patelli 860C", "P3": "Patelli 860C", "P4": "Patelli 860C"}
N_D = 1.4e18


def fit():
    w = json.load(open(os.path.join(HERE, "..", "data", "contact_checks.json")))["active Mg, Zhang 2026 Fig. 4(b)"]
    o = {}
    for n, (x, y) in w["pixels"].items():
        m = 1e19 * 10 ** ((x - w["x of 1e19"]) / w["pixels per decade, x"])
        a = 1e19 * 10 ** ((w["y of 1e19"] - y) / w["pixels per decade, y"])
        o[n] = {"Mg (cm^-3)": r3(m), "active (cm^-3)": r3(a), "share": r3(a / m)}
    return o


def density():
    from holegas import build as B
    o = {}
    for lab, name, below in (("B", "Zheng B", False), ("C", "Zheng C", False), ("D, AlN below", "Zheng D", True), ("D, AlN on top", "Zheng D", False), ("E", "Zheng E / Ng", False)):
        s, o[lab] = S[name], {}
        for consts in ("BFV", "HSE"):
            q = {}
            for a in (0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.3):
                kw = dict(x_bar=s["x"], t_bar=s["t_bar"], t_p=s["t_p"], Na_p=a * s["Na_p"], T=150.0, phi_B=2.2, t_buf=250.0, consts=consts, Na_bar=a * s["nMg_bar"] / (s["t_bar"] * 1e-7),
                          t_pint=10.0, Na_pint=a * s["N_Mg_interface"], Ea_bar=0.02, Nd_comp_frac=0.07 / a)
                if s.get("x_il"):
                    kw.update(x_interlayer=s["x_il"], t_interlayer=s["t_il"], interlayer_below=below)
                st = B.stack(**kw)
                r = st.solve(tol=1e-5, max_outer=150)
                q["%g" % a] = r3(B.sheets(st, r)["p2DHG"] / s["p2DHG"]) if r["converged"] else None
            v = [(float(a), y) for a, y in q.items() if y is not None]
            x, y = np.array(v).T
            need = float(np.interp(1.0, y, x)) if y.max() >= 1 else None
            o[lab][consts] = {"holes over measured, by active share": q, "needed if SIMS is right": need and r3(need), "needed if SIMS is 30 % too low": need and r3(need / 1.3)}
            print(lab, consts, o[lab][consts], flush=True)
    return o


def scatter():
    d, o = load("budget_xc.json"), {}
    par = lambda *g: 1 / sum(1 / v for v in g if v)  # noqa: E731
    for lab in ("B", "C", "D, AlN below", "D, AlN on top", "E", "P1", "P2", "P3", "P4"):
        v, n = d[lab], S[KEY[lab.split(",")[0]]]["N_Mg_interface"]
        name = {"P1": "Patelli pristine", "P2": "Patelli 780C", "P4": "Patelli 900C"}.get(lab, KEY[lab.split(",")[0]])
        p, h = S[name]["p2DHG"], v["alloy_rate_left_if_hidden"]
        ch, ne, al, dr = v["g_charged"], v["g_neutral"], [x or None for x in v["g_alloy"]], v["g_Drude"]
        f = lambda a: max(a * n - N_D, 0) / (n - N_D)  # noqa: B023, E731

        def both(a):
            lo = par(ch[0], ne[0] / f(a) if f(a) else None, al[0])  # noqa: B023
            hi = par(ch[1], ne[1] / f(a) if f(a) else None, al[1] and al[1] / h)  # noqa: B023
            return lo, hi

        def more(a):
            """neutral over charged scattering, middle of each range (in 1/g)"""
            c = (1 / ch[0] + 1 / ch[1]) / 2  # noqa: B023
            m = f(a) * (1 / ne[0] + 1 / ne[1]) / 2 + ((1 / al[0] + h / al[1]) / 2 if al[0] else 0)  # noqa: B023
            return m / c
        t = {}
        for a in (1.0, 0.8, 0.5, 0.3):
            lo, hi = both(a)
            t["%g" % a] = {"g of the known centres": [r3(lo), r3(hi)], "over the Drude g": [r3(lo / dr[1]), r3(hi / dr[0])], "missing centres (1e12 cm^-2)": [r3(max(0, np.pi * p / 2e12 * (1 / dr[1] - 1 / lo))), r3(max(0, np.pi * p / 2e12 * (1 / dr[0] - 1 / hi)))], "neutral over charged": r3(more(a))}
        x = np.linspace(0, 1, 1001)
        y = np.array([more(a) for a in x])
        o[lab] = {"by active share": t, "neutral atoms scatter more than charged ones down to a share of": r3(x[y > 1].min()) if (y > 1).any() else None}
    # P1 was never heated to drive hydrogen out. Drude g per hole of P1 over the mean of P2, P3, P4 (heated), measured, and calculated when the heated pieces have 80 % active Mg and P1 has less
    mob = lambda n: np.sqrt(d[n]["g_Drude"][0] * d[n]["g_Drude"][1]) / S[{"P1": "Patelli pristine", "P2": "Patelli 780C", "P3": "Patelli 860C", "P4": "Patelli 900C"}[n]]["p2DHG"]  # noqa: E731
    known = lambda n, a: np.array(o[n]["by active share"]["%g" % a]["g of the known centres"]) / S[{"P1": "Patelli pristine", "P2": "Patelli 780C", "P3": "Patelli 860C", "P4": "Patelli 900C"}[n]]["p2DHG"]  # noqa: E731
    hot = np.mean([known(n, 0.8) for n in ("P2", "P3", "P4")], 0)
    o["P1, not annealed"] = {"mobility over that of the annealed pieces, measured": r3(mob("P1") / np.mean([mob(n) for n in ("P2", "P3", "P4")])),
                             "the same at 80 K, corrected table": r3(59.7 / np.mean([55.3, 50.0, 53.7])), "calculated, share in P1": {"%g" % a: [r3(v) for v in known("P1", a) / hot] for a in (1.0, 0.8, 0.5, 0.3)}}
    return o


def turns(s, k, ten=None):
    """calculated over measured turning temperature of the eight gases that turn; Wa with the heat part of dense, disordered gases (run_new_platforms.py turning)"""
    import run_clean_heat as ch
    import run_new_platforms as np_
    from scipy.optimize import brentq
    d, N = load("spacer_series.json")["data"]["lowest resistance"], ("C", "B", "Wa", "X1", "D", "P2", "P4", "E")
    y = np.array([np.mean(d[n]["within 1.5 %"]) for n in N])
    s = np.ones(8) * s
    c = np.array([ch.turning_point(d[n]["g"], ch.PD[n] * u, 1.0, k)[0] for n, u in zip(N, s)], float)
    P, Rs = turns.rule = getattr(turns, "rule", None) or np_.factor()
    T, p = np.arange(12, 281, 1.0), 1.5e13 * s[2]
    f = lambda x: ch.H / np.maximum(x + k / np.pi * np.log(T / 100), 0.02) * (1 + P(T) / Rs) + P(T) * 5e13 / p  # noqa: E731
    c[2] = T[f(brentq(lambda x: ch.H / f(x).min() - d["Wa"]["g"], 0.05, 12)).argmin()]
    return dict(zip(N, [r3(v) for v in c / y]))


def scaled(s):
    import run_clean_heat as ch
    return {n: (a, p * (s[n] if isinstance(s, dict) else s)) for n, (a, p) in ch.curves().items()}


def counts():
    import run_clean_heat as ch
    o, st = {}, load("new_platforms.json")["strength"]["gases"]
    few = [n for n, v in st.items() if v["p (1e13)"] <= 1.455 and n in ("P1", "P2", "P3", "P4", "D", "E", "X1", "X5", "B", "C", "ShA", "ShB", "Pa")]
    f0 = {n: st[n]["strength of the heat part"] for n in few}
    o["strength of the heat part as measured"] = f0
    for s in (0.5, 0.6, 0.7, 0.77, 0.85, 1.0, 1.15, 1.3, 1.5, 1.75, 2.0):
        C = scaled(s)
        two, one = ch.fit(C, ch.SIX, 16, 130), ch.fit(C, ch.SIX, 16, 130, a=1.0)
        each = {n: ch.fit(C, (n,), *w, a=1.0)["k"][0] for n, w in ch.WINDOW.items()}
        free = {n: ch.fit(C, (n,), *w)["k"][0] for n, w in ch.WINDOW.items()}
        t = turns(s, one["k"][0])
        o["%g" % s] = {"k of six gases, heat part 1": one["k"], "rms of these fits (%)": one["rms (%)"], "k and heat part, both free": [two["k"], two["a"]], "k of each gas, heat part 1": each, "k of each gas, heat part free": free, "gases with a loss": sum(v > 0 for v in each.values()),
                       "strength of the heat part, all but B": [r3(s * min(v for n, v in f0.items() if n != "B")), r3(s * max(v for n, v in f0.items() if n != "B"))], "turning temperature over measured": t, "within 25 %": sum(abs(v - 1) <= 0.25 for v in t.values())}
        print(s, o["%g" % s], flush=True)
    return o


def limits():
    """how far all Hall counts of the Mg-capped gases together may be off (factor) before a statement misses by more than 25 %"""
    import run_clean_heat as ch
    d, S_ = load("data_checks.json"), np.round(np.geomspace(0.5, 2, 57), 3)
    f = [v for n, v in d["counts"]["strength of the heat part as measured"].items() if n != "B"]
    m = [q[c]["holes over measured, by active share"]["1"] for q in d["density"].values() for c in ("BFV", "HSE")]
    n = []
    for s in S_:
        t = turns(s, ch.fit(scaled(s), ch.SIX, 16, 130, a=1.0)["k"][0])
        n.append(sum(abs(v - 1) <= 0.25 for v in t.values()))
    good = S_[np.array(n) >= 7]
    return {"order of the turning temperatures": "no Hall count used", "loss in the cold, heat part free for each gas": "no Hall count used",
            "seven of eight turning temperatures within 25 %": [float(good.min()), float(good.max())], "turning temperatures within 25 %, by factor": dict(zip(map(str, S_), n)),
            "heat as in clean gases, mean strength 0.75 to 1.25": [r3(0.75 / np.mean(f)), r3(1.25 / np.mean(f))], "mean strength": r3(np.mean(f)),
            "calculated number of holes in B to E within 25 %": [r3(max(m) / 1.25), r3(min(m) / 0.75)]}


def random(sets=300, sd=0.3, seed=3):
    import run_clean_heat as ch
    rng, C0, K, W, L, F = np.random.default_rng(seed), ch.curves(), [], [], [], []
    N = tuple(ch.WINDOW)
    for _ in range(sets):
        s = dict(zip(N, np.exp(sd * rng.normal(size=len(N)))))
        C = {n: (C0[n][0], C0[n][1] * s[n]) for n in N}
        k = ch.fit(C, ch.SIX, 16, 130, a=1.0)["k"][0]
        K.append(k)
        L.append(sum(ch.fit(C, (n,), *w, a=1.0)["k"][0] > 0 for n, w in ch.WINDOW.items()))
        t = turns(np.array([s[n] for n in ("C", "B", "Wa", "X1", "D", "P2", "P4", "E")]), k)
        W.append(sum(abs(v - 1) <= 0.25 for v in t.values()))
        F.append(np.exp(np.std(np.log([1.0]) + sd * rng.normal(size=11), ddof=1)))
    st = load("new_platforms.json")["strength"]["gases"]
    f = [st[n]["strength of the heat part"] for n in ("P1", "P2", "P3", "P4", "D", "E", "X1", "X5", "C", "ShA", "ShB", "Pa") if n in st and st[n]["p (1e13)"] <= 1.455]
    q = lambda v: [r3(x) for x in np.percentile(v, (5, 50, 95))]  # noqa: E731
    return {"error put on each count": sd, "k of six gases, 5, 50, 95 %": q(K), "gases with a loss (of ten), 5, 50, 95 %": q(L), "turning temperatures within 25 % (of eight), 5, 50, 95 %": q(W),
            "spread of the heat strength in the data (log)": r3(np.std(np.log(f), ddof=1)), "number of gases in it": len(f), "the same with B": r3(np.std(np.log(f + [st["B"]["strength of the heat part"]]), ddof=1)), "spread that a 30 % error alone would give, 5, 50, 95 %": q(np.log(F)), "sets with a spread as small as the data": r3(np.mean(np.log(F) <= np.std(np.log(f), ddof=1)))}


if __name__ == "__main__":
    o = json.load(open(OUT)) if os.path.exists(OUT) else {}
    for n in sys.argv[1:] or ("fit", "density", "scatter", "counts", "limits", "random"):
        o[n] = globals()[n]()
        print(n, json.dumps(o[n], indent=1), flush=True)
        json.dump(o, open(OUT, "w"), indent=1)
