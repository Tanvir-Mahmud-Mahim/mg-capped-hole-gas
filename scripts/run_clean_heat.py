"""How much scattering does heat add to a hole gas in GaN, and what is left when it is taken out?

yu: three clean gases without Mg (Yu et al. 2024; data/gan_heat_curves.json) with p = 0.5 to 1.0e13 cm^-2 and cold resistances of 2.6 to 6.6 kOhm. Scattering that heat adds, e p (R(T) - R(10 K)) as 1/mobility, is the same in all three.
   rate(T) is their mean; resistance(p, T) = rate(T) / (e p) is what the same scattering adds to a gas of density p. Nothing is fitted.
amount: how much of this heat part each other gas of low density needs, a in R = (h/e^2) / (g_1 + k ln(T/100 K) / pi) + a rate / (e p), g_1 and a free, with k = 0, 0.77 and 0.82 (see cold).
   If heat added scattering in proportion to disorder, a would grow with the scattering of the cold gas, by a factor of ten over these gases.
   ten gases one by one: a and k of P1 to P4, D, E, X1, Wa, B, C, each over all its readings. The scatter of k/a says how far off a turning point is when one a and one k are used for all.
cold: six gases with g > 1 (P1 to P4, D, E) from 16 to 130 K with TWO numbers for all, a and k, and one g_1 per gas. Then each gas alone, one gas left out, each of the three clean curves in place of the mean, a = 1 fixed, and other shapes of the heat part.
   k = 1 is what interference of the holes alone gives in the simplest theory. P2 and P3 with the resistances at their right temperatures (since 2.0.0, see Patelli_SI_correction in data/samples.json).
dense: seven GaN/AlN gases without Mg at the holes and with nearly the same high density. R(T) - R(cold) against R(cold): straight line at each temperature (a part common to all and a part in proportion to the disorder).
turning: temperature of the lowest resistance of ten gases from their largest g and their density alone, with the clean heat part and one k for all (a, k from cold), nothing fitted to single gases. C, X1, B and Wa were not used to find k. Below 30 K the heat part is continued as T^1.7.
   Near the minimum (h/e^2) k / (pi g^2) = T dR_heat/dT, so the turning point falls with g and grows with the density.
turntest: is the agreement of these turning points a product of the fit of k. k from P1 and P3 alone, the two gases that do not turn (also other ranges and each of them), and for each gas k from the others; then the eight turning points again.
   Next to simpler rules (one temperature for all, A/g, a power of g, density alone; each gas predicted from the other seven), one density for all, and chance (the measured points given to the gases in all 40320 orders).
second: the part of the heat that grows with the disorder, found in the seven GaN/AlN gases without Mg (dense): R(T) = R0 + A(T) (5e13 / p) + b B(T) R0, b = 1 there. Is it present in the other gases.
   (1) P1 to P4, D, E (and X1) together with shared k, a and b. (2) Each gas from 75 K up with ONE number of its own, by the clean heat part (loss 0 or 0.82) or by the rule of the GaN/AlN gases taken unchanged (its small loss is contained in it). X2 to X5 have AlN right at the holes like the GaN/AlN gases, X1 of the same series has not.
   (3) the rule from six of the seven GaN/AlN gases. (4) X2 and X3 with their Hall densities or ours, and what Al (results/measured_al.json) then gives of the scattering that is needed.
   This corrects 1.83.0, which took the heat part of X2 and X3 as a sign against their Hall densities.
mooij: in disordered metals the resistance rises less with heat the more resistive the metal is (Mooij, Phys. Status Solidi A 17, 521 (1973)). His rule is for disordered alloys, mostly of transition metals, with a coefficient measured near room temperature and data up to 1100 K. Proposed reasons: the free path reaches a lower limit (Mooij himself; here as a limit in parallel, 1/R = 1/(R0 + heat) + 1/Rmax), disorder weakens the heat part itself (Ciuchi et al., npj Quantum Mater. 3, 44 (2018)), or a loss from interference hides it (Gantmakher, JETP Lett. 94, 626 (2011)).
   coefficient: his plot for our gases, (1/R) dR/dT at 100 K against R, straight lines in ln T through the readings from 69 to 145 K, no model; and the R at which the balance (a = 1, k = 0.82) gives zero, for three densities.
   Ten gases over all their readings, two numbers per gas each: heat part x a without a loss (it can only rise or fall with T, never turn), or the full clean heat part with a loss k. Then how much heat the seven gases measured both cold and warm seem to need without and with a loss (from amount).
errors: how much of the gas-to-gas scatter of a and k do errors alone give. 200 artificial sets of the ten gases with a = 1 and k = 0.82 for all, the same temperatures, and errors that we ASSUME (one standard deviation): readings 1 % at random and 1 % as a slope over the whole range,
   heat part 10 % and the curve of any one of the three clean gases, density 15 %, size of the device 10 %. Fitted like the data. Then the loss that the theory of run_full_interaction.py (F and g_D from theory) gives for each of the six gases, as a straight line of g against ln T from 16 to 60 K, next to the data without the heat part.
mose2: the balance in another material. One gated MoSe2 sample (Kim et al. 2026, data/mose2_kim2026.json), the only one of our gated samples with printed densities. Heat part from the best curve (holes 6.22, electrons 2.57e12 cm^-2, without its own loss), scaled with 1/density; loss k = 0.82 from GaN; nothing fitted.
   Also the heat part of the six curves above the crossover on its own, e p (R(T) - R(cold)): is it the same at each density.
mos2: the same two questions in two MoS2 samples with Hall densities (Baugher et al. 2013, data/mos2_baugher2013.json), M1 (one layer) and B2 (two layers). Density linear in the gate voltage, line through the values at 5 K for 0, 25 and 50 V, continued to the other voltages (0.10, 0.30 and 0.50e13 cm^-2 for B2 at -75, -50 and -25 V are such continued values).
bulk: is the heat part as strong as that of holes in bulk GaN? Mobility of lightly doped p-GaN, 86, 31 cm^2/Vs at 200, 300 K (Horita et al., Jpn. J. Appl. Phys. 56, 031001 (2017), data/gan_bulk_mobility.json; Hall), and of the first-principles calculation, 168, 85, 44 at 100, 200, 300 K (Ponce et al., Phys. Rev. B 100, 085204 (2019), Table II, drift).
   For acoustic vibrations with the same constants, 1/mu(layer) / 1/mu(bulk) = (2 sqrt(2 pi) / 3) hbar I / sqrt(m k_B T), I = int psi^4 dz (Fang-Howard, 3 b / 16), m = 1.9. constants: bulk mobility that the constants of phonons.py would give.
hiding: could charged defects give the part in proportion to the disorder. Boltzmann transport in a gas of 5e13 cm^-2 (mass 1.9, finite thickness), defects hidden by the warm gas (response at temperature T, Maldague 1978) and thermal average over the holes: scattering at T over that at 5 K, for charges at the interface and 1 nm away
   and for short-range defects that are hidden like any fixed potential. Charges scatter less when warm, since faster holes pass them more easily.
edge: gases with g < 1, energy edge of run_mobility_edge.py plus the clean heat part: temperature of the lowest resistance.
patches: B and C with an uneven density as in run_hall_patches.py plus 0.25 and 1 times the clean heat part.
theory: fit of run_full_interaction.py with the clean heat part: F for other readings of the formula, one gas left out, 0.75 and 1.25 times the heat, other masses of the holes.
share: heat at the temperature at which g is read in results/budget_xc.json, with 0.75 to 1.25 times the clean heat part (0.25 to 1.25 for B and C, see amount), and the Drude g of B and C without it.
Replaces the heat law of run_heat_law.py (1.73.0 to 1.75.0): with the curves of Yu et al. that law fails by up to 12 %, and the one common rate fits the 11 gases of low density better.
usage: python3 scripts/run_clean_heat.py [yu amount cold mooij errors dense second turning turntest mose2 mos2 bulk hiding edge patches theory share] -> results/clean_heat.json (about 25 min; set OMP_NUM_THREADS=1)"""
import json
import os
import sys

import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
R, DATA = os.path.join(HERE, "..", "results"), os.path.join(HERE, "..", "data")
OUT = os.path.join(R, "clean_heat.json")
H, QE = 25812.807, 1.602177e-19
r3 = lambda v: float("%.3g" % v)  # noqa: E731
js = lambda f: json.load(open(os.path.join(DATA, f)))  # noqa: E731
NAMES = ("46 nm", "26 nm", "16 nm")
_y = js("gan_heat_curves.json")["Yu 2024"]
TY = np.array(_y["T_K"], float)
ADD = np.array([QE * _y[n]["p"][0] * 1e13 * (np.array(_y[n]["R_ohm"], float) - _y[n]["R_ohm"][0]) for n in NAMES])      # 1/mobility (V s/cm^2), density of the cold gas
MEAN = ADD.mean(0)
# densities (cm^-2) used for the heat part: P1 to P4 mean Hall density over the fitted range; X2 and X3 calculated for their stacks (run_measured_al.py), as their Hall densities, 5.2 and 4.3e13, are over twice as large; the others Hall
PD = {"P1": 6.3e12, "P2": 6.4e12, "P3": 8.5e12, "P4": 6.9e12, "D": 9.6e12, "E": 1.2e13, "B": 2.9e12, "C": 4.7e12, "X1": 8.9e12, "Wa": 1.5e13, "X2": 1.9e13, "X3": 2.0e13, "X4": 2.12e13, "X5": 8.07e12}
SIX = ("P3", "P1", "E", "P4", "P2", "D")
ALN = ("X2", "X3", "X4", "X5")                                             # AlN right at the holes: heat adds a second part there (second), so they are not in the averages of amount


def rate(T, k=None):
    """scattering that heat adds to a clean gas, as 1/mobility (V s/cm^2), above that at 10 K; k: one of the three gases"""
    return np.interp(T, TY, MEAN if k is None else ADD[k])


def resistance(p, T, a=1.0):
    """added sheet resistance (ohm) at density p (cm^-2)"""
    return a * rate(T) / (QE * p)


def curves():
    """name: (T, R), density; P2 and P3 with the resistances at their right temperatures (Patelli_SI_correction in samples.json)"""
    import run_heat_law as hl
    G = hl.gases()
    o = {k: (np.array(G[k][0], float), PD[k]) for k in ("P1", "P2", "P3", "P4", "D", "E", "X2", "X3", "X4", "X5")}
    for k, v in hl.edge_gases().items():
        o[k] = (np.array(v[0], float), PD[k])
    h = js("samples.json")["Wang 2026"]["Hall_T_p_mu"]                          # Wa above 100 K from density and mobility
    o["Wa"] = (np.r_[o["Wa"][0], [[v[0], 1 / (QE * v[1] * v[2])] for v in h if v[0] > 105]], PD["Wa"])
    w = js("warm_gases_digitized.json")
    s = w["Shao A and B"]
    for k in "AB":
        o["Sh" + k] = (np.c_[s["T_K"], s[k]["R_ohm"]].astype(float), np.array(s[k]["p_1e13"]) * 1e13)
    o["Pa"] = (np.c_[w["Pardon"]["T_K"], w["Pardon"]["R_ohm"]].astype(float), 5e12)
    e = w["E, warm"]
    o["E, warm"] = (np.c_[e["T_K"], e["R_ohm"]].astype(float), 1.2e13)
    return {k: (a[np.argsort(a[:, 0])], p) for k, (a, p) in o.items()}


def yu():
    o = {"T (K)": list(TY), "scattering that heat adds (1e-3 V s/cm^2)": {n: [r3(1e3 * v) for v in ADD[i]] for i, n in enumerate(NAMES)}}
    o["mean"] = [r3(1e3 * v) for v in MEAN]
    s = 100 * ADD[:, 2:].std(0, ddof=1) / MEAN[2:]
    o["spread between the three gases, 50 to 290 K (%)"] = [r3(s.min()), r3(s.max())]
    o["cold resistance (ohm), cold mobility"] = {n: [_y[n]["R_ohm"][0], r3(1 / (QE * _y[n]["p"][0] * 1e13 * _y[n]["R_ohm"][0]))] for n in NAMES}
    import phonons
    o["over the published vibrations at 100, 200, 290 K"] = [r3(rate(T) / (phonons.bg(7.5e12, T) / phonons.mu_warm(7.5e12, T))) for T in (100, 200, 290)]
    # what the loss in the cold (k = 0.8) in these gases themselves would change
    f = [QE * _y[n]["p"][0] * 1e13 * (np.array(_y[n]["R_ohm"]) - H / (H / _y[n]["R_ohm"][0] + 0.8 / np.pi * np.log(TY / 10))) for n in NAMES]
    o["with the cold loss of these gases taken out, over the mean, 50, 90, 150 K"] = [r3(np.mean(f, 0)[i] / MEAN[i]) for i in (2, 4, 7)]
    return o


def fit(C, names, lo, hi, a=None, k=None, own=False, f=rate):
    """R = (h/e^2) / (g_1 + k ln(T/100 K) / pi) + a f(T) / (e p); a or k None: fitted; own: one k per gas"""
    D = {n: (C[n][0][(C[n][0][:, 0] >= lo) & (C[n][0][:, 0] <= hi)]) for n in names}
    P = {n: C[n][1] if np.ndim(C[n][1]) == 0 else C[n][1][(C[n][0][:, 0] >= lo) & (C[n][0][:, 0] <= hi)] for n in names}
    n0, nk = int(a is None), 0 if k is not None else (len(names) if own else 1)

    def model(q, i, n, T=None):
        t, p = (D[n][:, 0], P[n]) if T is None else (T, P[n])
        kk = k if k is not None else q[n0 + (i if own else 0)]
        return H / np.maximum(q[n0 + nk + i] + kk / np.pi * np.log(t / 100), 1e-3) + (q[0] if a is None else a) * f(t) / (QE * p)
    res = lambda q: np.concatenate([np.log(model(q, i, n) / D[n][:, 1]) / np.sqrt(len(D[n])) for i, n in enumerate(names)])  # noqa: E731
    s = least_squares(res, [1.0] * n0 + [0.8] * nk + [1.1 * H / np.median(D[n][:, 1]) for n in names])
    cov = np.linalg.pinv(s.jac.T @ s.jac) * 2 * s.cost / max(1, len(s.fun) - len(s.x))
    o = {}
    if a is None:
        o["a"] = [r3(s.x[0]), r3(np.sqrt(cov[0, 0]))]
    if k is None:
        o["k"] = [r3(s.x[n0]), r3(np.sqrt(cov[n0, n0]))] if not own else {n: r3(s.x[n0 + i]) for i, n in enumerate(names)}
    o["g at 100 K without heat"] = {n: r3(s.x[n0 + nk + i]) for i, n in enumerate(names)}
    o["rms (%)"] = {n: r3(100 * np.sqrt(np.mean(np.log(model(s.x, i, n) / D[n][:, 1]) ** 2))) for i, n in enumerate(names)}
    return o


def amount():
    C, o = curves(), {}
    for n in ("P1", "P2", "P3", "P4", "D", "E", "E, warm", "X1", "Wa", "X2", "X3", "X4", "X5", "ShA", "ShB"):
        a, p = C[n]
        r = [fit(C, (n,), 40 if n[0] in "PDE" else 80, 216, k=k) for k in (0.0, 0.77, 0.82)]
        g1 = r[1]["g at 100 K without heat"][n]
        o[n] = {"a (k = 0, 0.77, 0.82)": [v["a"][0] for v in r], "rms (%)": [v["rms (%)"][n] for v in r], "scattering without heat (1e-3 V s/cm^2)": r3(1e3 * QE * np.mean(p) * H / g1)}
    for n in "BC":                                                           # g < 1: fitted from 40 to 140 K
        r = [fit(C, (n,), 40, 140, k=k) for k in (0.77, 0.82, 1.2)]
        o["g < 1, " + n] = {"a with k = 0.77, 0.82, 1.2": [v["a"][0] for v in r], "rms (%)": [v["rms (%)"][n] for v in r]}
    a, p = C["Pa"]                                                           # two readings only, 77 and 300 K (rate to 290 K, 3 % more at 300 K)
    q = [(a[-1, 1] - H / (H / a[0, 1] * 1.13 + k / np.pi * np.log(300 / 77))) * QE * p / (1.03 * rate(290)) for k in (0.0, 0.77, 0.82)]
    o["Pa"] = {"a (k = 0, 0.77, 0.82)": [r3(v) for v in q], "scattering without heat (1e-3 V s/cm^2)": r3(1e3 * QE * p * a[0, 1] / 1.13)}
    for i, n in enumerate(NAMES):
        s = (TY >= 90) & (TY <= 200)
        o["Yu " + n] = {"a (k = 0, 0.77, 0.82)": [r3(np.mean(ADD[i][s] / MEAN[s]))] * 3, "scattering without heat (1e-3 V s/cm^2)": r3(1e3 * QE * _y[n]["p"][0] * 1e13 * _y[n]["R_ohm"][0])}
    for n, ph in (("X2", 5.2e13), ("X3", 4.3e13)):                            # with the Hall density in place of the calculated one (PD)
        o["g with Hall density, " + n] = {"a, k = 0.77": fit({n: (C[n][0], ph)}, (n,), 80, 216, k=0.77)["a"][0]}
    v = np.array([d["a (k = 0, 0.77, 0.82)"][1] for m, d in o.items() if m[:2] not in ("Yu", "E", "g ") + ALN])
    x = np.array([d["scattering without heat (1e-3 V s/cm^2)"] for m, d in o.items() if m[:2] not in ("Yu", "E", "g ") + ALN])
    o["Mg-capped gases"] = {"which": "all but X2 to X5", "number": len(v), "mean, scatter, smallest, largest": [r3(v.mean()), r3(v.std(ddof=1)), r3(v.min()), r3(v.max())], "scattering without heat, smallest, largest": [r3(x.min()), r3(x.max())]}
    al = [(d["scattering without heat (1e-3 V s/cm^2)"], d["a (k = 0, 0.77, 0.82)"][1]) for m, d in o.items() if m not in ("E", "Mg-capped gases") and m[:2] != "g "]
    s, c = np.polyfit(*np.log(np.array(al)).T, 1, cov=True)
    o["power of a against the scattering without heat, all gases of low density"] = [r3(s[0]), r3(np.sqrt(c[0, 0]))]
    return o


def cold():
    import phonons
    C, o = curves(), {}
    o["two numbers, 16 to 130 K"] = fit(C, SIX, 16, 130)
    o["a = 1"] = fit(C, SIX, 16, 130, a=1.0)
    o["one k per gas"] = fit(C, SIX, 16, 130, own=True)
    o["20 to 130 K"], o["16 to 100 K"] = fit(C, SIX, 20, 130), fit(C, SIX, 16, 100)
    o["no loss in the cold (k = 0)"] = fit(C, SIX, 16, 130, k=0.0)
    o["one gas left out"] = {n: {q: v for q, v in fit(C, [m for m in SIX if m != n], 16, 130).items() if q in "ak"} for n in SIX}
    o["one clean gas instead of the mean"] = {m: {q: v for q, v in fit(C, SIX, 16, 130, f=lambda T, i=i: rate(T, i)).items() if q in "ak"} for i, m in enumerate(NAMES)}
    o["each gas alone"] = {n: fit(C, (n,), 16, 130) for n in SIX}
    r = rate(100.0)
    sh = {"T^1.5": lambda T: r * (T / 100) ** 1.5, "T^2": lambda T: r * (T / 100) ** 2, "vibrations (Bloch-Grueneisen)": lambda T: r * np.array([phonons.bg(7e12, t) * t for t in np.atleast_1d(T)]) / (100 * phonons.bg(7e12, 100.0))}
    W = WINDOW
    q = {n: fit(C, (n,), *v) for n, v in W.items()}
    a, k = (np.array([v[m][0] for v in q.values()]) for m in "ak")
    o["ten gases one by one, a and k free"] = {**{n: {"from, to (K)": W[n], "a": v["a"], "k": v["k"], "rms (%)": v["rms (%)"][n]} for n, v in q.items()}, "a, mean and scatter": [r3(a.mean()), r3(a.std(ddof=1))], "k, mean and scatter": [r3(k.mean()), r3(k.std(ddof=1))],
                                                "scatter factor of k/a, and of the turning point that follows (power 0.6)": [r3(np.exp(np.std(np.log(k / a), ddof=1))), r3(np.exp(0.6 * np.std(np.log(k / a), ddof=1)))]}
    o["other shapes of the heat part"] = {n: {"all six": {q: v for q, v in fit(C, SIX, 16, 130, f=f).items() if q != "g at 100 K without heat"}, **{m: {q: v for q, v in fit(C, (m,), 16, 130, f=f).items() if q != "g at 100 K without heat"} for m in SIX}} for n, f in sh.items()}
    o["g < 1, a = 1"] = {"Wa, 20 to 100 K": fit(C, ("Wa",), 20, 100, a=1.0), "X1, 90 to 200 K": fit(C, ("X1",), 90, 200, a=1.0), "B, 40 to 140 K": fit(C, ("B",), 40, 140, a=1.0), "C, 40 to 140 K": fit(C, ("C",), 40, 140, a=1.0)}
    x = {}
    for n in SIX + ("Wa", "X1", "B", "C"):                                   # resistance without the heat part: coldest reading over the mean of 75 to 130 K
        a, p = C[n]
        w = (a[:, 0] >= 75) & (a[:, 0] <= 130)
        v = [(a[:, 1] - resistance(p, a[:, 0], q)) for q in (0.85, 1.0, 1.15)]
        x[n] = {"coldest (K)": r3(a[0, 0]), "coldest over warm, heat x 0.85, 1, 1.15": [r3(u[0] / u[w].mean()) for u in v], "warm part, 75 to 130 K, spread (%)": r3(100 * v[1][w].std() / v[1][w].mean())}
    o["resistance without heat"] = x
    o["g without heat"] = {n: [[r3(t), r3(H / (Rm - resistance(p, t)))] for t, Rm in a if t <= 130] for n, (a, p) in C.items() if n in SIX}
    return o


WINDOW = {"P1": (16, 130), "P2": (16, 130), "P3": (16, 130), "P4": (16, 130), "D": (20, 150), "E": (20, 100), "X1": (90, 200), "Wa": (20, 216), "B": (40, 150), "C": (40, 150)}


def limit(C, n, lo, hi):
    """1/R = 1/(R0 + clean heat part) + 1/Rmax: rms misfit (%) of the best R0 and Rmax"""
    x, p = C[n]
    m = (x[:, 0] >= lo) & (x[:, 0] <= hi)
    h, Rs = resistance(p if np.ndim(p) == 0 else p[m], x[m, 0]), x[m, 1]
    f = lambda q: np.log(1 / (1 / (np.exp(q[0]) + h) + 1 / np.exp(q[1])) / Rs)  # noqa: E731
    return r3(min(100 * np.sqrt(np.mean(least_squares(f, [np.log(a * Rs.mean()), np.log(b * Rs.mean())]).fun ** 2)) for a in (0.3, 1, 3, 30) for b in (1.01, 1.5, 5, 50)))


def coefficient(T0=100.0, lo=69, hi=145):
    from scipy.optimize import brentq
    from scipy.stats import spearmanr
    C, o = curves(), {}
    d = {n: (a[:, 0], a[:, 1]) for n, (a, _) in C.items() if n != "E, warm"}
    d.update({"Yu " + n: (TY, np.array(_y[n]["R_ohm"], float)) for n in NAMES})
    for n, (T, Rs) in d.items():
        m = (T >= lo) & (T <= hi)
        if m.sum() >= 3 and T[m].min() <= 0.9 * T0 and T[m].max() >= 1.1 * T0:
            s, c = np.polyfit(np.log(T[m] / T0), Rs[m], 1)
            o[n] = [r3(c / 1e3), r3(100 * s / T0 / c)]
    v = np.array(sorted(o.values()))
    x = np.log(np.linspace(lo, hi, 9) / T0)

    def zero(p):
        slope = lambda g: np.polyfit(x, H / (g + 0.82 / np.pi * x) + resistance(p, T0 * np.exp(x)), 1)  # noqa: E731
        return r3(slope(brentq(lambda g: slope(g)[0], 0.3, 5))[1] / 1e3)
    return {"resistance (kohm), coefficient (% per K)": dict(sorted(o.items(), key=lambda q: q[1][0])), "number": len(v), "rank correlation": r3(spearmanr(*v.T)[0]),
            "most resistive gas with a positive, least resistive with a negative one (kohm)": [float(v[v[:, 1] > 0, 0].max()), float(v[v[:, 1] < 0, 0].min())],
            "zero from the balance at 0.5, 1, 2e13 cm^-2 (kohm)": [zero(p) for p in (5e12, 1e13, 2e13)]}


def mooij():
    C, o = curves(), {}
    for n, w in WINDOW.items():
        a, b, c = fit(C, (n,), *w, k=0.0), fit(C, (n,), *w, a=1.0), fit(C, (n,), *w, a=1.0, k=0.82)
        o[n] = {"weakened heat, no loss: a, rms (%)": [a["a"][0], a["rms (%)"][n]], "full heat, loss: k, rms (%)": [b["k"][0], b["rms (%)"][n]], "full heat, k = 0.82: rms (%)": c["rms (%)"][n], "lower limit of the free path: rms (%)": limit(C, n, *w)}
    m = json.load(open(OUT))["amount"]
    s = [n for n in ("P1", "P2", "P3", "P4", "D", "E", "X1")]
    v = np.array([m[n]["a (k = 0, 0.77, 0.82)"] for n in s])
    q = np.array([[d["weakened heat, no loss: a, rms (%)"][1], d["full heat, loss: k, rms (%)"][1]] for d in o.values()])
    o["rms over the ten gases (%), weakened heat and loss"] = [r3(x) for x in np.sqrt((q ** 2).mean(0))]
    u = np.array([o[n]["lower limit of the free path: rms (%)"] for n in WINDOW])
    o["rms with a lower limit of the free path (%), ten gases and the six with g > 1"] = [r3(np.sqrt(np.mean(u ** 2))), r3(np.sqrt(np.mean([o[n]["lower limit of the free path: rms (%)"] ** 2 for n in SIX])))]
    o["temperature coefficient at 100 K"] = coefficient()
    o["loss fits better in"] = [n for n, x in zip(WINDOW, q) if x[1] < x[0]]
    o["heat needed by seven gases without a loss, with k = 0.77, with k = 0.82"] = {**{n: list(x) for n, x in zip(s, v)}, "mean": [r3(x) for x in v.mean(0)], "scatter": [r3(x) for x in v.std(0, ddof=1)]}
    return o


def errors(sets=200, seed=1):
    import run_full_interaction as rf
    C, rng, rows = curves(), np.random.default_rng(seed), []
    one = {n: fit(C, (n,), *w, a=1.0, k=0.82)["g at 100 K without heat"][n] for n, w in WINDOW.items()}
    for _ in range(sets):
        q = []
        for n, (lo, hi) in WINDOW.items():
            x, p = C[n]
            m = (x[:, 0] >= lo) & (x[:, 0] <= hi)
            T, pp = x[m, 0], p if np.ndim(p) == 0 else p[m]
            heat = np.exp(0.1 * rng.normal()) * rate(T, int(rng.integers(3))) / (QE * pp * np.exp(0.15 * rng.normal()))
            u = np.log(T / T.min()) / np.log(T.max() / T.min())
            Rs = (H / np.maximum(one[n] + 0.82 / np.pi * np.log(T / 100), 0.02) + heat) * np.exp(0.1 * rng.normal() + 0.01 * rng.normal(size=len(T)) + 0.01 * rng.normal() * (2 * u - 1))
            f = fit({n: (np.c_[T, Rs], pp)}, (n,), 0, 400)
            q.append([f["a"][0], f["k"][0]])
        rows.append(q)
    q, names = np.array(rows), list(WINDOW)
    d = json.load(open(OUT))["cold"]["ten gases one by one, a and k free"]
    a, k = (np.array([d[n][v][0] for n in names]) for v in "ak")
    e = [i for i, n in enumerate(names) if n != "Wa"]
    band = lambda v: [r3(x) for x in np.percentile(v, [50, 10, 90])]  # noqa: E731
    s9, s10, sk = q[:, e, 0].std(1, ddof=1), q[:, :, 0].std(1, ddof=1), q[:, :, 1].std(1, ddof=1)
    o = {"scatter of a, nine gases (without Wa): data": r3(a[e].std(ddof=1)), "mean of a, nine gases": r3(a[e].mean()), "from errors, median and 10 to 90 %": band(s9),
         "scatter of a, ten gases: data": r3(a.std(ddof=1)), "ten gases, from errors": band(s10), "scatter of k, ten gases: data": r3(k.std(ddof=1)), "k, from errors": band(sk),
         "sets with a scatter as large as the data: a of nine, a of ten, k of ten": [r3((s9 >= a[e].std(ddof=1)).mean()), r3((s10 >= a.std(ddof=1)).mean()), r3((sk >= k.std(ddof=1)).mean())],
         "a, 1 to 99 % of single gases": [r3(x) for x in np.percentile(q[:, :, 0], [1, 99])]}
    t, was = json.load(open(OUT))["theory"]["alpha = 0.26"], rf.HEAT
    rf.HEAT = lambda n, T: 0.0
    v = {}
    try:
        for n in SIX:
            x, p = C[n]
            x = x[(x[:, 0] >= 16) & (x[:, 0] <= 60)]
            T = np.geomspace(x[0, 0], x[-1, 0], 15)
            v[n] = [r3(np.pi * np.polyfit(np.log(T), H / rf.model_R(n, T, t["g_D"][n], t["F"], t["alpha"], mode="full"), 1)[0]),
                    r3(np.pi * np.polyfit(np.log(x[:, 0]), H / (x[:, 1] - resistance(p, x[:, 0])), 1)[0])]
    finally:
        rf.HEAT = was
    m = np.array(list(v.values()))
    o["k from 16 to 60 K with the full heat part, theory and data"] = {**v, "mean": [r3(x) for x in m.mean(0)], "scatter": [r3(x) for x in m.std(0, ddof=1)], "correlation": r3(np.corrcoef(m.T)[0, 1])}
    return o


def predict(ref, pr, curves_, dens, k=0.82):
    """turning points of the curves {name: [[T, R], ...]} (ohm) from the heat part of ref (density pr), scaled with 1/density, and one loss k; nothing fitted"""
    from scipy.interpolate import PchipInterpolator
    c, rows = np.array(ref, float), {}
    T, g = c[:, 0], H / c[:, 1]
    f = PchipInterpolator(np.log(T), np.maximum.accumulate(np.maximum(H / g - H / (g[0] + k / np.pi * np.log(T / T[0])), 0)))
    t = np.geomspace(T[0], T[-1], 900)
    h = f(np.log(t))
    for n, v in curves_.items():
        v = np.array(v, float)
        y = H / v[:, 1]
        near = v[y > y.max() / 1.015, 0]

        def Rs(g1):
            return H / np.maximum(g1 + k / np.pi * np.log(t / 100), 1e-3) + pr / dens[n] * h
        lo, hi = 0.01, 200.0
        for _ in range(60):
            mid = np.sqrt(lo * hi)
            lo, hi = (mid, hi) if H / Rs(mid).min() < y.max() else (lo, mid)
        c_ = float(t[Rs(lo).argmin()])
        o = {"largest g": r3(y.max()), "measured (K)": None, "calculated (K)": r3(c_)}
        if near.min() <= 1.01 * v[0, 0]:
            o["measured (K)"] = "below %.3g" % near.max() if near.max() > 1.3 * v[0, 0] else "below %.3g" % v[0, 0]
        elif near.max() >= 0.99 * v[-1, 0]:
            o["measured (K)"] = "above %.3g" % near.min()
        else:
            o["measured (K)"], o["ratio"] = r3(np.sqrt(near.min() * near.max())), r3(c_ / np.sqrt(near.min() * near.max()))
        rows[n] = o
    return rows


def own_heat(curves_, dens, at):
    """e p (R(T) - lowest R) in 1e-3 V s/cm^2 at the temperatures at, for each curve, with its scattering when cold, and the scatter (%) at each temperature"""
    o = {n: {"cold": r3(1e3 * QE * dens[n] * np.array(v)[:, 1].min()), "added": [r3(1e3 * QE * dens[n] * (np.interp(T, np.array(v)[:, 0], np.array(v)[:, 1]) - np.array(v)[:, 1].min())) for T in at]} for n, v in curves_.items()}
    m = np.array([v["added"] for v in o.values()])
    return {"T (K)": list(at), **o, "scatter (%)": [r3(x) for x in 100 * m.std(0, ddof=1) / m.mean(0)]}


def mose2(k=0.82):
    d, o = js("mose2_kim2026.json"), {}
    kohm = lambda c: {n: [[T, 1e3 * v] for T, v in q] for n, q in c.items()}  # noqa: E731
    short = lambda r: (lambda q: [len(q), r3(min(q)), r3(max(q)), r3(np.exp(np.mean(np.log(q))))] if q else None)([v["ratio"] for v in r.values() if "ratio" in v])  # noqa: E731
    for kind in ("holes", "electrons"):
        c, b = kohm(d[kind]), kohm(d["best curves"][kind])
        p, nb = {n: float(n) * 1e12 for n in c}, list(b)[0]
        o[kind] = predict(b[nb], float(nb) * 1e12, c, p, k)
        o[kind + ": curves that turn, smallest, largest, mean ratio"] = short(o[kind])
        if kind == "holes":
            v = [r for r in o[kind].values() if "ratio" in r]
            g = np.log([r["largest g"] for r in v])
            o["holes, turning point goes as g to the power, measured and calculated"] = [r3(np.polyfit(g, np.log([r[x] for r in v]), 1)[0]) for x in ("measured (K)", "calculated (K)")]
            q = {"k = 0.6": short(predict(b[nb], float(nb) * 1e12, c, p, 0.6)), "k = 1.2": short(predict(b[nb], float(nb) * 1e12, c, p, 1.2)), "density left out": short(predict(b[nb], 1.0, c, {n: 1.0 for n in c}, k))}
            up = sorted((n for n in c if np.array(c[n])[:, 1].argmin() == 0), key=float)
            for n in up:
                q["heat part from the curve at %s" % n] = short(predict(c[n], p[n], c, p, k))
            o["holes, other choices (number, smallest, largest, mean ratio)"] = q
            o["heat part of the curves above the crossover"] = own_heat({**{n: c[n] for n in up}, nb: b[nb]}, {**p, nb: float(nb) * 1e12}, (8, 12, 19))
    return o


def mos2(k=0.82):
    d, o = js("mos2_baugher2013.json"), {}
    for s, c, ok in (("B2, two layers", d["two layers"], ("0", "25", "50", "75")), ("M1, one layer", {n: v for n, v in d["one layer, M1"].items() if n != "source"}, ("-25", "0", "25", "50"))):
        q = d["density"][s[:2]]
        m, b = np.polyfit([0, 25, 50], [q[v][0] for v in ("0", "25", "50")], 1)
        p = {n: (b + m * float(n)) * 1e13 for n in c}
        o[s] = {"density (1e13 cm^-2)": {n: r3(v / 1e13) for n, v in p.items()}, "capacitance from the slope (nF/cm^2)": r3(m * 1e13 * QE * 1e9),
                "heat part": own_heat({n: c[n] for n in ok}, p, (100, 200, 299)), "turning": predict(c[ok[-1]], p[ok[-1]], {n: v for n, v in c.items() if n != ok[-1]}, p, k)}
    return o


def dense():
    import phonons
    import run_heat_law as hl
    G, ch, o = hl.gases(), js("gan_heat_curves.json")["Chaudhuri 2021"], {}
    D = {k: np.array(G[k][0], float) for k in ("Ch", "G1", "G2", "G3")}
    D.update({"C21 " + k: np.array(ch[k]["T, R"], float) for k in "ABC"})
    R0 = {k: v[v[:, 0] <= 21, 1].min() for k, v in D.items()}
    o["cold resistance (ohm)"] = {k: r3(v) for k, v in R0.items()}

    def line(T, names):
        x = np.array([R0[k] for k in names if D[k][-1, 0] >= T - 1])
        y = np.array([np.interp(T, *D[k].T) - R0[k] for k in names if D[k][-1, 0] >= T - 1])
        s, c = np.polyfit(x, y, 1, cov=len(x) > 3)
        return x, y, s, np.sqrt(np.diag(c))
    for T in (60, 100, 150, 200, 260, 300):
        x, y, s, e = line(T, list(D))
        o["%d K" % T] = {"gases": len(x), "added in all gases (ohm)": [r3(s[1]), r3(e[1])], "added per ohm of cold resistance": [r3(s[0]), r3(e[0])], "misfit (ohm)": r3(np.std(y - np.polyval(s, x), ddof=2)), "scatter if the same in all (ohm)": r3(np.std(y, ddof=1)),
                         "published vibrations (ohm)": r3(phonons.resistance(5e13, T)), "clean heat part of low density (ohm)": r3(resistance(5e13, min(T, 290))), "points": [[r3(a), r3(b)] for a, b in zip(x, y)]}
    o["one gas left out, added per ohm at 100, 200, 300 K"] = {n: [r3(line(T, [k for k in D if k != n])[2][0]) for T in (100, 200, 300)] for n in D}
    return o


HALL = {"X2": 5.2e13, "X3": 4.3e13}                                        # Hall densities at 90 K; PD holds the calculated ones


def second():
    import warnings
    from scipy.interpolate import PchipInterpolator
    warnings.filterwarnings("ignore")
    C, d = curves(), dense()
    t = (60, 100, 150, 200, 260, 300)

    def rule(skip=None):
        """A (ohm at 5e13) and B of the GaN/AlN gases against T"""
        A, B = [0.0], [0.0]
        names = [n for n in d["cold resistance (ohm)"] if n != skip]
        order = list(d["cold resistance (ohm)"])
        for T in t:
            here = [n for n in order if not ((T >= 260 and n == "G2") or (T >= 300 and n == "G3"))]
            q = np.array([v for n, v in zip(here, d["%d K" % T]["points"]) if n in names])
            b, a_ = np.polyfit(q[:, 0], q[:, 1], 1)
            A.append(a_)
            B.append(b)
        return PchipInterpolator((10,) + t, A), PchipInterpolator((10,) + t, B)
    A0, B0 = rule()
    o = {}

    # (1) shared numbers
    def shared(names, lo, hi, free, fixed):
        D = {n: C[n][0][(C[n][0][:, 0] >= lo) & (C[n][0][:, 0] <= hi)] for n in names}

        def res(q):
            v = dict(fixed, **dict(zip(free, q)))
            r = []
            for i, n in enumerate(names):
                T, R_ = D[n].T
                g = np.maximum(q[len(free) + i] + v["k"] / np.pi * np.log(T / 100), 0.02)
                r.append(np.log((H / g * (1 + v["b"] * B0(T)) + v["a"] * rate(T) / (QE * C[n][1])) / R_) / np.sqrt(len(T)))
            return np.concatenate(r)
        s_ = least_squares(res, [{"k": 0.8, "a": 1.0, "b": 0.1}[f] for f in free] + [1.1 * H / np.median(D[n][:, 1]) for n in names])
        c = np.linalg.pinv(s_.jac.T @ s_.jac) * 2 * s_.cost / (len(s_.fun) - len(s_.x))
        return {**{f: [r3(s_.x[i]), r3(np.sqrt(c[i, i]))] for i, f in enumerate(free)}, "rms (%)": r3(100 * np.sqrt(2 * s_.cost / len(names)))}
    for lab, names, hi in (("six gases, 16 to 130 K", SIX, 130), ("six gases and X1, all readings", SIX + ("X1",), 216)):
        o[lab] = {"k, a, b free": shared(names, 16, hi, ("k", "a", "b"), {}), "k, b free": shared(names, 16, hi, ("k", "b"), {"a": 1.0}), "k free": shared(names, 16, hi, ("k",), {"a": 1.0, "b": 0.0})}
    o["D alone, k = 0.82, b free"] = shared(("D",), 16, 150, ("b",), {"k": 0.82, "a": 1.0})

    # (2) one number per gas
    def one(D, p, way, k=0.0, ab=(A0, B0)):
        T, R_ = D.T

        def f(x):
            g = np.maximum(x + k / np.pi * np.log(T / 100), 0.02)
            return H / g + rate(np.minimum(T, 290)) / (QE * p) if way == "clean" else H / g * (1 + ab[1](T)) + ab[0](T) * 5e13 / p
        s_ = min((least_squares(lambda q: np.log(f(q[0]) / R_), [x0]) for x0 in (0.5, 1.5, 4.0)), key=lambda q: q.cost)
        return r3(100 * np.sqrt(np.mean(s_.fun ** 2))), float(s_.x[0])
    L = {n: (C[n][0], HALL.get(n, float(np.mean(C[n][1])))) for n in ("P1", "P2", "P3", "P4", "D", "X1", "Wa", "ShA", "ShB", "X2", "X3", "X4", "X5")}
    L.update({"Yu " + n: (np.c_[TY, np.array(_y[n]["R_ohm"], float)], _y[n]["p"][0] * 1e13) for n in NAMES})
    L.update({"X2, density calculated": (C["X2"][0], PD["X2"]), "X3, density calculated": (C["X3"][0], PD["X3"])})
    q = {}
    for n, (D, p) in L.items():
        D = D[(D[:, 0] >= 75) & (D[:, 0] <= 220)]
        q[n] = {"p (cm^-2)": p, "T (K)": [r3(D[0, 0]), r3(D[-1, 0])], "clean heat part, loss 0.82": one(D, p, "clean", 0.82)[0], "clean heat part, no loss": one(D, p, "clean")[0], "rule of the GaN/AlN gases": one(D, p, "AlN")[0], "the same with a loss 0.82": one(D, p, "AlN", 0.82)[0]}
    o["misfit (%), one number per gas, from 75 K up"] = q
    # (2b) two numbers per gas, the second one its own loss k (a negative k is a gain in the cold, the opposite of a loss)
    q = {}
    for n in ("X1", "X2", "X3", "X4", "X5", "P1", "P2", "P3", "P4", "D", "Wa"):
        D, p = L[n][0], L[n][1]
        T, R_ = D[(D[:, 0] >= (16 if n[0] in "PD" else 75)) & (D[:, 0] <= 220)].T
        q[n] = {}
        for way in ("clean", "AlN"):
            def f(x):
                g = np.maximum(x[0] + x[1] / np.pi * np.log(T / 100), 0.02)
                return np.log((H / g + rate(np.minimum(T, 290)) / (QE * p) if way == "clean" else H / g * (1 + B0(T)) + A0(T) * 5e13 / p) / R_)
            s_ = min((least_squares(f, [x0, k0]) for x0 in (0.7, 1.5, 3.0) for k0 in (0, 1, 2.5)), key=lambda v: v.cost)
            q[n][way] = {"k": r3(s_.x[1]), "misfit (%)": r3(100 * np.sqrt(np.mean(s_.fun ** 2)))}
    o["two numbers per gas, its own loss k"] = q
    # (3)
    o["rule from six of the seven, misfit (%) of X2 to X5 and X1"] = {s_: [one(L[n][0][(L[n][0][:, 0] >= 75) & (L[n][0][:, 0] <= 220)], L[n][1], "AlN", 0.0, rule(s_))[0] for n in ("X2", "X3", "X4", "X5", "X1")] for s_ in d["cold resistance (ohm)"]}
    # (4) scattering needed at 90 K with the Hall density: quantum effects as for the other gases of the series (0.51 to 0.95)
    m = json.load(open(os.path.join(R, "measured_al.json")))
    w = {}
    for n in ("X2", "X3", "X4", "X5"):
        D, p = L[n]
        g0 = one(D[D[:, 0] <= 220], p, "AlN")[1]
        w[n] = {"share of heat at 90 K": r3(1 - H / g0 / D[0, 1]), "needed (1e12 cm^-2)": [r3(np.pi * p * 1e-12 / 2 / (g0 + c)) for c in (0.95, 0.51)]}
    o["with the Hall density and this rule"] = w
    o["Al in X2 and X3"] = {k: v for k, v in m.get("sisters", {}).items()}
    return o


def turning_point(g, p, a=1.0, k=0.82):
    """temperature of the lowest resistance (K) and the range within 1.5 % of it, for a gas whose largest g is g"""
    from scipy.optimize import brentq
    T = np.arange(3, 281, 1.0)
    f = np.where(T < 30, rate(30.0) * (T / 30) ** 1.7, rate(T))

    def Rs(g1):
        v = g1 + k / np.pi * np.log(T / 100)
        return np.where(v > 0.03, H / np.maximum(v, 0.03), 1e9) + a * f / (QE * p)
    r = Rs(brentq(lambda x: H / Rs(x).min() - g, 0.05, 40))
    w = T[r < 1.015 * r.min()]
    return float(T[r.argmin()]), float(w.min()), float(w.max())


def turning():
    d, o = json.load(open(os.path.join(R, "spacer_series.json")))["data"]["lowest resistance"], {}
    for n in ("C", "B", "Wa", "X1", "D", "P2", "P4", "E", "P1", "P3"):
        v = d[n]
        o[n] = {"largest g": r3(v["g"]), "p (cm^-2)": PD[n], "calculated, a = 1, k = 0.82": [r3(x) for x in turning_point(v["g"], PD[n])], "calculated, a = 0.96, k = 0.77": [r3(x) for x in turning_point(v["g"], PD[n], 0.96, 0.77)],
                "measured": "below %g" % v["coldest point"] if v["still falling"] else [r3(x) for x in v["within 1.5 %"]]}
    q = {n: np.log(v["calculated, a = 1, k = 0.82"][0] / np.mean(v["measured"])) for n, v in o.items() if not isinstance(v["measured"], str)}
    o["calculated over measured"] = {n: r3(np.exp(v)) for n, v in q.items()}
    w = {n: v["largest g"] * np.mean(v["measured"]) for n, v in o.items() if n in q}
    o["measured turning point times g (K)"] = {**{n: r3(v) for n, v in w.items()}, "geometric mean": r3(np.exp(np.mean(np.log(list(w.values()))))), "scatter factor": r3(np.exp(np.std(np.log(list(w.values())), ddof=1)))}
    o["mean and scatter factor"] = [r3(np.exp(np.mean(list(q.values())))), r3(np.exp(np.std(list(q.values()), ddof=1)))]
    o["Yu, clean"] = {n: [r3(H / _y[n]["R_ohm"][0]), r3(turning_point(H / _y[n]["R_ohm"][0], _y[n]["p"][0] * 1e13)[0])] for n in NAMES}
    o["other densities"] = {"Wa, 6e12": r3(turning_point(d["Wa"]["g"], 6e12)[0]), "Wa, 1.2e13": r3(turning_point(d["Wa"]["g"], 1.2e13)[0]), "B, 6e12": r3(turning_point(d["B"]["g"], 6e12)[0])}
    return o


def turntest():
    from itertools import permutations
    d, C = json.load(open(os.path.join(R, "spacer_series.json")))["data"]["lowest resistance"], curves()
    N, S = ("C", "B", "Wa", "X1", "D", "P2", "P4", "E"), ("P1", "P2", "P3", "P4", "D", "E")
    y = np.log([np.mean(d[n]["within 1.5 %"]) for n in N])
    g, p = np.log([d[n]["g"] for n in N]), np.log([PD[n] for n in N])
    F = lambda r: r3(np.exp(np.sqrt(np.mean(np.square(r)))))  # noqa: E731
    calc = lambda k, dens=None: np.array([np.log(turning_point(d[n]["g"], dens or PD[n], 1.0, k)[0]) for n in N])  # noqa: E731
    K = lambda ns, lo=16, hi=130: fit(C, ns, lo, hi, a=1.0)["k"]  # noqa: E731

    def show(c):
        return {"over measured": dict(zip(N, [r3(v) for v in np.exp(c - y)])), "typical factor": F(c - y), "within 25 %": int(np.sum(np.abs(np.exp(c - y) - 1) <= 0.25))}

    def chance(c):
        return r3(np.mean([np.sum((c - y[list(q)]) ** 2) <= np.sum((c - y) ** 2) + 1e-9 for q in permutations(range(8))]))

    def others(X):
        e = []
        for i in range(8):
            m = np.arange(8) != i
            e.append(y[i] - X[i] @ np.linalg.lstsq(X[m], y[m], rcond=None)[0])
        return F(e)
    k2, o = K(("P1", "P3"))[0], {}
    o["k from P1 and P3 alone"] = {"k": K(("P1", "P3")), "k from 16 to 100, 20 to 130 K": [K(("P1", "P3"), 16, 100)[0], K(("P1", "P3"), 20, 130)[0]], **show(calc(k2)), "chance": chance(calc(k2))}
    for n in ("P1", "P3"):
        k1 = K((n,))[0]
        o["k from %s alone" % n] = {"k": k1, **show(calc(k1))}
    o["k from the six gases, 0.82"] = {**show(calc(0.82)), "chance": chance(calc(0.82))}
    c = []
    for i, n in enumerate(N):
        c.append(calc(K(tuple(m for m in S if m != n))[0])[i])
    o["k without the gas itself"] = show(np.array(c))
    e = np.ones(8)
    o["simpler rules, each gas from the other seven, typical factor"] = {"one temperature for all": others(np.c_[e]), "A / g": F([(y + g)[i] - np.delete(y + g, i).mean() for i in range(8)]), "A g^-n": others(np.c_[e, g]), "density alone": others(np.c_[e, p])}
    o["one density for all, k = 0.82"] = show(calc(0.82, float(np.exp(p.mean()))))
    j = [i for i, n in enumerate(N) if n not in ("B", "Wa")]
    q = float(np.exp(p[j].mean()))
    o["without B and Wa, k = 0.82, typical factor"] = {"own density": F((calc(0.82) - y)[j]), "one density for all": F((calc(0.82, q) - y)[j])}
    return o


def bulk(m=1.9, eps=10.4):
    import phonons
    hb, kB, M, e0 = 1.0545718e-34, 1.380649e-23, m * 9.1093837e-31, 8.8541878e-12
    o = {}
    I = lambda p: 3 / 16 * (33 * M * QE ** 2 * p * 1e4 / (8 * hb ** 2 * eps * e0)) ** (1 / 3)  # noqa: E731, E741
    conv = lambda T, p: 2 * np.sqrt(2 * np.pi) / 3 * hb * I(p) / np.sqrt(M * kB * T) * phonons.bg(p, T)  # noqa: E731
    dn = {T: dense()["%d K" % T]["added in all gases (ohm)"][0] * QE * 5e13 for T in (100, 200, 300)}
    for lab, d in (("measured bulk mobility (Horita et al.)", {200: 86.0, 300: 31.0}), ("the same with a Hall factor of 1.2", {200: 86 / 1.2, 300: 31 / 1.2}), ("first principles (Ponce et al.)", {100: 168.0, 200: 85.0, 300: 44.0})):
        o[lab] = {"%d K" % T: {"bulk (1e-3 V s/cm^2)": r3(1e3 / v), "in a layer of 7.5e12 cm^-2": r3(1e3 / v * conv(T, 7.5e12)), "clean heat part over it": r3(rate(min(T, 290.0)) * v / conv(T, 7.5e12)),
                                "in a layer of 5e13 cm^-2": r3(1e3 / v * conv(T, 5e13)), "common part of the dense gases over it": r3(dn[T] * v / conv(T, 5e13))} for T, v in d.items()}
    b = 2 * phonons.M0
    d = np.array(js("gan_bulk_mobility.json")["samples"]["Mg 6.5e16 cm^-3"])
    t = np.arange(130, 291, 20.0)
    x = rate(t) * np.interp(t, *d.T)
    sl = lambda y, u: r3(np.polyfit(np.log(u), np.log(y), 1)[0])  # noqa: E731
    o["measured bulk mobility, full curve"] = {"T (K)": list(t), "clean heat part over 1/mobility of bulk GaN": [r3(v) for v in x], "power of T, 130 to 230 K, heat part and bulk": [sl(rate(t[:6]), t[:6]), sl(1 / np.interp(t[:6], *d.T), t[:6])],
                                               "over the bulk value carried over to a layer": [r3(v / conv(u, 7.5e12)) for v, u in zip(x, t)]}
    o["constants of phonons.py, bulk mobility at 100, 200, 300 K (cm^2/Vs)"] = [r3(1e4 * 2 * np.sqrt(2 * np.pi) * QE * hb ** 4 * phonons.RHO * phonons.V ** 2 / (3 * b ** 2.5 * (kB * T) ** 1.5 * (phonons.D * QE) ** 2)) for T in (100, 200, 300)]
    o["thickness 1/I (nm) at 7.5e12 and 5e13"] = [r3(1e9 / I(7.5e12)), r3(1e9 / I(5e13))]
    return o


def hiding(p=5e13, m=1.9, eps=10.4):
    e, hb, kB, e0, M, n = 1.602177e-19, 1.0545718e-34, 1.380649e-23, 8.8541878e-12, m * 9.1093837e-31, p * 1e4
    D, o = M / (np.pi * hb ** 2), {}
    b, Ts = (33 * M * e ** 2 * n / (8 * hb ** 2 * eps * e0)) ** (1 / 3), (5.0, 100.0, 200.0, 300.0)
    F = lambda q: (8 * b ** 3 + 9 * b * b * q + 3 * b * q * q) / (8 * (b + q) ** 3)  # noqa: E731
    V = {"charges at the interface": lambda q: (b / (b + q)) ** 3 / q, "charges 1 nm away": lambda q: (b / (b + q)) ** 3 / q * np.exp(-q * 1e-9), "short-range defects, hidden": lambda q: 1 + 0 * q}
    q = np.linspace(1e-3, 1, 1500) * 2 * np.sqrt(2 * M * (n / D + 25 * kB * 300)) / hb
    r = {k: [] for k in V}
    for T in Ts:
        kT = kB * T
        x = n / (D * kT)
        mu = kT * (x + np.log1p(-np.exp(-x)))
        mp = np.linspace(max(mu - 25 * kT, 1e-6 * kT), mu + 25 * kT, 1200)
        w = 1 / (4 * kT * np.cosh((mu - mp) / 2 / kT) ** 2)
        P = np.array([D * np.trapezoid(np.where(v <= 2 * np.sqrt(2 * M * mp) / hb, 1, 1 - np.sqrt(np.clip(1 - 8 * M * mp / hb ** 2 / v ** 2, 0, 1))) * w, mp) for v in q])
        E, th = np.linspace(1e-3, 1, 300) * (max(mu, 0) + 16 * kT), np.linspace(0.002, np.pi - 1e-4, 300)
        f = 1 / (kT * 4 * np.cosh(np.clip((E - mu) / 2 / kT, -300, 300)) ** 2)
        for k, bare in V.items():
            S = bare(q) / (1 + e ** 2 / (2 * eps * e0 * q) * F(q) * P)
            rate_ = np.array([np.trapezoid(np.interp(2 * v * np.sin(th / 2), q, S) ** 2 * (1 - np.cos(th)), th) for v in np.sqrt(2 * M * E) / hb])
            r[k].append(np.trapezoid(E * f, E) / np.trapezoid(E / rate_ * f, E))
    for k, v in r.items():
        o[k + ", scattering at 100, 200, 300 K over cold"] = [r3(u / v[0]) for u in v[1:]]
    return o


def edge():
    import run_heat_law as hl
    import run_mobility_edge as me
    T, o = np.arange(20, 281, 2.0), {}
    for n, (a, ef, p) in hl.edge_gases().items():
        o[n] = {"measured, lowest resistance at (K)": r3(a[a[:, 1].argmin(), 0])}
        for q in (0.25, 0.75, 1.0, 1.25):
            mod = lambda x, t: np.array([H / np.exp(x[0]) / me.frac(v, ef, x[1] * ef / np.exp(x[0])) for v in t]) + resistance(p, t, q)  # noqa: E731, B023
            f = min((least_squares(lambda x: np.log(mod(x, a[:, 0]) / a[:, 1]), [np.log(g), k], diff_step=1e-3) for g in (0.6, 1.0, 1.6) for k in (0.8, 1.5, 2.2)), key=lambda r: r.cost)  # noqa: B023
            m = mod(f.x, T)
            o[n]["heat x %g" % q] = {"g_D": r3(np.exp(f.x[0])), "(kl)_c": r3(f.x[1]), "rms (%)": r3(100 * np.sqrt(np.mean(f.fun ** 2))), "lowest resistance at (K)": r3(T[m.argmin()])}
        print(n, o[n], flush=True)
    return o


def patches():
    import run_hall_patches as hp
    import run_microscopic as rm
    o, raw = {}, {n: dict(map(tuple, v)) for n, v in js("zhang2026_fig3b_RT_digitized.json").items() if n in ("B", "C")}
    for n, a in (("B", 0.25), ("B", 1.0), ("C", 0.25), ("C", 1.0)):
        EF = hp.EX[hp.KEY[n]]["subbands"]["EF_heavy_at_measured_p_meV"]

        def run(x, Ts, L=128):
            Rn, P = hp.patchy_edge_gas(*np.exp(x), EF, Ts, L=L, seeds=range(1, 4))  # noqa: B023
            return Rn + resistance(rm.PDEN[n], np.array(Ts), a), P  # noqa: B023
        Ts = [T for T in hp.PH[n] if 30 <= T <= 100]
        Rm, pm = np.array([raw[n][T] for T in Ts]), np.array([hp.PH[n][T] / hp.PH[n][100] for T in Ts])

        def res(x):
            Rc, P = run(x, Ts)  # noqa: B023
            return np.concatenate([np.log(Rc / Rm), np.log(P / P[-1] / pm)[:-1]])  # noqa: B023
        f = least_squares(res, np.log([0.95 if n == "B" else 0.7, 2.0, 0.8]), diff_step=1e-2, max_nfev=12)
        Rc, P = run(f.x, [20.0, 100.0])
        k = "%s, heat x %g" % (n, a)
        o[k] = {"g_D, (kl)_c, s": [r3(v) for v in np.exp(f.x)], "rms (%)": r3(100 * np.sqrt(np.mean(f.fun ** 2))), "Hall density at 20 K over 100 K, not fitted": r3(P[0] / P[1]), "measured": r3(hp.PH[n][20] / hp.PH[n][100]), "R at 20 K over measured": r3(Rc[0] / raw[n][20])}
        print(k, o[k], flush=True)
    return o


def theory():
    import run_full_interaction as rf
    import run_microscopic as rm
    import run_scaling_theory as st
    cur, C, o = {k: v.copy() for k, v in st.curves().items()}, curves(), {}
    p3 = C["P3"][0]
    cur["P3"] = p3[(p3[:, 0] <= 56) & (p3[:, 0] >= 12)]            # below 16 K the resistance of P3 falls by 12 %, which no version follows; the fit with these two readings is given as well
    EF, q = dict(rf.EF), {"a": 1.0}
    rf.HEAT = lambda n, T: resistance(PD[n], T, q["a"])

    def one(names=rm.MET, **kw):
        f, p = rf.fit(cur, names, **kw)
        k2 = {k: v for k, v in kw.items() if k not in ("alpha", "F")}
        ch = {}
        for n in names:
            a = cur[n][cur[n][:, 0] <= 60]
            m = rf.model_R(n, a[:, 0], p[3][n], p[0], p[1], **k2)
            ch[n] = [r3(100 * (m[-1] / m[0] - 1)), r3(100 * (a[-1, 1] / a[0, 1] - 1))]
        return {"F": f["F"], "alpha": f["alpha_meV_nm"], "rms": f["rms_lnR"], "g_D": f["g_D"], "change of g on cooling (%), calculated and measured": ch}
    try:
        o["alpha = 0.26"], o["alpha free"], o["other reading of the formula"] = one(alpha=0.26, mode="full"), one(mode="full"), one(alpha=0.26, mode="full", tvar="t_f")
        warm, cur["P3"] = cur["P3"], p3[p3[:, 0] <= 56]
        o["with P3 at 4.4 and 8 K, alpha = 0.26"], o["with P3 at 4.4 and 8 K, alpha free"] = one(alpha=0.26, mode="full"), one(mode="full")
        cur["P3"] = warm
        o["interference alone"], o["interference alone, alpha free"] = one(alpha=0.26, mode="none", F=-0.1), one(mode="none", F=-0.1)
        fl = [np.log(cur[n][:, 1]) - np.log(cur[n][:, 1]).mean() for n in rm.MET]
        o["flat line per gas, rms"] = r3(np.sqrt(np.mean(np.concatenate(fl) ** 2)))
        for a in (0.75, 1.25):
            q["a"] = a
            o["heat x %g" % a] = one(alpha=0.26, mode="full")
        q["a"] = 1.0
        o["one gas left out, F"] = {n: one([m for m in rm.MET if m != n], alpha=0.26, mode="full")["F"] for n in rm.MET}
        for m in (2.6, 1.61):
            rf.EF.update({k: v * 1.9 / m for k, v in EF.items()})
            o["mass %g" % m] = one(alpha=0.26, mode="full")
    finally:
        rf.HEAT = None
        rf.EF.update(EF)
    return o


def share():
    import run_budget_xc as bx
    b, o = json.load(open(os.path.join(R, "budget_xc.json"))), {}
    th = json.load(open(os.path.join(R, "flat_line_test.json")))["theory"]["theory, t integral"]["g_D"]
    for n in ("B", "C", "D", "E", "P1", "P2", "P3", "P4"):
        k, T = {"D": "D, AlN below"}.get(n, n), bx.TREAD[n]
        gm = b[k]["g_measured"]
        v = [resistance(PD[n], T, a) / H * gm for a in ((0.25, 0.75, 1.25) if n in "BC" else (0.75, 1.0, 1.25))]
        o[n] = {"T (K)": T, "share of heat": r3(v[1]), "smallest and largest": [r3(v[0]), r3(v[2])]}
        if n in "BC":
            d, a = [gm / (1 - v[0]) + 0.51, gm / (1 - v[2]) + 0.95], b[n]["g_all"]
            m = gm / (1 - v[1])
            o[n].update({"g without heat": r3(m), "Drude g": [r3(q) for q in d], "calculated over Drude g": [r3(a[0] / d[1]), r3(a[1] / d[0])], "missing small centres (1e12 cm^-2)": [r3(max(np.pi * PD[n] * 1e-12 / 2 * (1 / d[1] - 1 / a[0]), 0)), r3(max(np.pi * PD[n] * 1e-12 / 2 * (1 / d[0] - 1 / a[1]), 0))]})
        else:
            o[n]["Drude g"] = th[n]
    return o


if __name__ == "__main__":
    o = json.load(open(OUT)) if os.path.exists(OUT) else {}
    for k in sys.argv[1:] or ("yu", "amount", "cold", "mooij", "errors", "dense", "second", "turning", "turntest", "mose2", "mos2", "bulk", "hiding", "edge", "patches", "theory", "share"):
        o[k] = globals()[k]()
        json.dump(o, open(OUT, "w"), indent=1)
        print(k, json.dumps(o[k])[:6000], flush=True)
