"""What slows the holes, counted again with two corrections.

(1) Holes that repel each other keep apart (exchange and correlation), and such a gas hides fixed charges less well than its average repulsion alone
would. In Si/SiGe the mobility asks for such a correction, even about twice the usual Hubbard estimate (Dolgopolov et al., Superlattices Microstruct. 33, 271 (2003)).
(2) All holes move at the rate of the heavy ones. run_budget.py let the light holes (9 to 12 % in D, E, P3) carry their own current. For roughness and alloy
disorder they would then be 20 to 140 times more mobile and carry most of it, which the Hall data exclude (Letter; two bands would give a much lower Hall density).
Scatterers, each as g for all holes in one heavy band:
  charged centres: exact states of sheets above random ions (run_quantum_uneven.py scatter; 100 K for B and C, near where they are read, 20 K otherwise;
    range over three dampings);
  neutral Mg: exact, two acceptor radii (neutral_2d.json, heavy band);
  alloy disorder: U = 0.6 to 0.8 eV, either not hidden by the holes (Bastard) or hidden like any other fixed potential (Gold, JETP Lett. 98, 416 (2013));
  roughness: Gaussian of rms height D and correlation length L, field e p / 2 eps, Born, hidden by the holes with or without (1).
Then: the height D that closes the gap to the Drude g (flat_line_test.json, phase breaking 1 to 8 times standard; for B and C measured g plus 0.5 to 0.95), without the resistance that heat adds (0.75 to 1.25 times the part measured in clean gases of the same density, run_clean_heat.py; 0.25 to 1.25 for B and C, whose curves ask for 0.1 to 1.1)
for L = 1 to 4 nm; the height at which an undoped GaN/AlN gas would have 190 cm^2/Vs (Chaudhuri et al. 2019) for the same L; the height for each of
the four pieces of one wafer (P1 to P4); and the change of the mobility with density in that wafer with the roughness included.
usage: python3 scripts/run_budget_xc.py -> results/budget_xc.json (about 10 min)"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "src"))
import run_clean_heat as heat  # noqa: E402
import run_ion_spread as sp  # noqa: E402
from holegas import build as B  # noqa: E402

R = os.path.join(HERE, "..", "results")
H2, E2, PI = 76.1996, 1439.96 / 10.4, np.pi                       # hbar^2/m0 (meV nm^2), e^2/4 pi eps (meV nm)
HB, M0 = 1.054571817e-34, 9.1093837e-31
TH = (np.arange(500) + 0.5) / 500 * PI
TREAD = {"B": 100.0, "C": 140.0, "D": 60.0, "E": 40.0, "P1": 16.0, "P2": 40.0, "P3": 24.0, "P4": 40.0}     # temperature of the lowest resistance (K)
LS = (1.0, 1.5, 2.0, 2.5, 3.0, 4.0)
WAYS = ("holes keep apart", "average repulsion only")
r3 = lambda v: float("%.3g" % v)  # noqa: E731


def load(n):
    return json.load(open(os.path.join(R, n)))


def hidden(zg, wg, p, q, xc):
    """fraction of a fixed potential left after the holes have moved, at wave number q"""
    kF = np.sqrt(2 * PI * p)
    F = np.array([wg @ np.exp(-k * np.abs(zg[:, None] - zg[None, :])) @ wg for k in q])
    kin = q * sp.AB / 2 / sp.stern(q, kF)
    return kin / (F + kin - (sp.thick_field(zg, wg, p)(q) if xc else 0))


def g_rough(prof, p, m, L, xc, D=1.0):
    q = 2 * np.sqrt(2 * PI * p) * np.sin(TH / 2)
    f = hidden(*prof, p, q, xc)
    rate = m / H2 * np.mean((1 - np.cos(TH)) * PI * D ** 2 * L ** 2 * np.exp(-q ** 2 * L ** 2 / 4) * (2 * PI * E2 * p) ** 2 * f ** 2)
    return 2 * PI * H2 / m * p / rate


def left_over(prof, p, xc=True):
    """rate of short-range disorder (alloy) that is left when the holes hide it"""
    q = 2 * np.sqrt(2 * PI * p) * np.sin(TH / 2)
    return float(np.mean((1 - np.cos(TH)) * hidden(*prof, p, q, xc) ** 2))


def g_alloy(p, m, x, i4, U):
    om = np.sqrt(3) * 0.3189e-9 ** 2 * ((1 - x) * 0.5185e-9 + x * 0.4982e-9) / 4
    rate = m * M0 * om * (U * 1.602176634e-19) ** 2 * x * (1 - x) * i4 / HB ** 3
    return 2 * PI * HB * p * 1e18 / (m * M0 * rate) if rate > 0 else np.inf


def par(*g):
    return 1 / sum(1 / v for v in g)


def heights(prof, p, m, lo, hi, Dr):
    """smallest and largest rms height that closes the gap: known centres strongest and Drude g highest, and the reverse"""
    out = {}
    for way in WAYS:
        out[way] = {}
        for L in LS:
            g1 = g_rough(prof, p, m, L, way == WAYS[0])
            out[way]["%g nm" % L] = [r3(np.sqrt(max(g1 * (1 / d - 1 / v), 0))) for d, v in ((max(Dr), lo), (min(Dr), hi))]
    return out


def main():
    neu, SH, qu, qh = load("neutral_2d.json"), load("sixband_shares.json"), load("quantum_uneven.json")["scatter"], load("quantum_uneven.json")["scatter 100 K"]
    qk = load("quantum_uneven.json")                                  # finite thickness of the gas put in in two ways (run_quantum_uneven.thick)
    tk = {w: {**qk["scatter, " + w], **{n: qk["scatter 100 K, " + w][n] for n in "BC"}} for w in ("thick", "thick pair")}
    th = load("flat_line_test.json")["theory"]
    use = ["theory, t integral", "theory, t = f", "theory, spin flips r=0.04 alpha=0.15", "theory, collisions x4", "theory, collisions x8"]
    drude = {n: [min(th[u]["g_D"][n] for u in use), max(th[u]["g_D"][n] for u in use)] for n in ("D", "E", "P1", "P2", "P3", "P4")}
    AK, UA = ("from E_A 0.41 nm", "hydrogenic 0.29 nm"), (0.8, 0.6)
    scal = load("scaling_p.json")["k"]
    out = {}
    CASES = (("B", "Zheng B", False, "Zheng B"), ("C", "Zheng C", False, "Zheng C"), ("D, AlN below", "Zheng D", True, "Zheng D AlN below"),
             ("D, AlN on top", "Zheng D", False, "Zheng D"), ("E", "Zheng E / Ng", False, "Zheng E / Ng"), ("P3", "Patelli 860C", False, "Patelli 860C"),
             ("P1", "Patelli pristine", False, "Patelli 860C"), ("P2", "Patelli 780C", False, "Patelli 860C"), ("P4", "Patelli 900C", False, "Patelli 860C"))
    for lab, name, below, key in CASES:
        p, nk, sh = sp.SAMP[name]["p2DHG"] * 1e-14, neu[key], SH["Patelli 860C" if lab[0] == "P" else name]
        m = sh["m_heavy"]
        zg, wg, _, _, _ = sp.charges(name, below, p)
        prof = (zg, wg)
        ch = (qh if lab in "BC" else qu)[lab]
        gn = [2 * PI * HB * p * 1e18 / (m * M0 * nk[k]["rates_per_band"][0]) for k in AK]
        ga = [g_alloy(p, m, nk["x_al"], nk["int_psi4_AlGaN_per_m"], u) for u in UA]
        if lab in ("P1", "P2", "P4"):                              # same wafer as P3: rates scaled with the calculated mobility exponents (run_scaling_p.py)
            r = p / (sp.SAMP["Patelli 860C"]["p2DHG"] * 1e-14)
            p3 = sp.SAMP["Patelli 860C"]["p2DHG"] * 1e-14
            gn = [2 * PI * HB * p3 * 1e18 / (m * M0 * nk[k]["rates_per_band"][0]) * r ** (1 + scal["neutral " + k if "neutral " + k in scal else "neutral from E_A 0.41 nm"]) for k in AK]
            ga = [g_alloy(p3, m, nk["x_al"], nk["int_psi4_AlGaN_per_m"], u) * r ** (1 + scal["alloy"]) for u in UA]
        gt = [tk[w][lab][WAYS[0]]["g"] for w in tk]
        gc, h = gt[0] + gt[1], left_over(prof, p)
        lo, hi = par(min(gc), gn[0], ga[0]), par(max(gc), gn[1], ga[1] / h)
        gm = 25812.807 / sp.SAMP[name]["R_low"]
        T = TREAD[lab[0] if lab[0] in "DE" else lab]
        rh = [heat.resistance(p * 1e14, T, a) / 25812.807 for a in ((0.25, 0.75, 1.25) if lab in "BC" else (0.75, 1.0, 1.25))]                       # heat part in units of h/e^2; the Drude g is without it
        Dr = drude[lab[0] if lab[0] in "DE" else lab] if lab not in "BC" else [1 / (1 / gm - rh[0]) + 0.51, 1 / (1 / gm - rh[2]) + 0.95]
        row = {"g_measured": r3(gm), "g_Drude": [r3(v) for v in Dr], "g_charged": [r3(min(gc)), r3(max(gc))], "g_charged_thin": [r3(min(ch[WAYS[0]]["g"])), r3(max(ch[WAYS[0]]["g"]))], "g_charged_thick": [[r3(min(v)), r3(max(v))] for v in gt],
               "g_charged_average_repulsion_only": [r3(min(ch[WAYS[1]]["g"])), r3(max(ch[WAYS[1]]["g"]))], "g_neutral": [r3(v) for v in gn], "share of heat": r3(rh[1] * gm),
               "g_alloy": [r3(v) if v < 1e6 else None for v in ga], "alloy_rate_left_if_hidden": r3(h), "g_all": [r3(lo), r3(hi)],
               "all_over_measured": [r3(lo / gm), r3(hi / gm)], "all_over_Drude": [r3(lo / max(Dr)), r3(hi / min(Dr))],
               "shares_of_measured_R": {k: [r3(gm / x) for x in v[::-1]] for k, v in (("charged", [min(gc), max(gc)]), ("neutral", gn), ("alloy", [ga[0], ga[1] / h]))},
               "height_nm": heights(prof, p, m, lo, hi, Dr), "height_nm_to_measured_g": heights(prof, p, m, lo, hi, [gm])}
        out[lab] = row
        print(lab, json.dumps(row), flush=True)
        json.dump(out, open(os.path.join(R, "budget_xc.json"), "w"), indent=1)
    # undoped GaN/AlN gas of Chaudhuri et al.: 13 nm GaN on AlN, 5e13 cm^-2, 190 cm^2/Vs at 10 K; other scattering would only lower the height
    st = B.gan_on_aln(13.0, phi_B=2.2, consts="BFV", T=100.0)
    r = st.solve(tol=1e-5, max_outer=120)
    pq = r["p_quantum"]
    s = pq > 1e-6 * pq.max()
    prof, p = (r["z"][s], pq[s] / pq[s].sum()), 0.5
    g = 190 * 0.5e14 / 2.41799e14
    out["GaN/AlN 190 cm2/Vs"] = {way: {"%g nm" % L: r3(np.sqrt(g_rough(prof, p, 1.9, L, way == WAYS[0]) / g)) for L in LS} for way in WAYS}
    print(out["GaN/AlN 190 cm2/Vs"], flush=True)
    # charged lines (dislocations, charge e per c): g of extra_checks.json over the Born ratio of the two ways of hiding, charges spread over -10 to 10 nm
    ex, zs = load("extra_checks.json"), np.linspace(-10, 10, 41)
    out["dislocations_1e10_per_cm2"] = {}
    for lab, name, below in (("B", "Zheng B", False), ("C", "Zheng C", False), ("D", "Zheng D", False), ("E", "Zheng E / Ng", False), ("P3", "Patelli 860C", False)):
        p = sp.SAMP[name]["p2DHG"] * 1e-14
        zg, wg, _, _, _ = sp.charges(name, below, p)
        q = 2 * np.sqrt(2 * PI * p) * np.sin(TH / 2)
        a, b = [np.sum(np.mean((1 - np.cos(TH))[:, None] * sp.response(q, zg, wg, zs, p, w, sp.thick_field(zg, wg, p)(1e-6) / 1e-6 if w == "full" else None) ** 2, 0)) for w in ("full", "free")]
        out["dislocations_1e10_per_cm2"][lab] = {"stronger": r3(a / b), "g": r3(ex[name]["dislocations_f1"]["1e+10"]["g"] * b / a)}
    print(out["dislocations_1e10_per_cm2"], flush=True)
    # mobility against density in the wafer of Patelli et al.: exponent k of g/p at 6 to 9.5e12, roughness height as needed for P3
    P = np.array([0.060, 0.070, 0.080, 0.095])
    pr = [sp.charges("Patelli 780C", False, v)[:2] for v in P]
    p3, a = 0.091, out["P3"]
    lgc = np.log([np.mean(tk["thick"][n][WAYS[0]]["g"] + tk["thick pair"][n][WAYS[0]]["g"]) / sp.SAMP[k]["p2DHG"] for n, k in (("P1", "Patelli pristine"), ("P2", "Patelli 780C"), ("P3", "Patelli 860C"), ("P4", "Patelli 900C"))])
    lpc = np.log([sp.SAMP[k]["p2DHG"] for k in ("Patelli pristine", "Patelli 780C", "Patelli 860C", "Patelli 900C")])
    kc = float(np.polyfit(lpc, lgc, 1)[0])
    out["anneal"] = {"k_charged": r3(kc), "k_neutral": [r3(scal[k]) for k in scal if k.startswith("neutral")], "k_alloy": r3(scal["alloy"]), "k_roughness": {}, "k_all": {}}
    for L in LS:
        kr = float(np.polyfit(np.log(P), np.log([g_rough(u, v, 1.85, L, True) / v for u, v in zip(pr, P)]), 1)[0])
        out["anneal"]["k_roughness"]["%g nm" % L] = r3(kr)
        ks = []
        for i, D in ((0, max(a["g_Drude"])), (1, min(a["g_Drude"]))):
            gc, gn = a["g_charged"][i], a["g_neutral"][i]
            ga = a["g_alloy"][i] / (1 if i == 0 else a["alloy_rate_left_if_hidden"])
            w = np.array([1 / gc, 1 / gn, 1 / ga, max(1 / D - 1 / par(gc, gn, ga), 0)])
            ks.append(float(w @ np.array([kc, scal["neutral hydrogenic 0.29 nm"], scal["alloy"], kr]) / w.sum()))
        out["anneal"]["k_all"]["%g nm" % L] = [r3(v) for v in ks]
    print(out["anneal"])
    json.dump(out, open(os.path.join(R, "budget_xc.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
