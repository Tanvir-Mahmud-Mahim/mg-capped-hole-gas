"""How many small defects would the missing scattering need, at least?

A target much smaller than the hole wavelength scatters in one partial wave only, at most at the rate 4 hbar/m per centre and unit area (the quantum limit). A gas of density p with N such
centres per area then has g = pi p / (2 N). So the difference of 1/g between the known centres together (g_all) and the Drude g of the data needs at least
N = (pi p / 2) (1/g_Drude - 1/g_all) within the gas. The same formula turns the calculated scattering of the neutral Mg into a number at the limit, for comparison.
Larger or charged centres can scatter more, so this is a bound for small neutral defects only. Ranges as in results/budget_xc.json.
The last part puts three kinds of gases side by side: C, D and E, whose holes sit among Mg; X4, X5, S and Pa, with 10 to 20 nm of undoped GaN between the doped cap and the holes (from results/spacer_series.json);
and gases without Mg at the interface, for which all of the scattering is counted (quantum effects are small at their large g): G1 and G2 on AlN (Chaudhuri et al. 2019, about 5e13 cm^-2) and an N-polar gas (Yu et al. 2024).
Extra Si and O by a measured yardstick: at the GaN/AlN interface of Chaudhuri et al., arXiv:2106.15952, about 4.8e12 Si and O atoms per cm^2 (peak 1.6e19 cm^-3, 3 nm wide) lowered the mobility at 77 K from 54.2 or 48 to 19.1 cm^2/Vs.
A mobility mu means N = e / (4 hbar mu) centres at the quantum limit, whatever the mass. So each such atom counts as about 2.6 centres, and the missing part of a gas as so many atoms, if they scatter as strongly there.
Our theory gives 5 to 8 times less scattering by those atoms than measured. If the known charges of all gases scattered so much more than calculated, B would conduct worse than it does: 'charges, largest factor' is the most that the
Drude g allows, for each way to treat the thickness (weakest neutral Mg, no alloy disorder, largest g of the charges).
Growth: the low-temperature mobilities of two stacks that differ only in how the undoped GaN channel was grown, with the same Mg in SIMS (Wu et al. 2024, data/gan_growth_wu2024.json), as a difference in such centres.
usage: python3 scripts/run_missing_count.py -> results/missing_count.json"""
import json
import os

import numpy as np

R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
P = {"B": 2.9, "C": 4.7, "D, AlN below": 9.6, "D, AlN on top": 9.6, "E": 12.0, "P1": 6.8, "P2": 7.0, "P3": 9.1, "P4": 7.4}      # 1e12 cm^-2, table of samples


def count(p, g_drude, g_all):
    """fewest and most centres at the quantum limit (unit of p) over the ranges of both"""
    f = lambda a, b: max(np.pi * p / 2 * (1 / a - 1 / b), 0.0)  # noqa: E731
    return f(max(g_drude), min(g_all)), f(min(g_drude), max(g_all))


if __name__ == "__main__":
    b, out = json.load(open(os.path.join(R, "budget_xc.json"))), {}
    r3 = lambda v: float("%.3g" % v)  # noqa: E731
    for n, p in P.items():
        N = count(p, b[n]["g_Drude"], b[n]["g_all"])
        mg = [np.pi * p / 2 / g for g in b[n]["g_neutral"]]
        out[n] = {"missing small centres at the quantum limit (1e12 cm^-2)": [r3(v) for v in N], "neutral Mg, as centres at the limit (1e12 cm^-2)": [r3(min(mg)), r3(max(mg))],
                  "missing over neutral Mg": [r3(N[0] / max(mg)), r3(N[1] / min(mg))]}
        print(n, out[n])
    k = "missing small centres at the quantum limit (1e12 cm^-2)"
    s, u, d = json.load(open(os.path.join(R, "spacer_series.json")))["charged"], json.load(open(os.path.join(R, "..", "data", "gan_undoped_rt.json"))), json.load(open(os.path.join(R, "..", "data", "samples.json")))
    all_ = lambda p, R_: r3(np.pi * p / 2 * R_ / 25812.807)  # noqa: E731
    out["near and far from Mg"] = {"among Mg": {n: out[n][k] for n in ("C", "D, AlN below", "D, AlN on top", "E")}, "10 to 20 nm from the doped cap": {n: s[n][k] for n in ("X4", "X5", "S", "Pa")},
                                   "no Mg at the interface, all scattering": {"G1": all_(50.0, min(v[1] for v in u["A"])), "G2": all_(50.0, min(v[1] for v in u["B"])), "N": all_(7.5, d["Yu 2024 N-polar"]["R_low"])}}
    m = json.load(open(os.path.join(R, "..", "data", "gan_no_mg.json")))
    lim = lambda mu: 1.602177e-19 / (4 * 1.0545718e-34 * mu * 1e-4) * 1e-16  # noqa: E731  (1e12 cm^-2)
    G, so = m["gases"], m["Si and O at the interface of A21"]
    atoms = so["peak (cm^-3)"] * so["width (nm)"] * 1e-7 * 1e-12
    each = [(lim(G["A21"]["mobility"]) - lim(G[n]["mobility 77 K"])) / atoms for n in ("C21", "B21")]
    miss = {**out["near and far from Mg"]["among Mg"], **out["near and far from Mg"]["10 to 20 nm from the doped cap"]}
    out["near and far from Mg"]["no Mg at the interface, all scattering"].update({n: r3(lim(v["mobility"])) for n, v in G.items()})
    out["Si and O that would fill the gap, if they scatter as at the GaN/AlN interface"] = {"atoms there (1e12 cm^-2)": r3(atoms), "centres at the limit per atom": [r3(v) for v in each],
                                                                                         "needed (1e12 cm^-2)": {n: [r3(v[0] / each[1]), r3(v[1] / each[0])] for n, v in miss.items()}}
    print(out["near and far from Mg"], out["Si and O that would fill the gap, if they scatter as at the GaN/AlN interface"])
    x = json.load(open(os.path.join(R, "extra_donors.json")))["GaN/AlN, donors 1.6e19 in 3 nm"]
    f = {n: [r3(max(t) * (1 / min(b[n]["g_Drude"]) - 1 / max(b[n]["g_neutral"]))) for t in b[n]["g_charged_thick"]] for n in P}
    g = {n: [r3(min(t) * (1 / max(b[n]["g_Drude"]) - 1 / min(b[n]["g_neutral"]))) for t in b[n]["g_charged_thick"]] for n in P}
    mean = float(np.mean(x["measured, 1/(1/mu_without - 1/mu_with)"]))
    out["charges, scattering over calculated"] = {"at the GaN/AlN interface": [r3(x["as used"] / mean), r3(x["pair structure"] / mean)], "largest factor the Drude g allows": f, "smallest factor that fills the gap": g}
    print(out["charges, scattering over calculated"])
    w = json.load(open(os.path.join(R, "..", "data", "gan_growth_wu2024.json")))
    out["growth of the GaN channel alone, Wu et al. 2024 (1e12 cm^-2)"] = {T: {"high ratio, all scattering": r3(lim(w["V/III 3500"][T])), "low ratio": r3(lim(w["V/III 700"][T])), "difference": r3(lim(w["V/III 700"][T]) - lim(w["V/III 3500"][T]))} for T in ("2 K", "10 K")}
    print(out["growth of the GaN channel alone, Wu et al. 2024 (1e12 cm^-2)"])
    json.dump(out, open(os.path.join(R, "missing_count.json"), "w"), indent=1)
