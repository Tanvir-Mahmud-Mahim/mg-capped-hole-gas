"""Alloy scattering when Al tails into the cap.

Atom probe of Ga-polar GaN/AlN/GaN finds the interface with net negative polarization charge (GaN
grown on AlN, the top interface) chemically diffuse, with the Al composition tailing toward the
surface: 10-90 % widths of 1 nm against 0.35 nm for the positive interface, rms roughness 0.16 nm
against 0.06 nm (Mazumder et al., Appl. Phys. Lett. 101, 091601 (2012); MBE samples). The hole
gases here sit at exactly this kind of interface (the cap grown on the barrier, charge -sigma), and
the holes peak 0.3 nm into the cap, so Al carried into the first nanometre of the cap would put
alloy disorder where the holes are densest.

Model: the stack of gas_profiles.profile (self-consistent Schroedinger-Poisson at 150 K, SIMS cap
Mg, barrier Mg level lowered by the local field), with the first 3 nm of the cap replaced by 0.1 nm
layers of Al fraction x(z) = x_top exp(-z/lam) (x_top: Al fraction of the layer under the cap;
lam = w/ln 9 for a 10-90 % width w). Each graded layer carries its own polarization, band edges
and the cap Mg, so the spread of the bound charge and the small valence-band step are solved
self-consistently. The alloy rate uses int x(1-x)|psi|^4 dz over all layers (binary AlN gives 0),
compared with the abrupt stack solved the same way; the ratio scales the alloy g of the budget
(run_budget.py), which uses the same profiles. w = 0 (abrupt), 0.5, 1 (atom probe value) and 2 nm.
usage: python3 scripts/run_graded_interface.py -> results/graded_interface.json  (about 10 min);
       --plateau adds the uniform-cap-Al cases of plateau_cases() (about 5 min);
       --interlayer adds sample D with its 2 nm layer as Al0.47Ga0.53N (interlayer_cases(), about 1 min)."""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
from holegas import build as B  # noqa: E402
from holegas.stack import Structure  # noqa: E402

R = os.path.join(HERE, "..", "results")
SAMP = json.load(open(os.path.join(HERE, "..", "data", "samples.json")))
BUD = json.load(open(os.path.join(R, "budget.json")))
T_K = 150.0
GRADE_NM = 3.0


def build(x_bar, t_bar, t_p, Na_p, Na_bar, t_pint, Na_pint, w_nm, x_il=None, t_il=0.0, il_below=False,
          consts="BFV", plateau=None):
    """As build.stack (buffer / [AlN] / AlGaN / [AlN] / p-GaN low / p-GaN), with the first GRADE_NM of
    the cap replaced by graded 0.1 nm layers when w_nm > 0."""
    ea_bar = 0.17 + x_bar * (0.51 - 0.17)
    L = [B.layer("buffer", 300.0, 0.0, consts)]
    if x_il and il_below:
        L.append(B.layer("interlayer", t_il, x_il, consts))
    L.append(B.layer("barrier", t_bar, x_bar, consts, Na=Na_bar, Ea=ea_bar))
    x_top = x_bar
    if x_il and not il_below:
        L.append(B.layer("interlayer", t_il, x_il, consts))
        x_top = x_il
    nd = 0.07
    t_low = t_pint
    if plateau is not None:                         # (share of x_top, thickness in nm), uniform
        frac, t_pl = plateau
        n = int(round(t_pl / 0.1))
        for i in range(n):
            L.append(B.layer("plateau%d" % i, 0.1, frac * x_top, consts, Na=Na_pint, Nd=nd * Na_pint))
        t_low = t_pint - t_pl
    elif w_nm > 0:
        lam = w_nm / np.log(9.0)
        n = int(round(GRADE_NM / 0.1))
        for i in range(n):
            x = x_top * np.exp(-(i + 0.5) * 0.1 / lam)
            L.append(B.layer("graded%d" % i, 0.1, x, consts, Na=Na_pint, Nd=nd * Na_pint))
        t_low = t_pint - GRADE_NM
    L.append(B.layer("p-GaN low", t_low, 0.0, consts, Na=Na_pint, Nd=nd * Na_pint))
    L.append(B.layer("p-GaN", t_p - t_pint, 0.0, consts, Na=Na_p, Nd=nd * Na_p))
    z_bot = 300.0
    z_top = 300.0 + t_bar + (t_il if x_il else 0.0)
    s = Structure(L, phi_B=2.2, dz=0.1, T=T_K, quantum_window=(z_bot - 25.0, z_top + 15.0), n_states=30,
                  classical_outside=True, holes=True)
    s.z_bot, s.z_top = z_bot, z_top
    s.x_al = np.array([getattr(L[i], "_x", 0.0) for i in s.idx])
    return s


def make(name, below, w_nm, nb=None):
    s = SAMP[name]
    if name == "Patelli 860C":
        kw = dict(x_bar=0.2, t_bar=18.0, t_p=100.0, Na_p=2e19, Na_bar=nb, t_pint=10.0, Na_pint=2e19)
    else:
        kw = dict(x_bar=s["x"], t_bar=s["t_bar"], t_p=s["t_p"], Na_p=s["Na_p"],
                  Na_bar=s["nMg_bar"] / (s["t_bar"] * 1e-7), t_pint=10.0, Na_pint=s["N_Mg_interface"])
        if s.get("x_il"):
            kw.update(x_il=s["x_il"], t_il=s["t_il"], il_below=below)
    return kw


def solve(kw, w_nm, plateau=None):
    s = build(w_nm=w_nm, plateau=plateau, **kw)
    r = s.solve(tol=1e-5, max_outer=400, hook=B.field_lowered_levels(s))
    pz = r["p_quantum"]
    wz = pz / (pz.sum() * s.dz)                       # normalized hole profile, 1/nm
    x = s.x_al
    i_alloy = float((x * (1 - x) * wz ** 2).sum() * s.dz)     # 1/nm
    z = r["z"] - s.z_top
    return {"p": B.sheets(s, r)["p2DHG"], "I": i_alloy, "w": wz, "z": z, "x": x,
            "share_cap_0_1nm": float(wz[(z > 0) & (z < 1.0)].sum() * s.dz),
            "converged": bool(r["converged"])}


def p3_barrier_mg():
    lo, hi = 1e18, 2e19
    for _ in range(18):
        nb = np.sqrt(lo * hi)
        o = solve(make("Patelli 860C", False, 0.0, nb), 0.0)
        lo, hi = (nb, hi) if o["p"] < SAMP["Patelli 860C"]["p2DHG"] else (lo, nb)
        if abs(o["p"] / SAMP["Patelli 860C"]["p2DHG"] - 1) < 0.02:
            break
    return nb


def main():
    import holegas.build as hb
    orig = hb.layer

    def layer_with_x(name, t, x, *a, **k):          # remember x on each layer
        L = orig(name, t, x, *a, **k)
        L._x = x
        return L
    hb.layer = layer_with_x
    B.layer = layer_with_x
    out = {"source": "Mazumder et al., APL 101, 091601 (2012): negative-charge interface 10-90 % width 1 nm",
           "grade_nm": GRADE_NM, "cases": {}}
    nb3 = p3_barrier_mg()
    out["P3_barrier_Mg_cm3"] = nb3
    cases = [("Zheng B", False), ("Zheng C", False), ("Zheng D", True), ("Zheng D", False),
             ("Zheng E / Ng", False), ("Patelli 860C", False)]
    for name, below in cases:
        key = name + (" AlN below" if below else "")
        kw = make(name, below, 0.0, nb3)
        ref = solve(kw, 0.0)
        bud = BUD[key]
        row = {"p_abrupt": ref["p"], "p_meas": SAMP[name]["p2DHG"], "I_abrupt_per_nm": ref["I"],
               "g_alloy_abrupt": [bud["g_alloy_hi"], bud["g_alloy_lo"]], "graded": {}}
        for w in (0.5, 1.0, 2.0):
            o = solve(kw, w)
            ratio = o["I"] / ref["I"] if ref["I"] > 0 else float("inf")
            row["graded"]["w=%.1f nm" % w] = {
                "p": o["p"], "p_over_abrupt": o["p"] / ref["p"], "I_per_nm": o["I"],
                "alloy_rate_ratio": ratio,
                "g_alloy": [bud["g_alloy_hi"] / ratio, bud["g_alloy_lo"] / ratio],
                "share_cap_0_1nm": o["share_cap_0_1nm"], "converged": o["converged"]}
            print(key, w, "p %.3e (abrupt %.3e)" % (o["p"], ref["p"]), "ratio %.2f" % ratio,
                  "g_alloy %.1f-%.1f" % (bud["g_alloy_hi"] / ratio, bud["g_alloy_lo"] / ratio), flush=True)
        out["cases"][key] = row
    json.dump(out, open(os.path.join(R, "graded_interface.json"), "w"), indent=1)



def closure():
    """The quantum-limit bound of run_budget.py (every neutral Mg within 3 nm at 4 hbar/m, alloy at
    U = 0.6 eV, charged centres; heavy band holding all holes) with the alloy term of the graded
    interface in place of the abrupt one; also U = 0.8 eV. Absolute alloy rates from int x(1-x)|psi|^4."""
    Q, HBAR, M0 = 1.602176634e-19, 1.054571817e-34, 9.1093837015e-31
    H_E2 = 2 * np.pi * HBAR / Q ** 2
    d = json.load(open(os.path.join(R, "graded_interface.json")))
    neu = json.load(open(os.path.join(R, "neutral_2d.json")))
    sh = json.load(open(os.path.join(R, "sixband_shares.json")))
    out = {}
    for key, row in d["cases"].items():
        base = key.replace(" AlN below", "")
        b = BUD[key]
        p = SAMP[base]["p2DHG"]
        mh = sh[base]["m_heavy"]
        nk = neu[key]
        a, c = 0.3189e-9, 0.5185e-9
        om = np.sqrt(3) * a * a * c / 4
        unit = mh * M0 * om * Q ** 2 / HBAR ** 3           # rate per (eV^2 * m^-1) of int x(1-x)|psi|^4
        r_ab = unit * row["I_abrupt_per_nm"] * 1e9
        r_check = unit * nk["x_al"] * (1 - nk["x_al"]) * nk["int_psi4_AlGaN_per_m"]
        g_ql = b["g_quantum_limit"]
        r_lim = p * 1e4 * Q ** 2 / (mh * M0 * g_ql) * H_E2
        r_rest = r_lim - 0.36 * r_check                   # neutral at the limit + charged centres
        res = {"abrupt_alloy_rate_check": r_ab / r_check if r_check > 0 else None, "g_ql_abrupt": g_ql}
        for wl, gr in [("w=0 nm", {"I_per_nm": row["I_abrupt_per_nm"]})] + list(row["graded"].items()):
            for U in (0.6, 0.8):
                r = r_rest + U ** 2 * unit * gr["I_per_nm"] * 1e9
                res["%s, U=%.1f" % (wl, U)] = round(p * 1e4 * Q ** 2 / (mh * M0 * r) * H_E2, 3)
        out[key] = res
        print(key, json.dumps(res))
    d["quantum_limit_bound"] = out
    json.dump(d, open(os.path.join(R, "graded_interface.json"), "w"), indent=1)


def density_slope():
    """mu ~ p^k for alloy disorder in the P3 stack (anneal series): barrier Mg set for p = 6.0 and
    8.9e12 cm^-2 (abrupt), then the same stack with the graded cap (w = 1 and 2 nm)."""
    import holegas.build as hb
    orig = hb.layer

    def layer_with_x(name, t, x, *a, **k):
        L = orig(name, t, x, *a, **k)
        L._x = x
        return L
    B.layer = layer_with_x
    res = {}
    for pt in (6.0e12, 8.9e12):
        lo, hi = 1e18, 2e19
        for _ in range(20):
            nb = np.sqrt(lo * hi)
            o = solve(make("Patelli 860C", False, 0.0, nb), 0.0)
            lo, hi = (nb, hi) if o["p"] < pt else (lo, nb)
            if abs(o["p"] / pt - 1) < 0.01:
                break
        for w in (0.0, 1.0, 2.0):
            o = solve(make("Patelli 860C", False, 0.0, nb), w)
            res.setdefault("w=%.1f nm" % w, []).append((o["p"], o["I"]))
    out = {}
    for key, v in res.items():
        (p1, i1), (p2, i2) = v
        out[key] = {"p": [p1, p2], "I_per_nm": [i1, i2], "k": float(-np.log(i2 / i1) / np.log(p2 / p1))}
        print("alloy k", key, out[key]["k"])
    d = json.load(open(os.path.join(R, "graded_interface.json")))
    d["density_slope_P3"] = out
    json.dump(d, open(os.path.join(R, "graded_interface.json"), "w"), indent=1)


def plateau_cases():
    """Electron microscopy of MOCVD AlGaN/GaN transistors finds 12 to 20 % Al in the nominally pure GaN cap
    on barriers of 46 to 78 % Al, a quarter to a third of the barrier Al (Papamichail et al., Appl. Phys.
    Lett. 125, 123505 (2024); cap thickness and depth resolution not given). Here the first t = 1, 2 or
    3 nm of the cap hold that share of the Al under the cap, uniformly, in 0.1 nm layers solved
    self-consistently as in main(). Gives the alloy rate against the abrupt stack, the alloy g, and the
    quantum-limit bound of closure() with this alloy term."""
    import holegas.build as hb
    orig = hb.layer

    def layer_with_x(name, t, x, *a, **k):
        L = orig(name, t, x, *a, **k)
        L._x = x
        return L
    hb.layer = layer_with_x
    B.layer = layer_with_x
    Q, HBAR, M0 = 1.602176634e-19, 1.054571817e-34, 9.1093837015e-31
    H_E2 = 2 * np.pi * HBAR / Q ** 2
    d = json.load(open(os.path.join(R, "graded_interface.json")))
    neu = json.load(open(os.path.join(R, "neutral_2d.json")))
    sh = json.load(open(os.path.join(R, "sixband_shares.json")))
    nb3 = d["P3_barrier_Mg_cm3"]
    a, c = 0.3189e-9, 0.5185e-9
    om = np.sqrt(3) * a * a * c / 4
    out = {"source": "Papamichail et al., APL 125, 123505 (2024): cap Al 12-20 %, 1/4 to 1/3 of barrier Al",
           "cases": {}}
    for key, row in d["cases"].items():
        name = key.replace(" AlN below", "")
        below = key.endswith("AlN below")
        kw = make(name, below, 0.0, nb3)
        b = BUD[key]
        p = SAMP[name]["p2DHG"]
        mh = sh[name]["m_heavy"]
        nk = neu[key]
        unit = mh * M0 * om * Q ** 2 / HBAR ** 3
        r_check = unit * nk["x_al"] * (1 - nk["x_al"]) * nk["int_psi4_AlGaN_per_m"]
        r_lim = p * 1e4 * Q ** 2 / (mh * M0 * b["g_quantum_limit"]) * H_E2
        r_rest = r_lim - 0.36 * r_check
        res = {}
        for frac in (0.25, 1.0 / 3.0):
            for t_pl in (1.0, 2.0, 3.0):
                o = solve(kw, 0.0, plateau=(frac, t_pl))
                # abrupt alloy rate is ~0 when the cap sits on binary AlN (D, AlN on top): no ratio then
                ratio = o["I"] / row["I_abrupt_per_nm"] if row["I_abrupt_per_nm"] > 1e-9 else None
                ent = {"p": o["p"], "p_over_abrupt": o["p"] / row["p_abrupt"], "I_per_nm": o["I"],
                       "alloy_rate_ratio": ratio, "converged": o["converged"]}
                for U in (0.6, 0.8):
                    r_al = U ** 2 * unit * o["I"] * 1e9
                    ent["g_alloy_heavy_band_only_U=%.1f" % U] = round(p * 1e4 * Q ** 2 / (mh * M0 * r_al) * H_E2, 2)
                    ent["g_ql_U=%.1f" % U] = round(p * 1e4 * Q ** 2 / (mh * M0 * (r_rest + r_al)) * H_E2, 3)
                res["share=%.2f, t=%.0f nm" % (frac, t_pl)] = ent
                print(key, "%.2f %.0f" % (frac, t_pl), "p/abrupt %.3f" % ent["p_over_abrupt"],
                      "ratio", None if ratio is None else round(ratio, 2),
                      "g_alloy %.1f-%.1f" % (ent["g_alloy_heavy_band_only_U=0.6"], ent["g_alloy_heavy_band_only_U=0.8"]),
                      "g_ql %.2f %.2f" % (ent["g_ql_U=0.6"], ent["g_ql_U=0.8"]), flush=True)
        out["cases"][key] = res
    d["plateau"] = out
    json.dump(d, open(os.path.join(R, "graded_interface.json"), "w"), indent=1)


def interlayer_cases():
    """Atom probe of MOCVD AlGaN/AlN/GaN finds nominal 0.7 and 2 nm AlN interlayers to be Al0.47Ga0.53N
    (Mazumder et al., Appl. Phys. Lett. 102, 111603 (2013); MBE layers are nearly pure AlN). Sample D is
    listed as Al0.25Ga0.75N (7 nm)/AlN (2 nm), MOCVD. Here its 2 nm layer is Al0.47Ga0.53N, below or on top
    of the AlGaN, abrupt and with a 1 nm Al tail into the cap; density, alloy rate and the quantum-limit
    bound of closure() with this alloy term."""
    import holegas.build as hb
    orig = hb.layer

    def layer_with_x(name, t, x, *a, **k):
        L = orig(name, t, x, *a, **k)
        L._x = x
        return L
    hb.layer = layer_with_x
    B.layer = layer_with_x
    Q, HBAR, M0 = 1.602176634e-19, 1.054571817e-34, 9.1093837015e-31
    H_E2 = 2 * np.pi * HBAR / Q ** 2
    d = json.load(open(os.path.join(R, "graded_interface.json")))
    neu = json.load(open(os.path.join(R, "neutral_2d.json")))
    sh = json.load(open(os.path.join(R, "sixband_shares.json")))
    a, c = 0.3189e-9, 0.5185e-9
    om = np.sqrt(3) * a * a * c / 4
    out = {"source": "Mazumder et al., APL 102, 111603 (2013): MOCVD 'AlN' interlayers are Al0.47Ga0.53N",
           "x_interlayer": 0.47, "cases": {}}
    name = "Zheng D"
    p = SAMP[name]["p2DHG"]
    mh = sh[name]["m_heavy"]
    unit = mh * M0 * om * Q ** 2 / HBAR ** 3
    for key, below in (("Zheng D AlN below", True), ("Zheng D", False)):
        b = BUD[key]
        nk = neu[key]
        r_check = unit * nk["x_al"] * (1 - nk["x_al"]) * nk["int_psi4_AlGaN_per_m"]
        r_lim = p * 1e4 * Q ** 2 / (mh * M0 * b["g_quantum_limit"]) * H_E2
        r_rest = r_lim - 0.36 * r_check
        kw = make(name, below, 0.0)
        kw["x_il"] = 0.47
        res = {}
        for w in (0.0, 1.0):
            o = solve(kw, w)
            ent = {"p": o["p"], "p_over_measured": o["p"] / p, "I_per_nm": o["I"], "converged": o["converged"],
                   "alloy_rate_over_abrupt_AlN": o["I"] / d["cases"][key]["I_abrupt_per_nm"]
                   if d["cases"][key]["I_abrupt_per_nm"] > 1e-9 else None}
            for U in (0.6, 0.8):
                r_al = U ** 2 * unit * o["I"] * 1e9
                ent["g_ql_U=%.1f" % U] = round(p * 1e4 * Q ** 2 / (mh * M0 * (r_rest + r_al)) * H_E2, 3)
            res["w=%.0f nm" % w] = ent
            print(key, "w", w, json.dumps(ent), flush=True)
        out["cases"][key] = res
    d["interlayer_047"] = out
    json.dump(d, open(os.path.join(R, "graded_interface.json"), "w"), indent=1)


if __name__ == "__main__":
    if "--interlayer" in sys.argv:
        interlayer_cases()
        sys.exit(0)
    if "--plateau" in sys.argv:
        plateau_cases()
        sys.exit(0)
    if "--closure" not in sys.argv and "--slope" not in sys.argv:
        main()
    if "--slope" in sys.argv or "--closure" not in sys.argv:
        density_slope()
    closure()
