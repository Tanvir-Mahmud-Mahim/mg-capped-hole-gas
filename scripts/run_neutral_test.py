"""Is the scatterer that growth adds charged or neutral?

A positive charge (donor, N vacancy) near the holes takes holes away; a neutral defect does not. Two published pairs of samples differ mainly in growth, and one of each pair scatters much more:
Wu et al. 2024 (data/gan_growth_wu2024.json, ammonia to gallium ratio of the undoped channel 3500 or 700) and Chaudhuri et al. 2021 (data/gan_no_mg.json, GaN/AlN without and with layers that block Si and O).
pairs: extra scattering of the poorer sample, in centres at the quantum limit (run_missing_count.py; a mobility mu means e/(4 hbar mu) of them), against the holes it has lost.
   Both groups of authors blame charges (Mg2+ between the lattice sites; Si and O donors).
counts: can the numbers of holes of the GaN/AlN samples decide. Holes of A over B and C at 300 K (their Table I and Fig. 3) and at 100 K (Fig. 3), against what is expected if the known donors (1.6e19 cm^-3 over 3 nm) or all of the added
   scattering were charged. Mobility that these donors alone would allow in our calculation (results/extra_donors.json) against the measured difference. And what would happen to B and E if charges scattered that much more in all gases.
taken: holes that disappear per positive charge added at the holes, in the first 5 nm, or in the whole undoped layer (density model of the Supplement, 150 K; X5, S, a stack like that of Wu et al., C with its Mg
   profile, and undoped GaN on AlN).
strength: scattering of a point charge +1 or +3 at the interface (N vacancy next to the valence band: +3, Miceli and Pasquarello, Phys. Rev. B 93, 165207 (2016)), exact states (run_quantum_uneven.py scatter), in centres at the
   quantum limit per defect and per charge; also for a gas of 1e12 cm^-2 without other charges.
bound: an N vacancy (+3) with three Mg (-1 each) on the Ga sites next to it (0.195 nm), neutral as a whole. The electric field of the group alone, averaged over its directions, has the space integral
   (2 pi/3)(e^2/eps) sum(Z r^2). Times the largest density of the holes across the gas it is a point target u in the plane, and u scatters at the fraction sin^2 d of the quantum limit, tan d = m u/(2 hbar^2)
   (no resonance; the holes would hide a part of it). With the static dielectric constant 10.4 and, since the charges are so close, with the electronic one, 5.35. The chemical core of the vacancy is not known and left
   out. needed: number of such groups that would fill the gaps of results/missing_count.json.
Holes from the data of Wu et al. below 100 K: 1/(e mu R). Limits: the gas of Wu et al. has g < 0.2, where a mobility no longer counts collisions well; steps at the interface do not take holes either.
usage: python3 scripts/run_neutral_test.py [pairs counts taken bound strength] -> results/neutral_test.json (about 25 min)"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "src"))
R, DATA = os.path.join(HERE, "..", "results"), os.path.join(HERE, "..", "data")
OUT = os.path.join(R, "neutral_test.json")
r3 = lambda v: float("%.3g" % v)  # noqa: E731
limit = lambda mu: 1.602177e-19 / (4 * 1.0545718e-34 * mu * 1e-4) * 1e-16  # noqa: E731  (1e12 cm^-2)


def pairs():
    w = json.load(open(os.path.join(DATA, "gan_growth_wu2024.json")))["density and resistance"]
    hi, lo, out = w["V/III 3500"], w["V/III 700"], {}
    n = lambda s: {float(k[:-2]): 1 / (1.602177e-19 * s["mobility"][k] * v * 1e3) * 1e-12 for k, v in s["resistance"].items()}  # noqa: E731
    a, b = n(hi), n(lo)
    at = lambda d, T: float(np.exp(np.interp(-1 / T, [-1 / t for t in sorted(d)], [np.log(d[t]) for t in sorted(d)])))  # noqa: E731
    mob = lambda s: {float(k[:-2]): v for k, v in s["mobility"].items()}  # noqa: E731
    a[150.0], out["check of 1/(e mu R) against Fig. 4(a)"] = hi["density"]["150 K"], {"high, 100 K": [r3(a[100.0]), hi["density"]["100 K"]], "low, 141 K": [r3(b[141.0]), lo["density"]["142 K"]]}
    ma, mb = mob(hi), mob(lo)
    for T in (2.0, 10.0, 50.0, 100.0):
        m = [float(np.interp(T, sorted(x), [x[t] for t in sorted(x)])) for x in (ma, mb)]
        out["Wu, %g K" % T] = {"holes, better and poorer sample (1e12 cm^-2)": [r3(at(a, T)), r3(at(b, T))], "poorer over better": r3(at(b, T) / at(a, T)), "scattering, poorer over better": r3(m[0] / m[1]),
                               "extra centres in the poorer one (1e12 cm^-2)": r3(limit(m[1]) - limit(m[0]))}
    g = json.load(open(os.path.join(DATA, "gan_no_mg.json")))["gases"]
    for n_ in ("B21", "C21"):
        out["Chaudhuri, A21 and " + n_] = {"holes, better and poorer sample (1e12 cm^-2)": [r3(g[n_]["p"] / 1e12), r3(g["A21"]["p"] / 1e12)], "poorer over better": r3(g["A21"]["p"] / g[n_]["p"]),
                                          "scattering, poorer over better": r3(g[n_]["mobility 77 K"] / g["A21"]["mobility"]),
                                          "extra centres in the poorer one (1e12 cm^-2)": r3(limit(g["A21"]["mobility"]) - limit(g[n_]["mobility 77 K"]))}
    return out


def counts():
    c = json.load(open(os.path.join(DATA, "gan_heat_curves.json")))["Chaudhuri 2021"]
    g = json.load(open(os.path.join(DATA, "gan_no_mg.json")))["gases"]
    x = json.load(open(os.path.join(R, "extra_donors.json")))["GaN/AlN, donors 1.6e19 in 3 nm"]
    s = json.load(open(OUT))["strength"]
    b = json.load(open(os.path.join(R, "budget_xc.json")))
    p = {n: dict(c[n]["T, p"]) for n in "ABC"}
    o = {"A over B and C, 300 K, Table I": [r3(g["A21"]["p"] / g[n]["p"]) for n in ("B21", "C21")]}
    for T in (300, 200, 100):
        o["A over B and C, %d K, Fig. 3" % T] = [r3(p["A"][T] / p[n][T]) for n in "BC"]
    o["100 K over 300 K in A, B, C"] = [r3(p[n][100] / p[n][300]) for n in "ABC"]
    donors = 4.8
    o["expected A over the others if only the known donors (4.8e12 cm^-2) take one hole each"] = [r3(1 - donors / (g[n]["p"] / 1e12)) for n in ("B21", "C21")]
    per = [min(min(s[k]["per charge"]) for k in ("C, charge 1", "S, charge 1")), max(max(s[k]["per charge"]) for k in ("C, charge 1", "S, charge 1"))]
    extra = [limit(g["A21"]["mobility"]) - limit(g[n]["mobility 77 K"]) for n in ("B21", "C21")]
    o["expected if all added scattering came from single charges"] = [r3(1 - max(extra) / per[0] / 48.6), r3(1 - min(extra) / per[1] / 52.4)]
    lo, hi = min(x["measured, 1/(1/mu_without - 1/mu_with)"]), max(x["measured, 1/(1/mu_without - 1/mu_with)"])
    f = [x["as used"] / hi, x["pair structure"] / lo]
    o["scattering of these donors, measured over calculated"] = [r3(f[0]), r3(f[1])]
    o["g of the charges alone if they scattered 5 times more, and the Drude g"] = {n: {"g": [r3(v / 5) for v in b[n]["g_charged"]], "Drude": b[n]["g_Drude"]} for n in ("B", "E")}
    return o


def holes(kw, nb, add=0.0, hi=1.0):
    """hole density (1e12 cm^-2) with 'add' (1e12 cm^-2) donors spread over the first hi nm above the barrier"""
    from holegas import build as B
    st = B.stack(T=150.0, t_buf=250.0, Na_bar=nb, **kw)
    z = np.arange(len(st.Nd)) * st.dz - st.z_top
    i = (z >= -1e-6) & (z < hi - 1e-6)
    st.Nd = np.array(st.Nd, float)
    st.Nd[i] += add * 1e12 * 1e4 / (i.sum() * st.dz * 1e-9)
    return B.sheets(st, st.solve(tol=1e-5, max_outer=400, hook=B.field_lowered_levels(st) if nb else None))["p2DHG"] / 1e12


def taken():
    import run_spacer_series as S
    d, out = json.load(open(S.OUT))["density"], {}
    wu = dict(x_bar=0.27, t_bar=15.0, t_p=70.0, Na_p=3e19, x_interlayer=1.0, t_interlayer=1.0, interlayer_below=False, t_uid=20.0)
    cases = {n: (S.GASES[n][0], d[n]["barrier Mg that gives it (cm^-3)"]) for n in ("X5", "S")}
    cases.update({"like Wu et al., thicknesses assumed": (wu, 1e18), "15 nm of undoped GaN on AlN": (dict(x_bar=1.0, t_bar=100.0, t_p=1.0, Na_p=1e16, t_uid=14.0), 0.0)})
    for n, (kw, nb) in cases.items():
        p0 = holes(kw, nb)
        out[n] = {"holes without them (1e12 cm^-2)": r3(p0), **{"holes lost per charge, spread over %g nm" % h: r3((p0 - holes(kw, nb, 0.5, h)) / 0.5) for h in (1.0, 5.0, kw["t_uid"])}}
        print(n, out[n], flush=True)
    kw = {k: v for k, v in wu.items() if k != "t_uid"}
    kw.update(t_pint=20.0, Na_pint=1e18)                                       # the same stack with 1e18 cm^-3 Mg that has spread through the undoped layer: can it hand its holes over
    p0, n = holes(kw, 1e18), "like Wu et al., 1e18 Mg in the undoped layer"
    out[n] = {"holes without them (1e12 cm^-2)": r3(p0), **{"holes lost per charge, spread over %g nm" % h: r3((p0 - holes(kw, 1e18, 0.5, h)) / 0.5) for h in (1.0, 5.0)}}
    print(n, out[n], flush=True)
    return out


def bound():
    import run_ion_spread as sp
    import run_quantum_uneven as Q
    import run_spacer_series as S
    m, out = json.load(open(os.path.join(R, "missing_count.json")))["near and far from Mg"], {}
    gaps = {**m["among Mg"], **m["10 to 20 nm from the doped cap"]}
    gaps.pop("Pa")
    for n in gaps:
        if n in S.GASES:
            _, st, r, _ = S.matched(n)
            peak = float(r["p_quantum"].max() / (r["p_quantum"].sum() * st.dz))
        else:
            zg, wg = sp.charges(*Q.GASES[n], sp.SAMP[Q.GASES[n][0]]["p2DHG"] * 1e-14)[:2]
            peak = float(wg.max() / (zg[1] - zg[0]))
        f = []
        for eps in (10.4, 5.35):
            u = 2 * np.pi / 3 * 1439.96 / eps * 3 * 0.195 ** 2 * peak                     # meV nm^2
            f.append(float(np.sin(np.arctan(u / (2 * Q.HB2M))) ** 2))
        out[n] = {"largest density of the holes across the gas (1/nm)": r3(peak), "fraction of the quantum limit per group": [r3(v) for v in f],
                  "groups needed (1e12 cm^-2)": [r3(gaps[n][0] / f[1]), r3(gaps[n][1] / f[0])]}
        print(n, out[n], flush=True)
    return out


def strength(ns=8):
    from multiprocessing import Pool

    import run_quantum_uneven as Q
    import run_spacer_series as S

    def rate(K0, T):
        out = []
        for w in (1.0, Q.PAIR):
            with Pool(2) as pool:
                a = np.array(pool.map(Q.scatter_job, [(Q.thick(K0, w), T, s, True) for s in range(ns)], chunksize=1))
            out.append(1 / a[:, 0].mean(0)[1] - 1 / a[:, 1].mean(0)[1])
        return np.array(out)
    all_ = json.load(open(OUT)) if os.path.exists(OUT) else {}
    out = all_.setdefault("strength", {})                                     # finished gases are kept; delete the entry to repeat them
    for n, T in (("C", 100.0), ("S", 77.0), ("thin", 100.0)):
        if "%s, charge 3" % n in out:
            continue
        if n == "C":
            K, (zg, wg) = Q.kernel(n), Q.sp.charges(*Q.GASES[n], Q.kernel(n)["p"])[:2]
        else:
            m = "X5" if n == "thin" else n
            K, (_, st, r, _) = S.kernel(m), S.matched(m)
            z, w = r["z"] - st.z_top, r["p_quantum"] / r["p_quantum"].sum()
            s = w > 1e-6 * w.max()
            zg, wg = z[s], w[s] / w[s].sum()
        if n == "thin":
            K = {**K, "p": 0.01, "kF": np.sqrt(2 * np.pi * 0.01), "slabs": [], "x": Q.sp.xc_length(0.01)}
        E = np.array([wg @ np.exp(-k * np.abs(zg)) for k in K["q"]])
        base = rate(K, T) if K["slabs"] else np.zeros(2)
        for Z in (1, 3):
            nv = 0.15 * K["p"] / Z
            d = np.pi * K["p"] / 2 * (rate({**K, "slabs": K["slabs"] + [(-Z, nv, E, None)]}, T) - base) / nv
            out["%s, charge %d" % (n, Z)] = {"T_K": T, "defects (1e12 cm^-2)": r3(nv * 100), "centres at the limit per defect": [r3(v) for v in d], "per charge": [r3(v / Z) for v in d]}
            print(n, Z, out["%s, charge %d" % (n, Z)], flush=True)
            json.dump(all_, open(OUT, "w"), indent=1)
    return out


if __name__ == "__main__":
    out = json.load(open(OUT)) if os.path.exists(OUT) else {}
    for k in sys.argv[1:] or ("pairs", "taken", "bound", "strength", "counts"):
        out[k] = globals()[k]()
        json.dump(out, open(OUT, "w"), indent=1)
        if k in ("pairs", "counts"):
            print(json.dumps(out[k], indent=1))
