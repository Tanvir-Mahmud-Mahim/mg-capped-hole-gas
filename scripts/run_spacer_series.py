"""Hole gases with undoped GaN between them and the Mg: what does the distance to the cap Mg change?

Zhang T. et al., Fundam. Res. 5, 2901 (2025) measured five gases down to 90 K (data/samples.json, 'Zhang T 2025', read from their Fig. 2): X1, without extra AlN; X2 to X5, with 1.5 nm AlN and
0, 5, 10 and 15 nm of undoped GaN below the Mg-doped cap. With the gases of Shao et al. (S, 10 nm) and Pardon et al. (Pa, 20 nm) these are gases whose cap Mg is out of reach.
1. data: g, the temperature of the lowest resistance of every gas against its g, rise of the Hall density, slope of 1/mobility with T against that of the published phonons (phonons.py).
2. density: the model of the Supplement (150 K, field-lowered Mg level) for a uniform Mg in the barrier; the most it can hold with the Mg of the cap everywhere in the barrier, also in the AlN.
3. charged: g of the charged centres alone, exact states (run_quantum_uneven.py scatter), barrier Mg set to give the measured density, both ways to put in the thickness of the gas; the small centres
   that would still be missing (run_missing_count.count), with the same estimate of the quantum effects as for B and C.
4. steps: g of the alloy disorder (part of the holes inside the AlGaN; the AlN has none) and rms height of steps, counted with the fixed charge that moves with them (run_steps.py), that would close the gap that
   the charged centres and the alloy leave, for step sizes of 1.5 to 4 nm.
Not known and left out: Mg that diffuses into the undoped layer, and donors in it.
usage: python3 scripts/run_spacer_series.py [data density charged steps] -> results/spacer_series.json (about 1 h)"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "src"))
import phonons  # noqa: E402

R = os.path.join(HERE, "..", "results")
OUT = os.path.join(R, "spacer_series.json")
SAMP = json.load(open(os.path.join(HERE, "..", "data", "samples.json")))
X = SAMP["Zhang T 2025"]
H_E2 = 25812.807
r3 = lambda v: float("%.3g" % v)  # noqa: E731
XK = dict(x_bar=0.15, t_bar=15.0, t_p=70.0, Na_p=4.1e19)
AL = dict(x_interlayer=1.0, t_interlayer=1.5, interlayer_below=False)
GASES = {"X1": ({**XK}, 8.9e12), "X2": ({**XK, **AL}, 5.2e13), "X3": ({**XK, **AL, "t_uid": 5.0}, 4.3e13), "X4": ({**XK, **AL, "t_uid": 10.0}, 2.1e13), "X5": ({**XK, **AL, "t_uid": 15.0}, 8.1e12),
         "S": (dict(x_bar=0.35, t_bar=15.0, t_p=60.0, Na_p=1e19, t_uid=10.0), 1.3e13), "Pa": (dict(x_bar=0.20, t_bar=20.0, t_p=30.0, Na_p=3e19, t_uid=20.0), 5e12)}
READ = {"X4": (90.0, 10510.0), "X5": (90.0, 15650.0), "S": (77.0, 10200.0), "Pa": (77.0, 52000.0)}


def solve(kw, nb, nil=0.0, T=150.0):
    from holegas import build as B
    kw = dict(kw)
    if "x_interlayer" in kw:
        kw["Na_interlayer"] = nil
    st = B.stack(T=T, t_buf=250.0, Na_bar=nb, **kw)
    r = st.solve(tol=1e-5, max_outer=400, hook=B.field_lowered_levels(st))
    return st, r, B.sheets(st, r)["p2DHG"]


def matched(lab):
    """barrier Mg (cm^-3) that gives the measured density"""
    kw, p = GASES[lab]
    lo, hi = 3e17, 6e19
    for _ in range(14):
        nb = np.sqrt(lo * hi)
        st, r, q = solve(kw, nb)
        if abs(q / p - 1) < 0.02:
            break
        lo, hi = (nb, hi) if q < p else (lo, nb)
    return nb, st, r, q


def lowest():
    """temperature of the lowest resistance (range that the points allow) and g there"""
    rt = json.load(open(os.path.join(HERE, "..", "data", "zhang2026_fig3b_RT_digitized.json")))
    pt = SAMP["Patelli_SI_tables"]
    w = SAMP["Wang 2026"]["RT_20_100K_every_5K"] + [[v[0], 1 / (phonons.E * v[1] * v[2])] for v in SAMP["Wang 2026"]["Hall_T_p_mu"] if v[0] > 105]      # above 100 K from density and mobility, their Fig. 4(h)
    cur = {**{n: rt[n] for n in "BCDE"}, "P1": pt["pristine"], "P2": pt["780C"], "P3": pt["860C"], "P4": pt["900C"], "Wa": w, **{n: [v[:2] for v in X[n]["T_R_p_mu"]] for n in ("X1", "X2", "X3", "X4", "X5")}}
    out = {}
    for n, c in cur.items():
        c = np.array([v for v in c if v[1] is not None])
        c = c[np.argsort(c[:, 0])]
        i = int(np.argmin(c[:, 1]))
        near = c[c[:, 1] < 1.015 * c[i, 1], 0]                        # within the scatter of the points
        out[n] = {"g": r3(H_E2 / c[i, 1]), "T_K": c[i, 0], "within 1.5 %": [near.min(), near.max()], "coldest point": c[0, 0], "still falling": bool(i == 0)}
    return out


def data():
    out = {"lowest resistance": lowest()}
    for n in ("X1", "X2", "X3", "X4", "X5"):
        a = np.array([[np.nan if u is None else u for u in v] for v in X[n]["T_R_p_mu"]])
        im, T = 1 / a[:, 3], a[:, 0]
        s = T <= 126
        out[n] = {"g_90K": r3(H_E2 / a[0, 1]), "mobility_90K": r3(a[0, 3]), "Hall 90 K over 198 K": r3(a[0, 2] / a[-1, 2]) if a[-1, 2] == a[-1, 2] else None,
                  "R p e mu, 90 to 138 K": [r3(v) for v in a[:5, 1] * a[:5, 2] * a[:5, 3] * phonons.E],
                  "slope of 1/mu, 90 to 126 K (1e-4 Vs/cm^2/K)": r3(np.polyfit(T[s], im[s], 1)[0] * 1e4),
                  "published phonons, same": r3((phonons.bg(a[0, 2], 126) / phonons.mu_warm(a[0, 2], 126) - phonons.bg(a[0, 2], 90) / phonons.mu_warm(a[0, 2], 90)) / 36 * 1e4)}
    q = lambda T: phonons.bg(4.86e13, T) / phonons.mu_warm(4.86e13, T)  # noqa: E731
    out["undoped GaN/AlN, 1/mu(77 K) - 1/mu(20 K) (1e-3)"] = {"measured (54.2 and 85 cm^2/Vs, Chaudhuri et al. 2021)": r3((1 / 54.2 - 1 / 85) * 1e3), "published phonons": r3((q(77) - q(20)) * 1e3)}
    return out


def density():
    out = {}
    for n in ("X1", "X2", "X3"):
        kw, p = GASES[n]
        out[n] = {"measured": p, "most, cap Mg in the AlGaN": r3(solve(kw, 4.1e19)[2])}
        if "x_interlayer" in kw:
            out[n]["most, cap Mg in the AlGaN and AlN"] = r3(solve(kw, 4.1e19, 4.1e19)[2])
        print(n, out[n], flush=True)
    for n in ("X4", "X5", "S", "Pa"):
        nb, _, _, q = matched(n)
        out[n] = {"measured": GASES[n][1], "barrier Mg that gives it (cm^-3)": r3(nb), "model": r3(q)}
        print(n, out[n], flush=True)
    return out


def kernel(n):
    """as run_quantum_uneven.kernel, for a stack of this file"""
    _, st, r, _ = matched(n)
    p = GASES[n][1] * 1e-14
    z, dz = r["z"] - st.z_top, st.dz
    w = r["p_quantum"] / (r["p_quantum"].sum() * dz)
    s = w > 1e-6 * w.max()
    zg, wg = z[s], w[s] / w[s].sum()
    near = np.abs(z) < 40
    zz, na, nd = z[near], np.clip(np.nan_to_num(r["Na_ionized"][near] * 1e-27), 0, None) * dz, np.clip(np.nan_to_num(st.Nd[near] * 1e-27), 0, None) * dz
    q = np.concatenate([[1e-4], np.linspace(5e-3, 6.0, 260)])
    E = np.array([[wg @ np.exp(-k * np.abs(z0 - zg)) for z0 in zz] for k in q])
    F = np.array([wg @ np.exp(-k * np.abs(zg[:, None] - zg[None, :])) @ wg for k in q])
    slabs = []
    for c, sgn in ((np.where(zz < 0, na, 0), 1), (np.where(zz >= 0, na, 0), 1), (nd, -1)):
        if c.sum() <= 0:
            continue
        cum = np.minimum((np.cumsum(c) / c.sum() * 12).astype(int), 11)
        for b in range(12):
            i = cum == b
            if c[i].sum() > 0:
                slabs.append((sgn, float(c[i].sum()), E[:, i] @ c[i] / c[i].sum(), None))
    import run_ion_spread as sp
    return {"p": p, "kF": np.sqrt(2 * np.pi * p), "q": q, "F": F, "slabs": slabs, "x": sp.xc_length(p)}


NAMES = ("X4", "X5", "S", "Pa")


def charged(ns=8):
    from multiprocessing import Pool

    import run_missing_count as mc
    import run_quantum_uneven as Q
    out = {}
    for n in NAMES:
        K0, g = kernel(n), {}
        for way, c in (("thick", 1.0), ("thick pair", Q.PAIR)):
            K = Q.thick(K0, c)
            with Pool(2) as pool:
                r = np.array(pool.map(Q.scatter_job, [(K, READ[n][0], s, True) for s in range(ns)], chunksize=1))
            a, cl = r[:, 0].mean(0), r[:, 1].mean(0)
            g[way] = [r3(v) for v in 1 / (1 / a - 1 / cl)]
        p, (T, Rm) = GASES[n][1], READ[n]
        rp = phonons.resistance(p, T)
        gm = H_E2 / (Rm - rp)
        lo, hi = min(min(v) for v in g.values()), max(max(v) for v in g.values())
        dr = [gm + 0.51, gm + 0.95]
        N = mc.count(p * 1e-12, dr, (lo, hi))
        out[n] = {"T_K": T, "g measured": r3(H_E2 / Rm), "phonon share of R": r3(rp / Rm), "Drude g without phonons": [r3(v) for v in dr], "g of charged centres alone": g,
                  "neutral Mg that Eq. (1) would need (1e19 cm^-3)": [r3(np.pi * p / (10 * 0.29e-7 * v) / 1e19) for v in dr[::-1]],
                  "missing small centres at the quantum limit (1e12 cm^-2)": [r3(v) for v in N]}
        print(n, out[n], flush=True)
    return out


def steps():
    import run_budget_xc as bx
    import run_ion_spread as sp
    import run_steps as rs
    from holegas import materials as MM
    old = json.load(open(OUT))
    ch, out, m = old["charged"], {}, 1.87                                      # heavy-hole mass in the plane of D, E, P3 (1.85 to 1.89, sixband_shares.json)
    for n in NAMES:
        kw = GASES[n][0]
        st, r, _ = solve(kw, old["density"][n]["barrier Mg that gives it (cm^-3)"])
        x, p = kw.get("x_interlayer", kw["x_bar"]), GASES[n][1] * 1e-14
        z = r["z"] - st.z_top + st.dz / 2
        c = (z > -6) & (z < 14)
        z, U = z[c], -1e3 * r["Ev"][c]
        off, s = -1e3 * MM.alloy(x)["Ev"], abs(MM.sheet_charge_cm2(x)) * 1e-14
        w = rs.subbands(z, U, rs.MZ, 1)[1][:, 0] ** 2
        dz = z[1] - z[0]
        al = (z < -kw["t_interlayer"]) if "x_interlayer" in kw else (z < 0)
        i4 = float((w[al] ** 2).sum() * dz * 1e9)
        ga = [bx.g_alloy(p, m, kw["x_bar"], i4, u) for u in (0.8, 0.6)]
        k = w > 1e-6 * w.max()
        zg, wg = z[k], w[k] / w[k].sum()
        h = bx.left_over((zg, wg), p)
        g = [v for t in ch[n]["g of charged centres alone"].values() for v in t]
        lo, hi = bx.par(min(g), ga[0]), bx.par(max(g), ga[1] / h)
        d = ch[n]["Drude g without phonons"]
        inv = [max(1 / max(d) - 1 / lo, 0), max(1 / min(d) - 1 / hi, 0)]
        q = rs.waves(p)
        xc = sp.thick_field(zg, wg, p)
        W, _ = rs.element(z, U, off, s, p, m, q, xc=xc)
        g1 = {L: rs.g_steps(W, q, p, m, L) for L in rs.LS}
        var = {"exponential correlation": {L: rs.g_steps(W, q, p, m, L, "exp") for L in rs.LS}}
        for t, a, b in (("fixed charge +20 %", 1, 1.2), ("fixed charge -20 %", 1, 0.8), ("wall +20 %", 1.2, 1), ("wall -20 %", 0.8, 1)):          # as run_steps.py
            w1 = rs.element(z, U + (a - 1) * off * (z < 0), a * off, b * s, p, m, q, xc=xc)[0]
            var[t] = {L: rs.g_steps(w1, q, p, m, L) for L in rs.LS}
        out[n] = {"Al fraction at the holes": x, "fixed charge (cm^-2)": r3(s * 1e14), "wall (meV)": r3(off), "g of alloy": [r3(v) if v < 1e6 else None for v in ga], "alloy rate left if hidden": r3(h),
                  "g of charges and alloy": [r3(lo), r3(hi)], "over Drude g": [r3(lo / max(d)), r3(hi / min(d))], "g for 0.26 nm": {"%g nm" % L: r3(v / 0.26 ** 2) for L, v in g1.items()},
                  "height that closes the gap (nm)": {"%g nm" % L: [r3(np.sqrt(v * i)) for i in inv] for L, v in g1.items()},
                  "variants, height (nm)": {t: {"%g nm" % L: [r3(np.sqrt(v * i)) for i in inv] for L, v in g.items()} for t, g in var.items()}}
        print(n, json.dumps(out[n]), flush=True)
    return out


if __name__ == "__main__":
    o = json.load(open(OUT)) if os.path.exists(OUT) else {}
    for part in (sys.argv[1:] or ["data", "density", "charged", "steps"]):
        o[part] = {"data": data, "density": density, "charged": charged, "steps": steps}[part]()
        json.dump(o, open(OUT, "w"), indent=1)
    print(json.dumps(o["data"], indent=0)[:6000])
