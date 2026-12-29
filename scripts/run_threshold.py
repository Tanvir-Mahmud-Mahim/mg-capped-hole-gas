"""At which gate voltage does the hole channel switch off, and how much does Mg shift it?

The density model of the papers (Schroedinger and Poisson, src/holegas, Mg level in the barrier lowered by the local field) with a gate on top: Al2O3 (17 nm, relative permittivity 9) on the GaN that is left under the gate.
The surface potential is stepped, the drop over the oxide follows from the field at the surface, and the gate voltage is V = OFFSET - (E_c - E_F at the surface) - drop. OFFSET (metal work function minus electron affinity of GaN, and charge at the
oxide, 0.34 V per 1e12 cm^-2) is not known. For Ti on GaN without such charge it is about 0.2 V. It is the same for every thickness of one series, so differences do not depend on it. Threshold: straight line through the hole density from 1 to 4e12 cm^-2, continued to zero (0.5 to 2e12 as a check).
measured: Chowdhury et al., IEEE Electron Device Lett. 40, 1036 (2019), Fig. 5(a): 70 nm GaN with 3e19 cm^-3 Mg on 15 nm Al0.2Ga0.8N, etched to 9, 15 and 21 nm under the gate, threshold -1, 2 and 5 V. Hole density 4e12 cm^-2 (capacitance, 15 nm).
   Two numbers of the wafer were not measured: Mg in the barrier and in the last nanometres of the cap. map: both are varied. In the gases B to E the SIMS profiles give 3.7 to 13e12 cm^-2 and 2.5 to 6 times less than the nominal doping.
usage: python3 scripts/run_threshold.py [map fit vary second third fourth fifth] -> results/threshold.json (about 1 h on two cores)"""
import json
import os
import sys
import warnings
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
from holegas import build as B  # noqa: E402

warnings.filterwarnings("ignore")
OUT = os.path.join(HERE, "..", "results", "threshold.json")
E0, TOX, EOX, XB, TB, T = 8.8541878e-14, 17.0, 9.0, 0.2, 15.0, 300.0             # F/cm, nm, -, Al share, nm, K
OFFSET = 0.2
MEASURED = {9.0: -1.0, 15.0: 2.0, 21.0: 5.0}
CAPS, BARS, TS = (1e15, 5e18, 8e18, 1.2e19), (0.0, 1e12, 2e12, 3e12, 4e12, 6e12), (9.0, 15.0, 21.0)
r3 = lambda v: None if v is None or not np.isfinite(v) else float("%.3g" % v)  # noqa: E731


def point(a):
    """-> gate voltage without offset, holes (cm^-2), holes within 4 nm of the barrier. o: other values of xb, tb, tox, eox, consts, uid (undoped GaN between barrier and the Mg-doped part)"""
    t, cap, bar, phi, o = a
    tb, uid, top = o.get("tb", TB), o.get("uid", 0.0), o.get("al05", 0.0)              # al05: part of t that is undoped Al0.05GaN, on top
    t = t - top
    s = B.stack(x_bar=o.get("xb", XB), t_bar=tb, t_p=t - uid, t_uid=uid, Na_p=cap, Na_bar=bar / (tb * 1e-7), T=T, phi_B=phi, t_buf=150.0, win_above=min(15.0, t - uid - 0.3), Nd_buf=5e16, consts=o.get("consts", "BFV"), **({"t_pp": top, "Na_pp": 1e15, "x_pp": 0.05} if top else {}), **({"x_interlayer": 1.0, "t_interlayer": o["aln"]} if "aln" in o else {}))
    r = s.solve(tol=3e-5, max_outer=300, hook=B.field_lowered_levels(s) if bar else None)
    h = s.dz * 1e-7
    F = (3 * r["Ec"][-1] - 4 * r["Ec"][-2] + r["Ec"][-3]) / (2 * h)                 # dE_c/dz at the surface (eV/cm)
    p = (r["p_quantum"] + r["p_classical"]) * 1e-6
    near = (r["z"] >= s.z_top) & (r["z"] <= s.z_top + 4)
    return -(phi + s.eps[-1] * 1e-2 * F / (o.get("eox", EOX) * E0) * o.get("tox", TOX) * 1e-7), float(p.sum() * h), float(p[near].sum() * h)


def curve(t, cap, bar, pool, **o):
    v = np.array(pool.map(point, [(t, cap, bar, f, o) for f in np.linspace(0.0, 3.75, 41)]))
    return v[np.argsort(-v[:, 0])]


def threshold(v, lo=1e12, hi=4e12):
    V, p = v[:, 0], np.maximum.accumulate(v[:, 1])
    if p.min() > lo or p.max() < 1.3 * lo:
        return None
    g = np.linspace(lo, min(hi, 0.98 * p.max()), 12)
    s, c = np.polyfit(np.interp(g, p, V), g, 1)
    return -c / s + OFFSET


def map_():
    o = {}
    with Pool(2) as P:
        for cap in CAPS:
            for bar in BARS:
                k = "cap %.2g cm^-3, barrier %.2g cm^-2" % (0 if cap < 1e16 else cap, bar)
                c = [curve(t, cap, bar, P) for t in TS]
                near = [float(np.interp(3e12, np.maximum.accumulate(v[:, 1]), v[:, 2] / v[:, 1])) if v[:, 1].max() > 3e12 else None for v in c]
                o[k] = {"threshold (V) for 9, 15, 21 nm": [r3(threshold(v)) for v in c], "the same from 0.5 to 2e12": [r3(threshold(v, 5e11, 2e12)) for v in c],
                        "share of the holes within 4 nm of the barrier at 3e12": [r3(n) for n in near], "most holes calculated (1e12)": [r3(v[:, 1].max() / 1e12) for v in c]}
                print(k, o[k], flush=True)
    return o


def fit():
    """finer around the measured steps, offset free; then the same wafer with no Mg in the GaN under the gate"""
    o, m = {}, np.array([MEASURED[t] for t in TS])
    with Pool(2) as P:
        for cap in (3e18, 5e18, 6.5e18, 8e18, 1e19, 3e19):
            for bar in (3e12, 4e12, 5e12, 6e12):
                v = np.array([threshold(curve(t, cap, bar, P)) or np.nan for t in TS])
                d = m - v
                o["cap %.2g, barrier %.2g" % (cap, bar)] = {"threshold (V), offset 0.2 V": [r3(q) for q in v], "steps (V), measured 3.0 and 3.0": [r3(q) for q in np.diff(v)], "best offset (V)": r3(d.mean() + OFFSET), "rms with it (V)": r3(np.sqrt(np.mean((d - d.mean()) ** 2)))}
                print(cap, bar, o["cap %.2g, barrier %.2g" % (cap, bar)], flush=True)
    return o


def vary():
    """other inputs for one good pair (cap 5e18, barrier 4e12), and without Mg in the GaN"""
    o = {}
    with Pool(2) as P:
        for lab, q in {"as used": {}, "Al 0.18": {"xb": 0.18}, "Al 0.22": {"xb": 0.22}, "oxide 8": {"eox": 8.0}, "other polarization constants": {"consts": "HSE"}}.items():
            for cap in (5e18, 1e15):
                o["%s, %s" % (lab, "cap 5e18" if cap > 1e16 else "no Mg in the GaN")] = w = [r3(threshold(curve(t, cap, 4e12, P, **q))) for t in TS]
                print(lab, cap, w, flush=True)
    return o


def second():
    """Chowdhury et al., IEDM 2020: 20 nm undoped GaN and 20 nm GaN with 1e19 Mg (nominal) under the gate, 20 nm Al0.2GaN, 30 nm Al2O3, gate length 0.2 um, threshold -0.5 V. With the nominal Mg the model fails by far"""
    o = {}
    with Pool(2) as P:
        for bar in (0.0, 1e12, 2e12):
            for cap in (1e15, 1e18, 2e18, 4e18) + ((1e19,) if bar == 0 else ()):
                o["cap %.2g, barrier %.2g" % (0 if cap < 1e16 else cap, bar)] = w = r3(threshold(curve(40.0, cap, bar, P, uid=20.0, tb=20.0, tox=30.0)))
                print(cap, bar, w, flush=True)
    return o


def third():
    """X. Zhang et al., ISPSD 2026: 5 nm undoped GaN under the gate, 2 nm AlN, 15 nm Al0.2GaN, 20 nm Al2O3, Ti/TiN gate, threshold -1.5 V (straight line through the current). No Mg in the GaN here, so only the Mg in the barrier (not measured) and the offset are open.
    X. Zhang et al., IEEE Trans. Electron Devices 73, 3417 (2026): 5 nm undoped GaN and up to 5 nm undoped Al0.05GaN (taken as GaN) on 2 nm AlN, 23 nm AlGaN (share not given, 0.2 assumed), 20 nm oxide, -0.5 V at 10 uA/mm (another definition)"""
    o = {}
    with Pool(2) as P:
        for lab, t, tb in (("5 nm GaN, 15 nm barrier", 5.0, 15.0), ("10 nm GaN, 15 nm barrier", 10.0, 15.0), ("10 nm GaN, 23 nm barrier", 10.0, 23.0)):
            for bar in (0.0, 2e12, 4e12, 6e12, 8e12):
                c = curve(t, 1e15, bar, P, tb=tb, tox=20.0, aln=2.0)
                o["%s, Mg in the barrier %.2g" % (lab, bar)] = w = [r3(threshold(c)), r3(threshold(c, 5e11, 2e12))]
                print(lab, bar, w, r3(c[:, 1].min() / 1e12), flush=True)
    return o


def fourth():
    """Beckmann et al., IEEE J. Electron Devices Soc. 11, 248 (2023), Table 1 and Fig. 7: nominally undoped GaN (20 nm grown, then 14 nm with Mg, etched) on a relaxed Al0.29GaN buffer, so NO second GaN below the barrier and no charge there that balances that of the interface.
    21.2, 18.0, 14.8, 11.6 nm left: 3.8, 0.9, -0.8, -2.3 V (at 10 uA/mm). Without a gate they find more holes than undoped GaN should give, and ascribe it to Mg that diffused in.
    Estimate by hand (all charge in sheets, gate at the point where the holes vanish): dV/dt = e sigma / eps_GaN + e N (t / eps_GaN + t_ox / eps_ox), sigma the charge of the interface, N negative charge per volume in the GaN."""
    from holegas import materials as M
    e, e0, t, V = 1.602177e-19, 8.8541878e-14, np.array([21.2, 18.0, 14.8, 11.6]), np.array([3.8, 0.9, -0.8, -2.3])
    a0 = M.A_LAT["GaN"] + 0.29 * 0.85 * (M.A_LAT["AlN"] - M.A_LAT["GaN"])
    o = {"measured slope between neighbours (V/nm)": [r3(v) for v in -np.diff(V) / -np.diff(t)]}
    m, slope = (t[1:] + t[:-1]) / 2, np.abs(np.diff(V) / np.diff(t))
    for c in ("BFV", "HSE"):
        s = abs(M.alloy(0.29, c, a_sub=a0)["P"] - M.alloy(0.0, c, a_sub=a0)["P"]) / e * 1e-4                 # C/m^2 -> 1/cm^2
        own = e * s / (10.4 * e0) * 1e-7
        o["charge of the interface, constants " + c] = {"sigma (1e13 cm^-2)": r3(s / 1e13), "slope from it alone (V/nm)": r3(own), "charge in the GaN that gives the rest (1e18 cm^-3)": [r3((q - own) * 1e7 * e0 / (e * (x / 10.4 + 10 / 9) * 1e-7) / 1e18) for q, x in zip(slope, m)]}
    print(o)
    return o


def fifth():
    """X. Zhang et al., IEEE Electron Device Lett. 47, 712 (2026), Fig. 5: undoped layers under the gate, 5 nm GaN and up to 5 nm Al0.05GaN on 2 nm AlN and 23 nm AlGaN (share not given), 15 nm AlON (relative permittivity not given, 8 taken), Ti/TiN gate.
    10, 7 and 5 nm left: 0.5, 0.4 and -0.6 V (at 10 uA/mm). The doped GaN is grown on top of the Al0.05GaN, so Mg has 10 nm to go to reach the holes. Only the steps are compared, the offset is open"""
    o = {"measured (V) at 5, 7, 10 nm": [-0.6, 0.4, 0.5]}
    with Pool(2) as P:
        for lab, q in {"Al 0.2": {}, "Al 0.25": {"xb": 0.25}, "Al 0.2, Al0.05GaN taken as GaN": {"plain": 1}}.items():
            for bar in (0.0, 4e12) if lab == "Al 0.2" else (0.0,):
                w = []
                for t in (5.0, 7.0, 10.0):
                    d = {k: v for k, v in q.items() if k != "plain"}
                    if t > 5 and "plain" not in q:
                        d["al05"] = t - 5.0
                    w.append(r3(threshold(curve(t, 1e15, bar, P, tb=23.0, tox=15.0, eox=8.0, aln=2.0, **d))))
                o["%s, Mg in the barrier %.2g" % (lab, bar)] = w
                print(lab, bar, w, flush=True)
    # the outer face of Al0.05GaN carries a fixed negative charge that a GaN face does not have; if nothing compensates it, the voltage at 7 and 10 nm is higher by
    from holegas import materials as M
    c = abs(M.alloy(0.05)["P"] - M.alloy(0.0)["P"]) * 1e-4                               # C/cm^2
    o["charge of the outer face of Al0.05GaN (1e12 cm^-2), shift (V)"] = [r3(c / 1.602177e-19 / 1e12), r3(c * 15e-7 / (8 * E0))]
    return o


if __name__ == "__main__":
    out = json.load(open(OUT)) if os.path.exists(OUT) else {}
    for part in sys.argv[1:] or ("map", "fit", "vary", "second", "third", "fourth", "fifth"):
        out[part] = {"map": map_, "fit": fit, "vary": vary, "second": second, "third": third, "fourth": fourth, "fifth": fifth}[part]()
        json.dump(out, open(OUT, "w"), indent=1)
