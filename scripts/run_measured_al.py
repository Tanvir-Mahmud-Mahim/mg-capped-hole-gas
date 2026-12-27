"""The Al profile that was measured in a sister sample of X4 and X5, and the scattering it causes.

T. Zhang et al. (Fundam. Res. 5, 2901 (2025)) grew X1 to X5 as one series and measured the elements across X2 by X-ray spectroscopy in an electron microscope (data/al_profile_zhangt2025.json).
fit: the profile as a barrier (x_b) with two thin AlN layers of the nominal thickness (1 nm below, 1.5 nm on top, their Al fraction free), exponential tails on all four sides, and one blur (Gaussian, rms s) for the whole picture.
   The side facing the GaN channel below is as sharp as the blur, so the blur is known. The tail on the side of the p-GaN, where the holes sit, is then lam long (10 to 90 % width lam ln 9), for every blur that fits.
scatter: X4 and X5 (and X2) solved again with this profile without the blur (fixed charge, band edges and holes together, 150 K, barrier Mg set to give the measured density), alloy scattering in centres at the quantum limit as in
   run_al_mixing.py, against the small centres that are missing (warm_share.json). Nothing is fitted to the transport data.
sisters: the same for X2, where the profile was measured, and X3. Their Hall densities (5.2 and 4.3e13 cm^-2 at 90 K) are more than twice what the stack can hold, so the density is the calculated one with as much Mg in the barrier as in the cap.
   Needed: all scattering at that density, pi p / (2 g_Drude), with g measured at 90 K, the thermal part (X3: results/warm_share.json; X2 gets less mobile on cooling, so none to the published vibrations) and the same estimate of the quantum effects.
   Given: Al (range as above) and, in X2, the neutral Mg of the cap among the holes, Eq. (1) of the Letter times 0.7 to 1.3.
sims: the Al signal of mass spectrometry (SIMS) in B, C and D of H. Zhang et al. (Appl. Phys. Lett. 128, 202106 (2026), data/al_sims_zhang2026.json) rises exponentially on the side of the cap. The blur of the method can only make this rise
   slower, so its length is an upper limit for a tail of the Al there.
Limits: the profile is of X2, whose p-GaN was grown right on the AlN, not of X4 or X5; the picture averages over the foil (less than 80 nm thick), so it cannot tell mixed Al from steps.
usage: python3 scripts/run_measured_al.py [fit scatter sisters sims] -> results/measured_al.json (about 5 min)"""
import json
import os
import sys

import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
R, DATA = os.path.join(HERE, "..", "results"), os.path.join(HERE, "..", "data")
OUT = os.path.join(R, "measured_al.json")
r3 = lambda v: float("%.3g" % v)  # noqa: E731
H = 0.02
U = np.arange(-3, 37, H)


def read():
    d = json.load(open(os.path.join(DATA, "al_profile_zhangt2025.json")))
    return np.array(d["position_nm"]), np.array(d["Al_fraction"])


def shape(p, xb):
    """Al fraction without blur. p: lower layer (fraction, edge, tail up into the barrier), upper layer (fraction, edge, tail down into the barrier, tail lam up into the p-GaN), tail of the lower layer down into the channel"""
    x1, z1, lb, x2, z2, la, lam, l1 = p
    e = lambda d, L: np.exp(np.clip(d / max(L, 1e-3), -60, 0))  # noqa: E731
    low = np.where(U < z1, x1 * e(U - z1, l1), np.where(U < z1 + 1.0, x1, xb + (x1 - xb) * e(z1 + 1.0 - U, lb)))
    top = np.where(U < z2, xb + (x2 - xb) * e(U - z2, la), np.where(U < z2 + 1.5, x2, x2 * e(z2 + 1.5 - U, lam)))
    return np.where(U < 12, low, top)


def blur(f, s):
    k = np.arange(-6 * s, 6 * s + H, H)
    w = np.exp(-k * k / 2 / s / s)
    return np.convolve(f, w / w.sum(), "same")


def fit_all():
    z, x = read()
    xb = float(np.median(x[(z > 9) & (z < 17)]))
    p, out = [0.6, 4.1, 0.3, 0.6, 20.5, 0.7, 1.0, 0.05], {}
    for s in (0.3, 0.4, 0.45, 0.5, 0.55, 0.6, 0.7):
        f = least_squares(lambda q: np.interp(z, U, blur(shape(q, xb), s)) - x, p, bounds=([0.2, 3, 0, 0.2, 18, 0, 0, 0], [1, 5.5, 3, 1, 22.5, 3, 3, 1]))
        p = list(f.x)
        out["blur %g nm" % s] = {"rms misfit": r3(np.sqrt(np.mean(f.fun ** 2))), "parameters": [r3(v) for v in f.x], "tail towards the holes, 10 to 90 % (nm)": r3(f.x[6] * np.log(9)),
                                 "tail towards the channel below, 10 to 90 % (nm)": r3(f.x[7] * np.log(9))}
    return {"Al fraction of the barrier": r3(xb), **out}


def stack(n, par, xb, nb):
    """stack of run_spacer_series.GASES with the measured profile: 0.1 nm layers from 4 nm below to 8 nm above the upper edge of the thin AlN layer (z = 0)"""
    import run_al_mixing  # noqa: F401  (its layer() keeps the Al fraction)
    import run_spacer_series as S
    from holegas import build as B
    from holegas.stack import Structure
    kw, _ = S.GASES[n]
    f = shape(par, xb)
    x = lambda h: float(np.interp(par[4] + 1.5 + h, U, f))  # noqa: E731
    uid = kw.get("t_uid", 0.0)
    ea = lambda v: 0.17 + v * (0.51 - 0.17)  # noqa: E731
    L = [B.layer("buffer", 250.0, 0.0, "BFV"), B.layer("barrier", kw["t_bar"] + 1.5 - 4.0, xb, "BFV", Na=nb, Ea=ea(xb))]
    for i in range(120):
        h = -4.0 + (i + 0.5) * 0.1
        L.append(B.layer("al%d" % i, 0.1, x(h), "BFV", **(dict(Na=nb, Ea=ea(x(h))) if h < -1.5 else dict(Na=kw["Na_p"], Nd=0.07 * kw["Na_p"]) if h > uid else {})))
    if uid > 8:
        L.append(B.layer("uid", uid - 8.0, 0.0, "BFV"))
    L.append(B.layer("p-GaN", kw["t_p"] - max(8.0 - uid, 0), 0.0, "BFV", Na=kw["Na_p"], Nd=0.07 * kw["Na_p"]))
    top = 250.0 + kw["t_bar"] + 1.5
    s = Structure(L, phi_B=2.2, dz=0.1, T=150.0, quantum_window=(225.0, top + uid + 15.0), n_states=30, classical_outside=True, holes=True)
    s.z_bot, s.z_top = 250.0, top
    s.x_al = np.array([L[i]._x for i in s.idx])
    r = s.solve(tol=1e-5, max_outer=400, hook=B.field_lowered_levels(s))
    return s, r, B.sheets(s, r)["p2DHG"]


def scatter():
    import run_al_mixing as am
    import run_spacer_series as S
    fits = json.load(open(OUT))["fit"]
    xb, left = fits["Al fraction of the barrier"], json.load(open(os.path.join(R, "warm_share.json")))["left"]
    hid = json.load(open(os.path.join(R, "spacer_series.json")))["steps"]
    out = {}
    for n in ("X4", "X5"):
        for b in ("blur 0.45 nm", "blur 0.3 nm", "blur 0.7 nm"):
            par, goal, lo, hi = fits[b]["parameters"], S.GASES[n][1], 1e18, 8e19
            for _ in range(9):
                nb = np.sqrt(lo * hi)
                s, r, p = stack(n, par, xb, nb)
                if abs(p / goal - 1) < 0.03:
                    break
                lo, hi = (nb, hi) if p < goal else (lo, nb)
            w = r["p_quantum"] / (r["p_quantum"].sum() * s.dz)
            I = float((s.x_al * (1 - s.x_al) * w ** 2).sum() * s.dz)
            h = hid[n]["alloy rate left if hidden"]
            N = [am.centres(I, 1.87, 0.6) * h, am.centres(I, 1.87, 0.6), am.centres(I, 1.87, 0.7), am.centres(I, 1.87, 0.8)]
            m = left[n]["missing small centres (1e12 cm^-2)"]
            z = r["z"] - s.z_top
            out["%s, %s" % (n, b)] = {"barrier Mg (cm^-3)": r3(nb), "holes over measured": r3(p / goal), "converged": bool(r["converged"]), "mean height of the holes (nm)": r3((z * w).sum() * s.dz),
                                      "Al fraction where the holes are, mean": r3((s.x_al * w).sum() * s.dz), "centres (1e12 cm^-2), U = 0.6 eV hidden, 0.6, 0.7, 0.8": [r3(v) for v in N], "missing (1e12 cm^-2)": m,
                                      "share": [r3(N[0] / m[1]), r3(N[3] / m[0])]}
            if b == "blur 0.45 nm":
                k = (z > -4) & (z < 10)
                out["%s, %s" % (n, b)]["profile: height, Al fraction, holes per nm"] = [[r3(v) for v in a[k][::2]] for a in (z, s.x_al, w)]
            print(n, b, {k: v for k, v in out["%s, %s" % (n, b)].items() if "profile" not in k}, flush=True)
    return out


def sisters():
    import phonons
    import run_al_mixing as am
    import run_spacer_series as S
    fits, out = json.load(open(OUT))["fit"], {}
    f3 = [v["thermal share at 90 K"] for v in json.load(open(os.path.join(R, "warm_share.json")))["fits"]["X3"].values()]
    for n in ("X2", "X3"):
        s, r, p = stack(n, fits["blur 0.45 nm"]["parameters"], fits["Al fraction of the barrier"], 4.1e19)
        w = r["p_quantum"] / (r["p_quantum"].sum() * s.dz)
        I = float((s.x_al * (1 - s.x_al) * w ** 2).sum() * s.dz)
        al = [am.centres(I, 1.87, 0.6) * 0.58, am.centres(I, 1.87, 0.7), am.centres(I, 1.87, 0.8)]                      # hidden part as in X4
        neutral = float((np.clip(s.Na - np.nan_to_num(r["Na_ionized"]), 0, None) * w).sum() * s.dz) * 1e-6
        mg = 1e-12 * neutral * 10 * 0.29e-7 / 2                                                                              # pi p / (2 g) with Eq. (1)
        Rm, hall = S.X[n]["T_R_p_mu"][0][1:3]
        th = [min(f3), max(f3)] if n == "X3" else [0.0, phonons.resistance(p, 90.0) / Rm]
        g = [S.H_E2 / Rm / (1 - t) + q for t, q in zip(th, (0.51, 0.95))]
        need = [np.pi * p * 1e-12 / 2 / v for v in g[::-1]]
        out[n] = {"holes, calculated and Hall (1e12 cm^-2)": [r3(p / 1e12), r3(hall / 1e12)], "Al (1e12 cm^-2), low, U = 0.7 eV, high": [r3(v) for v in al], "neutral Mg": [r3(0.7 * mg), r3(mg), r3(1.3 * mg)],
                  "together": [r3(al[0] + 0.7 * mg), r3(al[1] + mg), r3(al[2] + 1.3 * mg)], "all scattering that is needed": [r3(v) for v in need]}
        print(n, out[n], flush=True)
    return out


def sims():
    out = {}
    for n, rows in json.load(open(os.path.join(DATA, "al_sims_zhang2026.json")))["samples"].items():
        r = [v for v in rows if v["decades below the top"] >= 0.6]
        x = [v["decades below the top"] * np.log(10) for v in r]
        lam = {side: abs(float(np.polyfit(x, [v[side] for v in r], 1)[0])) for side in ("cap side", "channel side")}
        out[n] = {"longest tail towards the holes: length, 10 to 90 % (nm)": [r3(lam["cap side"]), r3(lam["cap side"] * np.log(9))], "channel side, length (nm)": r3(lam["channel side"])}
        print(n, out[n])
    return out


if __name__ == "__main__":
    o = json.load(open(OUT)) if os.path.exists(OUT) else {}
    for k in sys.argv[1:] or ("fit", "scatter", "sisters", "sims"):
        o[k] = {"fit": fit_all, "scatter": scatter, "sisters": sisters, "sims": sims}[k]()
        json.dump(o, open(OUT, "w"), indent=1)
        if k == "fit":
            print(json.dumps(o[k], indent=1))
