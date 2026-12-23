"""The rise of the Hall density on cooling, gas by gas, against the causes proposed for it.

Data: Hall densities of B to E at the plotted points of Fig. 3(c) of Zhang et al., Appl. Phys. Lett. 128, 202106
(2026), read on the embedded 300 dpi image (T = (x - 625.5)/0.8763 K, log10 p = 13 - (y - 662)/190; one row is
1.2 %); sheet resistances from read_zhang_fig3b.py; sample A (almost no hole gas, the same 90 nm cap with
3e19 cm^-3 Mg as B) at its two coldest points; P1 to P4 from the printed tables of Patelli et al.
1. Split of the resistance into Hall density and Hall mobility for all eight gases.
2. Supply: the Hall density at 20 K against the Mg in the barrier, which supplies the holes.
3. A parallel path (Zhang et al.: hopping in the cap): the sheet conductance it needs if it gives no Hall voltage,
   against the conductance of sample A; and the Hall mobility it needs if it conducts no better than sample A.
4. Patches of density p(r) (mean p, rms fraction s) with local conductance g(p, T) and local Hall coefficient
   1/(e p), solved on a numerical resistor network. B, C (and D as a test): the energy edge of run_mobility_edge.py
   with E_c fixed (E_F and g_D are both proportional to p at fixed scatterers), fitted to R and the Hall density
   together from 30 K up (hopping, left out, matters below). The stuck holes count in the local Hall density: in a
   localized 2D electron gas the Hall coefficient stays near 1/(e n) (Johnson and Jiang, Phys. Rev. B 48, 2823
   (1993)). If they gave no Hall voltage the Hall density would fall on cooling, against the data. Checks: s fixed at
   the value of random charged centres (run_extra_checks.py), no patches, another distribution (gamma), one (kl)_c
   and s for both gases, other and larger networks. D, E and P1 to P4: the theory of run_full_interaction.py with
   effective-medium formulas (good for small s; checked against the network).
usage: python3 scripts/run_hall_patches.py [--metals] -> results/hall_patches.json (about 40 minutes)"""
import json
import os
import sys
from multiprocessing import Pool

import numpy as np
from scipy.optimize import brentq, least_squares
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.stats import gamma, norm

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_mobility_edge as me  # noqa: E402

R = os.path.join(HERE, "..", "results")
H_E2, QE = 25812.807, 1.602176634e-19
RT = {k: dict(map(tuple, v)) for k, v in me.RT.items()}
S = me.SAMP
YB = {20: 734.5, 40: 750.0, 60: 758.5, 80: 761.0, 100: 762.5, 120: 761.5, 140: 760.5}
YC = {20: 676.0, 30: 690.7, 40: 702.0, 60: 714.0, 80: 720.0, 100: 723.0, 120: 724.7, 140: 724.0}
YD = {20: 619.3, 40: 634.0, 60: 643.0, 80: 652.3, 100: 657.3, 120: 660.0, 140: 662.3, 160: 664.0}
PH = {n: {T: 10 ** (13 - (y - 662) / 190) for T, y in d.items()} for n, d in (("B", YB), ("C", YC), ("D", YD))}
PH["E"] = {T: 1.2e13 for T in (20, 40, 60, 80, 100)}          # flat within the reading (text of Ng et al.: 1.2e13 below 200 K)
R_A = {80: 1.94e6, 100: 8.96e5}
NBR = {"A": 2.8e11, "B": 3.7e12, "C": 5.4e12, "D": 1.1e13, "E": 1.3e13}


def r3(x):
    return float("%.3g" % x)


def network(f_sigma, f_sxy, field, L):
    """Effective sigma_xx and sigma_xy (first order in B) of a periodic L x L network of cells.

    The Hall part is averaged with the local currents, <rho_xy (j1 x j2)>, rho_xy = sigma_xy/sigma^2. Up to v1.42.0 it was averaged with the
    local fields, <sigma_xy (E1 x E2)>. Both agree for fine cells, but the field jumps between cells of very different conductance while the
    current does not, so the old form gave a Hall density too low by up to 20 % when patches were only a few cells wide (test_network_hall)."""
    sg, sh = f_sigma(field), f_sxy(field)
    N = L * L
    idx = np.arange(N).reshape(L, L)
    gx = 2 / (1 / sg + 1 / np.roll(sg, -1, 0))                   # bond between (i,j) and (i+1,j)
    gy = 2 / (1 / sg + 1 / np.roll(sg, -1, 1))
    ip, jp = np.roll(idx, -1, 0), np.roll(idx, -1, 1)
    r = np.concatenate([idx.ravel(), ip.ravel(), idx.ravel(), ip.ravel(), idx.ravel(), jp.ravel(), idx.ravel(), jp.ravel()])
    c = np.concatenate([idx.ravel(), ip.ravel(), ip.ravel(), idx.ravel(), idx.ravel(), jp.ravel(), jp.ravel(), idx.ravel()])
    v = np.concatenate([gx.ravel(), gx.ravel(), -gx.ravel(), -gx.ravel(), gy.ravel(), gy.ravel(), -gy.ravel(), -gy.ravel()])
    A = coo_matrix((v, (r, c)), shape=(N, N)).tocsc()
    A[0, 0] += 1.0
    lu = splu(A, permc_spec="MMD_AT_PLUS_A", options={"SymmetricMode": True}, diag_pivot_thresh=0.0)
    J = []
    for g, ax in ((gx, 0), (gy, 1)):
        phi = lu.solve((np.roll(g, 1, ax) - g).ravel()).reshape(L, L)       # unit applied field along ax, V = -E x + phi
        J.append((gx * (phi - np.roll(phi, -1, 0) + (ax == 0)), gy * (phi - np.roll(phi, -1, 1) + (ax == 1))))
    sxx = np.sqrt(np.mean(J[0][0]) * np.mean(J[1][1]))             # a finite sample is slightly anisotropic: R_H = s_xy/(s_xx s_yy)
    cen = lambda e, ax: 0.5 * (e + np.roll(e, 1, ax))            # noqa: E731  current at the cell centre
    j1x, j1y, j2x, j2y = cen(J[0][0], 0), cen(J[0][1], 1), cen(J[1][0], 0), cen(J[1][1], 1)
    return sxx, np.mean(sh / sg ** 2 * (j1x * j2y - j1y * j2x))


def smooth_field(L, corr, seed):
    k = np.fft.fftfreq(L) * 2 * np.pi
    kx, ky = np.meshgrid(k, k, indexing="ij")
    z = np.fft.ifft2(np.fft.fft2(np.random.default_rng(seed).normal(size=(L, L))) * np.exp(-(kx ** 2 + ky ** 2) * corr ** 2 / 4)).real
    return (z - z.mean()) / z.std()


# lognormal density with mean 1 and rms fraction s, 61-point Gauss-Hermite
_Z, _W = np.polynomial.hermite_e.hermegauss(61)
_W = _W / _W.sum()


def densities(s):
    w = np.sqrt(np.log(1 + s * s))
    return np.exp(w * _Z - w * w / 2)


def effective(sig, sh):
    """Effective-medium conductance of a two-dimensional patchy gas and its Hall response to first order."""
    f = lambda lx: np.sum(_W * (sig - np.exp(lx)) / (sig + np.exp(lx)))  # noqa: E731
    se = np.exp(brentq(f, np.log(sig.min()) - 1, np.log(sig.max()) + 1))
    w = _W / (sig + se) ** 2
    return se, np.sum(w * sh) / np.sum(w)


def level_field(L, corr, seed, s, shape):
    """Density over its mean on the network: lognormal or gamma values with rms fraction s, smooth in space."""
    z = smooth_field(L, corr, seed)
    if shape == "gamma":
        u = gamma.ppf(np.clip(norm.cdf(z), 1e-9, 1 - 1e-9), 1 / s ** 2, scale=s ** 2) + 1e-6
    else:
        u = np.exp(np.sqrt(np.log(1 + s * s)) * z)
    return u / u.mean()


def patchy_edge_gas(gd, klc, s, EF, Ts, L=128, corr=8.0, seeds=range(1, 6), shape="lognormal", stuck_count=True):
    """R and Hall density over the mean density of a patchy gas with one energy edge, from the network."""
    q, Ec = np.geomspace(1e-3, 60, 400), klc * EF / gd
    X, Y = [], []
    fr = {T: np.maximum([me.frac(T, EF * a, Ec) for a in q], 1e-12) for T in Ts}
    for sd in seeds:
        u = level_field(L, corr, sd, s, shape)
        lu = np.log(np.clip(u, q[0], q[-1]))
        x_, y_ = [], []
        for T in Ts:
            f = np.exp(np.interp(lu, np.log(q), np.log(fr[T])))
            g = np.maximum(gd * u * f, 1e-9)
            sh = g ** 2 / u if stuck_count else g ** 2 / (u * f)
            a, b = network(lambda v: g, lambda v: sh, u, L)  # noqa: B023
            x_.append(np.log(a))
            y_.append(np.log(a * a / b))
        X.append(x_)
        Y.append(y_)
    return H_E2 / np.exp(np.mean(X, 0)), np.exp(np.mean(Y, 0))


EX = json.load(open(os.path.join(R, "extra_checks.json")))
KEY = {"B": "Zheng B", "C": "Zheng C", "D": "Zheng D"}


def gas_info(n, tmin):
    Ts = [T for T in PH[n] if tmin <= T <= 100]
    return (EX[KEY[n]]["subbands"]["EF_heavy_at_measured_p_meV"], Ts, np.array([RT[n][T] for T in Ts]),
            np.array([PH[n][T] / PH[n][100] for T in Ts]))


def fit(job):
    """Joint fit of R and of the Hall density over its 100 K value, 3 % reading error on each point.
    names: gases fitted together, with their own g_D and shared (kl)_c and s; sfix: None (s free) or a number."""
    lab, names, tmin, sfix, shape = job
    inf = {n: gas_info(n, tmin) for n in names}
    k = len(names)

    def res(p, **kw):
        s, r = sfix or np.exp(p[k + 1]), []
        for i, n in enumerate(names):
            EF, Ts, Rm, pm = inf[n]
            Rc, P = patchy_edge_gas(np.exp(p[i]), np.exp(p[k]), s, EF, Ts, shape=shape, **kw)
            r += list(np.log(Rc / Rm)) + list(np.log(P / P[-1] / pm)[:-1])
        return np.array(r) / 0.03
    x0 = [np.log({"B": 0.85, "C": 0.65, "D": 1.6}[n]) for n in names] + [np.log(1.3)] + ([] if sfix else [0.0])
    f = least_squares(res, x0, diff_step=1e-2, max_nfev=12)
    err = np.sqrt(np.diag(np.linalg.pinv(f.jac.T @ f.jac)))
    p, s = f.x, sfix or float(np.exp(f.x[k + 1]))
    out = {"T_min_K": tmin, "shape": shape, "s": r3(s), "s_error": 0 if sfix else r3(s * err[k + 1]), "klc": r3(np.exp(p[k])),
           "klc_error": r3(np.exp(p[k]) * err[k]), "chi2": r3(2 * f.cost), "n_points": len(f.fun), "n_parameters": len(p),
           "rms_ln": r3(np.sqrt(np.mean((0.03 * f.fun) ** 2))), "gases": {}}
    big = res(p, L=200, seeds=range(11, 15))
    out["rms_ln_other_larger_networks"] = r3(np.sqrt(np.mean((0.03 * big) ** 2)))
    for i, n in enumerate(names):
        EF, _, _, _ = inf[n]
        _, T0, Rm, pm = gas_info(n, 0)
        a = (np.exp(p[i]), np.exp(p[k]), s, EF, T0)
        Rc, P = patchy_edge_gas(*a, shape=shape)
        d = {"g_D": r3(a[0]), "T_K": T0, "R_over_measured": [r3(v) for v in Rc / Rm], "Hall_over_100K": [r3(v) for v in P / P[-1]],
             "Hall_over_100K_measured": [r3(v) for v in pm], "Hall_100K_over_mean_density": r3(P[-1])}
        if lab in ("B", "C"):
            tc = [20.0, 25.0, 30.0, 35.0, 40.0, 50.0, 60.0, 80.0, 100.0]
            Rt, Pt = patchy_edge_gas(*a[:4], tc, seeds=range(1, 4))
            _, Ps = patchy_edge_gas(*a[:4], [20.0, 40.0, 100.0], seeds=range(1, 4), stuck_count=False)
            d.update(curve_T=tc, curve_R=[r3(v) for v in Rt], curve_Hall=[r3(v) for v in Pt / Pt[-1]],
                     Hall_over_100K_at_20_40K_if_stuck_holes_give_none=[r3(v) for v in Ps[:2] / Ps[-1]])
        out["gases"][n] = d
    return lab, out


def metallic(s0):
    """Patches in the gases above g = 1: the theory of run_full_interaction.py at local density (E_F and g_D
    proportional to p). Hall change for the calculated spread s0, and the spread that would give the measured
    Hall rise together with what that spread does to g."""
    import run_full_interaction as rf
    import run_microscopic as rm
    th = json.load(open(os.path.join(R, "flat_line_test.json")))["theory"]["theory, t integral"]
    rise = {"D": PH["D"][20] / PH["D"][60], "P1": 1.14, "P2": 1.04, "P3": 1.09, "P4": 1.08}   # hall_temperature.json at 24 K
    out = {}
    for n in ("D", "E", "P1", "P2", "P3", "P4"):
        EF, KF, PD = rm.EF[n], rm.KF[n], rm.PDEN[n]
        T1, T2 = (20.0, 60.0) if n in "DE" else (24.0, 56.0)
        us, G = np.linspace(0.15, 4.0, 24), {}
        for T in (T1, T2):
            G[T] = []
            for u in us:
                rm.EF[n] = rf.EF[n] = EF * u
                rm.KF[n], rm.PDEN[n] = KF * u ** 0.5, PD * u
                G[T].append(H_E2 / rf.model_R(n, [T], th["g_D"][n] * u, th["F"], th["alpha_meV_nm"], mode="full")[0])
        rm.EF[n] = rf.EF[n] = EF
        rm.KF[n], rm.PDEN[n] = KF, PD

        def at(s, T):
            q = densities(s)
            g = np.exp(np.interp(np.log(q), np.log(us), np.log(np.maximum(G[T], 1e-6))))  # noqa: B023
            a, b = effective(g, g * g / q)
            return a, a * a / b

        def change(s):
            return at(s, T1)[1] / at(s, T2)[1]  # noqa: B023
        out[n] = {"T_K": [T1, T2], "s_calculated": r3(s0[n]), "Hall_change_percent": r3(100 * (change(s0[n]) - 1))}
        if n in rise and change(0.6) > rise[n]:
            s = brentq(lambda v: change(v) - rise[n], 0.02, 0.6)
            out[n].update(Hall_rise_measured=r3(rise[n]), s_needed=r3(s),
                          g_change_on_cooling_from_these_patches_percent=r3(100 * ((at(s, T1)[0] / at(1e-3, T1)[0]) / (at(s, T2)[0] / at(1e-3, T2)[0]) - 1)))
        elif n in rise:
            out[n].update(Hall_rise_measured=r3(rise[n]), Hall_rise_at_s_0p6=r3(change(0.6)))
    return out


def spread_above_g1():
    sP = {n: EX[k]["puddles"]["density_rms_cm2"] / EX[k]["p_cm2"] for n, k in (("D", "Zheng D"), ("E", "Zheng E / Ng"), ("P3", "Patelli 860C"))}
    sP.update({n: sP["P3"] for n in ("P1", "P2", "P4")})
    return sP


def main():
    out = {"Hall_density_cm2": {n: {str(T): r3(v) for T, v in d.items()} for n, d in PH.items()}}
    # check of the network: uniform gas, and small s against 1 + (k - 1) s^2
    k = 3.0
    q = np.exp(np.sqrt(np.log(1 + 0.01)) * smooth_field(96, 8.0, 5))
    q /= q.mean()
    sxx, sxy = network(lambda u: u ** k, lambda u: u ** (2 * k - 1), q, 96)
    out["network_check_k3_s0.1"] = {"network": round(sxx ** 2 / sxy, 4), "formula": round(1 + (k - 1) * np.var(q), 4)}
    # 1, 2: split and supply
    sp = {}
    for n in "BCDE":
        Ts = [T for T in PH[n] if T in RT[n]]
        pmin = min(PH[n].values())
        sp[n] = {"T_K": Ts, "Hall_density_over_lowest": [r3(PH[n][T] / pmin) for T in Ts],
                 "Hall_mobility_cm2Vs": [r3(1 / (QE * PH[n][T] * RT[n][T])) for T in Ts],
                 "Hall_density_20K_over_barrier_Mg": r3(PH[n][20] / NBR[n])}
    out["split"] = sp
    # 3: parallel path
    pp = {}
    gA = H_E2 / R_A[80]
    for n in "BCD":
        pmin = min(PH[n].values())
        rows = {}
        for T in [T for T in PH[n] if T <= 80 and T in RT[n]]:
            sig = H_E2 / RT[n][T]
            share = 1 - (pmin / PH[n][T]) ** 0.5
            sA = min(gA, 0.99 * sig)
            # R_H sigma^2 = (sigma - s)^2/(e p) + s mu_2 / unit: Hall mobility the path needs if s = sample A
            u = 1 / H_E2
            mu2 = ((sig * u) ** 2 / (QE * PH[n][T]) - ((sig - sA) * u) ** 2 / (QE * pmin)) / (sA * u)
            rows[str(T)] = {"g": r3(sig), "share_no_Hall": r3(share), "g_path_no_Hall": r3(share * sig),
                            "Hall_mobility_needed_if_as_sample_A_cm2Vs": r3(mu2)}
        pp[n] = rows
    out["parallel_path"] = {"g_sample_A_80K": r3(gA), "g_sample_A_100K": r3(H_E2 / R_A[100]), "gases": pp}
    # effective medium against the network, a strongly density-dependent case (k = 3, s = 0.3)
    q = densities(0.3)
    a, b = effective(q ** 3, q ** 5)
    v = []
    for sd in (1, 2, 3):
        u = np.exp(np.sqrt(np.log(1.09)) * smooth_field(128, 12.0, sd))
        x, y = network(lambda w: w ** 3, lambda w: w ** 5, u / u.mean(), 128)
        v.append(x * x / y)
    out["effective_medium_check_k3_s0.3"] = {"effective_medium": round(a * a / b, 3), "network": round(float(np.mean(v)), 3)}
    # 4: patches in B, C and D, R and Hall density fitted together
    s0 = {n: EX[KEY[n]]["puddles"]["density_rms_cm2"] / EX[KEY[n]]["p_cm2"] for n in KEY}
    out["s_from_charged_centres"] = {n: r3(v) for n, v in s0.items()}
    jobs = [("B", "B", 30, None, "lognormal"), ("C", "C", 30, None, "lognormal"), ("B and C shared", "BC", 30, None, "lognormal"),
            ("B gamma", "B", 30, None, "gamma"), ("C gamma", "C", 30, None, "gamma"), ("B from 20 K", "B", 20, None, "lognormal"),
            ("C from 20 K", "C", 20, None, "lognormal"), ("B s calculated", "B", 30, s0["B"], "lognormal"),
            ("C s calculated", "C", 30, s0["C"], "lognormal"), ("B no patches", "B", 30, 1e-3, "lognormal"),
            ("C no patches", "C", 30, 1e-3, "lognormal"), ("D", "D", 30, None, "lognormal"), ("D from 20 K", "D", 20, None, "lognormal")]
    out["patches"] = {}
    with Pool(os.cpu_count()) as pool:
        for lab, r in pool.imap_unordered(fit, jobs):
            out["patches"][lab] = r
            print(lab, json.dumps(r), flush=True)
    out["patches_above_g1"] = metallic(spread_above_g1())
    print(json.dumps(out["patches_above_g1"]))
    # Wu et al.: 1/(e mu R) from their Fig. 4(b), (c), read here (markers at 2, 10 and 100 K)
    out["Wu_density_from_mu_and_R"] = {str(T): r3(1 / (QE * mu * Rs)) for T, mu, Rs in ((2, 54, 6.3e5), (10, 53, 6.0e5), (100, 43, 1.8e5))}
    for kk in ("network_check_k3_s0.1", "effective_medium_check_k3_s0.3", "split", "parallel_path", "Wu_density_from_mu_and_R"):
        print(kk, json.dumps(out[kk]))
    json.dump(out, open(os.path.join(R, "hall_patches.json"), "w"), indent=1)


if __name__ == "__main__":
    if "--metals" in sys.argv:                                   # only the part above g = 1
        f = os.path.join(R, "hall_patches.json")
        o = json.load(open(f))
        o["patches_above_g1"] = metallic(spread_above_g1())
        print(json.dumps(o["patches_above_g1"]))
        json.dump(o, open(f, "w"), indent=1)
    else:
        main()
