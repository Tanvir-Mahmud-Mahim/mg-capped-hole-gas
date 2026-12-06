"""Mg inside a metallic hole gas as a screened charge, not a hydrogen-like atom.

Inside the gas the holes screen charge over 1/q_TF = a_B/2 = 0.14 nm (0.145), shorter than the acceptor
radius (0.29 to 0.41 nm). The Mg there is then better described as a charge -e screened by the gas
itself (as hydrogen in a metal is a screened proton) than as an isolated neutral acceptor. Its
screening cloud must hold one hole: in two dimensions the Friedel sum rule reads
    Delta N = (2/pi) sum_m delta_m(E_F)        (spin included, m from -inf to inf)
summed over the occupied bands, so if the s wave carries the screening, delta_0 is near pi/2,
the quantum limit of scattering.

For each sample, each Mg at height z0 in the gas region (the neutral Mg of gas_profiles.py, so
that nothing is counted twice; the ionized barrier Mg below stays in run_charged_sc.py) gives the
holes the potential
    u(q, z0) = - e^2 / (2 eps q) * F(q, z0) / eps(q),  F(q, z0) = int |psi(z)|^2 exp(-q |z - z0|) dz,
with the static two-band dielectric function eps(q) = 1 + (q_s / q) F_cc(q) (each band screening
fully below its 2 k_F, reduced above as in scatter2d.py) and F_cc the self form factor of the same
computed profile. Exact partial waves (transport.phase_shifts), transport cross section per band,
rate 1/tau = v_k sum_z0 N(z0) dz sigma_tr(z0). Also reported: the strength of the strongest centre
(sigma_tr k / 4) and the Friedel sum (2/pi) sum_m delta_m over both bands for a centre at the
hole centroid (1 means exactly one hole screens the Mg); and the same strength with the potential
scaled to make the Friedel sum exactly 1.
usage: python3 scripts/run_screened_mg.py [sample] -> results/screened_mg.json (merged per sample)"""
import json
import os
import sys

import numpy as np
from scipy.optimize import brentq
from scipy.special import j0

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
sys.path.insert(0, HERE)
from holegas import transport as T  # noqa: E402
from holegas.prb import scatter2d as S  # noqa: E402
from holegas.prb.constants import HBAR, M0, PI, Q  # noqa: E402
from gas_profiles import profile, SAMP  # noqa: E402

R = os.path.join(HERE, "..", "results")
SH = json.load(open(os.path.join(R, "sixband_shares.json")))
OUT = os.path.join(R, "screened_mg.json")
EPS0, ER = 8.8541878128e-12, 10.4
H_E2 = 2 * PI * HBAR / Q ** 2
QG = np.linspace(1e6, 40e9, 1200)                 # 1/m
RG = T.R_GRID
CASES = {"Zheng B": False, "Zheng C": False, "Zheng D": False, "Zheng D AlN below": True,
         "Zheng E / Ng": False, "Patelli 860C": False}


def r3(x):
    return float("%.3g" % x)


def dielectric(q, bands, fcc):
    pol = 0.0
    for bd in bands:
        kf = S.fermi_wavevector(bd["n_s_cm2"])
        m = bd["m_over_m0"] * M0
        pol += m / (PI * HBAR ** 2) * (1.0 if q <= 2 * kf else 1.0 - np.sqrt(1.0 - (2 * kf / q) ** 2))
    return 1.0 + Q ** 2 * pol / (2 * ER * EPS0 * q) * fcc


def potential(zm, wn, z0, bands, fcc_q):
    """Real-space hole potential energy (J) of a charge -e at height z0 (nm)."""
    F = np.array([np.trapezoid(wn * np.exp(-q * np.abs(zm - z0 * 1e-9)), zm) for q in QG])
    u = -Q ** 2 / (2 * ER * EPS0 * QG) * F / np.array([dielectric(q, bands, f) for q, f in zip(QG, fcc_q)])
    out = np.empty(len(RG))
    for i0 in range(0, len(RG), 500):
        rr = RG[i0:i0 + 500]
        out[i0:i0 + 500] = np.trapezoid((QG * u)[None, :] * j0(np.outer(rr, QG)), QG, axis=1) / (2 * PI)
    return out


def run(key):
    name = key.replace(" AlN below", "")
    pr = profile(name, CASES[key])
    z, w, n0, dz = pr["z"], pr["w"], pr["n0"], pr["dz"]
    p = SAMP[name]["p2DHG"]
    sh = SH[name]
    lh = sh["light_share"]
    bands = [{"n_s_cm2": (1 - lh) * p, "m_over_m0": sh["m_heavy"]}]
    if lh > 1e-3:
        bands.append({"n_s_cm2": lh * p, "m_over_m0": sh["m_light"]})
    sel = (z > -4) & (z < 8)
    zm, wn = z[sel] * 1e-9, w[sel] * 1e9                    # m, 1/m (normalized over the window)
    wn = wn / np.trapezoid(wn, zm)
    # self form factor of the computed profile
    Zi, Zj = np.meshgrid(zm, zm, indexing="ij")
    W2 = np.outer(wn, wn)
    fcc_q = np.array([np.trapezoid(np.trapezoid(W2 * np.exp(-q * np.abs(Zi - Zj)), zm, axis=1), zm) for q in QG])
    zc = float(np.trapezoid(zm * wn, zm) * 1e9)
    # Mg heights: neutral Mg of the profile in the gas region (P3: cap side only, as in run_neutral_2d.py)
    lo = 0.0 if name == "Patelli 860C" else -3.0
    z0s = np.arange(lo + 0.25, 4.0, 0.5)
    rows, rates = [], np.zeros(len(bands))
    for z0 in z0s:
        m_ = (z > z0 - 0.25) & (z <= z0 + 0.25)
        nsheet = float(n0[m_].sum() * dz * 1e14)               # cm^-2 in this 0.5 nm slice
        V = potential(zm, wn, z0, bands, fcc_q)
        strengths = []
        for i, bd in enumerate(bands):
            k = S.fermi_wavevector(bd["n_s_cm2"])
            mk = bd["m_over_m0"] * M0
            d = T.phase_shifts(k, mk, RG, V, m_max=15)
            st = T.sigma_tr(k, d)
            rates[i] += HBAR * k / mk * nsheet * 1e4 * st
            strengths.append(st * k / 4)
        rows.append({"z0_nm": r3(z0), "Mg_sheet_cm2": r3(nsheet), "strength_heavy": r3(strengths[0])})
        print(key, rows[-1], flush=True)
    g = sum(bd["n_s_cm2"] * 1e4 * Q ** 2 / (bd["m_over_m0"] * M0 * r) for bd, r in zip(bands, rates)) * H_E2
    # Friedel sum for a centre at the centroid, linear screening, and with the sum rule enforced
    Vc = potential(zm, wn, zc, bands, fcc_q)

    def friedel(lam):
        tot = 0.0
        for bd in bands:
            k = S.fermi_wavevector(bd["n_s_cm2"])
            d = T.phase_shifts(k, bd["m_over_m0"] * M0, RG, lam * Vc, m_max=15)
            tot += (2 / PI) * (d[0] + 2 * np.sum(d[1:]))
        return tot
    f1 = friedel(1.0)
    k0 = S.fermi_wavevector(bands[0]["n_s_cm2"])
    d1 = T.phase_shifts(k0, bands[0]["m_over_m0"] * M0, RG, Vc, m_max=15)
    try:
        lam = brentq(lambda l: friedel(l) - 1.0, 0.2, 1.5, xtol=2e-3)
        dl = T.phase_shifts(k0, bands[0]["m_over_m0"] * M0, RG, lam * Vc, m_max=15)
        s_rule = T.sigma_tr(k0, dl) * k0 / 4
    except ValueError:
        lam, s_rule = float("nan"), float("nan")
    return {"hole_centroid_nm": r3(zc), "g_screened_Mg": r3(g), "Mg_in_window_cm2": r3(sum(r["Mg_sheet_cm2"] for r in rows)),
            "strength_at_centroid_linear": r3(T.sigma_tr(k0, d1) * k0 / 4), "delta0_at_centroid": r3(d1[0]),
            "friedel_sum_linear": r3(f1), "potential_scale_for_sum_rule": r3(lam),
            "strength_at_centroid_sum_rule": r3(s_rule), "by_height": rows}


if __name__ == "__main__":
    keys = sys.argv[1:] or list(CASES)
    for key in keys:
        res = run(key)
        out = json.load(open(OUT)) if os.path.exists(OUT) else {}
        out[key] = res
        json.dump(out, open(OUT, "w"), indent=1)
        print(key, {k: v for k, v in res.items() if k != "by_height"}, flush=True)
