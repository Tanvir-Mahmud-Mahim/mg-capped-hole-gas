"""Disorder budget of the Mg-capped hole gases with the Mg measured at the interface.

For each sample the low-temperature (Drude) conductance g = sigma/(e^2/h) is computed for each
kind of scatterer alone and for all known ones together:
  - ionized Mg in the barrier and charged compensation centres in the gas: band mobilities
    from the exact partial-wave calculation (results/g_breakdown.json);
  - neutral Mg in the gas: Erginsoy rate 1/tau = s 20 N0 a_B hbar / m per band, with
    N0 = N_int - N_D, N_int the Mg read from SIMS at the interface (data/samples.json),
    N_D = 1.4e18 cm^-3 the compensating donors fitted by Ng et al. (2023), s = 1, 2 or 4
    (s = 2 for the shallower real Mg level; carrying the 3D cross section into the thin gas
    with the Born rule multiplies the rate by pi/(k_F w), 2 to 4 here);
  - interface roughness (Gaussian, height Delta, correlation length Lambda) with the same
    two-band screening, effective field e p / (2 eps): the Delta needed for the known
    scatterers plus roughness to give the measured g is reported for Lambda = 1.5 and 2 nm.
Bands: heavy and light shares and masses from results/sixband_shares.json.
usage: python3 scripts/run_budget.py -> results/budget.json
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
from holegas.prb import scatter2d as S  # noqa: E402
from holegas.prb.constants import HBAR, M0, PI, Q  # noqa: E402

EPS0, ER, A0 = 8.8541878128e-12, 10.4, 0.0529177e-9
H_E2 = 2 * PI * HBAR / Q ** 2
N_D = 1.4e18                     # cm^-3, Ng et al. 2023 fit
R = os.path.join(HERE, "..", "results")
SAMP = json.load(open(os.path.join(HERE, "..", "data", "samples.json")))
BD = json.load(open(os.path.join(R, "g_breakdown.json")))
SH = json.load(open(os.path.join(R, "sixband_shares.json")))
NAMES = ["Zheng B", "Zheng C", "Zheng D", "Zheng E / Ng", "Patelli 860C"]


def bands_of(name, p):
    sh = SH[name]
    lh = sh["light_share"]
    out = [{"n_s_cm2": (1 - lh) * p, "m_over_m0": sh["m_heavy"]}]
    if lh > 1e-3:
        out.append({"n_s_cm2": lh * p, "m_over_m0": sh["m_light"] or 0.45})
    return out


def rates_from_mu(mus, bands):
    return [Q / (b["m_over_m0"] * M0 * mu * 1e-4) for mu, b in zip(mus, bands)]


def ir_rate(bands, p, delta, lam):
    """Interface-roughness transport rate (1/s) of each band, two-band static screening."""
    b_fh = S.fang_howard_b(p, 0.0, 1.88, ER)
    F = Q * p * 1e4 / (2 * ER * EPS0)
    th = np.linspace(1e-4, 2 * PI - 1e-4, 3001)
    out = []
    for bd in bands:
        k = S.fermi_wavevector(bd["n_s_cm2"])
        m = bd["m_over_m0"] * M0
        q = 2 * k * np.sin(th / 2)
        eps = np.array([S.dielectric(qq, bands, ER, b_fh) for qq in q])
        f = (1 - np.cos(th)) * PI * delta ** 2 * lam ** 2 * np.exp(-q ** 2 * lam ** 2 / 4) * (Q * F) ** 2 / eps ** 2
        out.append((m / (2 * PI * HBAR ** 3)) * np.trapezoid(f, th))
    return out


def g_of(bands, rates):
    return sum(b["n_s_cm2"] * 1e4 * Q ** 2 / (b["m_over_m0"] * M0 * r) for b, r in zip(bands, rates)) * H_E2


def erginsoy(bands, n0_cm3, s):
    return [s * 20 * n0_cm3 * 1e6 * (A0 * ER / b["m_over_m0"]) * HBAR / (b["m_over_m0"] * M0) for b in bands]


out = {}
for name in NAMES:
    s = SAMP[name]
    p = s["p2DHG"]
    g_meas = H_E2 / s["R_low"]
    bands = bands_of(name, p)
    nb = len(bands)
    r_bar = rates_from_mu(BD[name]["barrier Mg only (exact)"]["mu"][:nb], bands)
    r_cmp = rates_from_mu(BD[name]["compensation only"]["mu"][:nb], bands)
    n0 = max(s["N_Mg_interface"] - N_D, 0.0)
    row = {"p": p, "g_meas": g_meas, "N_int": s["N_Mg_interface"], "N0": n0,
           "g_barrier": g_of(bands, r_bar), "g_compensation": g_of(bands, r_cmp)}
    if nb == 2:                     # light/heavy mobility ratio for each kind of scatterer alone
        mh, ml = bands[0]["m_over_m0"], bands[1]["m_over_m0"]
        ri = ir_rate(bands, p, 1e-9, 1.5e-9)
        row["r_IR"] = (mh * ri[0]) / (ml * ri[1])
        row["r_barrier"] = (mh * r_bar[0]) / (ml * r_bar[1])
        rn = erginsoy(bands, n0, 1)
        row["r_neutral"] = (mh * rn[0]) / (ml * rn[1])
    for sf in (1, 2, 4):
        r_n = erginsoy(bands, n0, sf)
        row["g_neutral_s%d" % sf] = g_of(bands, r_n)
        r_known = [a + b + c for a, b, c in zip(r_bar, r_cmp, r_n)]
        row["g_known_s%d" % sf] = g_of(bands, r_known)
        for lam in (1.5e-9, 2.0e-9):
            r1 = ir_rate(bands, p, 1e-9, lam)             # rates scale as Delta^2
            row["g_IR_D0.3_L%.1f" % (lam * 1e9)] = g_of(bands, [x * 0.09 for x in r1])
            if nb == 2:
                mus = [1 / (b["m_over_m0"] * rr) for b, rr in zip(bands, r_known)]
                row["r_known_s%d" % sf] = mus[1] / mus[0]
            if row["g_known_s%d" % sf] <= g_meas:
                row["Delta_needed_s%d_L%.1f" % (sf, lam * 1e9)] = 0.0
                continue
            lo, hi = 0.0, 5.0
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                g = g_of(bands, [a + mid ** 2 * b for a, b in zip(r_known, r1)])
                lo, hi = (mid, hi) if g > g_meas else (lo, mid)
            row["Delta_needed_s%d_L%.1f" % (sf, lam * 1e9)] = 0.5 * (lo + hi)
            if nb == 2:                 # mobility ratio once roughness closes the gap
                dl = 0.5 * (lo + hi)
                tot = [a + dl ** 2 * b for a, b in zip(r_known, r1)]
                mus = [1 / (b["m_over_m0"] * rr) for b, rr in zip(bands, tot)]
                row["r_with_IR_s%d_L%.1f" % (sf, lam * 1e9)] = mus[1] / mus[0]
    out[name] = row
    print("%-13s p=%.1e g_meas=%.2f N_int=%.1e | barrier %.1f comp %.1f neutral %.1f-%.1f IR(0.3nm,1.5) %.1f "
          "known %.2f-%.2f (s=4: %.2f) | Delta needed (L=1.5) %.2f-%.2f nm"
          % (name, p, g_meas, s["N_Mg_interface"], row["g_barrier"], row["g_compensation"], row["g_neutral_s2"],
             row["g_neutral_s1"], row["g_IR_D0.3_L1.5"], row["g_known_s2"], row["g_known_s1"], row["g_known_s4"],
             row["Delta_needed_s2_L1.5"], row["Delta_needed_s1_L1.5"]), flush=True)
json.dump(out, open(os.path.join(R, "budget.json"), "w"), indent=1)
