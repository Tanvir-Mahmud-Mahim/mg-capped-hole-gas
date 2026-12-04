"""Disorder budget of the Mg-capped hole gases with the Mg measured at the interface.

For each sample the low-temperature (Drude) conductance g = sigma/(e^2/h) is computed for each
kind of scatterer alone and for all known ones together:
  - ionized Mg in the barrier and charged centres in the gas (ionized Mg and compensating donors):
    band mobilities from the exact partial-wave calculation with the self-consistent profiles
    (results/charged_sc.json, run_charged_sc.py);
  - neutral Mg on both sides of the interface: exact 2D partial waves for hydrogen-like targets
    in the thin gas (results/neutral_2d.json, run_neutral_2d.py), for acceptor radii of 0.29 and
    0.41 nm; Erginsoy's rate (s = 1, N0 = N_int - N_D) is kept for comparison;
  - alloy disorder in the AlGaN (the holes reach into the barrier): 1/tau = m Omega U^2 x(1-x)
    int_AlGaN |psi|^4 dz / hbar^3, Omega = sqrt(3) a^2 c / 4 per cation, U = 0.6 or 0.8 eV
    (the AlN/GaN valence-band offset, 0.70 +- 0.24 eV, Martin et al. 1996);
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
NEU = json.load(open(os.path.join(HERE, "..", "results", "neutral_2d.json")))
A_KEYS = {"lo": "from E_A 0.41 nm", "hi": "hydrogenic 0.29 nm"}   # lo = more scattering (lower g)
U_ALLOY = {"lo": 0.8, "hi": 0.6}
SAMP = json.load(open(os.path.join(HERE, "..", "data", "samples.json")))
CH = json.load(open(os.path.join(R, "charged_sc.json")))
SH = json.load(open(os.path.join(R, "sixband_shares.json")))
NAMES = ["Zheng B", "Zheng C", "Zheng D", "Zheng D AlN below", "Zheng E / Ng", "Patelli 860C"]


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


def alloy_rate(bands, x, i4):
    """Alloy-disorder rate (1/s) per band for U = 1 eV; scale by U^2."""
    a, c = 0.3189e-9, (1 - x) * 0.5185e-9 + x * 0.4982e-9
    om = np.sqrt(3) * a * a * c / 4
    return [b["m_over_m0"] * M0 * om * Q ** 2 * x * (1 - x) * i4 / HBAR ** 3 for b in bands]


def g_of(bands, rates):
    return sum(b["n_s_cm2"] * 1e4 * Q ** 2 / (b["m_over_m0"] * M0 * r) for b, r in zip(bands, rates)) * H_E2


def erginsoy(bands, n0_cm3, s):
    return [s * 20 * n0_cm3 * 1e6 * (A0 * ER / b["m_over_m0"]) * HBAR / (b["m_over_m0"] * M0) for b in bands]


out = {}
for name in NAMES:
    base = name.replace(" AlN below", "")
    s = SAMP[base]
    p = s["p2DHG"]
    g_meas = H_E2 / s["R_low"]
    bands = bands_of(base, p)
    nb = len(bands)
    r_bar = rates_from_mu(CH[name]["mu_barrier"][:nb], bands)
    r_cmp = rates_from_mu(CH[name]["mu_cap_charged"][:nb], bands)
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
    nk = NEU[name]
    i4 = nk["int_psi4_AlGaN_per_m"]
    ra1 = alloy_rate(bands, nk["x_al"], i4)
    row["share_in_AlGaN"] = nk["share_in_AlGaN"]
    rn_e = erginsoy(bands, n0, 1)
    row["g_erginsoy_s1"] = g_of(bands, rn_e)
    for lab in ("lo", "hi"):
        r_n = nk[A_KEYS[lab]]["rates_per_band"][:nb]
        r_a = [U_ALLOY[lab] ** 2 * v for v in ra1]
        row["g_neutral_" + lab] = g_of(bands, r_n)
        row["g_alloy_" + lab] = g_of(bands, r_a)
        r_known = [a + b + c + d for a, b, c, d in zip(r_bar, r_cmp, r_n, r_a)]
        row["g_known_" + lab] = g_of(bands, r_known)
        if nb == 2:
            row["r_neutral_" + lab] = (bands[0]["m_over_m0"] * r_n[0]) / (bands[1]["m_over_m0"] * r_n[1])
            row["r_alloy"] = (bands[0]["m_over_m0"] * ra1[0]) / (bands[1]["m_over_m0"] * ra1[1])
            mus = [1 / (b["m_over_m0"] * rr) for b, rr in zip(bands, r_known)]
            row["r_known_" + lab] = mus[1] / mus[0]
        for lam in (1.5e-9, 2.0e-9):
            r1 = ir_rate(bands, p, 1e-9, lam)
            row["g_IR_D0.3_L%.1f" % (lam * 1e9)] = g_of(bands, [x * 0.09 for x in r1])
            kk = "Delta_needed_%s_L%.1f" % (lab, lam * 1e9)
            if row["g_known_" + lab] <= g_meas:
                row[kk] = 0.0
                continue
            lo, hi = 0.0, 5.0
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                g = g_of(bands, [a + mid ** 2 * b for a, b in zip(r_known, r1)])
                lo, hi = (mid, hi) if g > g_meas else (lo, mid)
            row[kk] = 0.5 * (lo + hi)
            if nb == 2:
                tot = [a + row[kk] ** 2 * b for a, b in zip(r_known, r1)]
                mus = [1 / (b["m_over_m0"] * rr) for b, rr in zip(bands, tot)]
                row["r_with_IR_%s_L%.1f" % (lab, lam * 1e9)] = mus[1] / mus[0]
    # lower limit: every neutral Mg within 3 nm of the interface (cap side only for P3) at the 2D
    # s-wave quantum limit 4 hbar / m, plus alloy disorder (U = 0.6 eV) and the charged centres, in a
    # heavy band holding all the holes (counting the light holes would only raise g)
    zz, n3 = np.array(nk["z_nm"]), np.array(nk["neutral_Mg_per_nm3"])
    lo_z = 0.0 if base == "Patelli 860C" else -3.0
    n2 = float(n3[(zz > lo_z) & (zz < 3)].sum() * (zz[1] - zz[0]) * 1e14)
    mh = bands[0]["m_over_m0"]
    r_lim = 4 * HBAR / (mh * M0) * n2 * 1e4 + 0.36 * ra1[0] + r_bar[0] + r_cmp[0]
    row["neutral_Mg_in_gas_cm2"] = n2
    row["g_quantum_limit"] = p * 1e4 * Q ** 2 / (mh * M0 * r_lim) * H_E2
    # factor on the neutral rates of both bands that would give the measured g
    for lab in ("lo", "hi"):
        r_n = nk[A_KEYS[lab]]["rates_per_band"][:nb]
        r_a = [U_ALLOY[lab] ** 2 * v for v in ra1]
        a_, b_ = 1.0, 1000.0
        for _ in range(80):
            f_ = np.sqrt(a_ * b_)
            gg = g_of(bands, [w1 + w2 + f_ * w3 + w4 for w1, w2, w3, w4 in zip(r_bar, r_cmp, r_n, r_a)])
            a_, b_ = (f_, b_) if gg > g_meas else (a_, f_)
        row["neutral_factor_needed_" + lab] = f_
    out[name] = row
    print("%-13s p=%.1e g_meas=%.2f | barrier %.1f comp %.1f neutral %.1f-%.1f (Erginsoy s=1 %.1f) alloy %.1f-%.1f "
          "(%.0f%% of holes in AlGaN) | known %.2f-%.2f | quantum limit %.2f | neutral x %.1f-%.1f | Delta needed (L=1.5) %.2f-%.2f nm"
          % (name, p, g_meas, row["g_barrier"], row["g_compensation"], row["g_neutral_lo"], row["g_neutral_hi"],
             row["g_erginsoy_s1"], row["g_alloy_lo"], row["g_alloy_hi"], 100 * row["share_in_AlGaN"],
             row["g_known_lo"], row["g_known_hi"], row["g_quantum_limit"], row["neutral_factor_needed_lo"],
             row["neutral_factor_needed_hi"], row["Delta_needed_lo_L1.5"], row["Delta_needed_hi_L1.5"]),
          flush=True)
json.dump(out, open(os.path.join(R, "budget.json"), "w"), indent=1)
