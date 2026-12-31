"""Scattering of the holes by neutral Mg, computed for the real thin gas instead of Erginsoy's
three-dimensional formula.

1. Hole profile and neutral Mg along z for each sample (gas_profiles.py): self-consistent
   Schroedinger-Poisson with the SIMS cap profile and the barrier Mg level lowered by the local field.
   Neutral Mg = all Mg minus ionized Mg, on both sides of the interface. Also saved: the share of
   the holes in the AlGaN and int |psi|^4 over it, for alloy scattering (run_budget.py).
2. Each neutral Mg is the hydrogen-like target of results/neutral_model.json (singlet well and
   triplet step fitted to accurate electron-hydrogen phase shifts), scaled by an acceptor radius a*:
   0.29 nm (hydrogenic, m = 1.9, eps_r = 10.4) or 0.41 nm (e^2/(8 pi eps E_A) with E_A = 0.17 eV).
3. A centre at height z0 gives the holes the in-plane potential V2(rho) = int |psi(z)|^2 V3(...) dz
   (|psi|^2 = the normalized hole profile; one subband). Exact 2D phase shifts (variable phase,
   m = 0..5), transport cross section per spin channel, weighted 1/4 singlet + 3/4 triplet. Every
   cross section obeys the 2D unitarity limit, so a strong centre cannot exceed 4/k for m = 0.
4. Rate per band 1/tau = v_k sum_z0 N0(z0) dz sigma_tr(z0); conductance with the six-band shares.
   Compared with Erginsoy (s = 1) for N0 = N_int - N_D as used in run_budget.py.
usage: python3 scripts/run_neutral_2d.py ["Patelli 860C"] -> results/neutral_2d.json"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
from holegas import transport as T  # noqa: E402
from holegas.prb import scatter2d as S2  # noqa: E402
from holegas.prb.constants import HBAR, M0, PI, Q  # noqa: E402
sys.path.insert(0, HERE)
from gas_profiles import profile  # noqa: E402

R = os.path.join(HERE, "..", "results")
SAMP = json.load(open(os.path.join(HERE, "..", "data", "samples.json")))
SH = json.load(open(os.path.join(R, "sixband_shares.json")))
MOD = json.load(open(os.path.join(R, "neutral_model.json")))
H_E2 = 2 * PI * HBAR / Q ** 2
EPS0, M_H = 8.8541878128e-12, 1.9
N_D = 1.4e18                               # cm^-3, Ng et al. fit (for the Erginsoy comparison)
A_STAR = {"hydrogenic 0.29 nm": 0.2896, "from E_A 0.41 nm": 0.407}


def g5(a):
    return [float("%.5g" % v) for v in a]


def v2d(rho, z, w, z0, U, Rw):
    """In-plane potential (units of U) of a spherical well of radius Rw (nm) centred at z0."""
    out = np.zeros_like(rho)
    for i, rr in enumerate(rho):
        if rr >= Rw:
            continue
        h = np.sqrt(Rw * Rw - rr * rr)
        m = np.abs(z - z0) < h
        out[i] = U * np.trapezoid(w[m], z[m]) if m.sum() > 1 else U * w[np.argmin(np.abs(z - z0))] * 2 * h
    return out


def sigma_centre(k, m_kg, z, w, z0, a_nm, ha_J, born=False):
    tot = 0.0
    for spin, weight in (("singlet", 0.25), ("triplet", 0.75)):
        U, Rw = MOD[spin]["U_Ha"], MOD[spin]["R_a"] * a_nm
        rho = np.linspace(1e-4, Rw * 1.0001, 400)
        V = -v2d(rho, z, w, z0, U, Rw) * ha_J            # attractive for U > 0
        d = T.phase_shifts(k, m_kg, rho * 1e-9, V, m_max=5, born=born)
        tot += weight * T.sigma_tr(k, d)
    return tot


if __name__ == "__main__":
    out = {}
    cases = [("Zheng B", False), ("Zheng C", False), ("Zheng D", False), ("Zheng D", True), ("Zheng E / Ng", False),
             ("Patelli 860C", False)]
    if len(sys.argv) > 1:                       # only the gases named, the others stay as they are
        out = json.load(open(os.path.join(R, "neutral_2d.json")))
        cases = [c for c in cases if c[0] in sys.argv[1:]]
    for name, below in cases:
        key = name + (" AlN below" if below else "")
        pr = profile(name, below)
        z, w, n0, p_model, dz = pr["z"], pr["w"], pr["n0"], pr["p_model"], pr["dz"]
        s = SAMP[name]
        p = s["p2DHG"]
        sh = SH[name]
        lh = sh["light_share"]
        bands = [((1 - lh) * p, sh["m_heavy"])] + ([(lh * p, sh["m_light"])] if lh > 1e-3 else [])
        # P3: its SIMS profile shows Mg well into the AlGaN, so both sides count, as in the other gases
        # (up to 1.99.0 only the cap Mg counted for P3, at the full nominal doping)
        sel = (n0 > 1e-6) & (z > -6) & (z < 8)
        zs = z[sel][::2]
        ns = n0[sel][::2]
        step = 2 * dz
        am = pr["alloy_mask"]
        row = {"p_model": p_model, "neutral_Mg_sheet_cm2_within_gas": {}, "x_al": pr["x_al"],
               "share_in_barrier": float(w[z < 0].sum() * dz), "share_in_AlGaN": float(w[am].sum() * dz),
               "int_psi4_AlGaN_per_m": float((w[am] ** 2).sum() * dz * 1e9),
               "z_nm": g5(z[(z > -8) & (z < 10)]), "psi2_per_nm": g5(w[(z > -8) & (z < 10)]),
               "neutral_Mg_per_nm3": g5(n0[(z > -8) & (z < 10)])}
        for lab, (lo, hi) in (("barrier side", (-6, 0)), ("cap side 0-3 nm", (0, 3))):
            m = (zs > lo) & (zs <= hi)
            row["neutral_Mg_sheet_cm2_within_gas"][lab] = float(ns[m].sum() * step * 1e14)
        for alab, a in A_STAR.items():
            ha = HBAR ** 2 / (M_H * M0 * (a * 1e-9) ** 2)
            rates, rates_b, perc = [], [], []
            for n_b, m_b in bands:
                k = S2.fermi_wavevector(n_b)
                mk = m_b * M0
                sig = np.array([sigma_centre(k, mk, z, w, z0, a, ha) for z0 in zs])
                sig_b = np.array([sigma_centre(k, mk, z, w, z0, a, ha, born=True) for z0 in zs])
                v = HBAR * k / mk
                rates.append(v * np.sum(ns * 1e27 * step * 1e-9 * sig))
                rates_b.append(v * np.sum(ns * 1e27 * step * 1e-9 * sig_b))
                perc.append(float(np.max(sig) * k / 4))           # strongest centre / m=0 unitary limit
            g = sum(n_b * 1e4 * Q ** 2 / (m_b * M0 * r) for (n_b, m_b), r in zip(bands, rates)) * H_E2
            gb = sum(n_b * 1e4 * Q ** 2 / (m_b * M0 * r) for (n_b, m_b), r in zip(bands, rates_b)) * H_E2
            n_erg = max(s["N_Mg_interface"] - N_D, 0.0)
            r_erg = [T.erginsoy_inv_tau(n_erg, m_b) for _, m_b in bands]
            g_erg = sum(n_b * 1e4 * Q ** 2 / (m_b * M0 * r) for (n_b, m_b), r in zip(bands, r_erg)) * H_E2
            row[alab] = {"rates_per_band": rates, "g_neutral": g, "g_neutral_born": gb, "g_erginsoy_s1": g_erg,
                         "s_equivalent": g_erg / g, "strongest_centre_over_unitary_limit": perc,
                         "mobility_ratio_light_heavy": (rates[0] * bands[0][1] / (rates[1] * bands[1][1])) if len(bands) > 1 else None}
            print("%-20s a*=%s  g_neutral=%.2f (Born %.2f)  Erginsoy s=1 %.2f  -> s_eq=%.2f  strongest/unitary %s"
                  % (key, alab, g, gb, g_erg, g_erg / g, ["%.2f" % x for x in perc]), flush=True)
        print("   p_model %.2e  neutral Mg sheets %s" % (p_model, row["neutral_Mg_sheet_cm2_within_gas"]), flush=True)
        out[key] = row
        json.dump(out, open(os.path.join(R, "neutral_2d.json"), "w"), separators=(",", ":"))
