"""How warm are the gases where their conductance is read, and what does the heat change?

The Fermi energy of the heavy holes is only 4 to 13 meV (T_F = 51 to 155 K). B and C reach their
lowest resistance near 90 to 110 K, above T_F, D at 60 to 80 K, about half of T_F, and E and P3 at
20 to 24 K, below 0.2 T_F. Three consequences are computed here.

1. Short-range centres at the quantum limit: 1/tau = 4 hbar n / m at every energy, so heat does not
   change the quantum-limit g = pi p / (2 n) (checked numerically below with the same thermal average).
2. Charged centres: a warm gas screens less. The static polarizability at temperature T is the
   T = 0 one averaged over the chemical potential (Maldague, Surf. Sci. 73, 296 (1978)),
       Pi(q, T, mu) = int dmu' Pi0(q, mu') / (4 kT cosh^2((mu - mu') / 2kT)),
   with mu set by the band density, n = D kT ln(1 + exp(mu / kT)), D = m / (pi hbar^2).
   The ionized barrier Mg and the charged centres of the cap (run_charged_sc.py) are then
   rescattered with exact partial waves at each energy, and the conductance is the thermal average
       sigma = sum_bands (e^2 / m) D int E tau(E) (-df/dE) dE   (each band at its own density).
3. Phonons: E keeps its Hall density from 20 to 200 K (Ng et al.), so the rise of its resistance
   above its low-temperature value (Zhang et al. Fig. 3(b), digitized) bounds its phonon
   resistance from above. For acoustic phonons in a thin gas 1/tau = 3 m Xi^2 kT b / (16 hbar^3 rho v^2)
   does not depend on density, so R_ph scales as m^2 b / p, with b proportional to p^(1/3) here;
   this carries the bound from E to B, C and D at the temperatures where they are read.
usage: python3 scripts/run_hot_gas.py [--cap-only] [sample ...] -> results/hot_gas.json (merged per sample)
(the release runs B and C in full and D, D AlN below, E and P3 with --cap-only, where the ionized
barrier Mg gives g >= 54 and is read at T/T_F <= 0.6; about 40 min per sample in full)"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
sys.path.insert(0, HERE)
from holegas import transport as T  # noqa: E402
from holegas.prb import scatter2d as S  # noqa: E402
from holegas.prb.constants import HBAR, M0, PI, Q  # noqa: E402
from gas_profiles import profile, SAMP  # noqa: E402

KB = 1.380649e-23
R = os.path.join(HERE, "..", "results")
SH = json.load(open(os.path.join(R, "sixband_shares.json")))
CSC = json.load(open(os.path.join(R, "charged_sc.json")))
RT = json.load(open(os.path.join(HERE, "..", "data", "zhang2026_fig3b_RT_digitized.json")))
D_GRID = np.array([0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0])
W_GAS = 2.0
READ = {"Zheng B": [90.0], "Zheng C": [110.0, 250.0], "Zheng D": [70.0], "Zheng D AlN below": [70.0],
        "Zheng E / Ng": [20.0], "Patelli 860C": [24.0]}


def r3(x):
    return float("%.3g" % x) if np.isfinite(x) else None


def mu_of(n_m2, m, kT):
    D = m / (PI * HBAR ** 2)
    x = n_m2 / (D * kT)
    return kT * (x + np.log1p(-np.exp(-x)))          # inverse of n = D kT ln(1 + e^(mu/kT))


class WarmGas(T.Gas):
    """Gas with the finite-temperature static polarizability of each band."""

    def __init__(self, bands, temp):
        super().__init__(bands)
        self.kT = KB * temp
        self.mu = [mu_of(b["n_s_cm2"] * 1e4, b["m_over_m0"] * M0, self.kT) for b in self.bands]
        self._pol = {}

    def polar(self, q):
        tot = 0.0
        for bd, mu in zip(self.bands, self.mu):
            m = bd["m_over_m0"] * M0
            D = m / (PI * HBAR ** 2)
            lo, hi = max(mu - 30 * self.kT, 1e-6 * self.kT), mu + 30 * self.kT
            if hi <= lo:
                continue
            mp = np.linspace(lo, hi, 1500)
            w = 1.0 / (4 * self.kT * np.cosh((mu - mp) / (2 * self.kT)) ** 2)
            kp = np.sqrt(2 * m * mp) / HBAR
            p0 = np.where(q <= 2 * kp, 1.0, 1.0 - np.sqrt(np.clip(1.0 - (2 * kp / q) ** 2, 0, 1)))
            tot += D * np.trapezoid(p0 * w, mp)
        return tot

    def u_of_q(self, q, d_nm):
        v = Q ** 2 / (2.0 * self.eps_r * T.EPS0 * q)
        ff = S.form_factor_remote(q, self.b) if d_nm > 0 else S.form_factor_carrier(q, self.b)
        eps = 1.0 + Q ** 2 * self.polar(q) / (2.0 * self.eps_r * T.EPS0 * q) * S.form_factor_carrier(q, self.b)
        return v * np.exp(-q * d_nm * 1e-9) * ff / eps


def thermal_g(gas, centres, temp, sigma_fn=None):
    """Thermally averaged g; sigma_fn(k, m) gives a per-centre cross section (m) for tests."""
    kT = KB * temp
    sig = 0.0
    for i, bd in enumerate(gas.bands):
        m = bd["m_over_m0"] * M0
        n = bd["n_s_cm2"] * 1e4
        D = m / (PI * HBAR ** 2)
        mu = mu_of(n, m, kT)
        emax = max(mu, 0) + 12 * kT
        E = np.concatenate([np.geomspace(2e-3, 0.25, 6)[:-1], np.linspace(0.25, 1.0, 11)]) * emax
        tau = []
        for e in E:
            k = np.sqrt(2 * m * e) / HBAR
            v = HBAR * k / m
            rate = 0.0
            for Z, N, d in centres:
                if N <= 0:
                    continue
                if sigma_fn is not None:
                    st = sigma_fn(k, m)
                else:
                    V = Z * gas.v_of_r(T.R_GRID, d)
                    st = T.sigma_tr(k, T.phase_shifts(k, m, T.R_GRID, V, m_max=25, skip_below=1e-5))
                rate += v * N * 1e4 * st
            tau.append(1.0 / rate)
        tau = np.array(tau)
        x = np.clip((E - mu) / kT, -200, 200)
        mdf = np.exp(x) / (kT * (1 + np.exp(x)) ** 2)
        sig += Q ** 2 / m * D * np.trapezoid(E * tau * mdf, E)
    return sig * T.H_OVER_E2


def centres_of(name, below):
    pr = profile(name, below)
    z, dz = pr["z"], pr["dz"]
    bar = pr["barrier"] & (z < 0)
    sheet = pr["na_ion"] * dz * 1e14
    bins = np.zeros(len(D_GRID))
    for zz, ss in zip(z[bar], sheet[bar]):
        bins[np.argmin(np.abs(D_GRID - (-zz)))] += ss
    cen_bar = [(-1, float(n), float(d)) for n, d in zip(bins, D_GRID) if n > 0]
    cap = (z > 0) & (z < W_GAS)
    cen_cap = [(-1, float(pr["na_ion"][cap].sum() * dz * 1e14), 0.0), (+1, float(pr["nd"][cap].sum() * dz * 1e14), 0.0)]
    return cen_bar, cen_cap


def phonon_bound():
    e = np.array(RT["E"])
    base = float(np.mean(e[(e[:, 0] >= 10) & (e[:, 0] <= 60), 1]))
    out = {"E_base_ohm_10_60K": r3(base)}
    sE, mE = SAMP["Zheng E / Ng"]["p2DHG"], SH["Zheng E / Ng"]["m_heavy"]
    for name, tr in (("Zheng B", 90.0), ("Zheng C", 110.0), ("Zheng D", 70.0)):
        win = e[(e[:, 0] >= tr - 10) & (e[:, 0] <= tr + 10), 1]
        dR = max(float(np.mean(win)) - base, 0.0)
        p, m = SAMP[name]["p2DHG"], SH[name]["m_heavy"]
        scale = (m / mE) ** 2 * (p / sE) ** (1 / 3) * (sE / p)
        rx = dR * scale
        out[name] = {"T_K": tr, "E_rise_ohm": r3(dR), "scale_E_to_sample": r3(scale), "R_phonon_max_ohm": r3(rx),
                     "R_low_ohm": SAMP[name]["R_low"], "phonon_share_max": r3(rx / SAMP[name]["R_low"])}
    return out


def summary(out):
    """Quantum-limit g of run_closure.py (all allowances) with the charged centres taken warm."""
    cl = json.load(open(os.path.join(R, "closure.json")))
    res = {}
    for key, temps in READ.items():
        row = out.get(key)
        if not row or key not in cl:
            continue
        tt = "T=%g K" % temps[0]
        w = row[tt]
        inv = 1 / cl[key]["g_limit_all_allowances"]
        if w["g_barrier"] is not None:
            inv += 1 / w["g_barrier"] - 1 / row["g_barrier_T0"]
        inv += 1 / w["g_cap_charged"] - 1 / row["g_cap_charged_T0"]
        res[key] = {"T_K": temps[0], "g_limit_all_allowances_cold": cl[key]["g_limit_all_allowances"],
                    "g_limit_all_allowances_warm_charges": r3(1 / inv)}
    return res


def main(keys, cap_only=False):
    path = os.path.join(R, "hot_gas.json")
    out = json.load(open(path)) if os.path.exists(path) else {}
    out["phonon_bound_from_E"] = phonon_bound()
    for key in keys:
        temps = READ[key]
        name, below = key.replace(" AlN below", ""), key.endswith("AlN below")
        p = SAMP[name]["p2DHG"]
        sh = SH[name]
        lh = sh["light_share"]
        bands = [((1 - lh) * p, sh["m_heavy"])] + ([(lh * p, sh["m_light"])] if lh > 1e-3 else [])
        cen_bar, cen_cap = centres_of(name, below)
        g0 = CSC[key]["g_barrier"] if cap_only else T.conductance(T.Gas(bands), cen_bar)["g"]
        g0c = T.conductance(T.Gas(bands), cen_cap)["g"]
        mh = sh["m_heavy"] * M0
        ef = PI * HBAR ** 2 * (1 - lh) * p * 1e4 / mh
        row = {"EF_heavy_meV": r3(ef / Q * 1e3), "TF_heavy_K": r3(ef / KB), "g_barrier_T0": r3(g0),
               "g_barrier_T0_charged_sc": r3(CSC[key]["g_barrier"]), "g_cap_charged_T0": r3(g0c)}
        nq = 0.5 * p                                               # a test density of quantum-limit centres
        g_ql = thermal_g(T.Gas(bands), [(0, nq, 0.0)], temps[-1], sigma_fn=lambda k, m: 4.0 / k)
        row["quantum_limit_check"] = {"g_thermal": r3(g_ql), "pi_p_over_2n": r3(PI * p / (2 * nq))}
        for tt in temps:
            gw = WarmGas(bands, tt)
            gb = float("nan") if cap_only else thermal_g(gw, cen_bar, tt)
            gc = thermal_g(gw, cen_cap, tt)
            row["T=%g K" % tt] = {"T_over_TF": r3(tt / (ef / KB)), "g_barrier": r3(gb), "g_cap_charged": r3(gc),
                                  "barrier_rate_ratio": r3(g0 / gb), "cap_rate_ratio": r3(g0c / gc)}
        out = json.load(open(path)) if os.path.exists(path) else out
        out["phonon_bound_from_E"] = phonon_bound()
        out[key] = row
        out["summary_closure_warm"] = summary(out)
        print(key, row, flush=True)
        json.dump(out, open(path, "w"), indent=1)


if __name__ == "__main__":
    args = sys.argv[1:]
    cap = "--cap-only" in args            # D, E, P3: charged centres in the gas only (barrier Mg g >= 54 there)
    args = [a for a in args if a != "--cap-only"]
    main(args or list(READ), cap)
