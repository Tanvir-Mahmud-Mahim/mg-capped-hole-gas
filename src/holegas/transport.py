"""Low-temperature conductance of a two-band 2D hole gas limited by charged and
neutral Mg-related centres, with exact partial-wave cross sections.

The method follows the beyond-Born calculation of the GaN/AlN hole-mass paper
(Mahim, Mohsin and Rahman, Phys. Rev. B 114, L291304 (2026); code archived on
Zenodo): the screened potential of one centre is transformed to real space and
the phase shifts are obtained by the variable-phase method, so the strength of
the potential is not assumed small.

Screening is the static two-band RPA (Thomas-Fermi with the 2 k_F cut-off of
each band) of scatter2d.py, with the Fang-Howard form factors. It is linear
screening; where the bare potential greatly exceeds the Fermi energy this is an
approximation, and the result is compared with the Born value and with the
strong-scattering (unitary) bound to show how much it matters.

Conventions. A centre of charge Z e (Z = -1 for an ionized Mg acceptor) at
distance d from the hole gas gives a hole the potential energy Z u(r), u > 0;
Z < 0 attracts holes. Sheet densities in cm^-2, distances in nm.
"""

import numpy as np
from scipy.special import jv, yv, j0
from scipy.integrate import solve_ivp

from .prb import scatter2d as S
from .prb.constants import HBAR, M0, PI, Q

EPS0 = 8.8541878128e-12
H_OVER_E2 = 2 * PI * HBAR / Q ** 2          # 25812.8 Ohm


class Gas:
    """Two-band hole gas: list of (density cm^-2, in-plane mass m0) and the
    Fang-Howard parameter, set from the total density and the c-axis mass."""

    def __init__(self, bands, eps_r=10.4, m_z=1.88, n_depl_cm2=0.0):
        self.bands = [{"n_s_cm2": n, "m_over_m0": m} for n, m in bands]
        self.eps_r = eps_r
        p = sum(n for n, _ in bands)
        self.b = S.fang_howard_b(p, n_depl_cm2, m_z, eps_r)

    def u_of_q(self, q, d_nm):
        v = Q ** 2 / (2.0 * self.eps_r * EPS0 * q)
        ff = S.form_factor_remote(q, self.b) if d_nm > 0 else S.form_factor_carrier(q, self.b)
        return v * np.exp(-q * d_nm * 1e-9) * ff / S.dielectric(q, self.bands, self.eps_r, self.b)

    def v_of_r(self, r_m, d_nm, q_max=40e9, n_q=1500):
        key = (round(float(d_nm), 6), len(r_m), q_max, n_q)
        if not hasattr(self, "_vcache"):
            self._vcache = {}
        if key in self._vcache:
            return self._vcache[key]
        q = np.linspace(1e5, q_max, n_q)
        u = np.array([self.u_of_q(qq, d_nm) for qq in q])
        out = np.empty(len(r_m))
        for i0 in range(0, len(r_m), 500):                 # vectorized Hankel transform, in blocks
            rr = r_m[i0:i0 + 500]
            out[i0:i0 + 500] = np.trapezoid((q * u)[None, :] * j0(np.outer(rr, q)), q, axis=1) / (2.0 * PI)
        self._vcache[key] = out
        return out


def phase_shifts(k, m_kg, r, V, m_max=25, born=False, skip_below=1e-14):
    """Variable-phase method; V in J (hole potential energy). born=True returns the
    first-order phases (the 2D Born approximation)."""
    U = 2.0 * m_kg * V / HBAR ** 2
    bp = np.array([-(PI / 2.0) * np.trapezoid(U * jv(m, k * r) ** 2 * r, r) for m in range(m_max + 1)])
    if born:
        return bp
    out = np.zeros(m_max + 1)
    for m in range(m_max + 1):
        if abs(bp[m]) < skip_below:
            continue
        y = np.abs(yv(m, k * r))
        ok = np.isfinite(y) & (y < 1e50)
        if not ok.any():
            continue
        r0 = r[np.argmax(ok)]

        def rhs(rr, d, _m=m):
            Ur = np.interp(rr, r, U)
            x = k * rr
            f = np.cos(d[0]) * jv(_m, x) - np.sin(d[0]) * yv(_m, x)
            return [-(PI * rr / 2.0) * Ur * f * f]

        sol = solve_ivp(rhs, (r0, r[-1]), [0.0], rtol=1e-9, atol=1e-13, max_step=(r[-1] - r0) / 400)
        out[m] = sol.y[0, -1]
    return out


def sigma_tr(k, deltas):
    """Transport cross section (m) from phase shifts (sum over all m, delta_-m = delta_m)."""
    d = deltas
    return float((4.0 / k) * np.sum(np.sin(d[:-1] - d[1:]) ** 2))


R_GRID = np.concatenate([np.linspace(2e-12, 5e-9, 1500), np.linspace(5.01e-9, 60e-9, 1500)])


def cross_section(gas, band, Z, d_nm, born=False, m_max=25):
    """Transport cross section (m) of one centre of charge Z at distance d for one band."""
    if not hasattr(gas, "_scache"):
        gas._scache = {}
    key = (band, Z, round(float(d_nm), 6), born, m_max)
    if key in gas._scache:
        return gas._scache[key]
    gas._scache[key] = _cross_section(gas, band, Z, d_nm, born, m_max)
    return gas._scache[key]


def _cross_section(gas, band, Z, d_nm, born=False, m_max=25):
    bd = gas.bands[band]
    k = S.fermi_wavevector(bd["n_s_cm2"])
    V = Z * gas.v_of_r(R_GRID, d_nm)
    dl = phase_shifts(k, bd["m_over_m0"] * M0, R_GRID, V, m_max=m_max, born=born)
    return sigma_tr(k, dl)


def conductance(gas, centres, born=False, extra_inv_tau=None):
    """Dimensionless conductance g = sigma / (e^2/h) and band mobilities.

    centres: list of (Z, sheet density cm^-2, distance nm). Each band's transport
    rate is 1/tau = v_F sum_j N_j sigma_tr,j (independent centres, no interband
    scattering). extra_inv_tau: optional list of additional rates (1/s) per band."""
    out = []
    sig = 0.0
    for i, bd in enumerate(gas.bands):
        if bd["n_s_cm2"] <= 0:
            out.append(None)
            continue
        k = S.fermi_wavevector(bd["n_s_cm2"])
        m = bd["m_over_m0"] * M0
        vF = HBAR * k / m
        rate = 0.0
        for Z, N, d in centres:
            if N <= 0:
                continue
            rate += vF * N * 1e4 * cross_section(gas, i, Z, d, born=born)
        if extra_inv_tau is not None:
            rate += extra_inv_tau[i]
        tau = 1.0 / rate if rate > 0 else np.inf
        mu = Q * tau / m * 1e4
        sig += bd["n_s_cm2"] * 1e4 * Q * Q * tau / m
        out.append({"mu_cm2Vs": mu, "kF_l": k * vF * tau})
    return {"g": sig * H_OVER_E2, "R_sh_ohm": 1.0 / sig if sig > 0 else np.inf, "bands": out}


def erginsoy_inv_tau(N3d_cm3, m_over_m0, eps_r=10.4):
    """Neutral-impurity scattering rate (1/s), Erginsoy, Phys. Rev. 79, 1013 (1950):
    1/tau = 20 N a_B hbar / m with the hydrogenic radius a_B = 4 pi eps hbar^2 / (m e^2).
    A three-dimensional formula, used for centres inside the gas as an estimate."""
    m = m_over_m0 * M0
    aB = 4 * PI * eps_r * EPS0 * HBAR ** 2 / (m * Q ** 2)
    return 20.0 * N3d_cm3 * 1e6 * aB * HBAR / m
