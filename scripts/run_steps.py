"""Steps at the interface, counted with the fixed charge that moves with them.

The usual formula takes the potential of a step of height h as h times the mean field e p / 2 eps of the holes (run_budget_xc.py up to version 1.44.0). At a nitride
interface a step moves two things at once: the wall (valence-band offset W) and the fixed polarization charge s that attracts the holes. Raised by h into the
gas, the wall pushes the holes up by h W |psi(0)|^2, and the charge, now closer, pulls them down. For a ripple of wave number q (first order in h)
    M_ij(q)/h = W psi_i(0) psi_j(0) - (e^2 s / 2 eps) int psi_i psi_j sgn(z) exp(-q|z|) dz .
Reviews of electron gases ask for this (Hong, Neal, Mou, Semicond. Sci. Technol. 41, 063001 (2026)). The holes then move along the plane (static response at the wave number q, with
exchange and correlation of the gas with its thickness, run_ion_spread.thick_field) and across it (mixing with 19 higher subbands). W(q), the hidden matrix element, enters the golden rule.
Strain: the barrier is stretched to fit the GaN, so a ripple also strains the crystal around it. This shifts the valence-band edge and makes extra piezoelectric charge (Quang et al., Phys.
Rev. B 72, 245303 (2005), for electrons). Here the strain is solved exactly to first order in h for a hexagonal crystal with the elastic constants of GaN (strain()), with
the edge shift -(D1 + D3) e_zz - (D2 + D4)(e_xx + e_yy); D1 + D3 = 5.8 or 4.5 eV, D2 + D4 = -0.8 or 0.4 eV (Vurgaftman et al. 2001; Vurgaftman and Meyer 2003).
Checks: 'corrugated', the splitting of the two waves +-q/2 on an (x, z) grid with a rippled wall and a rippled sheet of charge of finite height, a separate
calculation; 'electrons', the AlN/GaN gas of Hong et al. (2.2e13 cm^-2, rms height 0.21 nm, size 3 nm, exponential correlation, mobility 9900 cm^2/Vs in
their full calculation and 9100 measured).
Then: g for steps of rms height 0.26 nm; the height that closes the gap of each gas (known centres and Drude g of budget_xc.json); the height at which undoped GaN/AlN would have
190 cm^2/Vs; the changes for +-20 % of s and of W, z mass 1.6 to 2.1, exponential correlation; the part of second order in h; the strength against the Al fraction.
usage: python3 scripts/run_steps.py [corrugated] -> results/steps.json (about 15 min)"""
import json
import os
import sys

import numpy as np
from scipy.linalg import eigh_tridiagonal

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "src"))
import run_ion_spread as sp  # noqa: E402
from holegas import build as B, materials as MM  # noqa: E402

R = os.path.join(HERE, "..", "results")
H2, E2, PI, MZ = 76.1996, 1439.96 / 10.4, np.pi, 1.88
TH = (np.arange(300) + 0.5) / 300 * PI
LS = (1.5, 2.0, 2.5, 3.0, 4.0)
GASES = (("B", "Zheng B", False), ("C", "Zheng C", False), ("D, AlN below", "Zheng D", True), ("D, AlN on top", "Zheng D", False),
         ("E", "Zheng E / Ng", False), ("P1", "Patelli pristine", False), ("P2", "Patelli 780C", False), ("P3", "Patelli 860C", False), ("P4", "Patelli 900C", False))
r3 = lambda v: float("%.3g" % v)  # noqa: E731


def subbands(z, U, mz, n=20):
    dz = z[1] - z[0]
    t = H2 / 2 / dz ** 2 / mz
    w, v = eigh_tridiagonal(U + 2 * t, np.full(len(z) - 1, -t), select="i", select_range=(0, n - 1))
    return w, v / np.sqrt(dz)


def waves(p):
    return 2 * np.sqrt(2 * PI * p) * np.sin(TH / 2)


CIJ = dict(C11=390.0, C12=145.0, C13=106.0, C33=398.0, C44=105.0)          # GaN, GPa
EPZ = dict(e31=-0.49, e33=0.73, e15=-0.30)                                 # GaN, C/m^2
DEF = ((5.8, -0.8), (4.5, 0.4))                                            # D1 + D3, D2 + D4 (eV)


def strain(q, zout, x, D):
    """hole energy per step height (meV/nm) from the strain around a ripple of wave number q in an Al(x)Ga(1-x)N wall: (edge shift, extra piezoelectric charge).
    Elastic equilibrium in Fourier space; the wall material brings its stress-free strain (ex, ex, ez). The part of a flat step (moved wall and moved sheet of charge) is taken out."""
    c, e = CIJ, EPZ
    ex, ez = x * (3.112 / 3.189 - 1), x * (4.982 / 5.185 - 1)
    n, dz = 2 ** 13, 0.03
    k = 2 * PI * np.fft.fftfreq(n, dz)
    k[0] = 1e-9
    sx, sz = (c["C11"] + c["C12"]) * ex + c["C13"] * ez, 2 * c["C13"] * ex + c["C33"] * ez
    a, b, d = c["C11"] * q * q + c["C44"] * k ** 2, (c["C13"] + c["C44"]) * q * k, c["C44"] * q * q + c["C33"] * k ** 2
    fx, fz, det = -1j * q * sx, -1j * k * sz, a * d - b * b
    ux, uz = (d * fx - b * fz) / det, (a * fz - b * fx) / det
    exx, ezz = 1j * q * ux, 1j * k * uz - sz / c["C33"]                      # without the delta function of a flat step
    P_x, P_z = e["e15"] * 1j * (k * ux + q * uz), e["e31"] * exx + e["e33"] * ezz
    phi = -(1j * q * P_x + 1j * k * P_z) / (q * q + k * k) * 1e-9 / (8.854e-12 * 10.4)
    z = np.arange(n) * dz
    o = np.argsort(np.where(z > n * dz / 2, z - n * dz, z))
    zs = np.where(z > n * dz / 2, z - n * dz, z)[o]
    back = lambda f: np.interp(zout, zs, (np.fft.ifft(f).real / dz)[o])  # noqa: E731
    return -1e3 * (D[0] * back(ezz) + D[1] * back(exx)), 1e3 * back(phi)


def element(z, U, off, s, p, m, q, mz=MZ, eps2=E2, xc=0.0, across=True, sheet=True, n=20, strained=None):
    """hidden and bare matrix element per step height (meV/nm). z: middle of the grid cells, interface between two cells at 0."""
    dz = z[1] - z[0]
    w, psi = subbands(z, U, mz, n)
    kF, P = np.sqrt(2 * PI * p), psi[:, [0]] * psi
    i0 = int(np.argmin(np.abs(z - dz / 2)))
    wall = off * 0.5 * (P[i0] + P[i0 - 1])
    n = n if across else 1
    c, r = np.cos((np.arange(48) + 0.5) / 48 * 2 * PI), np.sqrt((np.arange(16) + 0.5) / 16) * kF
    dist = np.abs(z[:, None] - z[None, :])
    hid, bare = [], []
    for k in q:
        M = wall + (dz * (P.T @ (-2 * PI * eps2 * s * np.sign(z) * np.exp(-k * np.abs(z)))) if sheet else 0)
        if strained:
            M = M + dz * (P.T @ sum(strain(k, z, *strained)))
        chi = np.array([-sp.stern(k, kF) * m / (PI * H2)] + [-2 * p * np.mean(1 / (w[j] - w[0] + H2 / 2 / m * (k * k + 2 * k * r[:, None] * c[None, :]))) for j in range(1, n)])
        K = 2 * PI * eps2 / k * dz * dz * (P[:, :n].T @ np.exp(-k * dist) @ P[:, :n])
        K[0, 0] -= 2 * PI * eps2 / k * (xc(k) if callable(xc) else min(k, kF) * xc)
        hid.append(np.linalg.solve(np.eye(n) - K * chi[None, :], M[:n])[0])
        bare.append(M[0])
    return np.array(hid), np.array(bare)


def g_steps(W, q, p, m, L, kind="gauss"):
    """g of the steps alone for an rms height of 1 nm"""
    S = PI * L * L * (np.exp(-(q * L) ** 2 / 4) if kind == "gauss" else (1 + (q * L) ** 2 / 2) ** -1.5)
    return 2 * PI * H2 / m * p / (m / H2 * np.mean((1 - np.cos(TH)) * S * W ** 2))


def second_order(z, U, off, s, L, p, m, q, x):
    """The part ~ h^2 for finite steps: lowest level E0(h) with the wall and the sheet of charge moved by +-0.26 nm (in-plane decay exp(-k|z|), the holes free to move
    across the gas), even part over h^2. Its ripple has the spectrum of h^2 for Gaussian heights. Returns the g of this part for an rms height of 1 nm, and the even part (meV/nm^2)."""
    zf = np.arange(round(-5 / 0.025), round(12 / 0.025)) * 0.025 + 0.0125
    Uf = np.interp(zf, z, U - off * (z < 0)) + off * (zf < 0)
    e0, ks, ev = subbands(zf, Uf, MZ, 1)[0][0], np.linspace(0.1, 2, 7) * np.sqrt(2 * PI * p), []
    for k in ks:
        e = [subbands(zf, Uf + off * (np.clip((h - zf) / 0.025 + 0.5, 0, 1) - np.clip(-zf / 0.025 + 0.5, 0, 1))
                      - 2 * PI * E2 * s / k * (np.exp(-k * np.abs(zf - h)) - np.exp(-k * np.abs(zf))), MZ, 1)[0][0] - e0 for h in (0.26, -0.26)]
        ev.append((e[0] + e[1]) / 2 / 0.26 ** 2)
    hid = element(z, U, off, 0.0, p, m, q, xc=x, across=False)
    W2, S = np.interp(q, ks, ev) * hid[0] / hid[1], 2 * PI * L * L / 2 * np.exp(-(q * L) ** 2 / 8)
    return 2 * PI * H2 / m * p / (m / H2 * np.mean((1 - np.cos(TH)) * S * W2 ** 2)), [ev[0], ev[3], ev[6]]


def sample(name, below):
    """grid, potential of the holes (meV), wall (meV), fixed charge (nm^-2), measured density (nm^-2)"""
    s = sp.SAMP[name]
    if name.startswith("Patelli"):
        lo, hi, xt = 1e18, 2e19, 0.2
        for _ in range(18):
            nb = np.sqrt(lo * hi)
            st = B.stack(x_bar=0.2, t_bar=18.0, t_p=100.0, Na_p=2e19, Na_bar=nb, T=150.0, t_buf=250.0)
            r = st.solve(tol=1e-5, max_outer=400, hook=B.field_lowered_levels(st))
            pm = B.sheets(st, r)["p2DHG"]
            lo, hi = (nb, hi) if pm < s["p2DHG"] else (lo, nb)
            if abs(pm / s["p2DHG"] - 1) < 0.02:
                break
    else:
        kw = dict(x_bar=s["x"], t_bar=s["t_bar"], t_p=s["t_p"], Na_p=s["Na_p"], T=150.0, t_buf=250.0, Na_bar=s["nMg_bar"] / (s["t_bar"] * 1e-7),
                  t_pint=10.0, Na_pint=s["N_Mg_interface"])
        xt = s["x"]
        if s.get("x_il"):
            kw.update(x_interlayer=s["x_il"], t_interlayer=s["t_il"], interlayer_below=below)
            xt = xt if below else 1.0
        st = B.stack(**kw)
        r = st.solve(tol=1e-5, max_outer=400, hook=B.field_lowered_levels(st))
    z = r["z"] - st.z_top + st.dz / 2
    c = (z > -6) & (z < 14)
    return z[c], -1e3 * r["Ev"][c], -1e3 * MM.alloy(xt)["Ev"], abs(MM.sheet_charge_cm2(xt)) * 1e-14, s["p2DHG"] * 1e-14


def bare_gas(off, s, p, m, mz, eps2, dz=0.05, zlo=-3.5, zhi=12.0):
    """self-consistent potential of a gas p at a wall with fixed charge s and no other charge nearby (first subband only)"""
    z = np.arange(round(zlo / dz), round(zhi / dz)) * dz + dz / 2
    n, U = np.where(z > 0, np.exp(-z), 0), None
    n = n / n.sum() / dz
    for _ in range(300):
        F = 4 * PI * eps2 * (p * (1 - np.cumsum(n) * dz) - s * (z < 0))
        V = np.cumsum(F) * dz
        V = V - V[int(np.argmin(np.abs(z)))] + np.where(z < 0, off, 0)
        U = V if U is None else 0.8 * U + 0.2 * V
        n = 0.7 * n + 0.3 * subbands(z, U, mz, 1)[1][:, 0] ** 2
    return z, U


def corrugated(z, U, off, s, h, q, nx=48):
    """splitting of the waves +-q/2 per height for a wall and a sheet of charge at h cos(q x), exact in h, without hiding"""
    import scipy.sparse as ss
    from scipy.sparse.linalg import eigsh
    c = (z > -3) & (z < 7)
    z, U, dz, Lx = z[c], U[c], z[1] - z[0], 2 * PI / q
    x, xs = (np.arange(nx) + 0.5) / nx * Lx, np.arange(400) / 400 * Lx
    hs = h * np.cos(q * xs)
    V = U[None, :] + off * np.array([np.clip((h * np.cos(q * a) - z) / dz + 0.5, 0, 1) - np.clip(-z / dz + 0.5, 0, 1) for a in x])
    for n in range(-8, 9):
        k = abs(n) * q
        f = [2 * PI * E2 * s * np.mean(np.abs(a - hs) - abs(a)) if n == 0 else -2 * PI * E2 * s / k * np.mean(np.exp(-k * np.abs(a - hs) - 1j * n * q * xs)) for a in z]
        V = V + (np.exp(1j * n * q * x)[:, None] * np.array(f)[None, :]).real
    tx, tz = H2 / 2 / MZ / (Lx / nx) ** 2, H2 / 2 / MZ / dz ** 2
    A = ss.diags([np.full(nx - 1, -tx)] * 2 + [np.full(nx, 2 * tx)], [1, -1, 0], dtype=complex).tolil()
    A[0, nx - 1] = A[nx - 1, 0] = tx                              # waves at the zone edge: phase -1 around the cell
    Bz = ss.diags([np.full(len(z) - 1, -tz)] * 2 + [np.full(len(z), 2 * tz)], [1, -1, 0])
    H = (ss.kron(A.tocsr(), ss.eye(len(z))) + ss.kron(ss.eye(nx), Bz) + ss.diags(V.ravel())).tocsc()
    w = np.sort(eigsh(H, k=2, sigma=V.min() - 5, which="LM")[0])
    return (w[1] - w[0]) / h


def main():
    bud, shares = json.load(open(os.path.join(R, "budget_xc.json"))), json.load(open(os.path.join(R, "sixband_shares.json")))
    out = {}
    for lab, name, below in GASES:
        z, U, off, s, p = sample(name, below)
        m, q, x = shares["Patelli 860C" if lab[0] == "P" else name]["m_heavy"], waves(p), sp.thick_field(*sp.charges(name, below, p)[:2], p)
        W, bare = element(z, U, off, s, p, m, q, xc=x)
        f = element(z, U, off, 0.0, p, m, q, xc=x, across=False)
        simple = 2 * PI * E2 * p * f[0] / f[1]
        inv = [max(1 / max(bud[lab]["g_Drude"]) - 1 / bud[lab]["g_all"][0], 0), max(1 / min(bud[lab]["g_Drude"]) - 1 / bud[lab]["g_all"][1], 0)]
        V = {"as calculated": (W, "gauss"), "exponential correlation": (W, "exp"), "wall only": (element(z, U, off, s, p, m, q, xc=x, sheet=False)[0], "gauss"),
             "usual formula": (simple, "gauss")}
        xw = 1.0 if lab == "D, AlN on top" else sp.SAMP[name]["x"]
        qs, dz = np.linspace(0.05, 2, 12) * np.sqrt(2 * PI * p), z[1] - z[0]
        psi2 = subbands(z, U, MZ, 1)[1][:, 0] ** 2
        for j, D in enumerate(DEF):
            ws = np.interp(q, qs, element(z, U, off, s, p, m, qs, xc=x, strained=(xw, D))[0])
            V["with strain %d" % (j + 1)], V["with strain %d, exponential" % (j + 1)] = (ws, "gauss"), (ws, "exp")
        row_strain = {"%g k_F" % v: [r3(dz * psi2 @ t) for t in strain(v * np.sqrt(2 * PI * p), z, xw, DEF[0])] for v in (0.5, 1, 1.5, 2)}
        for t, a, b, mz in (("fixed charge +20 %", 1, 1.2, MZ), ("fixed charge -20 %", 1, 0.8, MZ), ("wall +20 %", 1.2, 1, MZ), ("wall -20 %", 0.8, 1, MZ), ("z mass 1.6", 1, 1, 1.6), ("z mass 2.1", 1, 1, 2.1)):
            U2 = U + (a - 1) * off * (z < 0)                         # the wall also in the profile; the charge only on the step
            V[t] = (element(z, U2, a * off, b * s, p, m, q, mz=mz, xc=x)[0], "gauss")
        row = {"wall_meV": r3(off), "fixed_charge_cm2": r3(s * 1e14), "p_cm2": r3(p * 1e14), "bare meV/nm at q = 0.5, 1, 1.5, 2 k_F": [r3(np.interp(v * np.sqrt(2 * PI * p), q, bare)) for v in (0.5, 1, 1.5, 1.99)],
               "strain, edge shift and charge, meV/nm": row_strain, "g for 0.26 nm": {}, "height_nm closing the gap": {}}
        for t, (w, kind) in V.items():
            g1 = {L: g_steps(w, q, p, m, L, kind) for L in LS}
            row["g for 0.26 nm"][t] = {"%g nm" % L: r3(g1[L] / 0.26 ** 2) for L in LS}
            row["height_nm closing the gap"][t] = {"%g nm" % L: [r3(np.sqrt(g1[L] * i)) for i in inv] for L in LS}
        so = {L: second_order(z, U, off, s, L, p, m, q, x) for L in LS}
        row["second order, meV/nm^2 at q = 0.1, 1.05, 2 k_F"] = [r3(v) for v in so[2.0][1]]
        row["second order, g for 0.26 nm"] = {"%g nm" % L: r3(so[L][0] / 0.26 ** 4) for L in LS}
        # height with first and second order together
        both = {}
        for L in LS:
            a1, a2 = 1 / g_steps(W, q, p, m, L), 1 / so[L][0]
            both["%g nm" % L] = [r3(np.sqrt((-a1 + np.sqrt(a1 * a1 + 4 * a2 * i)) / 2 / a2)) for i in inv]
        row["height_nm closing the gap"]["with second order"] = both
        out[lab] = row
        print(lab, json.dumps(row), flush=True)
        if "corrugated" in sys.argv and lab in ("C", "E", "D, AlN below", "D, AlN on top"):
            out.setdefault("corrugated", {})[lab] = {"q=%g/nm" % k: {"first order": r3(abs(one_hole(z, U, off, s, k))), **{"h=%g nm" % h: r3(corrugated(z, U, off, s, h, k)) for h in (0.05, 0.13, 0.26, 0.4)}} for k in (0.6, 1.2)}
            print(out["corrugated"][lab], flush=True)
        json.dump(out, open(os.path.join(R, "steps.json"), "w"), indent=1)
    # undoped GaN/AlN of Chaudhuri et al.
    st = B.gan_on_aln(13.0, phi_B=2.2, consts="BFV", T=100.0)
    r = st.solve(tol=1e-5, max_outer=120)
    a = MM.A_LAT["AlN"]
    z = r["z"] - st.z_top + st.dz / 2
    c = (z > -6) & (z < 12)
    s, off = abs(MM.alloy(1.0, a_sub=a)["P"] - MM.alloy(0.0, a_sub=a)["P"]) / 1.602176634e-19 * 1e-18, -1e3 * (MM.alloy(1.0, a_sub=a)["Ev"] - MM.alloy(0.0, a_sub=a)["Ev"])
    p, m = 0.5, 1.9
    q, g = waves(p), 190 * 0.5e14 / 2.41799e14
    W, _ = element(z[c], -1e3 * r["Ev"][c], off, s, p, m, q, xc=sp.xc_length(p))
    out["GaN/AlN 190 cm2/Vs"] = {"fixed_charge_cm2": r3(s * 1e14), "height_nm": {"%g nm" % L: r3(np.sqrt(g_steps(W, q, p, m, L) / g)) for L in LS},
                                 "exponential correlation": {"%g nm" % L: r3(np.sqrt(g_steps(W, q, p, m, L, "exp") / g)) for L in LS}}
    print(out["GaN/AlN 190 cm2/Vs"], flush=True)
    # electrons, AlN/GaN of Hong et al.
    e2, n, m = 1439.96 / 9.5, 0.22, 0.2
    q, el = waves(n), {}
    mu = lambda w: r3(g_steps(w, q, n, m, 3.0, "exp") / 0.21 ** 2 / n / 1e14 * 2.41799e14)  # noqa: E731
    for s in (0.5, 0.55, 0.64):
        z, U = bare_gas(1900.0, s, n, m, m, e2)
        el["fixed charge %g e13" % (s * 10)] = {"wall and charge": mu(element(z, U, 1900.0, s, n, m, q, m, e2, across=False)[0]), "wall only": mu(element(z, U, 1900.0, s, n, m, q, m, e2, across=False, sheet=False)[0]),
                                               "usual formula": mu(2 * PI * e2 * n * q / (q + 2 * m * e2 / H2))}
    out["electrons, mobility cm2/Vs"] = {**el, "Hong et al., full, linear 1, linear 2, measured": [9900, 1500, 110000, 9100]}
    print(out["electrons, mobility cm2/Vs"], flush=True)
    # strength against the Al fraction: gas of fixed density at Al(x)Ga(1-x)N, no other charge nearby
    out["Al fraction"] = {}
    for p in (0.05, 0.1):
        for x in (0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.7, 1.0):
            off, s = -1e3 * MM.alloy(x)["Ev"], abs(MM.sheet_charge_cm2(x)) * 1e-14
            z, U = bare_gas(off, s, p, 1.85, MZ, E2)
            if s < p:
                continue
            q = waves(p)
            W, _ = element(z, U, off, s, p, 1.85, q, xc=sp.xc_length(p))
            out["Al fraction"].setdefault("p=%g e12" % (p * 100), {})["%g" % x] = r3(g_steps(W, q, p, 1.85, 2.5) / 0.26 ** 2)
    print(out["Al fraction"], flush=True)
    out["anneal"] = anneal(out, bud)
    print(out["anneal"], flush=True)
    json.dump(out, open(os.path.join(R, "steps.json"), "w"), indent=1)


def anneal(out, bud):
    """exponent k of the mobility, mu ~ p^k, in the wafer of Patelli et al.: steps, and the known centres without steps (weights of P3)"""
    a, b = bud["anneal"], bud["P3"]
    lp = np.log([out[n]["p_cm2"] for n in ("P1", "P2", "P4", "P3")])
    row = {"steps": {"%g nm" % L: r3(np.polyfit(lp, np.log([out[n]["g for 0.26 nm"]["as calculated"]["%g nm" % L] for n in ("P1", "P2", "P4", "P3")]) - lp, 1)[0]) for L in LS}, "known centres": []}
    for i in (0, 1):
        for j in (0, 1):
            w = np.array([1 / b["g_charged"][i], 1 / b["g_neutral"][j], (1 if i == 0 else b["alloy_rate_left_if_hidden"]) / b["g_alloy"][i]])
            row["known centres"].append(r3(w @ np.array([a["k_charged"], a["k_neutral"][j], a["k_alloy"]]) / w.sum()))
    return row


def one_hole(z, U, off, s, k):
    """first-order element of one hole (nothing hides the step), for the comparison with 'corrugated'"""
    dz, psi = z[1] - z[0], subbands(z, U, MZ, 1)[1][:, 0] ** 2
    i0 = int(np.argmin(np.abs(z - dz / 2)))
    return off * 0.5 * (psi[i0] + psi[i0 - 1]) - 2 * PI * E2 * s * dz * np.sum(psi * np.sign(z) * np.exp(-k * np.abs(z)))


if __name__ == "__main__":
    main()
